"""Adapter for the bundled original AMRG_TOOL.

Gcluster exposes ARG and VF only.  The bundled AMRG_TOOL historically names
its VFDB branch ``MRG``; Gcluster maps that legacy branch to VF.  To avoid a
second annotation pass, this adapter writes the prepared Gcluster CDS and
feature coordinates into AMRG_TOOL's expected Whole_gene/Whole_TFT layout and
runs the original workflow with ``-Ss T`` (skip sequence processing).
"""
from collections import defaultdict
from pathlib import Path
import os
import re
import subprocess

from gcluster.core.common import dump, tsv


def _db_path(cfg, key):
    raw = cfg.get(key, "").strip()
    if not raw:
        raise RuntimeError(f"{key} is not configured in program_paths.conf")
    p = Path(raw).expanduser().resolve()
    for name in ("seq_file.fasta", "id_list"):
        if not (p / name).is_file() or (p / name).stat().st_size == 0:
            raise RuntimeError(f"{key} is incomplete: expected non-empty {p / name}")
    return p


def _resolved_executable(runner, key):
    """Resolve a configured executable to an absolute path, including Conda tools."""
    cmd = runner.argv(key)
    if len(cmd) == 1:
        return str(Path(cmd[0]).resolve())
    # Runner.argv returns: conda run ... <environment> <executable>.
    probe = cmd[:-1] + ["which", cmd[-1]]
    result = subprocess.run(probe, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, timeout=60)
    if result.returncode:
        raise RuntimeError(f"Cannot resolve {key} inside its configured Conda environment: "
                           + (result.stderr or result.stdout)[-1500:])
    path = result.stdout.strip().splitlines()[-1] if result.stdout.strip() else ""
    if not path or not Path(path).is_file():
        raise RuntimeError(f"Configured {key} did not resolve to an executable path: {path!r}")
    return str(Path(path).resolve())


def check(runner, arg=False, vf=False):
    cfg = runner.cfg
    home = Path(cfg.get("AMRG_TOOL_HOME", "")).expanduser()
    script = Path(cfg.get("AMRG_TOOL_SCRIPT", "")).expanduser()
    if not home.is_dir() or not script.is_file():
        raise RuntimeError("Bundled AMRG_TOOL is missing; check AMRG_TOOL_HOME and AMRG_TOOL_SCRIPT")
    runner.probe("PERL")
    runner.probe("BLASTN")
    runner.probe("MAKEBLASTDB")
    _resolved_executable(runner, "BLASTN")
    _resolved_executable(runner, "MAKEBLASTDB")
    # Compile the real legacy entry point; this checks Bio::SeqIO and bundled Perl modules.
    cmd = runner.argv("PERL") + ["-c", str(script)]
    result = subprocess.run(cmd, cwd=home, capture_output=True, text=True, timeout=90)
    if result.returncode:
        raise RuntimeError("AMRG_TOOL Perl dependencies are unavailable:\n" + (result.stdout + result.stderr)[-3000:])
    if arg:
        _db_path(cfg, "AMRG_ARG_DB")
    if vf:
        _db_path(cfg, "AMRG_VF_DB")
    return True


def _safe_token(value, fallback="NA"):
    value = str(value or fallback)
    value = re.sub(r"[\s;#\t\r\n]+", "_", value)
    value = re.sub(r"[|]+", "_", value)
    return value or fallback


def _write_fasta_record(handle, header, sequence, width=60):
    handle.write(">" + header + "\n")
    for i in range(0, len(sequence), width):
        handle.write(sequence[i:i + width] + "\n")


def _write_prepared_inputs(db, workspace, scope):
    """Populate AMRG_TOOL Whole_gene and Whole_TFT from Gcluster's prepared CDS.

    ``Whole_gene`` contains nucleotide CDS FASTA records whose first header
    token is ``Gcluster_gene_id#product;Gcluster_genome_id.fasta``.  ``Whole_TFT``
    contains the legacy tabular feature rows used by AMRG_TOOL's result mapper.
    Coordinates are converted from Gcluster's 0-based half-open representation
    to GenBank-style 1-based inclusive coordinates.  The exact stored CDS
    nucleotide sequence is used, so split/compound CDSs need no re-annotation.
    """
    workspace = Path(workspace)
    whole_gene = workspace / "Whole_gene"
    whole_tft = workspace / "Whole_TFT"
    whole_gene.mkdir(parents=True, exist_ok=True)
    whole_tft.mkdir(parents=True, exist_ok=True)

    if scope == "local":
        selected = {r["gene"] for r in db.rows("feature")}
    elif scope == "global":
        selected = {r["id"] for r in db.rows("gene")}
    else:
        raise ValueError("functional_scope must be local or global")

    source_to_genome = {}
    total_cds = 0
    for gid in db.valid_genomes():
        contigs = {r["id"]: r for r in db.rows("contig", genome=gid)}
        genes_by_contig = defaultdict(list)
        for gene in db.rows("gene", genome=gid):
            if (gene["id"] in selected and gene["nt"]
                    and gene["feature_type"] in ("CDS", "pseudo")):
                if gene["contig"] not in contigs:
                    raise RuntimeError(f"AMRG_TOOL staging: missing contig {gene['contig']} for {gene['id']}")
                genes_by_contig[gene["contig"]].append(gene)
        if not genes_by_contig:
            continue

        # The legacy mapper expects qseqid source suffix ``;genome_id``;
        # it joins that suffix to Whole_TFT/<genome_id>.tbl and extracts FASTA
        # from Whole_gene/<genome_id>.fasta.
        source_name = gid
        gene_path = whole_gene / (source_name + ".fasta")
        tft_path = whole_tft / (source_name + ".tbl")
        with gene_path.open("w", encoding="utf-8", newline="\n") as fasta, \
                tft_path.open("w", encoding="utf-8", newline="\n") as tft:
            for contig_id in sorted(genes_by_contig):
                contig = contigs[contig_id]
                contig_label = _safe_token(contig["name"] or contig_id, contig_id)
                tft.write(f">Contig: {contig_label}\n")
                for gene in sorted(genes_by_contig[contig_id],
                                   key=lambda x: (int(x["start"]), int(x["end"]), x["id"])):
                    nt = re.sub(r"\s+", "", str(gene["nt"])).upper().replace("U", "T")
                    if not nt:
                        continue
                    if re.search(r"[^ACGTRYSWKMBDHVN]", nt):
                        raise ValueError(f"Invalid nucleotide character in prepared CDS {gene['id']}")
                    product = _safe_token(gene["product"], "hypothetical_protein")
                    gene_name = _safe_token(gene["gene_name"], "") if gene["gene_name"] else ""
                    locus_field = f"{gene_name};{gene['id']}" if gene_name else gene["id"]
                    header = f"{gene['id']}#{product};{source_name}"
                    _write_fasta_record(fasta, header, nt)

                    start0, end0 = int(gene["start"]), int(gene["end"])
                    if start0 < 0 or end0 <= start0:
                        raise ValueError(f"Invalid prepared coordinates for {gene['id']}: {start0}-{end0}")
                    if int(gene["strand"]) < 0:
                        start, end = end0, start0 + 1
                    else:
                        start, end = start0 + 1, end0
                    tft.write("\t".join((str(start), str(end), "CDS", locus_field,
                                          product, contig_label)) + "\n")
                    total_cds += 1
        source_to_genome[source_name] = gid

    return source_to_genome, total_cds



def _run_legacy_mode(runner, workspace, dbdir, analysis_mode, cutoff, threads,
                     label, extract_fasta=False):
    home = Path(runner.cfg["AMRG_TOOL_HOME"]).resolve()
    script = Path(runner.cfg["AMRG_TOOL_SCRIPT"]).resolve()
    workspace = Path(workspace).resolve()
    dbdir = Path(dbdir).resolve()
    cmd = [runner.exe("PERL"), script, "-dir", workspace, "-db", dbdir,
           "-t", analysis_mode, "-o", workspace, "-m", str(threads), "-Ss", "T"]
    if analysis_mode == "ARG":
        cmd.extend(["-ARGc", cutoff])
    elif analysis_mode == "VF":
        # Public VF selects the bundled legacy VFDB branch; -VFc sets its cutoff.
        cmd.extend(["-VFc", cutoff])
    else:
        raise ValueError("AMRG_TOOL analysis mode must be ARG or VF")
    cmd.extend(["-Ef", "T" if extract_fasta else "F"])

    env = os.environ.copy()
    env["AMRG_BLASTN"] = _resolved_executable(runner, "BLASTN")
    env["AMRG_MAKEBLASTDB"] = _resolved_executable(runner, "MAKEBLASTDB")
    runner.run(cmd, label, cwd=home, env=env)

    # Hide the legacy internal selector name from the user-facing Gcluster log.
    log = runner.out / (label + ".log")
    if analysis_mode == "VF" and log.is_file():
        content = log.read_text(encoding="utf-8", errors="replace")
        content = content.replace("RG_type: MRG", "RG_type: VF")
        log.write_text(content, encoding="utf-8")


def _rename_legacy_vf_artifacts(workspace):
    """Normalize legacy MRG-prefixed filenames to VF without changing file contents."""
    for path in sorted(workspace.rglob("*"), key=lambda p: len(p.parts), reverse=True):
        if "MRG" in path.name:
            destination = path.with_name(path.name.replace("MRG", "VF"))
            if destination.exists():
                raise RuntimeError(f"Cannot normalize legacy VF artifact; destination exists: {destination}")
            path.rename(destination)


def parse_mapping_line(line, kind, genome_id):
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) < 12 or fields[0].lower() == "qseqid":
        return None
    query, subject, gene_name, organism, compound, annotation, bitscore, evalue, identity, qcov, scov, match_len = fields[:12]
    gene_id = query.split("#", 1)[0]
    return (genome_id, gene_id, subject, gene_name, organism, compound, annotation,
            bitscore, evalue, identity, qcov, scov, match_len)


def _parse_mapping(workspace, kind, source_to_genome, db):
    filename = "ARG_cluster_mapping.txt" if kind == "ARG" else "VF_cluster_mapping.txt"
    path = workspace / filename
    rows = []
    if path.is_file():
        with path.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                query = line.split("\t", 1)[0]
                source_name = query.split(";", 1)[1] if ";" in query else ""
                gid = source_to_genome.get(source_name, "")
                parsed = parse_mapping_line(line, kind, gid)
                if parsed is None:
                    continue
                genome_id, gene_id, subject, gene_name, organism, compound, annotation, bits, ev, ident, qc, sc, mlen = parsed
                labels = [x for x in (gene_name, organism, compound, annotation) if x]
                try:
                    db.add("functional", (gene_id, kind, subject, labels,
                                           float(ident), float(qc), float(sc), float(ev), float(bits)))
                except (TypeError, ValueError):
                    pass
                rows.append(parsed)
    header = ["genome", "gene_id", "reference_id", "gene_name", "organism",
              "category", "annotation", "bitscore", "evalue", "identity",
              "query_coverage", "reference_coverage", "match_length"]
    tsv(workspace.parent / f"{kind}_hits.tsv", header, rows)
    return rows


def run(db, out, runner, args, do_arg=False, do_vf=False):
    if not do_arg and not do_vf:
        return
    check(runner, arg=do_arg, vf=do_vf)
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    source_maps = {}
    gene_count = 0
    extract_fasta = bool(getattr(args, "functional_extract_fasta", False))

    modes = []
    if do_arg:
        modes.append(("ARG", "AMRG_ARG_DB", "AMRG_ARG_CUTOFF",
                      getattr(args, "amrg_arg_cutoff", None) or runner.cfg.get("AMRG_ARG_CUTOFF", "1e-5,90,90,30"),
                      "amrg_tool_ARG"))
    if do_vf:
        modes.append(("VF", "AMRG_VF_DB", "AMRG_VF_CUTOFF",
                      getattr(args, "amrg_vf_cutoff", None) or runner.cfg.get("AMRG_VF_CUTOFF", "1e-5,70,90,30"),
                      "amrg_tool_VF"))

    for kind, db_key, cutoff_key, cutoff, label in modes:
        workspace = out / kind
        workspace.mkdir(parents=True, exist_ok=True)
        source_to_genome, count = _write_prepared_inputs(db, workspace, args.functional_scope)
        source_maps[kind] = source_to_genome
        gene_count = max(gene_count, count)
        if source_to_genome:
            _run_legacy_mode(runner, workspace, _db_path(runner.cfg, db_key), kind,
                             cutoff, args.threads, label, extract_fasta=extract_fasta)
            if kind == "VF":
                _rename_legacy_vf_artifacts(workspace)
            results[kind] = _parse_mapping(workspace, kind, source_to_genome, db)
        else:
            tsv(out / f"{kind}_hits.tsv",
                ["genome", "gene_id", "reference_id", "gene_name", "organism",
                 "category", "annotation", "bitscore", "evalue", "identity",
                 "query_coverage", "reference_coverage", "match_length"], [])
            results[kind] = []

    summary = []
    for gid in db.valid_genomes():
        row = [gid]
        for kind in ("ARG", "VF"):
            hits = results.get(kind, [])
            row.extend([sum(1 for x in hits if x[0] == gid),
                        len({x[1] for x in hits if x[0] == gid})])
        summary.append(tuple(row))
    tsv(out / "genome_ARG_VF_summary.tsv",
        ["genome", "ARG_reference_hits", "ARG_hit_genes", "VF_reference_hits", "VF_hit_genes"], summary)

    dump(out / "amrg_tool_run.json", {
        "backend": "original bundled AMRG_TOOL",
        "functional_scope": args.functional_scope,
        "input_genomes": len(db.valid_genomes()),
        "genomes_with_staged_CDS": len(set().union(*(set(m.values()) for m in source_maps.values()))) if source_maps else 0,
        "CDS_records_per_mode": gene_count,
        "extract_hit_gene_fasta": extract_fasta,
        "ARG_database": runner.cfg.get("AMRG_ARG_DB") if do_arg else None,
        "VF_database": runner.cfg.get("AMRG_VF_DB") if do_vf else None,
        "ARG_cutoff": modes[0][3] if do_arg else None,
        "VF_cutoff": modes[-1][3] if do_vf else None,
        "sequence_processing_skipped": True,
        "sequence_processing_flag": "-Ss T",
        "annotation_source": "Gcluster prepared CDS/contig records; no second Prodigal/Prokka pass",
        "legacy_note": "The bundled legacy VFDB selector/output uses MRG internally; Gcluster exposes and reports VF only. No metal-resistance analysis is performed."
    })
    db.commit()
