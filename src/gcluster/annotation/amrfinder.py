"""Optional NCBI AMRFinderPlus ARG backend.

This is an alternative ARG caller to the bundled AMRG_TOOL. It does not replace
AMRG_TOOL's VF analysis and is run without AMRFinderPlus --plus.
"""
from pathlib import Path
from collections import Counter
from gcluster.core.common import fa_write, tsv, dump


def check(runner):
    runner.probe("AMRFINDER")
    raw = runner.cfg.get("AMRFINDER_DB", "").strip()
    if not raw:
        raise RuntimeError("AMRFINDER_DB is not configured; initialize the NCBI AMRFinderPlus database first")
    db = Path(raw).expanduser().resolve()
    if not db.is_dir() or not any(db.iterdir()):
        raise RuntimeError("AMRFINDER_DB does not point to a populated AMRFinderPlus database directory: " + str(db))
    return db


def run(db, out, runner, a):
    database = check(runner)
    out.mkdir(parents=True, exist_ok=True)
    raw_dir = out / "raw"
    raw_dir.mkdir(exist_ok=True)
    if a.functional_scope == "local":
        selected = {r["gene"] for r in db.rows("feature")}
    else:
        selected = {r["id"] for r in db.rows("gene")}
    all_hits = []
    summaries = []
    for genome in db.rows("genome", status="valid"):
        gid = genome["id"]
        contigs = list(db.select("contig", "id seq", genome=gid))
        genes = [r for r in db.rows("gene", genome=gid)
                 if r["id"] in selected and r["aa"] and r["feature_type"] == "CDS"]
        if not contigs or not genes:
            summaries.append((gid, "no eligible CDS", 0, 0))
            continue
        nuc = raw_dir / f"{gid}.fna"
        faa = raw_dir / f"{gid}.faa"
        gff = raw_dir / f"{gid}.gff"
        result = raw_dir / f"{gid}.amrfinder.tsv"
        fa_write(nuc, ((r["id"], r["seq"]) for r in contigs))
        fa_write(faa, ((r["id"], r["aa"]) for r in genes))
        with gff.open("w", encoding="utf-8") as fh:
            fh.write("##gff-version 3\n")
            for r in genes:
                start, end = int(r["start"]) + 1, int(r["end"])
                strand = "+" if int(r["strand"]) >= 0 else "-"
                fh.write("\t".join((r["contig"], "Gcluster", "CDS", str(start), str(end),
                                    ".", strand, "0", f"ID={r['id']};Name={r['id']}")) + "\n")
        cmd = [runner.exe("AMRFINDER"), "-n", nuc, "-p", faa, "-g", gff,
               "-d", database, "-o", result, "--threads", str(a.threads)]
        organism = runner.cfg.get("AMRFINDER_ORGANISM", "").strip()
        if organism:
            cmd.extend(["--organism", organism])
        runner.run(cmd, "amrfinder_" + gid)
        n = 0
        if result.is_file() and result.stat().st_size:
            with result.open(encoding="utf-8", errors="replace") as fh:
                header = fh.readline().rstrip("\r\n").split("\t")
                idx = {name: i for i, name in enumerate(header)}
                for line in fh:
                    if not line.strip():
                        continue
                    cells = line.rstrip("\r\n").split("\t")
                    def value(name):
                        i = idx.get(name)
                        return cells[i] if i is not None and i < len(cells) else ""
                    protein_id = value("Protein identifier") or value("Contig id")
                    gene_id = protein_id.split()[0]
                    symbol = value("Gene symbol")
                    seq_name = value("Sequence name")
                    accession = value("Accession of closest sequence")
                    class_name = value("Class")
                    subclass = value("Subclass")
                    method = value("Method")
                    try: identity = float(value("% Identity to reference sequence") or 0)
                    except ValueError: identity = 0.0
                    try: coverage = float(value("% Coverage of reference sequence") or 0)
                    except ValueError: coverage = 0.0
                    labels = [x for x in (symbol, class_name, subclass, seq_name, method) if x]
                    ref = accession or seq_name or symbol or gene_id
                    all_hits.append((gid, gene_id, ref, symbol, class_name, subclass, seq_name,
                                     method, identity, coverage, accession))
                    # AMRFinderPlus reports reference coverage; it does not
                    # provide a separate query-coverage percentage here.
                    db.add("functional", (gene_id, "ARG", ref, labels, identity,
                                          None, coverage, None, None))
                    n += 1
        summaries.append((gid, "completed", n, len({x[1] for x in all_hits if x[0] == gid})))
    tsv(out / "ARG_hits.tsv",
        ["genome", "gene_id", "reference_id", "gene_symbol", "class", "subclass",
         "sequence_name", "method", "identity", "reference_coverage", "accession"],
        all_hits)
    tsv(out / "ARG_genome_summary.tsv",
        ["genome", "status", "reference_hits", "hit_genes"], summaries)
    dump(out / "amrfinder_run.json", {
        "backend": "NCBI AMRFinderPlus",
        "role": "optional alternative ARG caller",
        "database": str(database),
        "plus_mode": False,
        "functional_scope": a.functional_scope,
        "interpretation": "AMRFinderPlus core AMR results only. VF analysis remains with AMRG_TOOL; no MRG analysis is provided."
    })
    db.commit()
