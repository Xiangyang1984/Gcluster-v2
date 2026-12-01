# Gcluster v2.0-alpha.5：统一 Conda 环境

## 安装

```bash
bash install.sh --dry-run
bash install.sh --solve-only
bash install.sh
conda activate gcluster2
perl Gcluster.pl check
```

默认安装 core、orthofinder、roary、panaroo、panta、proteinortho、prokka 七个软件组。软件组只是依赖清单，不对应多个环境。初次安装执行 `conda create --name gcluster2`，已存在时执行 `conda install --name gcluster2`。安装器不会删除已有环境，不允许使用 base，不会自动建立其他环境。默认允许 Python 3.10–3.12，以便 Conda 求解；可用 `--python 3.11` 固定次版本。

```bash
# 仅核心（含 BLAST、DIAMOND、MMseqs2、MCL、Prodigal、MAFFT、IQ-TREE、CairoSVG）
bash install.sh --core
# 在同一环境增装选定工具
bash install.sh --profiles roary orthofinder
# 全部工具尝试统一求解
bash install.sh --all --solve-only
bash install.sh --all
# 可选：指定单一环境名称或绝对路径（不是多个环境的父目录）
bash install.sh --core --name gcluster2
```

`--dry-run` 只打印预览（对于命名环境预览 create），`--solve-only` 调用实际 Conda 进行 dry-run，会按环境是否存在选择 create 或 install。后者可能联网下载元数据，但不安装。`--single-env` 保留为兼容参数，不再需要。

## 依赖冲突

不保证所有 Bioconda 包能在同一个环境内共存。例如现行 SonicParanoid 配方要求 Python 3.10，现行 OrthoFinder 配方要求 Python 3.11–3.14。历史兼容构建是否可用须通过真实求解确认。遇到冲突时缩小工具清单或选择兼容版本，而不是静默建立额外环境。已有环境的依赖可能被 Conda 更新；可先用 `conda list -n gcluster2 --explicit > gcluster2-packages.txt` 保存软件清单。所有选择的包须安装成功，且可执行文件、核心 Python 导入检查通过后才更新配置。

## 路径与资源

`program_paths.conf` 是唯一运行工具路径配置。安装器将清单中的所有受管程序（包括未安装的可选程序）绑定到同一个环境绝对路径，防止意外调用其他环境或系统程序。未安装的可选工具会列出，只有在使用相关功能时才要求可用。备份为 `program_paths.conf.before_install`。ARG/VF 参考 FASTA、颜色文件、公共基因组路径和外部适配器配置保留。ERAST 模型与程序、FastOMA 工作流/物种树/OMAmer 模型、GTDB 数据、pubAutoTree 和 PanACoTA 自定义适配器仍需单独准备。软件安装不等于实现这些工具的原生分析接口。无需 SQLite、MySQL 或 Redis。

## 验证

`python tests/alpha5_test.py` 使用模拟 Conda 验证单环境命令、已有环境更新、路径统一和失败时不修改配置、仅求解及 base 防护。不是实际 Conda 软件安装验证。核心生物信息学分析源码从 alpha.4 继承。本版仍是开发版。
