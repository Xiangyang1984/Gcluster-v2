# alpha.12 — 功能注释边界、tANI R profile 与多环境安装器

## 本版调整

1. 保留用户提供的原始 `AMRG_TOOL` 发行目录（`third_party/AMRG_TOOL/`），未修改原始程序与数据库文件。
2. 明确区分原始 AMRG_TOOL 与 Gcluster-native AMRG-reference BLASTN 模块，避免把两者误称为同一程序。原始 AMRG_TOOL 端到端适配尚未验收；其输入格式、ARG/MRG/VF 数据库和输出解析需单独完成。
3. 新增独立的可选 NCBI AMRFinderPlus 调用模块。数据库通过 `AMRFINDER_DB` 配置；`--plus` 可选；结果写入 `11_Functional_Annotation/AMRFinderPlus/`，不覆盖原有参考匹配结果。
4. 增加 `r` Conda profile：R 4.4.0、ape、phangorn、MASS、Matrix、reshape2、OpenMx、stringr。该 profile 默认不安装。
5. 增加 `nextflow` profile；Nextflow、R、AMRFinderPlus 可选安装到主环境。
6. 安装器支持 SonicParanoid、PanACoTA、GTDB-Tk 分别安装到独立 Conda 环境；默认安装不包含这些冲突风险较高的可选软件。
7. `program_paths.conf` 增加 AMRFinderPlus 数据库、AMRG_TOOL 原始包路径和 tANI R 包声明。
8. 继续使用普通文件结果存储，不使用 SQLite 作为 Gcluster 结果数据库。

## 安装示例

```bash
# 主环境可选依赖预检查
bash install.sh --profiles r amrfinder nextflow --solve-only

# 确认计划无核心软件降级/删除后安装
bash install.sh --profiles r amrfinder nextflow

# 冲突风险较高的软件使用独立环境
bash install.sh --profiles sonicparanoid panacota gtdbtk --solve-only
bash install.sh --profiles sonicparanoid panacota gtdbtk
```

## 验证边界

- Python 语法编译、Perl 主入口语法和现有 smoke/alpha.11 回归测试通过。
- 当前容器没有用户服务器上的 Conda 环境，未执行真实 Conda 求解或软件安装。
- AMRFinderPlus 需要用户初始化匹配版本的数据库后才能运行。
- pubAutoTree core、marker、tANI 仍须在目标服务器上分别完成真实工具/数据库端到端测试。
- 原始 AMRG_TOOL 已随包保留，但不宣称已完成 Gcluster 内部调用适配。


> Superseded by alpha.14 (the alpha.13 architecture was retained and its AMRG_TOOL staging was improved): the functional backend design was corrected to ARG + VF only. AMRG_TOOL is the original ARG/VF tool; AMRFinderPlus is an optional ARG alternative only. There is no MRG analysis feature.
