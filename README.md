# CUT&Tag Snakemake pipeline

这是一个面向双端 CUT&Tag 数据的、可迁移到离线服务器运行的 Snakemake
流程。设计参考了 nf-core/cutandrun 1.1/3.x 和 Henikoff 实验室 CUT&Tag
分析教程，但没有照搬 Nextflow 实现。

## 流程

```text
FASTQ
  ├─ 多 lane 合并
  ├─ raw FastQC
  └─ fastp 去接头/质控
       ├─ trimmed FastQC
       ├─ Bowtie2 → 目标基因组
       │    ├─ proper-pair/MAPQ/blacklist 过滤
       │    ├─ duplicate 标记（可选去除）
       │    ├─ BAM/fragment BED
       │    ├─ CPM 或 spike-in 归一化
       │    └─ bedGraph/bigWig
       └─ Bowtie2 → spike-in 基因组（可选）

归一化 tracks
  ├─ MACS2（默认）
  ├─ SEACR 1.3（可选）
  ├─ FRiP
  ├─ replicate correlation
  ├─ TSS heatmap/profile（可选）
  ├─ condition consensus peaks
  └─ MultiQC + QC 汇总表
```

## 目录结构

```text
.
├── Snakefile
├── README.md
├── config
│   ├── config.yaml
│   └── samples.tsv
├── profiles
│   ├── local/config.yaml
│   └── slurm/config.yaml
├── resources
│   └── seacr/README.md
└── workflow
    ├── envs/cuttag.yaml
    ├── rules
    │   ├── alignment.smk
    │   ├── peaks.smk
    │   ├── preprocess.smk
    │   ├── qc.smk
    │   └── tracks.smk
    └── scripts
        ├── build_qc_summary.py
        ├── calculate_frip.py
        ├── compute_scale_factor.py
        └── validate_samples.py
```

运行后主要结果位于：

- `results/alignment/`：过滤、标记 duplicate 后的 BAM 和 BAI
- `results/fragments/`：每个样本的 fragment BED
- `results/tracks/`：归一化 bedGraph、bigWig、scale factor
- `results/peaks/`：MACS2/SEACR peaks 和 condition-level consensus peaks
- `results/qc/`：FastQC、fastp、alignment、FRiP、correlation、TSS QC
- `results/summary/qc_summary.tsv`：样本级 QC 总表
- `results/multiqc/multiqc_report.html`：MultiQC 报告

## 1. 准备样本表

编辑 `config/samples.tsv`。必须使用制表符分隔。

| 列 | 含义 |
|---|---|
| `sample` | 唯一样本 ID，仅允许字母、数字、`.`、`_`、`-` |
| `condition` | 生物学分组，用于生成 consensus peaks |
| `replicate` | 重复编号 |
| `role` | `target` 或 `control` |
| `control` | 匹配的 IgG/input 样本 ID；无对照时填 `.` |
| `fastq_r1` | R1 FASTQ 路径 |
| `fastq_r2` | R2 FASTQ 路径 |

同一个文库有多个 lane 时，用英文逗号列出文件；R1/R2 顺序必须对应：

```text
/data/L001_R1.fastq.gz,/data/L002_R1.fastq.gz
```

流程会利用 gzip multi-member 特性合并 `.fastq.gz`，不会重新压缩。

## 2. 准备本地参考文件

修改 `config/config.yaml` 中的路径。最少需要：

1. 目标基因组 Bowtie2 index prefix。
2. 与 index 完全一致的 `chrom.sizes`。
3. blacklist BED，推荐使用对应物种/版本的 ENCODE blacklist；若确实不使用可留空。

可选：

- `tss_bed`：BED6 格式的 TSS 集合；留空会跳过 TSS 图。
- spike-in Bowtie2 index：通常为实验使用的 *E. coli* 参考。
- 官方 `SEACR_1.3.sh`：放到 `resources/seacr/` 后启用。

参考基因组版本、chromosome 命名必须一致，例如不能混用 `chr1` 和 `1`。

## 3. 软件环境与离线迁移

### 推荐：联网机器上打包完整环境

```bash
mamba env create -f workflow/envs/cuttag.yaml -p ./cuttag_env
conda activate ./cuttag_env
conda install -c conda-forge conda-pack
conda-pack -p ./cuttag_env -o cuttag_env.tar.gz
```

把以下内容一起复制到离线服务器：

1. 整个 pipeline 目录。
2. `cuttag_env.tar.gz`。
3. FASTQ。
4. 目标基因组和 spike-in Bowtie2 indexes。
5. chrom.sizes、blacklist、TSS BED。
6. 若启用 SEACR，复制官方 `SEACR_1.3.sh`。

在离线服务器解包：

```bash
mkdir -p /path/to/envs/cuttag
tar -xzf cuttag_env.tar.gz -C /path/to/envs/cuttag
source /path/to/envs/cuttag/bin/activate
conda-unpack
```

此时所有工具都在同一个环境内，运行 Snakemake 时不需要
`--use-conda`，因此不会触发联网求解环境。

## 4. 运行

先编辑配置和样本表，再执行：

```bash
snakemake \
  --profile profiles/local \
  --configfile config/config.yaml
```

也可直接指定资源：

```bash
snakemake \
  --cores 32 \
  --configfile config/config.yaml \
  --rerun-incomplete \
  --printshellcmds
```

Slurm profile 需要 Snakemake 8 的 Slurm executor plugin。安装插件后，修改
`profiles/slurm/config.yaml` 中的 account/partition：

```bash
snakemake --profile profiles/slurm --configfile config/config.yaml
snakemake --profile profiles/local --configfile config/config.yaml
```

## 关键分析选择

### Duplicate

流程总是使用 `samtools markdup` 标记 duplicate 并输出 duplication metrics，
但默认不删除。CUT&Tag 文库可能在真实富集位点产生大量相同 fragments，盲目去重
会损失生物学信号。若文库复杂度和实验设计支持去重，可设置：

```yaml
alignment:
  remove_duplicates: true
```

### Spike-in

设置：

```yaml
spikein:
  enabled: true
  bowtie2_index: /local/path/ecoli
coverage:
  normalization: spikein
```

每个样本的 scale factor 为：

```text
scale_constant / properly_paired_spikein_fragments
```

若不使用 spike-in，默认按目标基因组 mapped fragments 做 CPM 归一化。

### Peak caller

MACS2 默认开启，使用 paired-end fragment 模式 `BAMPE`。组蛋白宽修饰可设置：

```yaml
peak_calling:
  macs2:
    broad: true
```

SEACR 更贴近 CUT&Tag/CUT&RUN 稀疏信号的分析习惯，但其官方脚本需要单独复制：

```yaml
peak_calling:
  primary: seacr
  seacr:
    enabled: true
    script: resources/seacr/SEACR_1.3.sh
```

`primary` 决定 FRiP 和 consensus peaks 使用哪个 caller。

默认 consensus 是所有重复 peaks 的 union。若要只保留至少两个重复都支持的
区域，可设置：

```yaml
peak_calling:
  consensus_min_replicates: 2
```

## 当前边界

- 仅支持 paired-end CUT&Tag。
- 不在流程内自动下载基因组或注释，避免离线服务器失败。
- consensus peaks 合并同一 condition 各重复的 peaks，第 4 列记录支持该区间的
  peak 数；可通过 `consensus_min_replicates` 设置最低重复支持数，但它不是 IDR。
- differential binding 不应直接依赖 peak caller 的 score。建议固定 consensus
  peak set 后，用 featureCounts/bedtools 计数，再在下游使用 DESeq2、edgeR 或
  DiffBind，并把 batch/replicate 写入设计矩阵。

## 参考实现

- [nf-core/cutandrun 1.1](https://nf-co.re/cutandrun/1.1/)
- [nf-core/cutandrun current documentation](https://nf-co.re/cutandrun/)
- [Henikoff CUT&Tag data processing and analysis tutorial](https://yezhengstat.github.io/CUTTag_tutorial/)
- [SEACR official repository](https://github.com/FredHutch/SEACR)
