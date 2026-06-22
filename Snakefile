from pathlib import Path
import csv


shell.executable("/bin/bash")
configfile: "config/config.yaml"

BASE_DIR = Path(workflow.basedir)
ENV_FILE = str(BASE_DIR / "workflow" / "envs" / "cuttag.yaml")
SAMPLE_SHEET = config.get("samplesheet", "config/samples.tsv")
RESULTS = config.get("results_dir", "results").rstrip("/")


def read_samples(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"Sample sheet is empty: {path}")
    required = {
        "sample",
        "condition",
        "replicate",
        "role",
        "control",
        "fastq_r1",
        "fastq_r2",
    }
    missing = required - set(rows[0])
    if missing:
        raise ValueError(
            f"Sample sheet is missing required columns: {', '.join(sorted(missing))}"
        )
    return rows


SAMPLE_ROWS = read_samples(SAMPLE_SHEET)
SAMPLE_META = {row["sample"]: row for row in SAMPLE_ROWS}
SAMPLES = list(SAMPLE_META)
TARGET_SAMPLES = [s for s in SAMPLES if SAMPLE_META[s]["role"].lower() == "target"]
CONTROL_SAMPLES = [s for s in SAMPLES if SAMPLE_META[s]["role"].lower() == "control"]
CONDITIONS = sorted({SAMPLE_META[s]["condition"] for s in TARGET_SAMPLES})
CONDITION_SAMPLES = {
    condition: [
        s for s in TARGET_SAMPLES if SAMPLE_META[s]["condition"] == condition
    ]
    for condition in CONDITIONS
}

USE_SPIKEIN = bool(config.get("spikein", {}).get("enabled", False))
NORMALIZATION = config.get("coverage", {}).get("normalization", "cpm").lower()
CALL_MACS2 = bool(config.get("peak_calling", {}).get("macs2", {}).get("enabled", True))
CALL_SEACR = bool(config.get("peak_calling", {}).get("seacr", {}).get("enabled", False))
PRIMARY_CALLER = config.get("peak_calling", {}).get("primary", "macs2").lower()
MACS_BROAD = bool(config.get("peak_calling", {}).get("macs2", {}).get("broad", False))
MACS_SUFFIX = "broadPeak" if MACS_BROAD else "narrowPeak"
TSS_BED = config.get("reference", {}).get("tss_bed", "")

if PRIMARY_CALLER == "macs2" and not CALL_MACS2:
    raise ValueError("peak_calling.primary is macs2, but MACS2 is disabled")
if PRIMARY_CALLER == "seacr" and not CALL_SEACR:
    raise ValueError("peak_calling.primary is seacr, but SEACR is disabled")
if PRIMARY_CALLER not in {"macs2", "seacr"}:
    raise ValueError("peak_calling.primary must be 'macs2' or 'seacr'")
if NORMALIZATION == "spikein" and not USE_SPIKEIN:
    raise ValueError("coverage.normalization=spikein requires spikein.enabled=true")


def split_fastqs(value):
    return [part.strip() for part in value.split(",") if part.strip()]


def fastqs_for(sample, mate):
    return split_fastqs(SAMPLE_META[sample][f"fastq_{mate}"])


def control_for(sample):
    value = SAMPLE_META[sample].get("control", "").strip()
    return None if value in {"", ".", "NA", "na", "None", "none"} else value


def final_bam(sample):
    return f"{RESULTS}/alignment/{sample}/{sample}.final.bam"


def bedgraph(sample):
    return f"{RESULTS}/tracks/bedgraph/{sample}.bedGraph"


def macs_peak(sample):
    return f"{RESULTS}/peaks/macs2/{sample}_peaks.{MACS_SUFFIX}"


def seacr_peak(sample):
    mode = config["peak_calling"]["seacr"].get("stringency", "stringent")
    return f"{RESULTS}/peaks/seacr/{sample}.{mode}.bed"


def primary_peak(sample):
    return macs_peak(sample) if PRIMARY_CALLER == "macs2" else seacr_peak(sample)


def consensus_peak(condition):
    return f"{RESULTS}/peaks/consensus/{condition}.{PRIMARY_CALLER}.bed"


ALL_OUTPUTS = [
    f"{RESULTS}/multiqc/multiqc_report.html",
    f"{RESULTS}/summary/qc_summary.tsv",
    f"{RESULTS}/summary/software_versions.txt",
]

ALL_OUTPUTS += expand(f"{RESULTS}/alignment/{{sample}}/{{sample}}.final.bam.bai", sample=SAMPLES)
ALL_OUTPUTS += expand(f"{RESULTS}/tracks/bigwig/{{sample}}.bw", sample=SAMPLES)
ALL_OUTPUTS += expand(f"{RESULTS}/fragments/{{sample}}.fragments.bed.gz", sample=SAMPLES)
ALL_OUTPUTS += expand(
    f"{RESULTS}/qc/fragment_length/{{sample}}.fragment_length.png", sample=SAMPLES
)
ALL_OUTPUTS += expand(f"{RESULTS}/qc/alignment/{{sample}}.flagstat.txt", sample=SAMPLES)
ALL_OUTPUTS += expand(f"{RESULTS}/qc/alignment/{{sample}}.bowtie2.txt", sample=SAMPLES)
ALL_OUTPUTS += expand(f"{RESULTS}/qc/alignment/{{sample}}.stats.txt", sample=SAMPLES)
ALL_OUTPUTS += expand(f"{RESULTS}/qc/alignment/{{sample}}.idxstats.txt", sample=SAMPLES)
ALL_OUTPUTS += expand(f"{RESULTS}/qc/frip/{{sample}}.frip.tsv", sample=TARGET_SAMPLES)
ALL_OUTPUTS += [consensus_peak(condition) for condition in CONDITIONS]

if CALL_MACS2:
    ALL_OUTPUTS += [macs_peak(sample) for sample in TARGET_SAMPLES]
if CALL_SEACR:
    ALL_OUTPUTS += [seacr_peak(sample) for sample in TARGET_SAMPLES]
if len(TARGET_SAMPLES) >= 2:
    ALL_OUTPUTS += [
        f"{RESULTS}/qc/correlation/pearson_correlation.png",
        f"{RESULTS}/qc/correlation/spearman_correlation.png",
    ]
if TSS_BED and TARGET_SAMPLES:
    ALL_OUTPUTS += [
        f"{RESULTS}/qc/tss/tss_heatmap.png",
        f"{RESULTS}/qc/tss/tss_profile.png",
    ]


rule all:
    input:
        ALL_OUTPUTS


include: "workflow/rules/preprocess.smk"
include: "workflow/rules/alignment.smk"
include: "workflow/rules/tracks.smk"
include: "workflow/rules/peaks.smk"
include: "workflow/rules/qc.smk"
