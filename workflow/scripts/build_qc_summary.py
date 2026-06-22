from pathlib import Path
import csv
import gzip
import json
import re


NULL_VALUES = {"", ".", "NA", "na", "None", "none"}
results = Path(snakemake.params.results)


def read_tsv_row(path):
    with Path(path).open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return rows[0] if rows else {}


def count_lines(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return sum(1 for line in handle if line.strip() and not line.startswith("#"))


def parse_flagstat(path):
    data = {"final_bam_reads": "", "properly_paired_reads": ""}
    with Path(path).open() as handle:
        text = handle.read()
    total_match = re.search(r"^(\d+) \+ \d+ in total", text, re.MULTILINE)
    proper_match = re.search(
        r"^(\d+) \+ \d+ properly paired", text, re.MULTILINE
    )
    if total_match:
        data["final_bam_reads"] = total_match.group(1)
    if proper_match:
        data["properly_paired_reads"] = proper_match.group(1)
    return data


def parse_bowtie2(path):
    with Path(path).open() as handle:
        text = handle.read()
    match = re.search(r"([\d.]+)% overall alignment rate", text)
    return match.group(1) if match else ""


def parse_markdup(path):
    data = {}
    with Path(path).open() as handle:
        for line in handle:
            if ":" not in line:
                continue
            key, value = line.rstrip().split(":", 1)
            data[key.strip()] = value.strip()
    duplication_rate = data.get("DUPLICATION RATIO", "")
    if not duplication_rate:
        try:
            duplication_rate = (
                int(data.get("DUPLICATE PRIMARY TOTAL", "0"))
                / int(data.get("EXAMINED", "0"))
            )
            duplication_rate = f"{duplication_rate:.6f}"
        except (ValueError, ZeroDivisionError):
            duplication_rate = ""
    return {
        "duplicate_primary_reads": data.get("DUPLICATE PRIMARY TOTAL", ""),
        "duplication_rate": duplication_rate,
        "estimated_library_size": data.get("ESTIMATED_LIBRARY_SIZE", ""),
    }


with Path(snakemake.input.samplesheet).open(newline="") as handle:
    sample_rows = list(csv.DictReader(handle, delimiter="\t"))

columns = [
    "sample",
    "condition",
    "replicate",
    "role",
    "control",
    "raw_reads",
    "filtered_reads",
    "bowtie2_alignment_rate",
    "final_bam_reads",
    "properly_paired_reads",
    "duplicate_primary_reads",
    "duplication_rate",
    "estimated_library_size",
    "genome_fragments",
    "spikein_fragments",
    "scale_factor",
    "normalization",
    "peak_count",
    "fragments_in_peaks",
    "frip",
]

output_rows = []
for metadata in sample_rows:
    sample = metadata["sample"]
    fastp_json = json.loads((results / "qc" / "fastp" / f"{sample}.fastp.json").read_text())
    before = fastp_json.get("summary", {}).get("before_filtering", {})
    after = fastp_json.get("summary", {}).get("after_filtering", {})
    row = {
        "sample": sample,
        "condition": metadata["condition"],
        "replicate": metadata["replicate"],
        "role": metadata["role"],
        "control": metadata["control"],
        "raw_reads": before.get("total_reads", ""),
        "filtered_reads": after.get("total_reads", ""),
        "bowtie2_alignment_rate": parse_bowtie2(
            results / "qc" / "alignment" / f"{sample}.bowtie2.txt"
        ),
    }
    row.update(parse_flagstat(results / "qc" / "alignment" / f"{sample}.flagstat.txt"))
    row.update(parse_markdup(results / "qc" / "duplicates" / f"{sample}.markdup.txt"))

    scale = read_tsv_row(results / "tracks" / "scaling" / f"{sample}.scale.tsv")
    row.update(
        {
            "genome_fragments": scale.get("genome_fragments", ""),
            "spikein_fragments": scale.get("spikein_fragments", ""),
            "scale_factor": scale.get("scale_factor", ""),
            "normalization": scale.get("method", ""),
            "peak_count": "",
            "fragments_in_peaks": "",
            "frip": "",
        }
    )

    if metadata["role"].lower() == "target":
        frip = read_tsv_row(results / "qc" / "frip" / f"{sample}.frip.tsv")
        row.update(
            {
                "peak_count": frip.get("peak_count", ""),
                "fragments_in_peaks": frip.get("fragments_in_peaks", ""),
                "frip": frip.get("frip", ""),
            }
        )
    output_rows.append(row)

output = Path(snakemake.output.tsv)
output.parent.mkdir(parents=True, exist_ok=True)
with output.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
    writer.writeheader()
    writer.writerows(output_rows)
