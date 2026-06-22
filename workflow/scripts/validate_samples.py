from pathlib import Path
import csv
import re


ID_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
NULL_VALUES = {"", ".", "NA", "na", "None", "none"}


def split_paths(value):
    return [Path(part.strip()) for part in value.split(",") if part.strip()]


def check_bowtie2_index(prefix):
    prefix = Path(prefix)
    small = [Path(f"{prefix}.{suffix}.bt2") for suffix in ("1", "2", "3", "4")]
    large = [Path(f"{prefix}.{suffix}.bt2l") for suffix in ("1", "2", "3", "4")]
    if not (all(path.exists() for path in small) or all(path.exists() for path in large)):
        return f"Bowtie2 index not found for prefix: {prefix}"
    return None


errors = []
samplesheet = Path(snakemake.input.samplesheet)
with samplesheet.open(newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

required = {
    "sample",
    "condition",
    "replicate",
    "role",
    "control",
    "fastq_r1",
    "fastq_r2",
}
if not rows:
    errors.append(f"Sample sheet is empty: {samplesheet}")
elif required - set(rows[0]):
    errors.append(
        "Missing columns: " + ", ".join(sorted(required - set(rows[0])))
    )

seen = set()
for row_number, row in enumerate(rows, start=2):
    sample = row.get("sample", "")
    condition = row.get("condition", "")
    role = row.get("role", "").lower()

    if not ID_PATTERN.match(sample):
        errors.append(
            f"Line {row_number}: invalid sample ID '{sample}'. "
            "Use letters, numbers, dot, underscore, or hyphen."
        )
    if sample in seen:
        errors.append(f"Line {row_number}: duplicate sample ID '{sample}'")
    seen.add(sample)
    if not ID_PATTERN.match(condition):
        errors.append(f"Line {row_number}: invalid condition '{condition}'")
    if role not in {"target", "control"}:
        errors.append(
            f"Line {row_number}: role must be target or control, found '{role}'"
        )

    r1 = split_paths(row.get("fastq_r1", ""))
    r2 = split_paths(row.get("fastq_r2", ""))
    if not r1 or not r2:
        errors.append(f"Line {row_number}: both fastq_r1 and fastq_r2 are required")
    if len(r1) != len(r2):
        errors.append(
            f"Line {row_number}: R1/R2 lane counts differ ({len(r1)} vs {len(r2)})"
        )
    for path in r1 + r2:
        if not path.is_file():
            errors.append(f"Line {row_number}: FASTQ not found: {path}")

sample_ids = {row.get("sample", "") for row in rows}
if not any(row.get("role", "").lower() == "target" for row in rows):
    errors.append("At least one sample with role=target is required")

for row_number, row in enumerate(rows, start=2):
    control = row.get("control", "").strip()
    if control not in NULL_VALUES and control not in sample_ids:
        errors.append(
            f"Line {row_number}: control '{control}' is not another sample ID"
        )
    elif control not in NULL_VALUES:
        control_role = next(
            (
                item.get("role", "").lower()
                for item in rows
                if item.get("sample", "") == control
            ),
            "",
        )
        if control_role != "control":
            errors.append(
                f"Line {row_number}: referenced control '{control}' "
                "must have role=control"
            )

reference = snakemake.config.get("reference", {})
index_error = check_bowtie2_index(reference.get("bowtie2_index", ""))
if index_error:
    errors.append(index_error)

for key in ("chrom_sizes",):
    path = Path(reference.get(key, ""))
    if not path.is_file():
        errors.append(f"Reference file not found ({key}): {path}")

for key in ("blacklist_bed", "tss_bed"):
    value = reference.get(key, "")
    if value and not Path(value).is_file():
        errors.append(f"Optional reference file not found ({key}): {value}")

spikein = snakemake.config.get("spikein", {})
if spikein.get("enabled", False):
    index_error = check_bowtie2_index(spikein.get("bowtie2_index", ""))
    if index_error:
        errors.append(index_error)

seacr = snakemake.config.get("peak_calling", {}).get("seacr", {})
if seacr.get("enabled", False):
    script = Path(seacr.get("script", ""))
    if not script.is_file():
        errors.append(f"SEACR script not found: {script}")

if errors:
    raise ValueError("Input validation failed:\n- " + "\n- ".join(errors))

Path(snakemake.output[0]).parent.mkdir(parents=True, exist_ok=True)
Path(snakemake.output[0]).touch()
