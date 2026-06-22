from pathlib import Path
import gzip
import subprocess


def count_lines(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        return sum(1 for line in handle if line.strip() and not line.startswith("#"))


total_fragments = count_lines(snakemake.input.fragments)
peak_count = count_lines(snakemake.input.peaks)

with gzip.open(snakemake.input.fragments, "rb") as fragments_handle:
    process = subprocess.Popen(
        [
            "bedtools",
            "intersect",
            "-u",
            "-a",
            "stdin",
            "-b",
            snakemake.input.peaks,
        ],
        stdin=fragments_handle,
        stdout=subprocess.PIPE,
        text=True,
    )
    fragments_in_peaks = sum(1 for _ in process.stdout)
    return_code = process.wait()
if return_code:
    raise subprocess.CalledProcessError(return_code, process.args)

frip = fragments_in_peaks / total_fragments if total_fragments else 0.0
output = Path(snakemake.output.tsv)
output.parent.mkdir(parents=True, exist_ok=True)
output.write_text(
    "sample\ttotal_fragments\tfragments_in_peaks\tpeak_count\tfrip\n"
    f"{snakemake.wildcards.sample}\t{total_fragments}\t{fragments_in_peaks}\t"
    f"{peak_count}\t{frip:.6f}\n"
)
