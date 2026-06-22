from pathlib import Path
import subprocess


def mapped_fragments(bam):
    command = [
        "samtools",
        "view",
        "-c",
        "-f",
        "2",
        "-F",
        "2828",
        str(bam),
    ]
    alignments = int(subprocess.check_output(command, text=True).strip())
    return alignments // 2


method = snakemake.params.method.lower()
genome_fragments = mapped_fragments(snakemake.input.bam)
spikein_fragments = 0

if snakemake.input.spikein:
    spikein_fragments = int(Path(snakemake.input.spikein[0]).read_text().strip())

if method == "cpm":
    if genome_fragments == 0:
        raise ValueError("Cannot calculate CPM scale factor: zero mapped fragments")
    scale_factor = 1_000_000 / genome_fragments
elif method == "spikein":
    if spikein_fragments == 0:
        raise ValueError(
            "Cannot calculate spike-in scale factor: zero mapped spike-in fragments"
        )
    scale_factor = float(snakemake.params.constant) / spikein_fragments
elif method == "none":
    scale_factor = 1.0
else:
    raise ValueError("coverage.normalization must be cpm, spikein, or none")

output = Path(snakemake.output.tsv)
output.parent.mkdir(parents=True, exist_ok=True)
output.write_text(
    "sample\tgenome_fragments\tspikein_fragments\tscale_factor\tmethod\n"
    f"{snakemake.wildcards.sample}\t{genome_fragments}\t{spikein_fragments}\t"
    f"{scale_factor:.12g}\t{method}\n"
)

