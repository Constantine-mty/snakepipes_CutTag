if len(TARGET_SAMPLES) >= 2:
    rule multi_bam_summary:
        input:
            bams=[final_bam(sample) for sample in TARGET_SAMPLES],
            bais=[
                f"{RESULTS}/alignment/{sample}/{sample}.final.bam.bai"
                for sample in TARGET_SAMPLES
            ]
        output:
            npz=f"{RESULTS}/qc/correlation/read_counts.npz",
            raw=f"{RESULTS}/qc/correlation/read_counts.tsv"
        params:
            labels=" ".join(TARGET_SAMPLES),
            bin_size=config["qc"]["correlation_bin_size"]
        threads:
            config["threads"]["deeptools"]
        conda:
            ENV_FILE
        log:
            f"{RESULTS}/logs/qc/multi_bam_summary.log"
        shell:
            """
            mkdir -p $(dirname {output.npz:q}) $(dirname {log:q})
            multiBamSummary bins \
              --bamfiles {input.bams:q} \
              --labels {params.labels} \
              --binSize {params.bin_size} \
              --numberOfProcessors {threads} \
              --outFileName {output.npz:q} \
              --outRawCounts {output.raw:q} > {log:q} 2>&1
            """


    rule plot_pearson:
        input:
            npz=rules.multi_bam_summary.output.npz
        output:
            png=f"{RESULTS}/qc/correlation/pearson_correlation.png",
            matrix=f"{RESULTS}/qc/correlation/pearson_correlation.tsv"
        conda:
            ENV_FILE
        log:
            f"{RESULTS}/logs/qc/pearson.log"
        shell:
            """
            plotCorrelation \
              --corData {input.npz:q} \
              --corMethod pearson --whatToPlot heatmap \
              --skipZeros --plotNumbers \
              --plotFile {output.png:q} \
              --outFileCorMatrix {output.matrix:q} > {log:q} 2>&1
            """


    rule plot_spearman:
        input:
            npz=rules.multi_bam_summary.output.npz
        output:
            png=f"{RESULTS}/qc/correlation/spearman_correlation.png",
            matrix=f"{RESULTS}/qc/correlation/spearman_correlation.tsv"
        conda:
            ENV_FILE
        log:
            f"{RESULTS}/logs/qc/spearman.log"
        shell:
            """
            plotCorrelation \
              --corData {input.npz:q} \
              --corMethod spearman --whatToPlot heatmap \
              --skipZeros --plotNumbers \
              --plotFile {output.png:q} \
              --outFileCorMatrix {output.matrix:q} > {log:q} 2>&1
            """


if TSS_BED and TARGET_SAMPLES:
    rule compute_tss_matrix:
        input:
            bigwigs=[
                f"{RESULTS}/tracks/bigwig/{sample}.bw" for sample in TARGET_SAMPLES
            ],
            regions=TSS_BED
        output:
            matrix=f"{RESULTS}/qc/tss/tss_matrix.gz"
        params:
            labels=" ".join(TARGET_SAMPLES),
            upstream=config["qc"]["tss_upstream"],
            downstream=config["qc"]["tss_downstream"],
            bin_size=config["qc"]["tss_bin_size"]
        threads:
            config["threads"]["deeptools"]
        conda:
            ENV_FILE
        log:
            f"{RESULTS}/logs/qc/tss_matrix.log"
        shell:
            """
            mkdir -p $(dirname {output.matrix:q}) $(dirname {log:q})
            computeMatrix reference-point \
              --referencePoint TSS \
              --scoreFileName {input.bigwigs:q} \
              --samplesLabel {params.labels} \
              --regionsFileName {input.regions:q} \
              --beforeRegionStartLength {params.upstream} \
              --afterRegionStartLength {params.downstream} \
              --binSize {params.bin_size} \
              --missingDataAsZero \
              --numberOfProcessors {threads} \
              --outFileName {output.matrix:q} > {log:q} 2>&1
            """


    rule plot_tss:
        input:
            matrix=rules.compute_tss_matrix.output.matrix
        output:
            heatmap=f"{RESULTS}/qc/tss/tss_heatmap.png",
            profile=f"{RESULTS}/qc/tss/tss_profile.png"
        conda:
            ENV_FILE
        log:
            f"{RESULTS}/logs/qc/tss_plot.log"
        shell:
            """
            plotHeatmap -m {input.matrix:q} -out {output.heatmap:q} \
              --colorMap RdBu --whatToShow 'heatmap and colorbar' \
              > {log:q} 2>&1
            plotProfile -m {input.matrix:q} -out {output.profile:q} \
              --perGroup >> {log:q} 2>&1
            """


rule fragment_length_qc:
    input:
        bam=rules.mark_duplicates.output.bam,
        bai=rules.index_bam.output.bai
    output:
        png=f"{RESULTS}/qc/fragment_length/{{sample}}.fragment_length.png",
        table=f"{RESULTS}/qc/fragment_length/{{sample}}.fragment_length.tsv"
    threads:
        config["threads"]["deeptools"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/qc/{{sample}}.fragment_length.log"
    shell:
        """
        mkdir -p $(dirname {output.png:q}) $(dirname {log:q})
        bamPEFragmentSize \
          --bamfiles {input.bam:q} \
          --histogram {output.png:q} \
          --table {output.table:q} \
          --numberOfProcessors {threads} > {log:q} 2>&1
        """


rule software_versions:
    output:
        txt=f"{RESULTS}/summary/software_versions.txt"
    conda:
        ENV_FILE
    shell:
        """
        mkdir -p $(dirname {output.txt:q})
        (
          echo "snakemake: $(snakemake --version 2>&1 || true)"
          echo "fastp: $(fastp --version 2>&1 | head -n1 || true)"
          echo "fastqc: $(fastqc --version 2>&1 || true)"
          echo "bowtie2: $(bowtie2 --version 2>&1 | head -n1 || true)"
          echo "samtools: $(samtools --version 2>&1 | head -n1 || true)"
          echo "bedtools: $(bedtools --version 2>&1 || true)"
          echo "macs2: $(macs2 --version 2>&1 || true)"
          echo "multiqc: $(multiqc --version 2>&1 || true)"
        ) > {output.txt:q}
        """


rule qc_summary:
    input:
        samplesheet=SAMPLE_SHEET,
        fastp=expand(f"{RESULTS}/qc/fastp/{{sample}}.fastp.json", sample=SAMPLES),
        flagstat=expand(
            f"{RESULTS}/qc/alignment/{{sample}}.flagstat.txt", sample=SAMPLES
        ),
        bowtie2=expand(
            f"{RESULTS}/qc/alignment/{{sample}}.bowtie2.txt", sample=SAMPLES
        ),
        duplicates=expand(
            f"{RESULTS}/qc/duplicates/{{sample}}.markdup.txt", sample=SAMPLES
        ),
        scaling=expand(
            f"{RESULTS}/tracks/scaling/{{sample}}.scale.tsv", sample=SAMPLES
        ),
        fragments=expand(
            f"{RESULTS}/fragments/{{sample}}.fragments.bed.gz", sample=SAMPLES
        ),
        frip=expand(f"{RESULTS}/qc/frip/{{sample}}.frip.tsv", sample=TARGET_SAMPLES),
        peaks=[primary_peak(sample) for sample in TARGET_SAMPLES]
    output:
        tsv=f"{RESULTS}/summary/qc_summary.tsv"
    params:
        results=RESULTS,
        primary=PRIMARY_CALLER,
        macs_suffix=MACS_SUFFIX
    conda:
        ENV_FILE
    script:
        "../scripts/build_qc_summary.py"


rule multiqc:
    input:
        fastqc_raw=expand(
            f"{RESULTS}/qc/fastqc/raw/{{sample}}.r1_fastqc.zip", sample=SAMPLES
        )
        + expand(
            f"{RESULTS}/qc/fastqc/raw/{{sample}}.r2_fastqc.zip", sample=SAMPLES
        ),
        fastqc_trimmed=expand(
            f"{RESULTS}/qc/fastqc/trimmed/{{sample}}.r1.trimmed_fastqc.zip",
            sample=SAMPLES,
        )
        + expand(
            f"{RESULTS}/qc/fastqc/trimmed/{{sample}}.r2.trimmed_fastqc.zip",
            sample=SAMPLES,
        ),
        fastp=expand(f"{RESULTS}/qc/fastp/{{sample}}.fastp.json", sample=SAMPLES),
        flagstat=expand(
            f"{RESULTS}/qc/alignment/{{sample}}.flagstat.txt", sample=SAMPLES
        ),
        bowtie2=expand(
            f"{RESULTS}/qc/alignment/{{sample}}.bowtie2.txt", sample=SAMPLES
        ),
        stats=expand(f"{RESULTS}/qc/alignment/{{sample}}.stats.txt", sample=SAMPLES),
        fragment_length=expand(
            f"{RESULTS}/qc/fragment_length/{{sample}}.fragment_length.tsv",
            sample=SAMPLES,
        ),
        versions=rules.software_versions.output.txt,
        summary=rules.qc_summary.output.tsv
    output:
        html=f"{RESULTS}/multiqc/multiqc_report.html"
    threads:
        config["threads"]["multiqc"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/multiqc.log"
    shell:
        """
        mkdir -p $(dirname {output.html:q}) $(dirname {log:q})
        multiqc {RESULTS:q} \
          --force --filename multiqc_report.html \
          --outdir $(dirname {output.html:q}) > {log:q} 2>&1
        """
