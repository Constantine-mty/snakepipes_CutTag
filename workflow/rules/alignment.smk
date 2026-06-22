rule align_genome:
    input:
        r1=f"{RESULTS}/trimmed/{{sample}}.r1.trimmed.fastq.gz",
        r2=f"{RESULTS}/trimmed/{{sample}}.r2.trimmed.fastq.gz"
    output:
        bam=temp(f"{RESULTS}/alignment/{{sample}}/{{sample}}.raw.bam"),
        report=f"{RESULTS}/qc/alignment/{{sample}}.bowtie2.txt"
    params:
        index=config["reference"]["bowtie2_index"],
        min_insert=config["alignment"]["min_insert_size"],
        max_insert=config["alignment"]["max_insert_size"],
        extra=config["alignment"].get("bowtie2_extra", "")
    threads:
        config["threads"]["bowtie2"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/bowtie2/{{sample}}.genome.log"
    shell:
        """
        mkdir -p $(dirname {output.bam:q}) $(dirname {output.report:q}) $(dirname {log:q})
        bowtie2 \
          -x {params.index:q} \
          -1 {input.r1:q} -2 {input.r2:q} \
          -I {params.min_insert} -X {params.max_insert} \
          -p {threads} {params.extra} 2> {output.report:q} \
        | samtools view -@ {threads} -b - 2> {log:q} \
        | samtools sort -@ {threads} -o {output.bam:q} - 2>> {log:q}
        """


rule filter_bam:
    input:
        bam=rules.align_genome.output.bam
    output:
        bam=temp(f"{RESULTS}/alignment/{{sample}}/{{sample}}.filtered.bam")
    params:
        mapq=config["alignment"]["mapq"],
        blacklist=config["reference"].get("blacklist_bed", "")
    threads:
        config["threads"]["samtools"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/samtools/{{sample}}.filter.log"
    shell:
        """
        mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
        tmp_bam=$(mktemp --suffix=.bam)
        name_bam=$(mktemp --suffix=.name.bam)
        clean_bam=$(mktemp --suffix=.clean.bam)
        trap 'rm -f "$tmp_bam" "$name_bam" "$clean_bam"' EXIT
        samtools view -@ {threads} -b -q {params.mapq} -f 2 -F 2828 \
          {input.bam:q} -o "$tmp_bam" 2> {log:q}
        if [[ -n "{params.blacklist}" ]]; then
          samtools sort -@ {threads} -n -o "$name_bam" "$tmp_bam"
          bedtools pairtobed -abam "$name_bam" -b {params.blacklist:q} \
            -type neither > "$clean_bam" 2>> {log:q}
          samtools sort -@ {threads} -o {output.bam:q} "$clean_bam"
        else
          mv "$tmp_bam" {output.bam:q}
        fi
        """


rule mark_duplicates:
    input:
        bam=rules.filter_bam.output.bam
    output:
        bam=f"{RESULTS}/alignment/{{sample}}/{{sample}}.final.bam",
        metrics=f"{RESULTS}/qc/duplicates/{{sample}}.markdup.txt"
    params:
        remove_flag=lambda wc: "-r" if config["alignment"].get("remove_duplicates", False) else ""
    threads:
        config["threads"]["samtools"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/samtools/{{sample}}.markdup.log"
    shell:
        """
        mkdir -p $(dirname {output.bam:q}) $(dirname {output.metrics:q}) $(dirname {log:q})
        name_bam=$(mktemp --suffix=.name.bam)
        fixmate_bam=$(mktemp --suffix=.fixmate.bam)
        coord_bam=$(mktemp --suffix=.coord.bam)
        trap 'rm -f "$name_bam" "$fixmate_bam" "$coord_bam"' EXIT
        samtools sort -@ {threads} -n -o "$name_bam" {input.bam:q}
        samtools fixmate -@ {threads} -m "$name_bam" "$fixmate_bam"
        samtools sort -@ {threads} -o "$coord_bam" "$fixmate_bam"
        samtools markdup -@ {threads} -s {params.remove_flag} \
          -f {output.metrics:q} "$coord_bam" {output.bam:q} 2> {log:q}
        """


rule index_bam:
    input:
        bam=rules.mark_duplicates.output.bam
    output:
        bai=f"{RESULTS}/alignment/{{sample}}/{{sample}}.final.bam.bai"
    threads:
        config["threads"]["samtools"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/samtools/{{sample}}.index.log"
    shell:
        """
        samtools index -@ {threads} {input.bam:q} {output.bai:q} 2> {log:q}
        """


if USE_SPIKEIN:
    rule align_spikein:
        input:
            r1=f"{RESULTS}/trimmed/{{sample}}.r1.trimmed.fastq.gz",
            r2=f"{RESULTS}/trimmed/{{sample}}.r2.trimmed.fastq.gz"
        output:
            bam=f"{RESULTS}/spikein/{{sample}}.spikein.bam",
            count=f"{RESULTS}/spikein/{{sample}}.spikein_fragments.txt",
            report=f"{RESULTS}/qc/spikein/{{sample}}.bowtie2.txt"
        params:
            index=config["spikein"]["bowtie2_index"],
            min_insert=config["alignment"]["min_insert_size"],
            max_insert=config["alignment"]["max_insert_size"],
            extra=config["alignment"].get("bowtie2_extra", "")
        threads:
            config["threads"]["bowtie2"]
        conda:
            ENV_FILE
        log:
            f"{RESULTS}/logs/bowtie2/{{sample}}.spikein.log"
        shell:
            """
            mkdir -p $(dirname {output.bam:q}) $(dirname {output.report:q}) $(dirname {log:q})
            bowtie2 \
              -x {params.index:q} \
              -1 {input.r1:q} -2 {input.r2:q} \
              -I {params.min_insert} -X {params.max_insert} \
              -p {threads} {params.extra} 2> {output.report:q} \
            | samtools view -@ {threads} -b -f 2 -F 2828 - 2> {log:q} \
            | samtools sort -@ {threads} -o {output.bam:q} - 2>> {log:q}
            alignments=$(samtools view -@ {threads} -c -f 2 -F 2828 {output.bam:q})
            echo $((alignments / 2)) > {output.count:q}
            """
