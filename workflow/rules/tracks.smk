def scale_spikein_input(wc):
    if USE_SPIKEIN:
        return f"{RESULTS}/spikein/{wc.sample}.spikein_fragments.txt"
    return []


rule alignment_qc:
    input:
        bam=rules.mark_duplicates.output.bam,
        bai=rules.index_bam.output.bai
    output:
        flagstat=f"{RESULTS}/qc/alignment/{{sample}}.flagstat.txt",
        stats=f"{RESULTS}/qc/alignment/{{sample}}.stats.txt",
        idxstats=f"{RESULTS}/qc/alignment/{{sample}}.idxstats.txt"
    threads:
        config["threads"]["samtools"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/samtools/{{sample}}.qc.log"
    shell:
        """
        mkdir -p $(dirname {output.flagstat:q}) $(dirname {log:q})
        samtools flagstat -@ {threads} {input.bam:q} > {output.flagstat:q}
        samtools stats -@ {threads} {input.bam:q} > {output.stats:q}
        samtools idxstats {input.bam:q} > {output.idxstats:q} 2> {log:q}
        """


rule fragments_bed:
    input:
        bam=rules.mark_duplicates.output.bam
    output:
        bed=f"{RESULTS}/fragments/{{sample}}.fragments.bed.gz"
    params:
        max_length=config["alignment"]["max_fragment_length"],
        chrom_sizes=config["reference"]["chrom_sizes"]
    threads:
        config["threads"]["samtools"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/fragments/{{sample}}.log"
    shell:
        """
        mkdir -p $(dirname {output.bed:q}) $(dirname {log:q})
        name_bam=$(mktemp --suffix=.name.bam)
        trap 'rm -f "$name_bam"' EXIT
        samtools sort -@ {threads} -n -o "$name_bam" {input.bam:q}
        bedtools bamtobed -bedpe -i "$name_bam" 2> {log:q} \
        | awk -v maxlen={params.max_length} 'BEGIN{{OFS="\\t"}} \
            $1==$4 && $2>=0 && $6>$2 && ($6-$2)<=maxlen \
            {{print $1,$2,$6}}' \
        | bedtools sort -g {params.chrom_sizes:q} -i - \
        | bgzip -c > {output.bed:q}
        """


rule scale_factor:
    input:
        bam=rules.mark_duplicates.output.bam,
        spikein=scale_spikein_input
    output:
        tsv=f"{RESULTS}/tracks/scaling/{{sample}}.scale.tsv"
    params:
        method=NORMALIZATION,
        constant=config.get("spikein", {}).get("scale_constant", 10000)
    conda:
        ENV_FILE
    script:
        "../scripts/compute_scale_factor.py"


rule bedgraph:
    input:
        fragments=rules.fragments_bed.output.bed,
        scale=rules.scale_factor.output.tsv
    output:
        bedgraph=f"{RESULTS}/tracks/bedgraph/{{sample}}.bedGraph"
    params:
        chrom_sizes=config["reference"]["chrom_sizes"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/tracks/{{sample}}.bedgraph.log"
    shell:
        """
        mkdir -p $(dirname {output.bedgraph:q}) $(dirname {log:q})
        factor=$(awk 'NR==2{{print $4}}' {input.scale:q})
        bedtools genomecov -bg -scale "$factor" \
          -i <(gzip -dc {input.fragments:q}) \
          -g {params.chrom_sizes:q} > {output.bedgraph:q} 2> {log:q}
        """


rule bigwig:
    input:
        bedgraph=rules.bedgraph.output.bedgraph
    output:
        bigwig=f"{RESULTS}/tracks/bigwig/{{sample}}.bw"
    params:
        chrom_sizes=config["reference"]["chrom_sizes"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/tracks/{{sample}}.bigwig.log"
    shell:
        """
        mkdir -p $(dirname {output.bigwig:q}) $(dirname {log:q})
        bedGraphToBigWig {input.bedgraph:q} {params.chrom_sizes:q} \
          {output.bigwig:q} 2> {log:q}
        """
