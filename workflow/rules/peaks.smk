def macs_control_input(wc):
    control = control_for(wc.sample)
    return final_bam(control) if control else []


def macs_control_arg(wc):
    control = control_for(wc.sample)
    return f"-c {final_bam(control)}" if control else ""


def seacr_control_input(wc):
    control = control_for(wc.sample)
    return bedgraph(control) if control else []


def seacr_control_arg(wc):
    control = control_for(wc.sample)
    if control:
        return bedgraph(control)
    return str(config["peak_calling"]["seacr"].get("threshold", "0.01"))


def peaks_for_condition(wc):
    return [primary_peak(sample) for sample in CONDITION_SAMPLES[wc.condition]]


if CALL_MACS2:
    rule call_macs2:
        input:
            treatment=lambda wc: final_bam(wc.sample),
            control=macs_control_input
        output:
            peak=f"{RESULTS}/peaks/macs2/{{sample}}_peaks.{MACS_SUFFIX}",
            xls=f"{RESULTS}/peaks/macs2/{{sample}}_peaks.xls"
        params:
            control=macs_control_arg,
            genome_size=config["peak_calling"]["macs2"]["genome_size"],
            qvalue=config["peak_calling"]["macs2"]["qvalue"],
            broad=lambda wc: (
                f"--broad --broad-cutoff {config['peak_calling']['macs2']['broad_cutoff']}"
                if MACS_BROAD
                else ""
            ),
            extra=config["peak_calling"]["macs2"].get("extra", "")
        conda:
            ENV_FILE
        log:
            f"{RESULTS}/logs/peaks/{{sample}}.macs2.log"
        shell:
            """
            mkdir -p $(dirname {output.peak:q}) $(dirname {log:q})
            macs3 callpeak \
              -t {input.treatment:q} {params.control} \
              -f BAMPE -g {params.genome_size} \
              -n {wildcards.sample} \
              --outdir $(dirname {output.peak:q}) \
              --keep-dup all -q {params.qvalue} \
              {params.broad} {params.extra} > {log:q} 2>&1
            """


if CALL_SEACR:
    rule call_seacr:
        input:
            treatment=lambda wc: bedgraph(wc.sample),
            control=seacr_control_input
        output:
            peak=f"{RESULTS}/peaks/seacr/{{sample}}.{config['peak_calling']['seacr'].get('stringency', 'stringent')}.bed"
        params:
            script=config["peak_calling"]["seacr"]["script"],
            control=seacr_control_arg,
            normalization=config["peak_calling"]["seacr"].get("normalization", "norm"),
            stringency=config["peak_calling"]["seacr"].get("stringency", "stringent"),
            prefix=lambda wc: f"{RESULTS}/peaks/seacr/{wc.sample}"
        conda:
            ENV_FILE
        log:
            f"{RESULTS}/logs/peaks/{{sample}}.seacr.log"
        shell:
            """
            mkdir -p $(dirname {output.peak:q}) $(dirname {log:q})
            bash {params.script:q} \
              {input.treatment:q} {params.control:q} \
              {params.normalization} {params.stringency} \
              {params.prefix:q} > {log:q} 2>&1
            test -s {output.peak:q}
            """


rule consensus_peaks:
    input:
        peaks=peaks_for_condition
    output:
        bed=f"{RESULTS}/peaks/consensus/{{condition}}.{PRIMARY_CALLER}.bed"
    params:
        min_replicates=config["peak_calling"].get("consensus_min_replicates", 1)
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/peaks/{{condition}}.consensus.log"
    shell:
        """
        mkdir -p $(dirname {output.bed:q}) $(dirname {log:q})
        cat {input.peaks:q} \
        | awk 'BEGIN{{OFS="\\t"}} !/^#/ && NF>=3 {{print $1,$2,$3}}' \
        | LC_ALL=C sort -k1,1 -k2,2n \
        | bedtools merge -i - -c 1 -o count \
        | awk -v min_reps={params.min_replicates} '$4>=min_reps' \
          > {output.bed:q} 2> {log:q}
        """


rule frip:
    input:
        fragments=lambda wc: f"{RESULTS}/fragments/{wc.sample}.fragments.bed.gz",
        peaks=lambda wc: primary_peak(wc.sample)
    output:
        tsv=f"{RESULTS}/qc/frip/{{sample}}.frip.tsv"
    conda:
        ENV_FILE
    script:
        "../scripts/calculate_frip.py"
