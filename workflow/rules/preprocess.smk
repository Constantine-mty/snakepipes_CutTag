rule validate_inputs:
    input:
        samplesheet=SAMPLE_SHEET,
        config="config/config.yaml"
    output:
        temp(f"{RESULTS}/.inputs.validated")
    conda:
        ENV_FILE
    script:
        "../scripts/validate_samples.py"


rule merge_fastq:
    input:
        validated=rules.validate_inputs.output,
        reads=lambda wc: fastqs_for(wc.sample, wc.mate)
    output:
        temp("work/merged/{sample}.{mate}.fastq.gz")
    log:
        f"{RESULTS}/logs/merge_fastq/{{sample}}.{{mate}}.log"
    shell:
        """
        mkdir -p $(dirname {output:q}) $(dirname {log:q})
        cat {input.reads:q} > {output:q} 2> {log:q}
        """


rule fastqc_raw:
    input:
        r1="work/merged/{sample}.r1.fastq.gz",
        r2="work/merged/{sample}.r2.fastq.gz"
    output:
        html1=f"{RESULTS}/qc/fastqc/raw/{{sample}}.r1_fastqc.html",
        zip1=f"{RESULTS}/qc/fastqc/raw/{{sample}}.r1_fastqc.zip",
        html2=f"{RESULTS}/qc/fastqc/raw/{{sample}}.r2_fastqc.html",
        zip2=f"{RESULTS}/qc/fastqc/raw/{{sample}}.r2_fastqc.zip"
    threads:
        config["threads"]["fastqc"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/fastqc/raw/{{sample}}.log"
    shell:
        """
        mkdir -p $(dirname {output.html1:q}) $(dirname {log:q})
        fastqc --threads {threads} --outdir $(dirname {output.html1:q}) \
          {input.r1:q} {input.r2:q} > {log:q} 2>&1
        """


rule fastp:
    input:
        r1="work/merged/{sample}.r1.fastq.gz",
        r2="work/merged/{sample}.r2.fastq.gz"
    output:
        r1=f"{RESULTS}/trimmed/{{sample}}.r1.trimmed.fastq.gz",
        r2=f"{RESULTS}/trimmed/{{sample}}.r2.trimmed.fastq.gz",
        json=f"{RESULTS}/qc/fastp/{{sample}}.fastp.json",
        html=f"{RESULTS}/qc/fastp/{{sample}}.fastp.html"
    params:
        quality=config["preprocessing"]["fastp"]["qualified_quality_phred"],
        min_length=config["preprocessing"]["fastp"]["length_required"],
        detect=lambda wc: (
            "--detect_adapter_for_pe"
            if config["preprocessing"]["fastp"].get("detect_adapter_for_pe", True)
            else ""
        ),
        extra=config["preprocessing"]["fastp"].get("extra", "")
    threads:
        config["threads"]["fastp"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/fastp/{{sample}}.log"
    shell:
        """
        mkdir -p $(dirname {output.r1:q}) $(dirname {output.json:q}) $(dirname {log:q})
        fastp \
          --in1 {input.r1:q} --in2 {input.r2:q} \
          --out1 {output.r1:q} --out2 {output.r2:q} \
          --json {output.json:q} --html {output.html:q} \
          --thread {threads} \
          --qualified_quality_phred {params.quality} \
          --length_required {params.min_length} \
          {params.detect} {params.extra} > {log:q} 2>&1
        """


rule fastqc_trimmed:
    input:
        r1=f"{RESULTS}/trimmed/{{sample}}.r1.trimmed.fastq.gz",
        r2=f"{RESULTS}/trimmed/{{sample}}.r2.trimmed.fastq.gz"
    output:
        html1=f"{RESULTS}/qc/fastqc/trimmed/{{sample}}.r1.trimmed_fastqc.html",
        zip1=f"{RESULTS}/qc/fastqc/trimmed/{{sample}}.r1.trimmed_fastqc.zip",
        html2=f"{RESULTS}/qc/fastqc/trimmed/{{sample}}.r2.trimmed_fastqc.html",
        zip2=f"{RESULTS}/qc/fastqc/trimmed/{{sample}}.r2.trimmed_fastqc.zip"
    threads:
        config["threads"]["fastqc"]
    conda:
        ENV_FILE
    log:
        f"{RESULTS}/logs/fastqc/trimmed/{{sample}}.log"
    shell:
        """
        mkdir -p $(dirname {output.html1:q}) $(dirname {log:q})
        fastqc --threads {threads} --outdir $(dirname {output.html1:q}) \
          {input.r1:q} {input.r2:q} > {log:q} 2>&1
        """
