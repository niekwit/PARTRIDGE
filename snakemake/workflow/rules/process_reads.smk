# fetch genome sequence from Ensembl, or copy the local FASTA of config.yaml
# "reference: fasta" (gzipped or not)
# -----------------------------------------------------
rule get_genome:
    input:
        genome_resources.local_fasta or [],
    output:
        fasta=genome_resources.fasta,
    log:
        "logs/get_genome.log",
    conda:
        "../envs/get_genome.yaml"
    params:
        url=genome_resources.fasta_url,
    shell:
        "if [ -n '{input}' ]; then "
        "zcat -f {input} > {output.fasta} 2> {log}; "
        "else "
        "wget -O {output.fasta}.gz {params.url} > {log} 2>&1 && "
        "gunzip {output.fasta}.gz >> {log} 2>&1; "
        "fi"


rule bwa_mem2_index:
    input:
        genome_resources.fasta,
    output:
        "resources/{genome}.0123",
        "resources/{genome}.amb",
        "resources/{genome}.ann",
        "resources/{genome}.bwt.2bit.64",
        "resources/{genome}.pac",
    log:
        "logs/bwa-mem2_index/{genome}.log",
    threads: 12
    wrapper:
        "v7.2.0/bio/bwa-mem2/index"


rule trim_galore_pe:
    input:
        ["reads/{sample}_R1_001.fastq.gz", "reads/{sample}_R2_001.fastq.gz"],
    output:
        fasta_fwd="results/trimmed/{sample}_R1.fastq.gz",
        report_fwd="results/trimmed/reports/{sample}_R1_trimming_report.txt",
        fasta_rev="results/trimmed/{sample}_R2.fastq.gz",
        report_rev="results/trimmed/reports/{sample}_R2_trimming_report.txt",
    log:
        "logs/trim_galore/{sample}.log",
    conda:
        "../envs/trim_galore.yml"
    threads: 6
    params:
        extra=config["trim_galore_args"],
    wrapper:
        "v9.9.0/bio/trim_galore/pe"


rule bwa_mem2_mem:
    input:
        reads=[
            "results/trimmed/{sample}_R1.fastq.gz",
            "results/trimmed/{sample}_R2.fastq.gz",
        ],
        # Index needs to be a list of all index files created by bwa
        idx=expand(
            "resources/{genome}.fasta.{ext}",
            genome=GENOME,
            ext=["amb", "ann", "bwt.2bit.64", "pac", "0123"],
        ),
    output:
        "results/mapped/{sample}.bam",
    log:
        "logs/bwa_mem2/{sample}.log",
    threads: 12
    params:
        # -Y (soft-clip supplementary alignments) is required: junction reads
        # whose LTR part is longest align primarily to a reference IAP, so the
        # insertion-site junction is a supplementary alignment, and with hard
        # clipping its LTR bases are lost to isa_hmmer2.py
        # {{sample}}: f-string escape, filled in by Snakemake as a wildcard
        extra=rf"-R '@RG\tID:{{sample}}\tSM:{{sample}}' {config.get('bwa_mem2_args', '-Y')}",
        sort="samtools",  # Can be 'none', 'samtools', or 'picard'.
        sort_order="coordinate",  # Can be 'coordinate' (default) or 'queryname'.
        sort_extra="",  # Extra args for samtools/picard sorts.
    wrapper:
        "v9.4.1/bio/bwa-mem2/mem"


rule samtools_index:
    input:
        "results/mapped/{sample}.bam",
    output:
        "results/mapped/{sample}.bam.bai",
    log:
        "logs/samtools_index/{sample}.log",
    threads: 4
    params:
        extra="",  # optional params string
    wrapper:
        "v9.4.2/bio/samtools/index"


rule samtools_stats:
    input:
        bam="results/mapped/{sample}.bam",  #Optional input, specify target regions
    output:
        "results/qc/samtools_stats/{sample}.txt",
    log:
        "logs/samtools_stats/{sample}.log",
    params:
        extra="",  # Optional: extra arguments.
    wrapper:
        "v9.4.2/bio/samtools/stats"


# make QC report
# -----------------------------------------------------
rule fastqc:
    input:
        fastq="reads/{sample}_{read}_001.fastq.gz",
    output:
        html="results/fastqc/{sample}_{read}_fastqc.html",
        zip="results/fastqc/{sample}_{read}_fastqc.zip",
    log:
        "results/fastqc/{sample}_{read}.log",
    threads: 1
    params:
        extra="--quiet",
    wrapper:
        "v7.6.0/bio/fastqc"


# run multiQC on tool output
# -----------------------------------------------------
rule multiqc:
    input:
        expand(
            "results/fastqc/{sample}_{read}_fastqc.{ext}",
            sample=SAMPLES,
            read=["R1", "R2"],
            ext=["html", "zip"],
        ),
        expand(
            "results/qc/samtools_stats/{sample}.txt",
            sample=SAMPLES,
        ),
    output:
        report="results/qc/multiqc_report.html",
    log:
        "results/multiqc/multiqc.log",
    params:
        extra="--verbose --dirs",
    wrapper:
        "v8.1.1/bio/multiqc"
