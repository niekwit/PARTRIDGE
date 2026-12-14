# Downloads the UCSC rmsk table (goldenPath database dump -- the same table
# hgTables serves under Track: RepeatMasker), or reads the local table of
# config.yaml "reference: repeat_mask" (same format), and converts it to a plain BED
# file (chrom, start, end, repName/repClass, ., strand, repClass, repFamily).
# The "chr" prefix is stripped (chrM -> MT) and only standard chromosomes are
# kept, to match the Ensembl-style contigs of the BAM files.
rule prepare_repeat_mask:
    input:
        genome_resources.local_repeat_mask or [],
    output:
        genome_resources.repeat_mask_bed,
    log:
        "logs/prepare_repeat_mask.log",
    conda:
        "../envs/get_genome.yaml"
    threads: 1
    params:
        url=genome_resources.repeat_mask_url,
    shell:
        "if [ -n '{input}' ]; then cp {input} {output}.gz 2> {log}; "
        "else wget -q {params.url} -O {output}.gz 2> {log}; fi ;"
        "zcat -f {output}.gz | "
        "awk -F'\\t' -v OFS='\\t' -v sep=/ "
        '\'{{sub(/^chr/, "", $6); if ($6 == "M") $6 = "MT"; '
        "if ($6 !~ /^([0-9]+|X|Y|MT)$/) next; "
        'print $6, $7, $8, $11 sep $12, ".", $10, $12, $13}}\' '
        "> {output} 2>> {log} ;"
        "rm -f {output}.gz"


# Only the ERVK family (repFamily, BED column 8), which includes the IAP
# elements
rule prepare_ervk_bed:
    input:
        genome_resources.repeat_mask_bed,
    output:
        genome_resources.ervk_bed,
    log:
        "logs/prepare_ervk_bed.log",
    threads: 1
    shell:
        "awk -F'\\t' -v OFS='\\t' '$8 == \"ERVK\"' {input} > {output} 2> {log}"


# Fraction of all reads that are non-clipped, low-mismatch hits on a known
# ERVK element, as a measure of capture enrichment. The script processes
# every *.bam in --bam-dir and writes a fully-matched fragment coverage
# bigWig next to each BAM.
rule ervk_enrichment_qc:
    input:
        bams=expand("results/mapped/{sample}.bam", sample=SAMPLES),
        bed=genome_resources.ervk_bed,
    output:
        csv="results/qc/ervk_enrichment_qc.csv",
        plot="results/qc/ervk_enrichment_qc.pdf",
        bw=expand("results/mapped/{sample}.fully_matched.bw", sample=SAMPLES),
    log:
        "logs/ervk_enrichment_qc.log",
    conda:
        "../envs/ervk_qc.yaml"
    # BAMs are processed in parallel, one process (and core) per BAM. Each
    # process holds a BAM's fragments in memory while writing its bigWig, so
    # this is capped rather than set to the number of samples.
    threads: 6
    params:
        script=os.path.join(PARTRIDGE_DIR, "partridge/ervk_enrichment_qc.py"),
        bam_dir=lambda wc, input: os.path.dirname(input["bams"][0]),
        max_mismatches=config["ervk_qc"]["max_mismatches"],
    shell:
        "python {params.script} "
        "--bam-dir {params.bam_dir} "
        "--bed {input.bed} "
        "--max-mismatches {params.max_mismatches} "
        "--jobs {threads} "
        "--output-csv {output.csv} "
        "--output-plot {output.plot} > {log} 2>&1"
