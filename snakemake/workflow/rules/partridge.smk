# The IAP HMM is part of the PARTRIDGE repository; copy it to resources/ so
# that hmmpress writes its index files there and not into the repository
rule copy_hmm:
    input:
        os.path.join(PARTRIDGE_DIR, "resources/iap.hmm"),
    output:
        "resources/iap.hmm",
    log:
        "logs/copy_hmm.log",
    shell:
        "cp {input} {output} > {log} 2>&1"


rule press_model:
    input:
        hmm="resources/iap.hmm",
    output:
        expand("resources/iap.hmm.{ext}", ext=["h3f", "h3i", "h3m", "h3p"]),
    log:
        "logs/press_model.log",
    conda:
        "../envs/partridge.yaml"
    shell:
        "hmmpress {input.hmm} > {log} 2>&1"


rule extract_insertions:
    input:
        bam="results/mapped/{sample}.bam",
        # isa_hmmer2.py checks the .hmm file itself, next to its pressed index
        hmm_file="resources/iap.hmm",
        hmm=expand("resources/iap.hmm.{ext}", ext=["h3f", "h3i", "h3m", "h3p"]),
    output:
        tsv="results/insertions/{sample}.isa.tsv",
    log:
        "logs/partridge/extract_insertions/{sample}.log",
    conda:
        "../envs/partridge.yaml"
    threads: 6
    params:
        script=os.path.join(PARTRIDGE_DIR, "partridge/isa_hmmer2.py"),
        outdir=lambda wc, output: os.path.dirname(output["tsv"]),
        chunk_size=config["hmmer2_args"]["chunk_size"],
    shell:
        "python {params.script} "
        "--threads {threads} "
        "--bam {input.bam} "
        "--hmm {input.hmm_file} "
        "--outdir {params.outdir} > {log} 2>&1"


rule collect_insertions:
    input:
        tsv=expand("results/insertions/{sample}.isa.tsv", sample=SAMPLES),
        metadata="config/metadata.xlsx",
    output:
        somatic_pdf="results/insertions/somatic.pdf",
        germline_pdf="results/insertions/germline.pdf",
        table="results/insertions/aggregated_insertions_table.xlsx",
        audit="results/insertions/manual_review_audit_table.xlsx",
    log:
        "logs/partridge/collect_insertions.log",
    conda:
        "../envs/partridge.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "scripts/collect_insertions.R"),
        merge_distance=config.get("collect_insertions", {}).get("merge_distance", 5),
    shell:
        "Rscript {params.script} "
        "--tsv {input.tsv} "
        "--metadata {input.metadata} "
        "--merge-distance {params.merge_distance} "
        "--germline-pdf {output.germline_pdf} "
        "--somatic-pdf {output.somatic_pdf} "
        "--output-xlsx {output.table} "
        "--audit-xlsx {output.audit} > {log} 2>&1 && "
        "[ -f {output.germline_pdf} ] || touch {output.germline_pdf}"


# Gathers the clipped evidence sequences and paired mates for each candidate
# insertion site of a sample, for manual verification. Only somatic sites are
# included: the audit table's "mouse" column holds the Expt.ID of the sample a
# site was found in, or "multi" for sites found in more than one sample.
rule collect_evidence:
    input:
        audit="results/insertions/manual_review_audit_table.xlsx",
        bam="results/mapped/{sample}.bam",
        bai="results/mapped/{sample}.bam.bai",
    output:
        "results/evidence/{sample}.evidence.fa.gz",
    log:
        "logs/partridge/collect_evidence/{sample}.log",
    conda:
        "../envs/partridge.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "partridge/collect_evidence.py"),
    shell:
        "python {params.script} "
        "--audit-xlsx {input.audit} "
        "--bam {input.bam} "
        "--sample {wildcards.sample} "
        "--output {output} > {log} 2>&1"


rule samtools_faidx:
    input:
        genome_resources.fasta,
    output:
        f"{genome_resources.fasta}.fai",
    log:
        "logs/samtools_faidx.log",
    params:
        extra="",
    wrapper:
        "v9.4.2/bio/samtools/faidx"


# BLAT database: a .2bit file is much faster to load than the FASTA
rule fa_to_twobit:
    input:
        genome_resources.fasta,
    output:
        genome_resources.twobit,
    log:
        "logs/fa_to_twobit.log",
    conda:
        "../envs/fatotwobit.yaml"
    shell:
        "faToTwoBit {input} {output} > {log} 2>&1"


# Applies the manual validation rules (PARTRIDGE step 5, rules 1-5) to every
# somatic site in the audit table and flags sites that pass all of them as
# possible novel insertions. No site is removed; germline ("multi") sites are
# kept and never flagged, but with vaf: include_multi they are evaluated on
# the clips of all samples pooled to find their source (VAF control). The flag is a pre-screen for manual validation, not
# a replacement for it. Rule 6 (on_strain_segment, not in the flag) marks sites in a
# cluster on a non-reference strain segment (rules/strain_segments.smk), so
# that rule runs first; cluster_tests.tsv is missing when there are no
# clusters, which the script reads as none.
rule flag_novel_insertions:
    input:
        audit="results/insertions/manual_review_audit_table.xlsx",
        bams=expand("results/mapped/{sample}.bam", sample=SAMPLES),
        bais=expand("results/mapped/{sample}.bam.bai", sample=SAMPLES),
        fasta=genome_resources.fasta,
        fai=f"{genome_resources.fasta}.fai",
        twobit=genome_resources.twobit,
        rmsk=genome_resources.repeat_mask_bed,
        strain_segments="results/strain_segments/tables",
    output:
        "results/insertions/flagged_insertions.xlsx",
    log:
        "logs/partridge/flag_novel_insertions.log",
    conda:
        "../envs/flag_novel_insertions.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "partridge/flag_novel_insertions.py"),
        samples=SAMPLES,
        extra=config["flag_novel_insertions"]["extra"],
        max_cluster_q=STRAIN_SEGMENTS["max_cluster_q"],
        min_cluster_odds=STRAIN_SEGMENTS["min_cluster_odds"],
        min_density_fold=STRAIN_SEGMENTS["min_density_fold"],
        multi_sources="--multi-sources" if VAF["include_multi"] else "",
    shell:
        "python {params.script} "
        "--audit-xlsx {input.audit} "
        "--bam {input.bams} "
        "--sample {params.samples} "
        "--genome {input.fasta} "
        "--blat-db {input.twobit} "
        "--rmsk {input.rmsk} "
        "--cluster-tests {input.strain_segments}/cluster_tests.tsv "
        "--max-cluster-q {params.max_cluster_q} "
        "--min-cluster-odds {params.min_cluster_odds} "
        "--min-density-fold {params.min_density_fold} "
        "{params.multi_sources} "
        "--output {output} "
        "{params.extra} > {log} 2>&1"


# PARTRIDGE step 6: unique molecules spanning the two outer edges of the
# source element of every selected site (config.yaml "vaf"), in the sample
# with the site, or in every sample for inherited ("multi") sites. The per-
# sample table gives every source in every sample, to compare capture
# efficiency between samples.
rule source_coverage:
    input:
        sites=VAF_SITES,
        bams=expand("results/mapped/{sample}.bam", sample=SAMPLES),
        bais=expand("results/mapped/{sample}.bam.bai", sample=SAMPLES),
    output:
        table="results/vaf/source_coverage.xlsx",
        per_sample="results/vaf/source_coverage_per_sample.xlsx",
    log:
        "logs/partridge/source_coverage.log",
    conda:
        "../envs/partridge.yaml"
    # one process per source/sample pair at a time
    threads: 8
    params:
        script=os.path.join(PARTRIDGE_DIR, "scripts/cluster_source_coverage.R"),
        classification_column=VAF["classification_column"],
        include_multi="--include-multi" if VAF["include_multi"] else "",
    shell:
        "Rscript {params.script} "
        "--bam {input.bams} "
        "--audit-xlsx {input.sites} "
        "--classification-column {params.classification_column} "
        "{params.include_multi} "
        "--threads {threads} "
        "--output-xlsx {output.table} "
        "--source-table-xlsx {output.per_sample} > {log} 2>&1"


# VAF = insertion molecules / source molecules, with an exact Poisson CI;
# also marks the carriers of inherited sites (index hopping discounted) and
# whether the source is identical to the insertion
rule calculate_vaf:
    input:
        insertions="results/insertions/aggregated_insertions_table.xlsx",
        coverage="results/vaf/source_coverage.xlsx",
    output:
        "results/vaf/vaf.xlsx",
    log:
        "logs/partridge/calculate_vaf.log",
    conda:
        "../envs/partridge.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "partridge/calculate_vaf.R"),
        conf_level=VAF["conf_level"],
        carrier_fraction=VAF["carrier_fraction"],
        identical_min=VAF["identical_min"],
    shell:
        "Rscript {params.script} "
        "--insertions {input.insertions} "
        "--source-coverage {input.coverage} "
        "--conf-level {params.conf_level} "
        "--carrier-fraction {params.carrier_fraction} "
        "--identical-min {params.identical_min} "
        "--output {output} > {log} 2>&1"


# Inheritance (rules/common.smk INHERITANCE, config.yaml "inheritance"): the
# molecules of every VAF site in every sample, also in samples where the site
# was not called, counted like the VAF numerator from the isa_hmmer2.py reads
rule site_support:
    input:
        sites="results/vaf/vaf.xlsx",
        tsv=expand("results/insertions/{sample}.isa.tsv", sample=SAMPLES),
    output:
        "results/inheritance/site_support.tsv",
    log:
        "logs/partridge/site_support.log",
    conda:
        "../envs/partridge.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "partridge/site_support.py"),
        window=INHERITANCE["window"],
    shell:
        "python {params.script} "
        "--sites {input.sites} "
        "--tsv {input.tsv} "
        "--window {params.window} "
        "--output {output} > {log} 2>&1"


# Per site and mouse: germline copy or not (VAF CI against germline_min_vaf);
# per site: inherited, germline or somatic, using the relations between the
# mice from the optional "pedigree" sheet of metadata.xlsx
rule classify_inheritance:
    input:
        vaf="results/vaf/vaf.xlsx",
        support="results/inheritance/site_support.tsv",
        coverage="results/vaf/source_coverage_per_sample.xlsx",
        metadata="config/metadata.xlsx",
    output:
        "results/inheritance/inheritance.xlsx",
    log:
        "logs/partridge/classify_inheritance.log",
    conda:
        "../envs/partridge.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "partridge/classify_inheritance.R"),
        germline_min_vaf=INHERITANCE["germline_min_vaf"],
        conf_level=VAF["conf_level"],
    shell:
        "Rscript {params.script} "
        "--vaf {input.vaf} "
        "--site-support {input.support} "
        "--source-coverage {input.coverage} "
        "--metadata {input.metadata} "
        "--germline-min-vaf {params.germline_min_vaf} "
        "--conf-level {params.conf_level} "
        "--output {output} > {log} 2>&1"
