# Chromosome segments from a non-reference strain background per sample.
# Single-mouse insertion sites that cluster on such a segment are probably
# inherited IAP polymorphisms of that strain, not somatic insertions.
#
# 1. call_snps: joint SNP calling in all samples, one job per chromosome
#    (off-target and IAP-flanking capture reads give genotypes genome-wide)
# 2. strain_segments: per-sample non-reference SNP fractions in bins and a
#    test of each cluster of single-mouse sites (cluster_tests.tsv, only
#    written when there are clusters)
# 3. plot_snp_blocks: the bins of all samples with the single-mouse sites


rule call_snps:
    input:
        bams=expand("results/mapped/{sample}.bam", sample=SAMPLES),
        bais=expand("results/mapped/{sample}.bam.bai", sample=SAMPLES),
        fasta=genome_resources.fasta,
        fai=f"{genome_resources.fasta}.fai",
    output:
        vcf=temp("results/strain_segments/snps/{chrom}.vcf.gz"),
        tbi=temp("results/strain_segments/snps/{chrom}.vcf.gz.tbi"),
    params:
        min_mapq=STRAIN_SEGMENTS["min_mapq"],
        min_baseq=STRAIN_SEGMENTS["min_baseq"],
    log:
        "logs/strain_segments/call_snps/{chrom}.log",
    threads: 1
    conda:
        "../envs/strain_segments.yaml"
    shell:
        "(bcftools mpileup -f {input.fasta} -r {wildcards.chrom} --ignore-RG "
        "-q {params.min_mapq} -Q {params.min_baseq} --max-depth 1000 "
        "-a FORMAT/AD,FORMAT/DP -Ou {input.bams} | "
        "bcftools call -mv -V indels -Ou | "
        "bcftools view -i 'QUAL>=30' -Oz -o {output.vcf} && "
        "bcftools index -t {output.vcf}) > {log} 2>&1"


rule concat_snps:
    input:
        vcf=expand("results/strain_segments/snps/{chrom}.vcf.gz", chrom=SNP_CHROMS),
        tbi=expand(
            "results/strain_segments/snps/{chrom}.vcf.gz.tbi", chrom=SNP_CHROMS
        ),
    output:
        vcf="results/strain_segments/snps.vcf.gz",
        tbi="results/strain_segments/snps.vcf.gz.tbi",
    log:
        "logs/strain_segments/concat_snps.log",
    conda:
        "../envs/strain_segments.yaml"
    shell:
        "(bcftools concat -Oz -o {output.vcf} {input.vcf} && "
        "bcftools index -t {output.vcf}) > {log} 2>&1"


rule strain_segments:
    input:
        vcf="results/strain_segments/snps.vcf.gz",
        tbi="results/strain_segments/snps.vcf.gz.tbi",
        aggregated="results/insertions/aggregated_insertions_table.xlsx",
        rmsk=genome_resources.repeat_mask_bed,
        fai=f"{genome_resources.fasta}.fai",
    output:
        directory("results/strain_segments/tables"),
    params:
        script=os.path.join(PARTRIDGE_DIR, "partridge/strain_segments.py"),
        min_qual=STRAIN_SEGMENTS["min_qual"],
        min_dp=STRAIN_SEGMENTS["min_dp"],
        min_called_frac=STRAIN_SEGMENTS["min_called_frac"],
        max_nonref_frac=STRAIN_SEGMENTS["max_nonref_frac"],
        bin_size=STRAIN_SEGMENTS["bin_size"],
        min_sites=STRAIN_SEGMENTS["min_sites"],
        site_flank=STRAIN_SEGMENTS["site_flank"],
        chroms=SNP_CHROMS,
    log:
        "logs/strain_segments/strain_segments.log",
    conda:
        "../envs/strain_segments.yaml"
    shell:
        "python {params.script} "
        "--vcf {input.vcf} "
        "--aggregated {input.aggregated} "
        "--exclude-bed {input.rmsk} "
        "--fai {input.fai} "
        "--chroms {params.chroms} "
        "--min-qual {params.min_qual} "
        "--min-dp {params.min_dp} "
        "--min-called-frac {params.min_called_frac} "
        "--max-nonref-frac {params.max_nonref_frac} "
        "--bin-size {params.bin_size} "
        "--min-sites {params.min_sites} "
        "--site-flank {params.site_flank} "
        "--outdir {output} > {log} 2>&1"


rule plot_snp_blocks:
    input:
        "results/strain_segments/tables",
    output:
        "results/plots/snp_blocks.pdf",
    params:
        script=os.path.join(PARTRIDGE_DIR, "scripts/plot_snp_blocks.R"),
    log:
        "logs/plots/plot_snp_blocks.log",
    conda:
        "../envs/plot_insertions.yaml"
    shell:
        "Rscript {params.script} "
        "--bins {input}/snp_bins.tsv "
        "--sites {input}/single_mouse_sites.tsv "
        "--output {output} > {log} 2>&1"
