# Plots of the flagged insertion sites (flag_novel_insertions.py output)


# One circos plot per sample of the somatic sites that passed all five
# manual validation rules, one row of plots per genotype (metadata column
# "genotype")
rule plot_novel_insertions_circos:
    input:
        flagged="results/insertions/flagged_insertions.xlsx",
        metadata="config/metadata.xlsx",
        fai=f"{genome_resources.fasta}.fai",
    output:
        "results/plots/novel_insertions_circos.pdf",
    params:
        script=os.path.join(PARTRIDGE_DIR, "scripts/plot_novel_insertions_circos.R"),
    log:
        "logs/plots/plot_novel_insertions_circos.log",
    conda:
        "../envs/plot_insertions.yaml"
    shell:
        "Rscript {params.script} "
        "--flagged-xlsx {input.flagged} "
        "--metadata {input.metadata} "
        "--fai {input.fai} "
        "--output {output} > {log} 2>&1"


# Inherited sites (found in more than one sample) over the chromosomes,
# height = number of samples with the site
rule plot_inherited_insertions:
    input:
        flagged="results/insertions/flagged_insertions.xlsx",
        fai=f"{genome_resources.fasta}.fai",
    output:
        "results/plots/inherited_insertions_chromosomes.pdf",
    params:
        script=os.path.join(PARTRIDGE_DIR, "scripts/plot_inherited_insertions.R"),
    log:
        "logs/plots/plot_inherited_insertions.log",
    conda:
        "../envs/plot_insertions.yaml"
    shell:
        "Rscript {params.script} "
        "--flagged-xlsx {input.flagged} "
        "--fai {input.fai} "
        "--output {output} > {log} 2>&1"
