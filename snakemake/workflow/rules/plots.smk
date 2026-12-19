# Plots of the flagged insertion sites (flag_novel_insertions.py output)


# One circos plot per sample of the somatic sites that passed all five
# manual validation rules, one row of plots per genotype (metadata column
# "genotype"), each site linked to its rule 5 source element. config.yaml
# plots: circos_include_strain_segment false leaves out sites on a
# non-reference strain segment (on_strain_segment).
rule plot_novel_insertions_circos:
    input:
        flagged="results/insertions/flagged_insertions.xlsx",
        metadata="config/metadata.xlsx",
        fai=f"{genome_resources.fasta}.fai",
    output:
        "results/plots/novel_insertions_circos.pdf",
    log:
        "logs/plots/plot_novel_insertions_circos.log",
    conda:
        "../envs/plot_insertions.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "scripts/plot_novel_insertions_circos.R"),
        include_strain_segment=str(
            bool(config.get("plots", {}).get("circos_include_strain_segment", True))
        ).upper(),
    shell:
        "Rscript {params.script} "
        "--flagged-xlsx {input.flagged} "
        "--metadata {input.metadata} "
        "--fai {input.fai} "
        "--include-strain-segment {params.include_strain_segment} "
        "--output {output} > {log} 2>&1"


# Inherited sites (found in more than one sample) over the chromosomes,
# height = number of samples with the site
rule plot_inherited_insertions:
    input:
        flagged="results/insertions/flagged_insertions.xlsx",
        fai=f"{genome_resources.fasta}.fai",
    output:
        "results/plots/inherited_insertions_chromosomes.pdf",
    log:
        "logs/plots/plot_inherited_insertions.log",
    conda:
        "../envs/plot_insertions.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "scripts/plot_inherited_insertions.R"),
    shell:
        "Rscript {params.script} "
        "--flagged-xlsx {input.flagged} "
        "--fai {input.fai} "
        "--output {output} > {log} 2>&1"


# VAF of the sites by group (somatic candidates, on a strain segment,
# inherited, and inherited sites with one carrier): inherited sites are
# germline (about 0.5 or 1), so strain-segment sites should look like them and
# somatic insertions lie well below. Colour: genotype; triangles: source not
# identical.
rule plot_vaf:
    input:
        vaf="results/vaf/vaf.xlsx",
        # on_strain_segment, when the VAF site table lacks it
        flagged="results/insertions/flagged_insertions.xlsx",
    output:
        "results/plots/vaf.pdf",
    log:
        "logs/plots/plot_vaf.log",
    conda:
        "../envs/plot_insertions.yaml"
    params:
        script=os.path.join(PARTRIDGE_DIR, "scripts/plot_vaf.R"),
    shell:
        "Rscript {params.script} "
        "--vaf-xlsx {input.vaf} "
        "--flagged-xlsx {input.flagged} "
        "--output {output} > {log} 2>&1"
