# PARTRIDGE

**P**recise **A**nalysis of **R**etro**T**ransposed **R**eplications of **I**APs by **D**eep
**G**enomic **E**nrichment.

PARTRIDGE detects novel insertions of IAP (intracisternal A-particle) retrotransposons in
hybridisation-capture enriched, paired-end sequencing data. Capture probes on the IAP LTRs pull
down the junctions between each IAP copy and its flanking genome. Reads that span the junction of
an IAP copy absent from the reference genome are soft-clipped where the genome ends and the LTR
begins. PARTRIDGE finds those reads, groups them into insertion sites, separates sites present in
one animal (candidate somatic insertions) from sites shared between animals (inherited), and
checks each candidate against a set of validation rules.

PARTRIDGE was developed by Jeremy Deuel. The Snakemake workflow, the command-line versions of the
R steps, the automated rule checks and the strain-segment analysis were added by Niek Wit.

## Two ways to run it

[Standalone scripts](analysis/steps.md)
: Run each step yourself: alignment, insertion extraction (`isa_hmmer2.py`), aggregation
  (`collect_insertions.R`), evidence collection, validation and source coverage.

[Snakemake workflow](workflow/overview.md)
: One command from FASTQ files to flagged insertion sites, QC reports and plots, with conda or
  container environments for every step. This is the recommended route for new data.

Both routes end with the same manual review of candidate insertions
([validation rules](analysis/validation.md)).

```{toctree}
:caption: Getting started
:maxdepth: 2

installation
tutorial
```

```{toctree}
:caption: Wet lab
:maxdepth: 2

wetlab
```

```{toctree}
:caption: Standalone analysis
:maxdepth: 2

analysis/steps
analysis/validation
```

```{toctree}
:caption: Snakemake workflow
:maxdepth: 2

workflow/overview
workflow/setup
workflow/running
workflow/output
workflow/strain_segments
workflow/review
```

```{toctree}
:caption: Reference
:maxdepth: 1

reference/index
references
license
```
