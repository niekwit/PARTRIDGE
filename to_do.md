# To do

## Evidence file format (`collect_evidence.py`)

Replace the custom, hand-rolled `*.fa.gz` evidence format with a small
per-breakpoint **BAM/CRAM subset** instead:

- `collect_evidence.py` already opens the source BAM with `pysam` — instead
  of writing clipped fragments into padded ASCII text blocks, write out just
  the relevant reads to a small indexed BAM per sample, tagged with a custom
  SAM tag for the breakpoint (e.g. `XB:Z:chr6:136776527`) and the read's role
  (e.g. `XC:Z:RIGHT_CLIP` / `LEFT_CLIP` / `MATE`).
- This keeps QNAME, quality scores, CIGAR, and true coordinates — all of
  which the current format throws away — and is directly viewable as a real
  read pileup in IGV, which the README's manual-curation step already leans
  on for genome-browser checks, instead of hand-rolled right/left padding
  logic to fake alignment.
- Trade-off: loses the copy-paste-straight-into-BLAT convenience of the
  current flat `RIGHT_CLIP`/`LEFT_CLIP` text blocks — but that's trivial to
  regenerate on demand from the BAM subset with a few lines of `pysam` if
  that step still needs it.
- Also fixes a real bug in the current format: `LEFT_MATE`/`RIGHT_MATE`
  sections can silently contain the literal text `None` when `pysam` finds
  no stored sequence for a mate (unhandled `None` from `query_sequence`,
  written straight into the file via an f-string).

## CLI parameterisation

Full audit lives in `cli_parameterization_notes.md`; `isa_hmmer2.py`,
`collect_insertions.R` (formerly `03_collect_insertions.Rmd`), and
`collect_evidence.py` are already done. Outstanding:

- [ ] `scripts/06_cluster_source_coverage.R`: convert to a proper CLI
      (`--bam-dir`, `--sources`, `--audit-xlsx`, `--cache-xlsx`, `--output`).
      While in there, fix the hardcoded literal `chr` prefix in the
      source-region regex (`regexec(r"(^(chr\w+):(\d+)-(\d+)$)", virus)`) —
      it silently produces `NA` coordinates on non-UCSC-style region names.
- [ ] `scripts/make_bams.sh`: rewrite as a small standalone script taking
      explicit `--fastq`, `--index`, `--output`, `--threads` arguments,
      processing one sample per invocation, instead of looping over a
      hardcoded `fastq/` directory with a hardcoded thread count and index
      path.
- [ ] Remove `partridge/collect_evidence.slurm` and
      `partridge/collect_evidence.submit.sh` — cluster/job-submission
      concerns belong in the external workflow repo, not here. Also strip
      the hardcoded singularity image path
      (`/home/jd862/rds/rds-sjl83-green/jd862/py13_pandas_pysam.sif`) from
      `collect_evidence.py`'s header comment.
- [ ] `partridge/find_source_locus.py` and `partridge/extract_sequences.py`
      are WIP/unused (one has a stray `exit(0)` dead-coding most of the
      file) — decide whether to finish and parameterize them or delete them.
- [ ] Fix bare/local imports (`from insertion import ...`,
      `from qualityseq import ...`, `from revcomp import ...`,
      `from consensus import ...`) so the package works regardless of the
      invoking working directory — package `partridge/` properly
      (`pyproject.toml`, `pip install -e .`) and switch to absolute imports.
- [ ] Standardize sample-ID handling across scripts: every script should
      take an explicit sample ID or file path(s) as a CLI argument, instead
      of each one inventing its own filename regex/suffix convention or
      scanning a directory to find "the" matching file.
