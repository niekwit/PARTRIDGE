PARTRIDGE — hardcoded paths & CLI-parameterization audit
=============================================================
Generated 2026-07-04, updated 2026-07-04. Purpose: catalogue every
hardcoded path, filename convention, and other machine/user-specific
assumption that needs to be removed so each script becomes a standalone,
CLI-driven Python/R script (explicit arguments in, explicit files out).

IMPORTANT: this repo should NOT become Snakemake-specific. The goal is
plain, workflow-engine-agnostic scripts (argparse for Python, an R CLI-arg
mechanism for R) that a *separate* repo will later string together into a
workflow (Snakemake or otherwise). Nothing here should assume Snakemake's
input/output/wildcard/params/threads/script: machinery, config.yaml,
samples.tsv conventions, or its cluster-submission integration — all
orchestration concerns belong in that other repo, not in this one.

Pipeline order (per README.md): make_bams.sh -> isa_hmmer2.py ->
03_collect_insertions.Rmd -> collect_evidence.py -> (manual step) ->
06_cluster_source_coverage.R


1. partridge/isa_hmmer2.py  (Step 2: extract insertions)
---------------------------------------------------------
- Line 491: self.hmmfile = "resources/iap.hmm"
  Hardcoded relative path to the HMM model, silently ignoring the "hmm"
  positional CLI arg documented in the usage string (line 469-476: usage
  claims arg 4 = hmm path, but it is never read from sys.argv).
  -> Fix: actually read sys.argv[4] (the bug already intends this) and
     default only as a true fallback, not a silent override. Better:
     replace the whole hand-rolled sys.argv parsing with `argparse`, with
     `--hmm` defaulting to None and failing loudly if not supplied and no
     sensible default exists. **DONE**
- Uses plain `sys.argv` positional parsing (bam, output, threads, [hmm],
  [chunksize]) instead of a proper CLI library.
  -> Rewrite with `argparse`: `--bam`, `--output`, `--threads`, `--hmm`,
     `--chunksize`, all with `required=True` where there's no safe
     default. This makes the script trivially callable from any external
     workflow (Snakemake `shell:`, Nextflow, a plain bash pipeline, etc.)
     without depending on positional-arg order or on any particular
     runner's conventions. **DONE**
- `resources/iap.hmm` must already be `hmmpress`-ed (produces .h3f/.h3i/
  .h3m/.h3p siblings, all present in resources/). Document this as a
  one-time manual setup step (or a tiny separate `press_hmm.sh` helper) —
  no workflow-engine machinery needed for that, just clear documentation.


2. scripts/03_collect_insertions.Rmd  (Step 3: collect insertions)
---------------------------------------------------------
This is an Rmd meant to be run interactively in RStudio — no CLI args at
all. All paths are hardcoded and relative to the `scripts/` working dir
(i.e. assumes `setwd` into scripts/ or that it's knit from there).
- Line 64: "../test_data/01_raw_breakpoints.rds"          (cache file, read+write)
- Line 68: list.files("../test_data", pattern="\\.isa\\.tsv$", full.names=T)
  Reads ALL tsv files from a fixed dir instead of taking an explicit file
  list as an argument — an external workflow needs to be able to pass in
  exactly which files to process, not have the script discover them itself.
- Line 71: gsub("_step2\\.isa\\.tsv$","",basename(f))
  Sample-ID extraction baked into a regex tied to isa_hmmer2's output
  naming convention ("<id>_step2.isa.tsv"). Comment even says "adjust this
  to your naming convention" — should become an explicit sample-ID
  argument (or a two-column mapping file passed in) rather than a
  filename regex baked into the script.
- Line 74: saveRDS(d,"../test_data/01_raw_breakpoints.rds")
- Line 90: read.xlsx("../test_data/metadata.xlsx")          — metadata table path hardcoded
- Line 96: ggsave("../test_data/raw_somatic.pdf", ...)
- Line 99: ggsave("../test_data/raw_germline.pdf", ...)      (conditionally created — the calling workflow needs to know this output is optional/conditional, so document that clearly rather than hiding it in an `if`)
- Line 101: write.xlsx(..., "../test_data/isa_hmmer2_out.xlsx")
- Line 102: write.xlsx(..., "../test_data/isa.audit.xlsx")
- All of the above use "../test_data" — every one of these paths should
  become an explicit parameter.
  Recommended conversion: turn this into a plain, non-interactive
  `Rscript`-executable `.R` file (drop the notebook format, or keep an
  Rmd purely for interactive exploration and have it call the same
  underlying functions as the script) that parses its own CLI arguments,
  e.g. via the base-R `commandArgs(trailingOnly = TRUE)` or the
  `optparse` / `argparser` package: input tsv file(s) or a directory,
  metadata xlsx path, and output paths for the rds cache, both PDFs, and
  both xlsx files should all be arguments — nothing hardcoded. **DONE**
- No `library(BiocManager)` install management — R deps are documented in
  README only, not captured in a renv.lock/DESCRIPTION; consider adding
  one for reproducibility (independent of any workflow engine).


3. partridge/collect_evidence.py  (Step 4: gather evidence sequences)
---------------------------------------------------------
README explicitly flags this (line 120): "you have to adjust the path to
the excel file... it is hardcoded. Also the input file and output file
roots are hard-coded."
- Line 12: PATH_TO_AUDIT = 'test_data/isa.audit.xlsx'        (hardcoded, not a CLI arg)
- Line 13: PATH_TO_OUTPUT = f'test_data/{sys.argv[1]}.fa.gz' (output dir hardcoded, only the sample stem is parameterized)
- Line 16: for f in os.listdir("test_data"):                 (hardcoded BAM search directory)
- Line 19: PATH_TO_BAM = "test_data/"+f
- Sample identity is inferred by substring match (`if sys.argv[1] in f`)
  against whatever happens to live in test_data/ — fragile, and prevents
  an external caller from stating exactly which BAM to use.
-> Rewrite using `argparse`: `--audit-xlsx`, `--bam`, `--output`
   (or similar), all explicit, required arguments with no directory
   scanning and no hardcoded defaults. This is the single most important
   fix in the repo per the README's own note. **DONE**
- The comment (line 3) documents an ad hoc singularity invocation and a
  cluster-local absolute path baked into a comment:
  `/home/jd862/rds/rds-sjl83-green/jd862/py13_pandas_pysam.sif`
  — not executed, but should just be deleted; the container image and how
  this script gets invoked is entirely the concern of the downstream
  workflow repo, not this one. **DONE**


4. partridge/collect_evidence.slurm  (SLURM submission wrapper)
---------------------------------------------------------
- Line 2: #SBATCH -A GREEN-SL2-CPU                — cluster account, user/cluster-specific
- Line 7: #SBATCH --partition=cclake              — cluster partition name, user/cluster-specific
- Line 10: SLX=slx26226                           — hardcoded batch/run ID
- Lines 11-16: singularity exec bind paths all reference a fixed
  naming convention: `bam_$SLX`, `${SLX}_evidence`, `${SLX}_insertions.xlsx`,
  and an absolute path to the container image:
  `/home/jd862/rds/rds-sjl83-green/jd862/py13_pandas_pysam.sif`
-> Out of scope for this repo: job submission, cluster accounts/partitions,
   and container binding are all orchestration concerns that belong in the
   separate workflow repo. Recommend removing this file from PARTRIDGE
   entirely once collect_evidence.py takes proper CLI args — the workflow
   repo can invoke the plain python script however it needs to (locally,
   via a container, via SLURM, via Snakemake, etc.) without a bespoke
   .slurm file living next to the analysis code.


5. partridge/collect_evidence.submit.sh  (batch submission loop)
---------------------------------------------------------
- Line 3: xGenUDI$i-UMI naming convention for barcode/sample IDs (1..96),
  hardcoded loop range assumes exactly 96 samples on a 96-well/UDI plate.
- Line 6: sbatch -o slx26173_evidence/... -e slx26173_evidence/...
  hardcoded output dir name tied to one specific sequencing run
  ("slx26173"), inconsistent even with the .slurm file's SLX=slx26226.
-> Same as above: sample enumeration and job submission are the
   responsibility of the external workflow repo. Recommend removing this
   file too; the list of samples to process should come from whatever
   drives the workflow externally, not be embedded as a loop range here.


6. scripts/make_bams.sh  (Step 1: generate bam files)
---------------------------------------------------------
- Line 1: module load samtools                    — HPC environment-module specific, not portable
- Line 3: for i in fastq/*.fq.gz                  — hardcoded input dir "fastq/"
- Line 7: bwa-mem2 mem -c 1000000 -L 100 -t 56 -a ../bwa-index-mm39 ...
  - hardcoded thread count `-t 56`
  - hardcoded reference genome index path `../bwa-index-mm39`
  - output redirected to fixed relative dir "bam/$i.bam"
-> README already calls this "an example," so it's a good candidate to
   rewrite as a small standalone script (bash or Python) that takes
   explicit arguments: input fastq path(s), reference index path, output
   bam path, and thread count (e.g. `./make_bam.sh --fastq X --index Y
   --output Z --threads N`), processing one sample per invocation rather
   than looping over a hardcoded "fastq/" directory. Let the external
   workflow repo handle iterating over samples and picking thread counts.


7. scripts/06_cluster_source_coverage.R  (Step 6: source virus coverage)
---------------------------------------------------------
README explicitly flags this (line 181): "has to be lightly adapted to
your circumstances... adapt the list of source viruses."
- Line 6: list.files("test_data",pattern="^\\w+\\.bam$")  — hardcoded BAM directory + implicit sample discovery via filename pattern (again: sample IDs = BAM basenames, an implicit convention repeated across scripts)
- Line 15: sources <- c('chr6:31776305-31781572')          — hardcoded list of source-virus loci; this is *intentionally* user/analysis-specific (README says to adapt it), so it should become a CLI argument or a small input file path (e.g. `--sources sources.txt`) rather than a line to edit in the code
- Line 22: system(paste0("samtools view test_data/",Expt.ID,".bam ",virus))
  — hardcoded "test_data/" dir baked into a shell-out `system()` call;
    also shells out to `samtools` assuming it's on PATH (document this
    dependency clearly; not a workflow-engine concern)
- Line 75-76: file.exists("test_data/source.coverage.xlsx") / read.xlsx(...)
  — hardcoded cache/checkpoint file; incremental "skip already-done
    sources" logic via `if (s %in% d$source) next` (line 83). This manual
    memoization can stay (it's a legitimate script-level optimization,
    not something that needs a workflow engine to replace) but the cache
    file path must become an argument rather than hardcoded.
- Line 92: write.xlsx(d,"test_data/source.coverage.xlsx")
- Line 95: read.xlsx("test_data/isa.audit.xlsx")            — depends on Step 3/5 output, hardcoded path again
- Line 122: write.xlsx(...,"test_data/isa.audit.source_coverage.xlsx")
- All of "test_data/" throughout should become explicit CLI arguments.
  Recommended conversion: same approach as the Rmd — parse arguments via
  `commandArgs(trailingOnly = TRUE)` or `optparse`, e.g. `--bam-dir`,
  `--sources`, `--audit-xlsx`, `--cache-xlsx`, `--output`.


8. partridge/find_source_locus.py  (appears unused/WIP — not referenced in README pipeline)
---------------------------------------------------------
- Line 4: BAM_DIR = "resources"                            — hardcoded, and inconsistent with all other scripts which use "test_data" as the BAM dir
- Line 5: SOMATIC_INSERITONS = "somatic.insertions.txt.gz"  — hardcoded relative filename (typo in var name too)
- Line 8: pd.read_table(SOMATIC_INSERITONS, sep=" ")
- Note: contains `exit(0)` at line 53 that dead-codes everything below it
  (lines 54-126) — looks like an abandoned/incomplete script. Check with
  the author whether this needs finishing/parameterizing at all before
  spending effort on it.


9. partridge/extract_sequences.py  (appears unused/WIP — not referenced in README pipeline)
---------------------------------------------------------
- Line 4: from insertion import Insertion, ...              — bare module import (no package-relative import); only works if run with partridge/ as CWD or on PYTHONPATH. Same pattern in consensus.py ("from qualityseq import QualitySeq") and qualityseq.py ("from revcomp import revcomp"). These bare imports will break the moment the script is invoked from a different working directory — needs to become relative package imports (`from .insertion import ...`) or the package needs a proper `pip install -e .` setup so `partridge` is importable regardless of CWD. This is independent of any workflow engine — it's needed simply so the scripts work as standalone, installable CLI tools.
- Line 11: TABLE_OF_EVIDENCE_READS = 'evidence.reads.txt.gz' — hardcoded default, though overridden by sys.argv in __main__ (line 17-20), so this one is already close to being properly parameterized — just needs the raw positional sys.argv parsing replaced with `argparse` for clarity and validation.
- Line 12: PATH_TO_BAMS = 'resources'                        — same as above, hardcoded default overridden by argv.
- Line 14: OUT_FILE = 'sequences.fq.gz'                       — same.
- Line 13: BAM_SUFFIX = '.bycoords.bam'                       — hardcoded filename convention, NOT overridden by argv; needs to become a CLI argument (e.g. `--bam-suffix`) or simply be replaced by taking a full BAM path directly.


10. Cross-cutting patterns to address for the whole repo
---------------------------------------------------------
a. Bare/local imports (`from insertion import ...`, `from qualityseq import
   ...`, `from revcomp import revcomp`, `from consensus import
   find_consensus`) in extract_sequences.py, consensus.py, qualityseq.py —
   all assume the script is run with `partridge/` as the working directory
   or on PYTHONPATH. Any external caller that invokes these scripts from a
   different working directory will hit ModuleNotFoundError. Recommended
   fix: package `partridge/` properly (setup.py/pyproject.toml) and
   `pip install -e .`, then use absolute imports `from partridge.insertion
   import ...`. This makes the scripts runnable as `python -m
   partridge.extract_sequences ...` from anywhere.
b. Implicit sample-ID-from-filename conventions repeated in 3+ places with
   *different* regexes/suffixes each time:
   - isa_hmmer2.py output: user-supplied, no fixed suffix
   - 03_collect_insertions.Rmd: expects "<ID>_step2.isa.tsv"
   - collect_evidence.py: substring match against "test_data/*" listing
   - 06_cluster_source_coverage.R: expects "<ID>.bam" directly in "test_data/"
   - extract_sequences.py: expects "<mouse>.bycoords.bam"
   Every script should instead take the sample ID (or the full file
   path(s) it needs) as an explicit CLI argument. None of them should
   infer sample identity from scanning a directory or matching a
   substring — that logic belongs in whatever external tool drives the
   pipeline over many samples, not in the per-sample script itself.
c. Universal use of a single directory called "test_data" (or "../test_data"
   from scripts/) as BOTH the input staging area AND the output/scratch
   area for every pipeline stage. Every stage reads and writes into the
   same flat directory by default. Once every path is a required CLI
   argument (per points above), this stops being a correctness problem —
   but it's worth flagging that "test_data" should really only be example/
   test fixtures, not a stand-in for a general working directory.
d. Manual "if file already exists, skip/load cache" logic (03_collect_
   insertions.Rmd line 64, 06_cluster_source_coverage.R lines 75-76 & 83)
   is fine to keep as a script-level optimization/checkpoint — just make
   sure the cache file's path is itself a CLI argument, not hardcoded.
e. No config file anywhere (config.yaml / samples.tsv) — every path,
   thread count, and reference-genome location is inline in code/comments.
   That's fine to leave as-is here: per-run configuration (sample lists,
   reference paths, thread counts) is the responsibility of whatever
   external repo strings these scripts together. This repo just needs
   each script to accept those as CLI arguments rather than hardcoding
   them internally.
f. Absolute, user/cluster-specific paths that must be removed:
   - /home/jd862/rds/rds-sjl83-green/jd862/py13_pandas_pysam.sif
     (appears in both collect_evidence.py's header comment and
     collect_evidence.slurm) — delete these references; container/image
     paths are an orchestration-repo concern.
g. Hardcoded thread/CPU counts scattered in shell scripts that should
   become CLI arguments instead:
   - scripts/make_bams.sh line 7: `-t 56`
   - partridge/collect_evidence.slurm: `--cpus-per-task=1`, `--ntasks=1`
     (moot if this file is removed per section 4 above)
h. SLURM-specific submission scripts (collect_evidence.slurm,
   collect_evidence.submit.sh) should most likely just be deleted from
   this repo — job submission, cluster accounts, and sample enumeration
   for batch runs are entirely the responsibility of the separate
   workflow repo, not something to keep (even in adapted form) here.


Suggested next steps
---------------------------------------------------------
Since the goal is standalone, engine-agnostic scripts (not a Snakemake
workflow), the cleanest path is:
1. Give every script proper CLI argument parsing for ALL paths and
   parameters — `argparse` in Python, `optparse`/`argparser`/base-R
   `commandArgs()` in R — with no hardcoded path defaults and no directory
   scanning to infer inputs. Every input and output file should be
   something the caller states explicitly.
2. Fix the bare imports in partridge/*.py (extract_sequences.py,
   consensus.py, qualityseq.py) so the package works regardless of the
   invoking working directory — package it properly and use absolute
   imports.
3. Standardize sample-ID handling: each script should take a sample
   identifier or explicit file path(s) as an argument; none should invent
   its own filename regex/suffix convention or scan a directory to find
   "the" matching file.
4. Convert 03_collect_insertions.Rmd into a plain, non-interactive
   Rscript-executable `.R` file that takes CLI arguments for every input/
   output path (keep an Rmd version for interactive exploration only, if
   desired, sharing the same underlying functions).
5. Remove the SLURM-specific launcher files (collect_evidence.slurm,
   collect_evidence.submit.sh) and the absolute cluster path referenced in
   collect_evidence.py's header comment — none of this belongs in a
   library of standalone scripts; the workflow repo will handle execution/
   submission however it needs to.
6. Once every script takes explicit arguments and can run from any working
   directory, the separate workflow repo can wire them together (via
   Snakemake or any other engine) purely by passing file paths on rule
   input/output — no changes should be needed on this side to accommodate
   a specific engine's conventions.
