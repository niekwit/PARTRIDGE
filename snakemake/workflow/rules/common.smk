# import basic packages
import datetime
import os
import subprocess

import pandas as pd
from snakemake.utils import validate
from scripts.resources import Resources as GenomeResources

# validate sample sheet and config file
# validate(samples, schema="../schemas/samples.schema.yaml")
# validate(config, schema="../schemas/config.schema.yaml")


def samples():
    df = pd.read_excel("config/metadata.xlsx")

    return df["Expt.ID"].tolist()


# The PARTRIDGE code (partridge/, scripts/, resources/) is in the repository
# root, two levels above the directory of the Snakefile (snakemake/workflow/)
PARTRIDGE_DIR = os.path.normpath(os.path.join(workflow.basedir, "..", ".."))

# config.yaml "reference": local FASTA and RepeatMasker files instead of the
# downloads (e.g. the two-region test reference in test_data/)
genome_resources = GenomeResources(
    config["genome"],
    config["ensembl_genome_build"],
    local_fasta=config.get("reference", {}).get("fasta", ""),
    local_repeat_mask=config.get("reference", {}).get("repeat_mask", ""),
)
GENOME = genome_resources.genome
SAMPLES = samples()

# Strain-segment detection (rules/strain_segments.smk): SNPs are called on
# config.yaml "strain_segments: chromosomes", by default the autosomes and X
# (Ensembl names, no "chr" prefix); settings from config.yaml
# "strain_segments", with these defaults for keys left out
STRAIN_SEGMENTS = {
    "chromosomes": [str(c) for c in range(1, 20 if GENOME.startswith("mm") else 23)]
    + ["X"],
    "min_mapq": 30,
    "min_baseq": 20,
    "min_qual": 50,
    "min_dp": 8,
    "min_called_frac": 0.75,
    "max_nonref_frac": 0.33,
    "bin_size": 5000000,
    "min_sites": 5,
    "site_flank": 1000,
    "max_cluster_q": 0.05,
    "min_cluster_odds": 2,
    "min_density_fold": 10,
    **config.get("strain_segments", {}),
}
SNP_CHROMS = [str(c) for c in STRAIN_SEGMENTS["chromosomes"]]

# Insertion VAF (rules/partridge.smk, source_coverage and calculate_vaf);
# settings from config.yaml "vaf", with these defaults for keys left out
VAF = {
    "site_table": "",
    "classification_column": "possible_novel_insertion",
    "include_multi": True,
    "conf_level": 0.95,
    "carrier_fraction": 0.05,
    "identical_min": 100,
    **config.get("vaf", {}),
}
VAF_SITES = VAF["site_table"] or "results/insertions/flagged_insertions.xlsx"

# Inheritance classification (rules/partridge.smk, site_support and
# classify_inheritance); settings from config.yaml "inheritance", with these
# defaults for keys left out
INHERITANCE = {
    "germline_min_vaf": 0.1,
    "window": 20,
    **config.get("inheritance", {}),
}


indent = 21


def conda_version():
    try:
        out = subprocess.run(
            ["conda", "--version"], capture_output=True, text=True, check=True
        )
        return out.stdout.strip().split(" ")[1]
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "unknown"


cmdline = sys.argv[0]
for i in range(1, len(sys.argv)):
    if sys.argv[i].startswith("-"):
        cmdline += f"\n{' ' * indent}{sys.argv[i]}"
    else:
        cmdline += f" {sys.argv[i]}"

border_length = 70
logger.info("=" * border_length)
logger.info("")
logger.info("▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄")
logger.info("████████ ▄▄ █ ▄▄▀██ ▄▄▀█▄▄ ▄▄██ ▄▄▀█▄ ▄██ ▄▄▀██ ▄▄ ██ ▄▄▄███████")
logger.info("████████ ▀▀ █ ▀▀ ██ ▀▀▄███ ████ ▀▀▄██ ███ ██ ██ █▀▀██ ▄▄▄███████")
logger.info("████████ ████ ██ ██ ██ ███ ████ ██ █▀ ▀██ ▀▀ ██ ▀▀▄██ ▀▀▀███████")
logger.info("▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀")
logger.info("")
now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
logger.info(f"  Date:                {now}")
logger.info(f"  Python:              {sys.version.split(' ')[0]}")
logger.info(f"  Conda:               {conda_version()}")
logger.info(f"  Snakemake:           {snakemake.__version__}")
logger.info(f"  partridge-workflow:  {VERSION.replace('v', '')}")
logger.info(
    f"  Genome:              {config['genome']} "
    f"(Release {config['ensembl_genome_build']})"
)
logger.info(f"  Samples:             {len(SAMPLES)}")
logger.info(f"  Command:             {cmdline}")
logger.info("")

# Print contents of profile if parsed from command line
# i.e. if --profile flag used
if "--profile" in sys.argv:
    profile = sys.argv[sys.argv.index("--profile") + 1]
    file_ = os.path.join(profile, "config.yaml")
    logger.info(f"  Using profile:     {file_}")
    counter = 0
    with open(file_, "r") as file:
        for line in file:
            if counter == 0:
                logger.info(f"  Profile contents:  {line.strip()}")
                counter += 1
            else:
                logger.info(" " * indent + line.strip())
                counter += 1

logger.info("=" * border_length)
logger.info("")


def multi_sample_run(SAMPLES):
    return len(SAMPLES) > 1


# Rule 6 in the circos plot (config.yaml plots: circos_apply_rule6, default
# true); older configs set the opposite, circos_include_strain_segment
def circos_apply_rule6():
    plots = config.get("plots") or {}
    if "circos_apply_rule6" in plots:
        return bool(plots["circos_apply_rule6"])
    if "circos_include_strain_segment" in plots:
        return not bool(plots["circos_include_strain_segment"])
    return True
