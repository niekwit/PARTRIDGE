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

genome_resources = GenomeResources(config["genome"], config["ensembl_genome_build"])
GENOME = genome_resources.genome
SAMPLES = samples()

# Strain-segment detection (rules/strain_segments.smk): SNPs are called on
# the autosomes and X (Ensembl names, no "chr" prefix); settings from
# config.yaml "strain_segments", with these defaults for keys left out
SNP_CHROMS = [
    str(c) for c in range(1, 20 if GENOME.startswith("mm") else 23)
] + ["X"]
STRAIN_SEGMENTS = {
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

# Insertion VAF (rules/partridge.smk, source_coverage and calculate_vaf);
# settings from config.yaml "vaf", with these defaults for keys left out
VAF = {
    "site_table": "",
    "classification_column": "possible_novel_insertion",
    "include_multi": True,
    "conf_level": 0.95,
    **config.get("vaf", {}),
}
VAF_SITES = VAF["site_table"] or "results/insertions/flagged_insertions.xlsx"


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
        cmdline += "\n" + (" " * indent) + sys.argv[i]
    else:
        cmdline += " " + sys.argv[i]

border_length = 70
logger.info("=" * border_length)
logger.info("")
logger.info("▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄")
logger.info("████████ ▄▄ █ ▄▄▀██ ▄▄▀█▄▄ ▄▄██ ▄▄▀█▄ ▄██ ▄▄▀██ ▄▄ ██ ▄▄▄███████")
logger.info("████████ ▀▀ █ ▀▀ ██ ▀▀▄███ ████ ▀▀▄██ ███ ██ ██ █▀▀██ ▄▄▄███████")
logger.info("████████ ████ ██ ██ ██ ███ ████ ██ █▀ ▀██ ▀▀ ██ ▀▀▄██ ▀▀▀███████")
logger.info("▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀")
logger.info("")
logger.info(
    "  Date:                " + datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
)
logger.info("  Python:              " + str(sys.version.split(" ")[0]))
logger.info("  Conda:               " + conda_version())
logger.info("  Snakemake:           " + snakemake.__version__)
logger.info("  partridge-workflow:  " + VERSION.replace("v", ""))
logger.info("  Genome:              " + config["genome"] + f" (Release {config['ensembl_genome_build']})")
logger.info("  Samples:             " + str(len(SAMPLES)))
logger.info("  Command:             " + cmdline)
logger.info("")

# Print contents of profile if parsed from command line
# i.e. if --profile flag used
if "--profile" in sys.argv:
    profile = sys.argv[sys.argv.index("--profile") + 1]
    file_ = os.path.join(profile, "config.yaml")
    logger.info("  Using profile:     " + file_)
    counter = 0
    with open(file_, "r") as file:
        for line in file:
            if counter == 0:
                logger.info("  Profile contents:  " + line.strip())
                counter += 1
            else:
                logger.info(" " * indent + line.strip())
                counter += 1

logger.info("=" * border_length)
logger.info("")


def multi_sample_run(SAMPLES):
    return len(SAMPLES) > 1


