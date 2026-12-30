import csv
import os
import sys

import numpy as np
import pandas as pd
import yaml

NO_READ = 3


def load_config():
    """Load the config given on the command line, by default the one for the full dataset."""
    with open(sys.argv[1] if len(sys.argv) > 1 else "config/checks.yaml", "r") as f:
        return yaml.safe_load(f)


def load_anno(config):
    return pd.read_csv(config["anno_file"], sep="\t", quoting=csv.QUOTE_NONE, na_values="..", low_memory=False)


def find_column(anno, text):
    """The column headers are long descriptions that change between releases, so look them up by a part of the text."""
    return next(anno[c] for c in anno.columns if text in c)


def load_age(anno):
    return pd.to_numeric(find_column(anno, "Date mean in BP"), errors="coerce")


def load_sample_type(anno):
    """Suffix of the genetic ID, for example DG for diploid shotgun genomes."""
    return anno.iloc[:, 0].str.rsplit(".", n=1).str[-1]


def load_chromosomes(config):
    """Chromosome of each SNP, 23 is X, 24 is Y."""
    return np.loadtxt(config["snp_file"], usecols=1, dtype=int)


def save_plot(figure, config, name):
    os.makedirs(config["plot_folder"], exist_ok=True)
    path = os.path.join(config["plot_folder"], name)
    figure.savefig(path, dpi=100, bbox_inches="tight")
    print(f"Saved {path}")
