from itertools import combinations
from multiprocessing import Pool

import matplotlib.pyplot as plt
import numpy as np
import zarr

from common import NO_READ, find_column, load_anno, load_chromosomes, load_config, load_sample_type, save_plot

"""
Checks that the genotypes make sense, using what we know about the individuals:
- the number of SNPs with a read is the one given in the annotation
- the reference genome only has reference alleles
- only diploid samples have heterozygous calls, and only males have a Y chromosome
- two samples of the same person agree more often than those of different people
"""

# Use every 10th autosomal SNP to compare samples
SNP_STEP = 10
# Fewer shared SNPs than this are too few to compare two samples
MIN_SHARED = 2000


def init_worker(config):
    global genotypes, regions, compared_snps
    chromosomes = load_chromosomes(config)
    regions = [chromosomes <= 22, chromosomes == 24]
    compared_snps = np.flatnonzero(regions[0])[::SNP_STEP]
    genotypes = zarr.open(config["ind_chunked"], mode="r")["calldata/GT"]


def read_individual(i):
    row = genotypes[i]
    return [np.bincount(row[region], minlength=4) for region in regions], row[compared_snps]


def agreement(a, b):
    """Share of identical calls. Heterozygous calls are left out, pseudo-haploid samples don't have them."""
    shared = (a % 2 == 0) & (b % 2 == 0)
    return (a[shared] == b[shared]).mean() if shared.sum() >= MIN_SHARED else np.nan


def main():
    config = load_config()
    anno = load_anno(config)
    sample_type = load_sample_type(anno).values
    failed = []

    def check(name, ok):
        print(f"{'OK    ' if ok else 'FAILED'} {name}", flush=True)
        if not ok:
            failed.append(name)

    with Pool(5, initializer=init_worker, initargs=(config,)) as pool:
        counts, thinned = zip(*pool.imap(read_individual, range(len(anno)), chunksize=100))
    counts, thinned = np.array(counts), np.array(thinned)
    # Counts of 0, 1, 2 and 3 per individual
    autosomes, y_chromosome = counts[:, 0], counts[:, 1]
    reads = autosomes[:, :NO_READ].sum(axis=1)

    expected = find_column(anno, "easystats on 1240k snpset").astype(int).values
    matching = (reads == expected).sum()
    check(f"SNP count is the one in the annotation for {matching} of {len(anno)} individuals", matching == len(anno))

    reference = np.flatnonzero(anno.iloc[:, 0] == "Href.REF")[0]
    check(f"human reference genome is 0 at {autosomes[reference, 0]} of {reads[reference]} SNPs",
          autosomes[reference, 0] == reads[reference] > 0)

    enough = (reads > 20000) & (sample_type != "REF")
    heterozygous = autosomes[:, 1] / np.maximum(reads, 1)
    diploid = np.median(heterozygous[enough & (sample_type == "DG")])
    haploid = np.median(heterozygous[enough & (sample_type != "DG")])
    check(f"heterozygous calls: {diploid:.1%} in diploid (.DG) samples, {haploid:.1%} in others",
          diploid > 0.1 and haploid < 0.01)

    y_share = y_chromosome[:, :NO_READ].sum(axis=1) / np.maximum(reads, 1)
    sex = anno["Molecular Sex"]
    male, female = (np.median(y_share[enough & (sex == s)]) for s in "MF")
    check(f"Y chromosome SNPs relative to autosomal ones: {male:.2%} in males, {female:.2%} in females",
          male > 10 * female)

    # Leave out large groups, those are references or placeholders
    groups = [g for g in anno.groupby("Individual ID").indices.values() if 1 < len(g) < 6]
    same = np.array([agreement(thinned[i], thinned[j]) for g in groups for i, j in combinations(g, 2)])
    people = np.flatnonzero(sample_type != "REF")
    pairs = np.random.default_rng(0).choice(people, (6000, 2))
    different = np.array([agreement(thinned[i], thinned[j]) for i, j in pairs if i != j])
    same, different = same[~np.isnan(same)], different[~np.isnan(different)]
    check(f"identical calls: {np.median(same):.1%} for the same person ({len(same)} pairs), "
          f"{np.median(different):.1%} for random pairs", np.percentile(same, 5) > np.percentile(different, 95))

    figure, ax = plt.subplots(figsize=(9, 4))
    bins = np.linspace(0.5, 1, 101)
    ax.hist(different, bins, density=True, alpha=0.7, label="two random samples")
    ax.hist(same, bins, density=True, alpha=0.7, label="two samples of the same person")
    ax.set(xlabel="Share of identical calls", ylabel="Density", title=f"Agreement between samples ({config['title']})")
    ax.legend()
    save_plot(figure, config, "same_person.png")

    if failed:
        raise SystemExit(f"{len(failed)} check(s) failed")


if __name__ == "__main__":
    main()
