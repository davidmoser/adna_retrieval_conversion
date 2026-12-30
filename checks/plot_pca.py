from multiprocessing import Pool

import matplotlib.pyplot as plt
import numpy as np
import zarr

from common import NO_READ, load_age, load_anno, load_chromosomes, load_config, load_sample_type, save_plot

"""
Plots a principal component analysis of the present-day people with diploid genotypes.
If the genotypes are sound, people from the same part of the world end up close together.
"""

# Use every 10th autosomal SNP
SNP_STEP = 10
COMPONENTS = 4

COUNTRIES = {
    "Sub-Saharan Africa": ["Angola", "Cameroon", "Central African Republic", "Congo", "Gambia", "Kenya", "Lesotho",
                           "Namibia", "Nigeria", "Senegal", "Sierra Leone", "South Africa", "South Sudan"],
    "Middle East, North Africa, Caucasus": ["Abkhazia", "Algeria", "Armenia", "Georgia", "Iran", "Iraq", "Israel",
                                            "Jordan", "Morocco", "Turkey", "Yemen"],
    "Europe": ["Albania", "Bulgaria", "Czechia", "Estonia", "Finland", "France", "Greece", "Hungary", "Iceland",
               "Italy", "Norway", "Poland", "Spain", "United Kingdom"],
    "South Asia": ["Bangladesh", "India", "Nepal", "Pakistan", "Sri Lanka"],
    "East, North, Central Asia": ["Brunei", "Cambodia", "China", "Japan", "Kyrgyzstan", "Myanmar", "Philippines",
                                  "Republic of Korea", "Taiwan", "Tajikistan", "Thailand", "Vietnam"],
    "Oceania": ["Australia", "New Zealand", "Papua New Guinea"],
    "Americas": ["Barbados", "Brazil", "Colombia", "Mexico", "Peru", "Puerto Rico", "USA"],
}
REGION_OF_COUNTRY = {country: region for region, countries in COUNTRIES.items() for country in countries}
# Groups sampled in the USA that are defined by their origin elsewhere
REGION_OF_GROUP = {"CEU": "Europe", "GIH": "South Asia", "Gujarati": "South Asia", "Hawaiian": "Oceania"}
CAUCASUS_GROUPS = ("Adygei", "Chechen", "Lezgin", "Ossetian")


def find_region(country, group, longitude):
    for prefix, region in REGION_OF_GROUP.items():
        if group.startswith(prefix):
            return region
    if country == "Russia":
        if group.startswith(CAUCASUS_GROUPS):
            return "Middle East, North Africa, Caucasus"
        # Either side of the Ural, the far east goes beyond 180 degrees
        return "Europe" if 0 < longitude < 60 else "East, North, Central Asia"
    return REGION_OF_COUNTRY.get(country, "Other")


def init_worker(path, snps):
    global genotypes, used_snps
    genotypes, used_snps = zarr.open(path, mode="r")["calldata/GT"], snps


def read_individual(i):
    return genotypes[i][used_snps]


def principal_components(calls):
    """Returns the components and their share of the variance."""
    calls = calls.astype("float32")
    calls[calls == NO_READ] = np.nan
    calls = calls[:, np.isnan(calls).mean(axis=0) < 0.05]
    frequency = np.nanmean(calls, axis=0) / 2
    common = (frequency > 0.02) & (frequency < 0.98)
    calls, frequency = calls[:, common], frequency[common]
    # Scale by the expected variation of each SNP, missing calls become the mean
    calls = np.nan_to_num((calls - 2 * frequency) / np.sqrt(2 * frequency * (1 - frequency)))
    print(f"PCA of {calls.shape[0]} people and {calls.shape[1]} SNPs")
    values, vectors = np.linalg.eigh(calls @ calls.T / calls.shape[1])
    values, vectors = values[::-1], vectors[:, ::-1]
    return vectors[:, :COMPONENTS] * np.sqrt(values[:COMPONENTS]), values[:COMPONENTS] / values.sum()


def main():
    config = load_config()
    anno = load_anno(config)
    present_day = (load_age(anno) == 0) & (load_sample_type(anno) == "DG") & ~anno["Individual ID"].duplicated()
    present_day &= anno["Political Entity"].notna()
    people = np.flatnonzero(present_day)
    snps = np.flatnonzero(load_chromosomes(config) <= 22)[::SNP_STEP]
    with Pool(5, initializer=init_worker, initargs=(config["ind_chunked"], snps)) as pool:
        calls = np.array(pool.map(read_individual, people, chunksize=50))
    # Leave out people with many missing calls
    complete = (calls != NO_READ).mean(axis=1) > 0.8
    people = people[complete]
    components, variance = principal_components(calls[complete])

    selected = anno.iloc[people]
    regions = np.array([find_region(*row) for row in
                        zip(selected["Political Entity"], selected["Group ID"], selected["Longitude"].astype(float))])

    figure, axes = plt.subplots(1, 2, figsize=(16, 7))
    for i, region in enumerate([*COUNTRIES, "Other"]):
        rows = regions == region
        if rows.any():
            print(f"{region}: {rows.sum()}")
            for ax, x in zip(axes, (0, 2)):
                ax.scatter(components[rows, x], components[rows, x + 1], s=9, alpha=0.7, color=f"C{i}", label=region)
    for ax, x in zip(axes, (0, 2)):
        ax.set(xlabel=f"PC{x + 1} ({variance[x]:.1%})", ylabel=f"PC{x + 2} ({variance[x + 1]:.1%})")
    axes[0].legend()
    figure.suptitle(f"Principal components of present-day people ({config['title']})", y=0.93)
    save_plot(figure, config, "pca.png")


if __name__ == "__main__":
    main()
