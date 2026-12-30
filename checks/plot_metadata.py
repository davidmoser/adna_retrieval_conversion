import matplotlib.pyplot as plt
import pandas as pd
from mpl_toolkits.basemap import Basemap

from common import load_age, load_anno, load_config, save_plot

"""Plots the age distribution and the locations of the samples."""

MAX_AGE = 10000


def plot_ages(age, config):
    figure, ax = plt.subplots(figsize=(10, 5))
    ax.hist(age[(age > 0) & (age <= MAX_AGE)], bins=range(0, MAX_AGE + 1, 100), color="skyblue", edgecolor="black")
    ax.set(xlabel="Age (years before present)", ylabel="Number of samples", title=f"Sample ages ({config['title']})")
    ax.grid(axis="y", alpha=0.75)
    save_plot(figure, config, "ages.png")


def plot_locations(anno, age, config):
    latitude, longitude = (pd.to_numeric(anno[c], errors="coerce") for c in ("Latitude", "Longitude"))
    known = latitude.notna() & longitude.notna() & age.notna()
    figure, ax = plt.subplots(figsize=(16, 8.5))
    world = Basemap(projection="merc", llcrnrlat=-60, urcrnrlat=75, llcrnrlon=-180, urcrnrlon=180, resolution="l",
                    area_thresh=5000, ax=ax)
    world.drawcoastlines(linewidth=0.5)
    world.fillcontinents(color="lightgray", lake_color="white")
    x, y = world(longitude[known].values, latitude[known].values)
    points = world.scatter(x, y, c=age[known], cmap="coolwarm", s=10, linewidth=0, zorder=5, vmin=0, vmax=MAX_AGE)
    figure.colorbar(points, ax=ax, fraction=0.03, pad=0.02, extend="max", label="Age (years before present)")
    ax.set_title(f"Sample locations ({config['title']})")
    save_plot(figure, config, "locations.png")


if __name__ == "__main__":
    config = load_config()
    anno = load_anno(config)
    age = load_age(anno)
    plot_ages(age, config)
    plot_locations(anno, age, config)
