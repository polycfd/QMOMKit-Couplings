"""Plots of the output of cqmomTransport2D.

Usage:
    python3 plot_cqmom.py <output> <case>

Plots M_{0,0} over the domain at four output times, those nearest to a quarter, a half, three quarters and all of the last output time: the exact
solution in the first row, and every run of the case below it. The plot is written as a PDF file into <output>/figures/, named after the case.
"""

import argparse
import glob
import os
import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

# One blue from the surface colour for zero to dark blue for the largest value.
BLUES = LinearSegmentedColormap.from_list("blues", ["#ffffff", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])

# Compressed PDF files store an image with few colours with fewer than eight bits per pixel, which some versions of Matplotlib, such as 3.7.1, write
# incorrectly. The exact fields have only a few colours.
plt.rcParams["pdf.compression"] = 0


def read_field(path):
    """The columns of one output file, by name, each as a square array indexed [row in y, column in x]."""
    with open(path) as file:
        names = file.readline().lstrip("#").split()
    data = np.loadtxt(path, ndmin=2)
    side = int(round(np.sqrt(data.shape[0])))
    return {name: data[:, i].reshape(side, side) for i, name in enumerate(names)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output", help="the output directory of cqmomTransport2D")
    parser.add_argument("case")
    arguments = parser.parse_args()
    directory = os.path.join(arguments.output, arguments.case)

    # The output files by run, N<Nu>x<Nv>, and output time.
    files = {}
    for path in glob.glob(os.path.join(directory, "N*x*_t*.txt")):
        match = re.search(r"N(\d+)x(\d+)_t([0-9.]+)\.txt$", os.path.basename(path))
        time = float(match.group(3))
        if time > 0.0:
            files.setdefault((int(match.group(1)), int(match.group(2))), {})[time] = path
    if not files:
        print(f"No output in {directory}")
        return
    runs = sorted(files)
    all_times = sorted({t for run in runs for t in files[run]})
    times = sorted({min(all_times, key=lambda t: abs(t - all_times[-1] * quarter / 4)) for quarter in (1, 2, 3, 4)})

    rows = [("exact", "exact_m00", {t: next(files[run][t] for run in runs if t in files[run]) for t in times})]
    rows += [(f"N = {nu} x {nv}", "m00", files[(nu, nv)]) for nu, nv in runs]
    largest = max(read_field(path)["exact_m00"].max() for path in rows[0][2].values())

    figure, axes = plt.subplots(len(rows), len(times), figsize=(1.9 * len(times) + 1.0, 1.9 * len(rows) + 0.4), squeeze=False)
    for r, (label, column, paths) in enumerate(rows):
        for c, time in enumerate(times):
            axis = axes[r, c]
            axis.set_xticks([])
            axis.set_yticks([])
            if time in paths:
                image = axis.imshow(read_field(paths[time])[column], origin="lower", extent=(0.0, 1.0, 0.0, 1.0), cmap=BLUES, vmin=0.0,
                                    vmax=largest, interpolation="nearest")
            else:
                axis.set_visible(False)
            if r == 0:
                axis.set_title(f"t = {time:g}", fontsize=10)
            if c == 0:
                axis.set_ylabel(label, fontsize=10)
    figure.colorbar(image, ax=axes, shrink=0.6, label="$M_{0,0}$")
    figure.suptitle(f"{arguments.case}, $M_{{0,0}}$ over the unit square")

    os.makedirs(os.path.join(arguments.output, "figures"), exist_ok=True)
    path = os.path.join(arguments.output, "figures", f"{arguments.case}_m00.pdf")
    figure.savefig(path, bbox_inches="tight")
    print(path)


if __name__ == "__main__":
    main()
