"""Plots of the output of cqmomTransport1D.

Usage:
    python3 plot_cqmom.py <output> <case>

Plots M_{0,0} over x at four output times, those nearest to a quarter, a half, three quarters and all of the last output time, with the exact
solution and every run of the case. The plot is written as a PDF file into <output>/figures/, named after the case.
"""

import argparse
import glob
import os
import re

import matplotlib.pyplot as plt
import numpy as np

# One colour per run, in the order of the run names, and the exact solution in dark grey.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#6250d6"]
EXACT = "#2b2b2b"


def read_profile(path):
    """The columns of one output file, by name."""
    with open(path) as file:
        names = file.readline().lstrip("#").split()
    data = np.loadtxt(path, ndmin=2)
    return {name: data[:, i] for i, name in enumerate(names)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output", help="the output directory of cqmomTransport1D")
    parser.add_argument("case")
    arguments = parser.parse_args()
    directory = os.path.join(arguments.output, arguments.case)

    # The output files by run, named after its configuration file, and output time.
    files = {}
    for path in glob.glob(os.path.join(directory, "*_t*.txt")):
        match = re.search(r"^(.+)_t([0-9.]+)\.txt$", os.path.basename(path))
        if match and float(match.group(2)) > 0.0:
            files.setdefault(match.group(1), {})[float(match.group(2))] = path
    if not files:
        print(f"No output in {directory}")
        return
    runs = sorted(files)
    all_times = sorted({t for run in runs for t in files[run]})
    times = sorted({min(all_times, key=lambda t: abs(t - all_times[-1] * quarter / 4)) for quarter in (1, 2, 3, 4)})

    figure, axes = plt.subplots(len(times), 1, figsize=(7.0, 1.4 * len(times) + 0.8), sharex=True, sharey=True, squeeze=False)
    for axis, time in zip(axes[:, 0], times):
        exact = read_profile(next(files[run][time] for run in runs if time in files[run]))
        axis.plot(exact["x"], exact["exact_m00"], color=EXACT, linewidth=1.2, label="exact")
        for slot, run in enumerate(runs):
            if time in files[run]:
                profile = read_profile(files[run][time])
                axis.plot(profile["x"], profile["m00"], color=SERIES[slot % len(SERIES)], linewidth=1.4, label=run)
        axis.text(0.01, 0.85, f"t = {time:g}", transform=axis.transAxes)
        axis.set_ylabel("$M_{0,0}$")
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(color="#e4e3df", linewidth=0.6)
        axis.set_axisbelow(True)
    axes[0, 0].legend(ncol=len(runs) + 1, loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False)
    axes[-1, 0].set_xlabel("x")
    figure.suptitle(f"{arguments.case}, $M_{{0,0}}$ over x", y=1.0)
    figure.tight_layout()

    os.makedirs(os.path.join(arguments.output, "figures"), exist_ok=True)
    path = os.path.join(arguments.output, "figures", f"{arguments.case}_m00.pdf")
    figure.savefig(path, bbox_inches="tight")
    print(path)


if __name__ == "__main__":
    main()
