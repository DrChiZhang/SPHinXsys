"""Compare results of dambreak_obstacle.py with the experiment.

usage: python compare_dambreak.py test_case_2_exp_data.xls <figure.png> <result.npz> ...

The data of the experiment is in the archive of https://www.spheric-sph.org/tests/test-02. Needs xlrd and matplotlib.
"""
import sys

import matplotlib
import numpy as np
import xlrd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

GRID = np.arange(0.0, 5.9, 0.002)  # s
NAMES = [f"H{k + 1}" for k in range(4)] + [f"P{k + 1}" for k in range(8)]


def read_experiment(file):
    sheet = xlrd.open_workbook(file).sheet_by_index(0)
    columns = [0, 10, 11, 12, 13] + list(range(1, 9))
    data = np.array([[sheet.cell_value(row, column) for column in columns] for row in range(1, sheet.nrows)], float)
    return data[:, 0], data[:, 1:]


def smooth(time, values, width):
    """The average over an interval of time, so that both have the same resolution."""
    integral = np.concatenate(([0.0], np.cumsum(0.5 * (values[1:] + values[:-1]) * np.diff(time))))
    lower, upper = np.clip(GRID - 0.5 * width, time[0], None), np.clip(GRID + 0.5 * width, None, time[-1])
    return (np.interp(upper, time, integral) - np.interp(lower, time, integral)) / (upper - lower)


def first_time(values, limit, start=0.0):
    return GRID[np.argmax((values > limit) & (GRID >= start))]


results = {}
for file in sys.argv[3:]:
    data = np.load(file)
    results[file.rsplit("/", 1)[-1][:-4]] = (data["time"], np.hstack((data["height"], data["pressure"])))
results["experiment"] = read_experiment(sys.argv[1])
fine = {name: np.array([smooth(t, v, 0.01) for v in values.T]) for name, (t, values) in results.items()}
coarse = {name: np.array([smooth(t, v, 0.1) for v in values.T]) for name, (t, values) in results.items()}

for name, values in fine.items():
    arrival = [first_time(values[k], 0.03) for k in range(3)] + [first_time(values[4], 500.0)]
    back = [first_time(coarse[name][3], 0.15, 2.0), first_time(coarse[name][1], 0.2, 4.2)]
    impact = (GRID > 0.35) & (GRID < 0.7)
    peaks = values[4:8, impact].max(axis=1) / 1000
    impulse = values[4:8, impact].sum(axis=1) * 0.002 / 1000
    print(f"{name:11s} arrival at H1 H2 H3 P1 (s):", " ".join(f"{t:.3f}" for t in arrival),
          "| returning wave at H4, second one at H2 (s):", " ".join(f"{t:.2f}" for t in back),
          "| P1-P4 peak (kPa):", " ".join(f"{p:.1f}" for p in peaks),
          "| P1-P4 impulse, 0.35-0.7 s (kPa s):", " ".join(f"{i:.2f}" for i in impulse))
reference = coarse["experiment"]
for name in list(results)[:-1]:
    error = np.sqrt(((coarse[name] - reference) ** 2).mean(axis=1))
    print(f"{name:11s} root mean square difference, averaged over 0.1 s:",
          " ".join(f"{n} {e:.3f}" if n[0] == "H" else f"{n} {e:.0f}" for n, e in zip(NAMES, error)), "(m, Pa)")

figure, axes = plt.subplots(4, 3, figsize=(16, 13), constrained_layout=True)
for k, axis in enumerate(axes.flat):
    for name, (t, values) in results.items():
        curve = smooth(t, values[:, k], 0.02) / (1 if k < 4 else 1000)
        axis.plot(GRID, curve, "k" if name == "experiment" else "-", linewidth=1.3 if name == "experiment" else 0.9, label=name)
    axis.set_title(NAMES[k] + (" (m)" if k < 4 else " (kPa)"))
    axis.set_xlim(0, GRID[-1])
axes.flat[0].legend()
for axis in axes[-1]:
    axis.set_xlabel("time (s)")
figure.savefig(sys.argv[2], dpi=70)
