"""Compare results of heave_decay.py with the experiment.

usage: python compare_heave_decay.py <directory with the files *_CI95_Normalized.txt> <figure.png> <result.npz> ...

The data of the experiment is in the supplementary material of https://www.mdpi.com/1996-1073/14/2/269. Needs matplotlib.
"""
import os
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PERIOD = 0.76  # s, used by the authors to normalize the time
CASES = {0.03: "01D", 0.09: "03D", 0.15: "05D"}  # drop height (m) and name in the data


def extrema(time, height):
    """Time and height of the troughs and peaks, which are half a period apart"""
    found = []
    for k in range(1, 8):
        part = np.flatnonzero(np.abs(time - 0.5 * k) < 0.25)
        if part.size == 0 or time[-1] < 0.5 * k + 0.25:
            break
        found.append(part[np.argmin(height[part]) if k % 2 else np.argmax(height[part])])
    return time[found], height[found]


def report(name, time, height):
    times, heights = extrema(time, height)
    swings = np.abs(np.diff(np.concatenate(([height[0]], heights))))
    # the first swing starts at rest, the later ones show the damping
    ratio = (swings[5] / swings[1]) ** 0.25
    print(f"  {name:20s} extrema (t/T: x/H):", " ".join(f"{t:.2f}: {h:+.3f} " for t, h in zip(times, heights)),
          f"| period {times[5] - times[1]:.2f} for 2, ratio of successive swings {ratio:.3f}", end="")


results = []
for file in sys.argv[3:]:
    data = np.load(file)
    results.append((os.path.basename(file)[:-4], float(data["drop"]), data["time"] / PERIOD, data["height"] / data["drop"]))

figure, axes = plt.subplots(len(CASES), 1, figsize=(11, 11), constrained_layout=True)
for axis, (drop, name) in zip(axes, CASES.items()):
    data = np.loadtxt(os.path.join(sys.argv[1], name + "_CI95_Normalized.txt"), skiprows=1)
    data = data[(data[:, 0] >= 0.0) & (data[:, 0] <= 5.0)]
    print(f"drop height {drop} m")
    report("experiment", data[:, 0], data[:, 1])
    print()
    axis.fill_between(data[:, 0], data[:, 2], data[:, 3], color="0.8")
    axis.plot(data[:, 0], data[:, 1], "k", label="experiment")
    for label, result_drop, time, height in results:
        if abs(result_drop - drop) > 1.0e-6:
            continue
        report(label, time, height)
        difference = np.interp(data[:, 0], time, height) - data[:, 1]
        print(f", difference {np.sqrt((difference ** 2).mean()):.3f} H (root mean square), {difference.mean():+.3f} H (mean)")
        axis.plot(time, height, linewidth=0.9, label=label)
    axis.set_title(f"drop height {drop} m")
    axis.set_ylabel("x / H")
    axis.set_xlim(0, 5)
    axis.grid(alpha=0.3)
    axis.legend()
axes[-1].set_xlabel("t / 0.76 s")
figure.savefig(sys.argv[2], dpi=70)
