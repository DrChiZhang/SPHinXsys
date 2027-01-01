#!/usr/bin/env python3
"""
Generate the reference data of the time-window regression test.

Usage, in the folder bin/input of the built test case:
    python3 regression_test_tool.py [number of runs, 40 by default]

The old reference data in bin/input is replaced. After checking the new data,
copy the files *_time_window.xml to the folder regression_test_tool of the source.
"""
import pathlib
import subprocess
import sys

CASE_NAME = "test_3d_dambreak_sycl"

number_of_runs = int(sys.argv[1]) if len(sys.argv) > 1 else 40
input_folder = pathlib.Path(__file__).resolve().parent
bin_folder = input_folder.parent

for old_reference in input_folder.glob("*_time_window.xml"):
    old_reference.unlink()

for run in range(number_of_runs):
    print(f"Reference run {run + 1} of {number_of_runs}", flush=True)
    subprocess.run([str(bin_folder / CASE_NAME), "--regression=true", "--state_recording=false"],
                   cwd=bin_folder, check=True, stdout=subprocess.DEVNULL)
