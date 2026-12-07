#!/usr/bin/env python3
import csv
import shutil
import pytest
from util import (
    run_dagswem,
    run_parallel,
    run_serial,
    time_dgswem_run,
)
import os


def test_quarter_annular(binpath, test_dir):
    run_serial(binpath, str(test_dir("quarter_annular")), 0.05, 1e-7)

def test_quarter_annular_parallel(binpath, test_dir):
    run_parallel(binpath, str(test_dir("quarter_annular")), 0.05, 1e-7)

def test_quarter_annular_dagswem(binpath, test_dir):
    run_dagswem(binpath, str(test_dir("quarter_annular")), 0.05, 1e-7, num_ranks=2)

def test_wetdry(binpath, test_dir):
    run_serial(binpath, str(test_dir("wetdry")), 0.01, 1e-7)

def test_wetdry_parallel(binpath, test_dir):
    run_parallel(binpath, str(test_dir("wetdry")), 0.01, 1e-7)

def test_mass_conservation(binpath, test_dir):
    run_serial(binpath, str(test_dir("mass_conservation")), 1e-3, 1e-7)

def test_strong_scaling_dg_sb(binpath, test_dir, strong_scaling, capsys):
    ''' Scan the current machine and run a strong scaling test on DGSEWM
    for SlopingBeach to a csv, from serial, to full utilization'''

    workdir = test_dir("slopingbeach")

    required_inputs = ("fort.14", "fort.15")
    for fname in required_inputs:
        if not (workdir / fname).exists():
            raise FileNotFoundError(f"Required input file '{fname}' not found in {workdir}")

    optional_inputs = ("fort.dg",)
    input_files = [
        fname for fname in (*required_inputs, *optional_inputs) if (workdir / fname).exists()
    ]

    timings = {}
    csv_path = workdir / "scaling_slopingbeach.csv"

    total = len(strong_scaling)
    with capsys.disabled():
        print(f"\nRunning strong scaling for sequence: {strong_scaling.sequence}", flush=True)

    for idx, num_ranks in enumerate(strong_scaling, start=1):
        with capsys.disabled():
            print(f"[{idx}/{total}] Running np={num_ranks}...", end=" ", flush=True)
        run_dir = workdir / f"np_{num_ranks}"
        run_dir.mkdir(parents=True, exist_ok=True)
        for fname in input_files:
            shutil.copy2(workdir / fname, run_dir / fname)
        elapsed = time_dgswem_run(binpath, str(run_dir), num_ranks)
        timings[num_ranks] = elapsed
        with capsys.disabled():
            print(f"done ({elapsed:.2f}s)", flush=True)

        serial_time = timings.get(1)
        with open(csv_path, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["ncpu", "time_s", "speedup"])
            for ranks in sorted(timings):
                t = timings[ranks]
                if serial_time is not None and t > 0:
                    speedup = f"{serial_time / t:.6f}"
                else:
                    speedup = ""
                writer.writerow([ranks, f"{t:.6f}", speedup])

    assert csv_path.exists()