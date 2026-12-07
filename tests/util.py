#!/usr/bin/env python3

import numpy as np
import pandas as pd
import sys
import subprocess
import pytest
import os
import time


def mean_rel_err(xs, ys):
    ab = np.abs(xs - ys)
    mask = ab < 90000
    e = ab[mask]
    e = e / np.maximum(np.abs(xs[mask]), np.abs(ys[mask]))
    return np.mean(e)

def max_abs_err(xs, ys):
    e = np.abs(xs - ys)
    e = e[e < 90000]
    return np.max(e)


def mean_abs_err(xs, ys):
    e = np.abs(xs - ys)
    # Remove wet/dry outliers
    e = e[e < 90000]
    return np.mean(e)

def last_snapshot(filename):
    f = pd.read_csv(filename,
                    sep=r"\s+",
                    lineterminator='\n',
                    skiprows=0)
    num_nodes = int(f.iloc[0,1])
    last = f.iloc[-num_nodes:, 1].to_numpy()
    return last, num_nodes

def run_serial(binpath, testpath, rtol=0.05, atol=0.01):
    if not os.path.exists(os.path.join(binpath, "dgswem_serial")):
        raise FileNotFoundError('dgswem_serial not found')

    result = subprocess.run(os.path.join(binpath, "dgswem_serial"),
                            check=False, cwd=testpath, shell=True,
                            stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT)
    if result.returncode != 0:
        print(result.stdout.decode())
        sys.exit("DG-SWEM serial run failed. See output above.")

    d1, _ = last_snapshot(os.path.join(testpath , "fort.63.true"))
    d2, _ = last_snapshot(os.path.join(testpath , "fort.63"))
    np.testing.assert_allclose(d2, d1, rtol=rtol, atol=atol)

def run_parallel(binpath, testpath, rtol=0.05, atol=0.01, num_ranks = 2):
    if not os.path.exists(os.path.join(binpath, "dgswem")):
        pytest.skip("dgswem executable not found. Skipping...")
    if not os.path.exists(os.path.join(binpath, "adcprep")):
        pytest.skip("adcprep executable not found. Skipping...")
    if not os.path.exists(os.path.join(binpath, "adcpost")):
        pytest.skip("adcpost executable not found. Skipping...")

    with open(os.path.join(testpath, "in.prep"), "r") as file:
        lines = file.readlines()

    lines[0] = f"{num_ranks}\n"

    with open(os.path.join(testpath, "in.prep"), "w") as file:
        file.writelines(lines)

    result = subprocess.run(os.path.join(binpath, "adcprep") + " < in.prep", check=False, cwd=testpath, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        print(result.stdout.decode())
        sys.exit("ADCPREP failed. See output above.")


    result = subprocess.run(f"mpirun -np  {num_ranks:d} " + os.path.join(binpath, "dgswem"), check=False, cwd=testpath, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        print(result.stdout.decode())
        sys.exit("DG-SWEM parallel run failed. See output above.")

    result = subprocess.run(os.path.join(binpath, "adcpost") + " < out.prep", check=False, cwd=testpath, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        print(result.stdout.decode())
        sys.exit("ADCPOST failed. See output above.")

    d1, _ = last_snapshot(os.path.join(testpath , "fort.63.true"))
    d2, _ = last_snapshot(os.path.join(testpath , "fort.63"))
    np.testing.assert_allclose(d2, d1, rtol=rtol, atol=atol)


def run_dagswem(binpath, testpath, rtol=0.05, atol=0.01, num_ranks=2):
    if not os.path.exists(os.path.join(binpath, "dagswem")):
        pytest.skip("dagswem executable not found. Skipping...")
    if not os.path.exists(os.path.join(binpath, "adcprep")):
        pytest.skip("adcprep executable not found. Skipping...")
    if not os.path.exists(os.path.join(binpath, "adcpost")):
        pytest.skip("adcpost executable not found. Skipping...")

    with open(os.path.join(testpath, "in.prep"), "r") as file:
        lines = file.readlines()

    lines[0] = f"{num_ranks}\n"

    with open(os.path.join(testpath, "in.prep"), "w") as file:
        file.writelines(lines)

    result = subprocess.run(os.path.join(binpath, "adcprep") + " < in.prep", check=False, cwd=testpath, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        print(result.stdout.decode())
        sys.exit("ADCPREP failed. See output above.")

    result = subprocess.run(os.path.join(binpath, "dagswem"), check=False, cwd=testpath, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        print(result.stdout.decode())
        sys.exit("DAGSWEM run failed. See output above.")

    result = subprocess.run(os.path.join(binpath, "adcpost") + " < out.prep", check=False, cwd=testpath, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        print(result.stdout.decode())
        sys.exit("ADCPOST failed. See output above.")

    d1, _ = last_snapshot(os.path.join(testpath, "fort.63.true"))
    d2, _ = last_snapshot(os.path.join(testpath, "fort.63"))
    np.testing.assert_allclose(d2, d1, rtol=rtol, atol=atol)


def get_physical_cpu_count() -> int:
    """Return the number of available physical CPU cores."""
    cores = set()
    try:
        with open("/proc/cpuinfo", "r") as f:
            phys_id = None
            core_id = None
            for line in f:
                if not line.strip():
                    if phys_id is not None and core_id is not None:
                        cores.add((phys_id, core_id))
                    phys_id = None
                    core_id = None
                elif line.startswith("physical id"):
                    phys_id = line.split(":", 1)[1].strip()
                elif line.startswith("core id"):
                    core_id = line.split(":", 1)[1].strip()
            if phys_id is not None and core_id is not None:
                cores.add((phys_id, core_id))
    except OSError:
        pass
    if cores:
        return len(cores)

    try:
        out = subprocess.check_output(
            ["lscpu", "-p=CORE,SOCKET"], text=True, stderr=subprocess.DEVNULL
        )
        lscpu_cores = {
            line.strip()
            for line in out.splitlines()
            if line.strip() and not line.startswith("#")
        }
        if lscpu_cores:
            return len(lscpu_cores)
    except (OSError, subprocess.SubprocessError):
        pass

    return os.cpu_count() or 1


def strong_scaling_sequence(ncpu: int) -> list[int]:
    """Return processor counts indexed by (ncpu - 2^i), starting at ncpu and ending at 1."""
    if ncpu < 1:
        raise ValueError(f"ncpu must be >= 1, got {ncpu}")
    seq = [ncpu]
    i = 0
    while ncpu - (1 << i) > 1:
        seq.append(ncpu - (1 << i))
        i += 1
    if seq[-1] != 1:
        seq.append(1)
    return seq


def time_dgswem_run(binpath: str, workdir: str, num_ranks: int) -> float:
    """Run DG-SWEM (serial for num_ranks==1, MPI parallel otherwise) and return wall-clock seconds."""
    if num_ranks == 1:
        exe = os.path.join(binpath, "dgswem_serial")
        if not os.path.exists(exe):
            pytest.skip("dgswem_serial executable not found. Skipping...")
        start = time.perf_counter()
        result = subprocess.run(
            [exe],
            check=False,
            cwd=workdir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        elapsed = time.perf_counter() - start
        if result.returncode != 0:
            print(result.stdout.decode(errors="replace"))
            pytest.fail(f"DG-SWEM serial run failed (exit code {result.returncode}).")
        return elapsed

    dgswem_exe = os.path.join(binpath, "dgswem")
    adcprep_exe = os.path.join(binpath, "adcprep")
    if not os.path.exists(dgswem_exe):
        pytest.skip("dgswem executable not found. Skipping...")
    if not os.path.exists(adcprep_exe):
        pytest.skip("adcprep executable not found. Skipping...")

    prep_input = f"{num_ranks}\nprep\nfort.14\nfort.15\nskip\n"
    prep_res = subprocess.run(
        [adcprep_exe],
        input=prep_input,
        text=True,
        check=False,
        cwd=workdir,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if prep_res.returncode != 0:
        print(prep_res.stdout)
        pytest.fail(f"ADCPREP failed for {num_ranks} ranks (exit code {prep_res.returncode}).")

    start = time.perf_counter()
    run_res = subprocess.run(
        ["mpirun", "-np", str(num_ranks), dgswem_exe],
        check=False,
        cwd=workdir,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    elapsed = time.perf_counter() - start
    if run_res.returncode != 0:
        print(run_res.stdout.decode(errors="replace"))
        pytest.fail(f"DG-SWEM parallel run failed for {num_ranks} ranks (exit code {run_res.returncode}).")
    return elapsed
