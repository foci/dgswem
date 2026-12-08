#!/usr/bin/env python3
import pytest
from util import run_serial, run_parallel
import os


def test_quarter_annular(binpath):
    run_serial(binpath, "quarter_annular", 0.05, 1e-7)

def test_quarter_annular_parallel(binpath):
    run_parallel(binpath, "quarter_annular", 0.05, 1e-7)

def test_performance_quarter_annular(binpath, mpi_aps):
    run_parallel(binpath, "quarter_annular", 0.05, 1e-7, num_ranks=4)

def test_wetdry(binpath):
    run_serial(binpath, "wetdry", 0.01, 1e-7)

def test_wetdry_parallel(binpath):
    run_parallel(binpath, "wetdry", 0.01, 1e-7)

def test_mass_conservation(binpath):
    run_serial(binpath, "mass_conservation", 1e-3, 1e-7)


def test_katrina_owi(binpath):
    # NWS=12 (OWI basin+region winds). CPU and GPU builds agree bit-for-bit,
    # so use a tight tolerance to catch races/porting errors in wind forcing.
    run_serial(binpath, "katrina_owi", 1e-6, 1e-6)

def test_katrina_owi_parallel(binpath):
    run_parallel(binpath, "katrina_owi", 1e-6, 1e-6)
