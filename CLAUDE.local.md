# Local notes for this VM — OpenACC porting work

These notes supplement the project's `.claude/CLAUDE.md` (architecture, build
options, tests, code style). Where the two differ, use the build directories
and workflow described here.

Goal: expand OpenACC coverage so more of the time loop runs on the GPU,
without changing numerical results.

## Environment
- Compilers: NVIDIA HPC SDK 2026 (nvfortran/nvc/nvc++), profile in /etc/profile.d/nvhpc.sh
- Python tooling (meson, pytest): `source /home/namo/.venvs/dgswem/bin/activate`
- GPU addressing mode on this VM: HMM (HMM/ATS = system-wide unified memory)
- GPU build uses `-acc -cuda -gpu=mem:unified`, so ANY host memory (allocatable,
  module/static, stack) is GPU-accessible. Data clauses are optional (performance
  hints), not correctness requirements. Do not add explicit data regions unless
  profiling shows migration overhead.

## Builds on this VM (use these instead of build/ and build-parallel/)
- CPU reference: `meson compile -C build-gcc`   (gfortran, the "ground truth")
- GPU:           `meson compile -C build-gpu 2>&1 | tee build-gpu/minfo_accel.log`
  - `-Minfo=accel` output shows which loops were parallelized / why not.
- Reconfigure from scratch: `meson setup --wipe build-gpu`
- Sources are fixed-form `.F` with `-Mextend` (132 cols). Continue directives
  with `!$acc&` in column 1.

## Tests (must pass for both builds after every change)
```
cd tests
pytest test_run.py --binpath ../build-gcc
pytest test_run.py --binpath ../build-gpu
```

## Finding what to port next
- Current coverage: `rg -c '!\$acc' src | sort -t: -k2 -nr`
- Profile host vs device time and page-migration traffic:
  `nsys profile --stats=true --cuda-um-cpu-page-faults=true --cuda-um-gpu-page-faults=true ./dgswem_serial`
  (run inside a test case directory). Host-side loops in the time step and
  CPU page faults on large arrays are the porting targets.
- Runtime diagnostics: `NVCOMPILER_ACC_NOTIFY=1` (kernel launches),
  `NVCOMPILER_ACC_TIME=1` (per-region timing).

## Conventions
- Procedures called from device code need `!$acc routine seq` (or vector/gang).
- Watch for loop-carried dependencies and scatter updates to shared nodes/edges;
  use `!$acc atomic update` or restructure, and say which you chose and why.
- Avoid I/O, STOP, or MPI calls inside compute regions.
- Prefer small, reviewable commits: one routine or loop nest per change, with
  the Minfo output and test results noted in the commit message.
