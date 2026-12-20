# SmogCast - CC425 Parallel and Distributed Computing (Fall 2026)
## Phase 1: Analyze and Establish the Baseline

Group members: Aima Idrees (F2023266216), Alishba Shahid (F2023266234)

### Contents of this submission
| File / folder | Content |
|---|---|
| `01_Problem_Analysis.pdf` | A1.1 - problem, stakeholders, requirements, conflicts, acceptance criteria, assumptions |
| `02_Decomposition_Design.pdf` | A1.2 - dependencies, partition diagram, Foster's four steps, halo and platform strategies, rejected alternatives |
| `03_Serial_Baseline/` | A1.3 - serial source (`serial.cpp`), config files, scripts, sample output, benchmark logs |
| `04_Baseline_Performance.pdf` | A1.4 - hardware/compiler, timing, profile, performance model, Amdahl bound |
| `Contribution_Log.pdf` | Work done by each member: Aima Idrees - deliverables 1 and 2; Alishba Shahid - deliverables 3 and 4 (hours and evidence to be completed) |

### Build and run the serial program (C++17, g++ 9 or newer)
```bash
cd 03_Serial_Baseline
g++ -O2 -std=c++17 serial.cpp -o serial

./serial selftest=1                  # verification checks, must print "SELFTEST PASSED"
./serial config/tierS.cfg            # tier S: 120x120 grid, 16 members, ~1 s
./serial config/tierM.cfg            # tier M: 480x480 grid, 1 member, ~3 s
./serial config/tierL.cfg            # tier L: 1200x1200 grid, 1 member, ~1 min
./serial tier=S members=4 outdir=out # any key=value can override the config
```
Outputs are written to `output/` (or `outdir=`): `district_stats.csv` (hourly mean, max, population-weighted exposure per district), `domain_summary.csv` (counts of cells above the two thresholds), `hotspots_top20.csv`, `exceedance_prob_1km_h48.csv` (1 km probability map), `final_field_member0.csv`, `checksum.txt` (use it to compare against parallel versions) and `timing.txt`.

Benchmarking (same input repeated, prints mean / min / std. deviation):
```bash
scripts/run_benchmark.sh M 1 5       # tier, members, repetitions
gcc -O2 scripts/bandwidth.c -o /tmp/bw && /tmp/bw    # memory bandwidth for the performance model
```

### Input data
The instructor's synthetic generator / file format has not been announced. Until then `generate_inputs()` in `serial.cpp` builds a **stand-in** with the same field types (emission grids incl. the eastern crop-burning band, hourly winds for up to 32 members, 9-district mask, population grid) from a fixed seed (42). When the real files are released, replace only `generate_inputs()`; the numerical kernel does not change. Do not invent filenames before the instructor announces them.

### Model summary
Explicit Euler, 5-point stencil, first-order upwind advection, zero-gradient boundaries, `current_grid` read / `next_grid` written / pointers swapped each step, dt from the stability formula rounded so an integer number of steps fills one hour (25, 109, 320, 800 steps per hour for tiers S, M, L, XL).

### Verification status
* `./serial selftest=1` passes: work table for all four tiers (1,200 / 5,232 / 15,360 / 38,400 steps), uniform-field invariance, decay vs analytic solution, mass conservation, stability at |u|=|v|=3 m/s, in-place-update demonstration. Output saved in `03_Serial_Baseline/output_sample/selftest.txt`.
* The instructor's reference test is **not yet applied** (no reference output was supplied). Run it as soon as it is released; Phase 2 may not start until the baseline passes it.

### Hardware used for the reported timings
Cloud VM, Intel Xeon @ 2.3 GHz, 1 vCPU, ~4 GB RAM, g++ 13.3.0 (details in `03_Serial_Baseline/benchmark_results/system_info.txt`). **Re-run `scripts/run_benchmark.sh` on the machine your group actually uses/the course platform and update the tables in `04_Baseline_Performance.pdf` accordingly.** Absolute times will differ; the methodology and scripts stay the same.

### AI assistance disclosure
An AI assistant (Claude, Anthropic) was used to draft the document text, structure the serial program, and produce the figures and benchmark scripts from the course guidelines. All members must read, run and understand every submitted line and document before submission; edit this section to state exactly what was asked and what each member checked.

### Sources and reused code
No third-party libraries are used (C++ standard library only). Model, tier table and requirements come from the instructor documents "CC425 SmogCast Phase-wise Student Guidelines" and "CCP PDC Fall 2026".
