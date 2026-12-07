# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Generating sequences

All sequence generation runs in MATLAB. The normal workflow:

```matlab
% From the ArbEPI/ directory in MATLAB:
setup         % once: paths + dependency check (setup(true) clones missing deps)
main          % generates all 4 sequences at once
```

Or step by step:
```matlab
cfg = params();
omegas = gen_sampling_masks(cfg);  % Ny × Nz × Nframes logical mask
ArbEPI(cfg, omegas);               % writes output/ArbEPI.seq/.pge, output/samp_locs.mat
EPIcal(cfg);                       % writes output/EPIcal.seq/.pge, output/kxoe<Nx>.mat
GRE(cfg);                          % writes output/GRE.seq/.pge
noise(cfg);                        % writes output/noise.seq/.pge
```

`EPIcal` and `noise` must run after `ArbEPI` — they load `output/samp_locs.mat`.

There is no automated test suite. Each sequence function runs `seq.checkTiming()` internally and prints pass/fail.

## Architecture

### Data flow

```
params.m  ──►  gen_sampling_masks(R)  ──►  omegas (Ny×Nz×Nframes logical)
                                                │
                                                ▼
                                          ArbEPI(omegas)
                                            │  mask2epi() called per frame
                                            │  schedules: Nframes×Nshots×ETL×2
                                            │  saved to output/samp_locs.mat
                                            ▼
                                 EPIcal() / noise()   ← load samp_locs.mat
```

### Key design decisions

**`mask2epi`** (`lib/mask2epi.m`) is the core algorithm. It partitions a 2D `(Ny, Nz)` sampling mask into `Nshots` EPI trajectories, each of length `ETL`. Ordering constraints: samples near ky = 0 are spread center-out across shots; ky is non-decreasing within each echo train.

**`make_readout_grads`** (`lib/make_readout_grads.m`) returns a struct `rg` with pre-built gradient objects. Blips (`rg.gyBlip`, `rg.gzBlip`) are stored at *unit amplitude* and scaled at assembly time via `mr.scaleGrad(rg.gyBlip, step_size)`. The readout trapezoid (`rg.gro`) is circularly shifted so blips fit within each Pulseq block boundary. `rg.gro1` and `rg.gro2` are the leading/trailing half-trapezoids played outside and inside the echo loop respectively.

**`EPIcal`** mirrors `ArbEPI`'s gradient design exactly (same `rg`) but sets all blip scale factors to 0, so it acquires unencoded lines at k-space center for EPI ghost correction.

**`write_to_ge`** (`lib/write_to_ge.m`) converts a Pulseq `mr.Sequence` to GE TOPPE `.pge` format. It also runs the acoustic frequency check. It gets the gradient waveforms needed by `check_grad_acoustics` from a local `get_waveforms` helper (same loop as `pge2.plot`, no figure), because `pge2.plot` calls `ylim(0*[-1 1])` and errors on sequences with an all-zero gradient axis such as EPIcal.

### Toolchain

- **Pulseq** (`mr.*`) — sequence object, gradient/RF construction
- **TOPPE** (`toppe.*`, `trap4ge`) — GE-compatible gradient rounding to CRT
- **pge2** (`pge2.*`, `seq2ceq`) — convert Pulseq → GE `.pge` format

`trap4ge(grad, CRT, sys)` rounds all gradient timing to the common raster time (`CRT = 20e-6 s`). Every gradient in the sequence must pass through it before being added to blocks.

### Configuration

`params.m` is a **function** `cfg = params()` returning a struct of every setting (it gathers its own local variables with `who` at the end). `main(cfg)` calls `setup()` (paths + dependency check) and passes `cfg` explicitly: `gen_sampling_masks(cfg)`, `ArbEPI(cfg, omegas)`, `EPIcal(cfg)`, `GRE(cfg)`, `noise(cfg)`. Each of those unpacks the fields it needs into locals at the top (`Nx = cfg.Nx; ...`) — add a line there when using a new field. Do not call `params;` as a script, and do not use `run('params.m')`.

`ArbEPI` calls `fit_etl(omegas, cfg.ETL)` so that `ETL*Nshots` equals the mask's per-frame sample count (largest `ETL` ≤ requested that divides it, with a warning), then `apply_shots` re-derives `TR`, `fa` and `Ndummyshots`. `apply_shots` mirrors those lines of `params.m`; keep the two in sync. `EPIcal`/`noise` recover `ETL`/`Nshots` from the size of `schedules` in `samp_locs.mat`.

Avoid naming workspace variables after MATLAB built-in functions. For example, the EPI flip angle is `fa` (not `alpha`, which shadows the built-in `alpha()` transparency function and causes a runtime error).

`params.m` defines two RF-timing variables with similar names — do not confuse them:

- `rf_ringdown_margin` (200 µs) — extra margin added to Pulseq's `rfRingdownTime` to prevent RF-gradient overlap. Used only inside the `mr.opts(...)` call.
- `psd_rf_wait` (150 µs) — GE MR750 hardware RF-gradient delay, defined in the GE hardware section. Passed to `pge2.opts(...)` in every sequence file.

**`ticaipi_sample`** (`lib/ticaipi_sample.m`) accepts `(N, R, frame)` — not a pre-computed shift. Both `ticaipi_sample` and `caipi_sample` factor `R` into `Ry * Rz` using the most balanced split (start from `floor(sqrt(R))`, step down to find a divisor), then assign the **larger** factor to the **larger** dimension: if `Ny >= Nz` then `Ry = R/Rsmall`, `Rz = Rsmall`; otherwise swap. `ticaipi_sample` then maps `frame_idx = mod(frame-1, R)` to `kz_offset = mod(frame_idx, Rz)` and `y_shift = floor(frame_idx / Rz)`. Full k-space coverage across R frames is achieved by applying two independent global circshifts to a fixed CAIPI base pattern (`shift_offset = 0`): `kz_offset` shifts which kz columns are sampled (dim 2), and `y_shift` shifts which ky rows are sampled (dim 1). The `shift_offset` parameter in `caipi_sample` only rotates the CAIPI ky-offset assignment among kz column groups — it does NOT change which kz columns are sampled — so relying on it alone cannot produce full coverage. Callers should pass the 1-based frame index directly.

### Output files

All generated files go to `output/` (gitignored). Key files consumed by reconstruction:

- `output/samp_locs.mat` — `schedules` (Nframes×Nshots×ETL×2 ky/kz indices) and `parts` (Ny×Nz partition map)
- `output/kxoe<Nx>.mat` — odd/even echo k-space trajectories from EPIcal, used for ghost correction
