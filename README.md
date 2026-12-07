# ArbEPI: matlab/pulseq code for generating 3D-EPI sequences from arbitrary 2D sampling masks in the phase-encode-partition (ky-kz) plane
![An example of a Poisson-Disc 3D-EPI trajectory and corresponding PSF.](poisson3DEPI.png)

ArbEPI is a framework that accepts arbitrary 2D sampling masks in the phase-encoding-partition (ky-kz) plane and creates fast, vendor-agnostic 3D-EPI sequences using the open-source Pulseq library.

## Requirements
- MATLAB with **Signal Processing Toolbox** and **Curve Fitting Toolbox** (used by Pulseq/TOPPE RF pulse design and k-space trajectory calculation).
- Dependencies: [Pulseq](https://github.com/pulseq/pulseq), [toppe](https://github.com/toppeMRI/toppe), and [PulCeq](https://github.com/HarmonizedMRI/PulCeq) (provides `trap4ge`, `seq2ceq` and `pge2.*`; archived upstream). Run `setup` to add ArbEPI to the path and check them, or `setup(true)` to clone any that are missing into `deps/` (needs `git`).
- Tested versions: MATLAB R2026a; Pulseq `v1.5.1-291-g11e459d`, toppe `v1.9.1-4-gf3ae4f3`, PulCeq `v2.5.2.4-26-g434f871` (commit hashes; the PulCeq repository is archived upstream).
- Licensed under the MIT License (see `LICENSE`).

## Background
According to compressed sensing, randomly sampling k-space results in incoherent interference in some sparse transform domain e.g. wavelets. This effectively turns the dealiasing problem into a denoising problem, thus allowing the image the be reconstructed from sub-Nyquist sampled k-space. The same principles can be extended to dynamic MRI, where the desired image, when reshaped into a (space x time) matrix, is low-rank in applications like fMRI. By definition, a low-rank matrix is sparse in the singular value domain, thus we want aliasing artifacts that are dense in the singular value domain i.e. high-rank or noise-like when reshaped into a (space x time) matrix. This can be achieved by randomly sampling k-t-space, but there are two obstacles: 1. It is unclear what is the best random sampling strategy. 2. It is technically nontrivial to program the MRI scanner randomly sample k-space. To address these challenges, we present ArbEPI, a framework that accepts arbitrary 2D sampling masks in the phase-encoding-partition (ky-kz) plane and creates fast vendor-agnostic 3D-EPI sequences using the open-source Pulseq library. Examples include: CAIPI, temporally-interleaved CAIPI (TI-CAIPI), Poisson-disc, and Gaussian-weighted random sampling. Tested on GE scanners.

## Getting started
1. Run `setup` once from the repo root (adds paths, checks dependencies).
2. Set experimental parameters in `params.m`, a function that returns a config struct `cfg`. The sampling method (`samplingMethod`) and GE hardware constants are also configured here. Make a copy of this file for each experiment (e.g. `params_subject01.m`, renaming the function) to preserve parameters for reconstruction.
3. Generate all four sequences at once:
    ```matlab
    main                       % uses params()
    main(params_subject01())   % or your own config
    ```
    Or run individual sequences manually in order, passing the same `cfg`:
    ```matlab
    cfg = params();
    omegas = gen_sampling_masks(cfg);  % Ny x Nz x Nframes logical mask
    ArbEPI(cfg, omegas);  % writes ArbEPI.seq/.pge and samp_locs.mat
    EPIcal(cfg);          % writes EPIcal.seq/.pge and kxoe<Nx>.mat
    GRE(cfg);             % writes GRE.seq/.pge (optional)
    noise(cfg);           % writes noise.seq/.pge (optional)
    ```
    All outputs go to `cfg.outputDir` (`output/` by default). `EPIcal` and `noise` must run after `ArbEPI` as they load `samp_locs.mat`.

    If the mask's samples per frame are not a multiple of the requested `ETL`, `ArbEPI` uses the largest `ETL` that divides it (with a warning) and re-derives `Nshots`, `TR` and the flip angle; `EPIcal` and `noise` pick up the adjusted values from `samp_locs.mat`.

## On the scanner (GE)
1. Set up `.pge` files by following: https://github.com/jfnielsen/TOPPEpsdSourceCode/tree/UserGuide/v7#running-a-sequence-on-the-scanner (private repo).
2. Run a localizer sequence.
3. Run `EPIcal.pge` using auto-prescan.
4. Run `noise.pge` using manual-prescan, keeping the same receiver gain settings from the previous step.
5. Run `ArbEPI.pge` using manual-prescan, keeping the same receiver gain settings from the previous step.
6. (optional) Run `GRE.pge` using auto-prescan.

## File overview

**Root — key files**

| File | Purpose |
|------|---------|
| `params.m` | Central configuration function returning a `cfg` struct: scan geometry, timing, GE hardware constants, sampling method, output directory. Make a copy per experiment. |
| `main.m` | Run all four sequences in order from a single entry point: `main` or `main(cfg)` |
| `setup.m` | Add ArbEPI to the path, check (or with `setup(true)`, clone) dependencies |
| `LICENSE` | MIT |

**`src/` — sequence generation (normally invoked via `main.m`; can also be called individually, see Getting started)**

| File | Purpose |
|------|---------|
| `gen_sampling_masks.m` | Generate `Ny × Nz × Nframes` sampling mask given acceleration factor `R` |
| `ArbEPI.m` | Main 3D-EPI sequence function; takes sampling mask as input |
| `EPIcal.m` | Calibration sequence (mirrors ArbEPI, blips zeroed) |
| `GRE.m` | Gradient echo reference sequence for sensitivity maps |
| `noise.m` | Noise prescan for noise prewhitening |
| `plot_epi.m` | Visualization scripts (trajectories, sampling mask, PSF) |

**`lib/` — helper functions (called by the scripts above)**

| File | Purpose |
|------|---------|
| `mask2epi.m` | Core algorithm: partition 2D mask into efficient EPI trajectories |
| `caipi_sample.m` | Regular CAIPI-shifted sampling masks |
| `ticaipi_sample.m` | Temporally-interleaved CAIPI masks (golden-angle frame rotation) |
| `pd_sample.m` | Variable-density Poisson-disc sampling masks [1] |
| `rand_sample.m` | Weighted random sampling masks |
| `circus_sample.m` | CIRCUS (golden-ratio, concentric-ring, radial-like) masks with time interleaving [2] |
| `pd_sample.m` + radial echo-train ordering | **Radial-PD** is the Poisson-disc mask above with radially ordered echo trains (each shot a spoke through the k-space center). The ordering exists only in ArbEPI-python (`mask2epi_radial`); this MATLAB `mask2epi` is laminar-only, so `prototype_out/export_ball_masks.m` exports the masks for ArbEPI-python to order and build |
| `gocart_sample.m` | GOCART (golden-angle Cartesian spokes thinned with probability P, central P = 1 region, repeat window W) [3]; a stream cut into frames, returns all frames at once |
| `gen_gaussian_pdf.m` | 2D Gaussian probability density for use with `rand_sample` |
| `make_fatsat_rf.m` | Create fat-saturation RF pulse object |
| `make_excitation_pulse.m` | Create slab-selective sinc excitation pulse |
| `make_readout_grads.m` | Create EPI readout gradients, blips, and ADC event |
| `make_prephasers.m` | Create x/y/z prephaser trapezoids |
| `make_spoilers.m` | Create x/y/z spoiler trapezoids |
| `calc_te_tr_delays.m` | Compute TE and TR padding delays |
| `plot_kt_mask.m` | Interactive viewer for k-t sampling mask `(ky, kz, time)`; scroll wheel, slider, or arrow keys to scrub through frames |
| `write_to_ge.m` | Convert Pulseq sequence to GE TOPPE format and write `.pge` |
| `rf2pulseq.m` | Convert RF waveform from Gauss to Hz |
| `check_grad_acoustics.m` | Check gradient waveforms for forbidden frequencies |

**`output/`** — generated `.seq`, `.pge`, and `.mat` files (gitignored)

## Methods overview
1. The core logic is in `mask2epi()`, which accepts any 2D sampling mask of size `(Ny, Nz)` and partitions it into efficient 3D-EPI trajectories given the echo train length and number of shots.
2. Sampling mask generators:
    - `caipi_sample()` — uniformly spaced, CAIPI-shifted masks.
    - `ticaipi_sample()` — temporally-interleaved CAIPI; the CAIPI shift rotates each frame to improve temporal incoherence.
    - `pd_sample()` — variable-density Poisson-disc masks based on the SigPy implementation [1]. Density falloff, calibration region size, and corner cropping are configurable via `params.m`.
    - `rand_sample()` — random masks weighted by a 2D probability mass function (e.g. `gen_gaussian_pdf()`). Gaussian sigma is configurable via `params.m`.
    - All methods are dispatched through `gen_sampling_masks(R)` via the `samplingMethod` parameter in `params.m`.
3. Trajectory generation details:
    - Samples near ky = 0 are distributed evenly across the echo train (center-out ordering) so that the effective echo time is approximately constant across shots.
    - ky is non-decreasing within each echo train so that B0-induced distortion along the phase-encode direction stays coherent.
4. Pulseq implementation details:
    - All ky and kz blips share the same duration and are contained within their readout block, enabling efficient representation as scaled copies of a single waveform.
    - The readout trapezoid is circularly shifted (split and sign-flipped) so that blips fall within the block boundary.
5. Unsolved problems:
    - Acquisition speed is bottlenecked by large k-space jumps between EPI lines. Constraining jump size whilst preserving sampling incoherence is an ongoing research problem.

## Notes
The "Arb" in the package name has two meanings:
1. The framework accepts arbitrary sampling masks as input.
2. The package was developed in Ann Arbor, Michigan.

## References
1. Ong, F., & Lustig, M. (2019, May). SigPy: a python package for high performance iterative reconstruction. In Proceedings of the ISMRM 27th Annual Meeting, Montreal, Quebec, Canada (Vol. 4819, No. 5).
2. Liu, J., & Saloner, D. (2014). Accelerated MRI with CIRcular Cartesian UnderSampling (CIRCUS). Quant Imaging Med Surg, 4(1), 57-67.
3. Zhu, Y., Guo, Y., Lebel, R. M., Law, M., & Nayak, K. S. (2016). GOCART: GOlden-angle CArtesian randomized time-resolved 3D MRI. Magn Reson Imaging, 34(7), 940-950.
