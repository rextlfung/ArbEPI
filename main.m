function main(cfg)
%% main  Generate all 4 sequences (ArbEPI, EPIcal, GRE, noise) for a scan session.
%
%   main            % use the defaults in params.m
%   main(cfg)       % use a config struct, e.g. main(params_subject01())
%
% Sequences are written to cfg.outputDir. Order matters: ArbEPI must run
% first because EPIcal and noise load the samp_locs.mat that it produces.

setup();                       % path + dependency check
if nargin < 1, cfg = params(); end
if ~isfolder(cfg.outputDir), mkdir(cfg.outputDir); end

%% 1. Generate sampling masks and main EPI sequence
omegas = gen_sampling_masks(cfg);
plot_kt_mask(omegas);
ArbEPI(cfg, omegas);

%% 2. Calibration sequence (ghost correction + receiver gain)
EPIcal(cfg);

%% 3. Gradient echo reference (sensitivity maps)
GRE(cfg);

%% 4. Noise prescan (noise covariance)
noise(cfg);
end
