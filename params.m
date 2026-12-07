function cfg = params()
%% params  Central configuration for ArbEPI. Returns every setting as a struct.
%
% Usage:
%   cfg = params();                 % defaults
%   main(cfg)                       % generate all sequences
%
% Do not override fields on the returned struct (cfg.R = 4 would leave fov,
% Nshots, TR, fa, ... stale). Edit a copy of this file instead (below).
%
% Make a copy of this file per experiment (e.g. params_subject01.m), edit it,
% and pass its output to main:   main(params_subject01())
%
% Derived quantities (fov, Nshots, TR, ...) are computed below, so edit the
% base values in this file rather than overriding derived fields afterwards.
%
% Dependencies (see setup.m, which checks for them / can clone them):
%   Pulseq, TOPPE, pge2 + seq2ceq (HarmonizedMRI/PulCeq), trap4ge (PulCeq)

%% Define MRI system hardware limits

% Extra margin added to Pulseq rfRingdownTime to prevent RF-gradient overlap.
% Larger than psd_rf_wait below to be conservative across GE scanner variants.
rf_ringdown_margin = 200e-6; % s

% Create Siemens/pulseq MRI system
% rfRingdownTime is extended by rf_ringdown_margin to ensure that the
% subsequent wait pulse (delay block) doesn't overlap with the true RF
% ringdown time (54 us).
sys = mr.opts('maxGrad', 50, 'gradUnit','mT/m', ...
              'maxSlew', 160, 'slewUnit', 'T/m/s', ...
              'rfDeadTime', 100e-6, ...
              'rfRingdownTime', 60e-6 + rf_ringdown_margin, ...
              'adcDeadTime', 20e-6, ...
              'adcRasterTime', 2e-6, ...
              'rfRasterTime', 2e-6, ...
              'gradRasterTime', 4e-6, ...
              'blockDurationRaster', 4e-6, ...
              'B0', 3.0);

% Create GE MRI system (for tv6)
sysGE = toppe.systemspecs('maxGrad', sys.maxGrad/sys.gamma*100, ...   % G/cm
    'maxSlew', sys.maxSlew/sys.gamma/10, ...           % G/cm/ms
    'maxRF', 0.25);

% Common raster time of Siemens: 10e-6, GE: 4e-6;
CRT = 20e-6; % s

% ADC sample time
dwell = 4e-6; % s

%% Scan parameters for echo-planar imaging (EPI) sequence

% Spatial parameters
res = [2.4 2.4 2.4]*1e-3; % resolution (m)
N = [90 90 60]; % acquisition tensor size
fov = N .* res; % field of view (m)
Nx = N(1); Ny = N(2); Nz = N(3);

% Acceleration parameters
R = 6;
ETL = 75;
Nshots = ceil(Ny*Nz/R/ETL);

% Decay parameters
TE = 30e-3; % echo time (s)
volumeTR = 0.8; % temporal frame rate (s)
TR = volumeTR / Nshots; % repetition time (s)
T1 = 1.3; % T1 (s)

% Number of frames to write in sequence, which is then looped on the scanner
duration = 0; % experiment duration (s)
discardDuration = 9.6; % instructional duration to be discarded (s)
Nframes = round((duration + discardDuration)/volumeTR);

% Dummy parameters
Ndummyshots = round(discardDuration/TR); % dummy shots to reach steady state for calibration

% Exciting stuff
fa = 180/pi * acos(exp(-TR/T1)); % flip angle, Ernst angle (degrees)
rfDur = 2e-3;                       % RF pulse duration (s)
rfTB  = 6;                          % RF pulse time-bandwidth product
rf_phase_0 = 117;                   % RF spoiling initial phase (degrees)
NcyclesSpoil = 2;                 % number of gradient spoiler cycles

% Fat saturation
fatChemShift = 3.5*1e-6;                        % 3.5 ppm
fatOffresFreq = sys.gamma*sys.B0*fatChemShift;  % Hz
fatsat.flip    = 90;      % degrees
fatsat.slThick = 1e5;     % dummy value (determines slice-select gradient, but we won't use it; just needs to be large to reduce dead time before+after rf pulse)
fatsat.tbw     = 3;       % time-bandwidth product
fatsat.dur     = 4;     % pulse duration (ms)

%% Scan parameters for gradient echo (GRE) sequence. Used for sensitivity maps

% Spatial parameters
res_gre = [2, 2, 2]*1e-3; % resolution (m)
fov_gre = [21.6, 21.6, 21.6]*1e-2; % field of view (m)
N_gre = round(fov_gre./res_gre); % acquisiton tensor size
Nx_gre = N_gre(1); Ny_gre = N_gre(2); Nz_gre = N_gre(3);

% Temporal parameters
NdummyZloops = 4; % number of dummy excitations to reach steady state

% Other acquisition params
TE_gre = 1/fatOffresFreq + 8e-4; % fat and water in phase for both echoes
TR_gre = 6e-3; % constant TR
T1_gre = 1.3; % approximate T1
alpha_gre = 180/pi*acos(exp(-TR_gre/T1_gre)); % flip angle (degrees)

% Sequence parameters
rfDur_gre = 0.4e-3;  % RF duration
nCyclesSpoil = 2; % number of spoiler cycles
Tpre = 1.0e-3; % prephasing trapezoid duration

%% Noise prescan parameters
Ncoils = 32; % number of receive coils

%% Output directory for generated sequence and data files
outputDir = 'output';

%% GE MR750 scanner hardware parameters
psd_rf_wait  = 150e-6;     % RF-gradient delay (s)
psd_grd_wait = 120e-6;     % ADC-gradient delay (s)
b1_max       = 0.25;       % max B1 (Gauss)
g_max        = 5;          % max gradient amplitude (Gauss/cm)
slew_max     = 20;         % max slew rate (Gauss/cm/ms)
PNSwt        = [0.8 1 0.7]; % PNS direction weights [x, y, z]
pislquant    = 10;         % ADC events for receive gain calibration

%% Sampling mask parameters
% 'caipi' | 'ticaipi' | 'pd' | 'rand' | 'circus' | 'gocart'
samplingMethod = 'pd';

% Poisson-disc sampling (pd)
pdCalib      = [9, 6];  % fully-sampled calibration region [ny, nz] (0 = none)
pdCropCorner = true;    % crop k-space corners (elliptical mask)
pdDecay      = 1.4;     % density falloff exponent (1 = linear; >1 = steeper toward center)

% Gaussian-weighted random sampling (rand)
randGaussianSigma = [];  % sigma [sy, sz] for Gaussian pdf (empty = [Ny,Nz]/6)

% CIRCUS sampling (circus), Liu & Saloner, Quant Imaging Med Surg 2014
circusVariant    = 'rect';   % 'rect' (nested rectangles, squares in physical k-space) | 'rowselect' (paper's Ny x Ny -> Nz row selection)
circusB          = 30;       % ring shift multiplier (Eq. 2): 0 = radial lines, larger = more broken up
circusCalib      = [0, 0];   % fully-sampled calibration region [ny, nz] (0 = none)
circusCropCorner = false;    % crop k-space corners (elliptical mask)

% GOCART sampling (gocart), Zhu et al., Magn Reson Imaging 2016
gocartP       = 0.5;   % PE sampling probability outside the central region (1 = plain golden-angle Cartesian)
gocartCentral = 0.15;  % central P = 1 region, fraction of the PEs per frame
gocartW       = 0.7;   % repeat window, fraction of the PEs per frame
gocartSeed    = 0;     % RandStream seed (0 = start at angle 0)

%% Collect every variable defined above into the output struct
names = who;
for i = 1:numel(names)
    cfg.(names{i}) = eval(names{i});
end
end
