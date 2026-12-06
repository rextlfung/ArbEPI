function cfg = apply_shots(cfg, ETL, Nshots)
%% apply_shots  Set ETL/Nshots in a config and re-derive everything that depends on them.
%   Mirrors the corresponding lines of params.m (keep the two in sync):
%   TR = volumeTR/Nshots, Ernst-angle fa, and the dummy-shot count.
cfg.ETL = ETL;
cfg.Nshots = Nshots;
cfg.TR = cfg.volumeTR / Nshots;
cfg.fa = 180/pi * acos(exp(-cfg.TR/cfg.T1));
cfg.Ndummyshots = round(cfg.discardDuration / cfg.TR);
end
