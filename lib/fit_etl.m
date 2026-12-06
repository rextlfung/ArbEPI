function [ETL, Nshots, nSamp] = fit_etl(omegas, ETLreq)
%% fit_etl  Choose an echo-train length that divides the mask's sample count.
%   omegas: Ny x Nz x Nframes logical mask (every frame must hold the same
%           number of samples, which mask2epi requires)
%   ETLreq: requested echo-train length
%
% Returns the largest ETL <= ETLreq with nSamp/ETL an integer, Nshots =
% nSamp/ETL, and the per-frame sample count nSamp. Warns when ETL changes.
nPerFrame = squeeze(sum(sum(omegas, 1), 2));
assert(all(nPerFrame == nPerFrame(1)), ...
    'All frames must have the same number of samples (found %d to %d).', ...
    min(nPerFrame), max(nPerFrame));
nSamp = nPerFrame(1);
assert(nSamp >= 1, 'Sampling mask is empty.');
ETL = min(ETLreq, nSamp);
while mod(nSamp, ETL) ~= 0
    ETL = ETL - 1;
end
Nshots = nSamp / ETL;
if ETL ~= ETLreq
    warning('fit_etl:adjusted', ...
        ['Mask has %d samples per frame, not a multiple of ETL = %d. ' ...
         'Using ETL = %d (%d shots per frame).'], nSamp, ETLreq, ETL, Nshots);
    if ETL < ETLreq/2
        warning('fit_etl:shortETL', ['Fitted ETL is less than half the request; ' ...
            'consider a different R or sampling mask so the sample count factors well.']);
    end
end
end
