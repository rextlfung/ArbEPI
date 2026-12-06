function ceq = write_to_ge(seq, filepath, sysPGE2, PNSwt, pislquant)
%% write_to_ge  Convert Pulseq sequence to GE TOPPE format and write .pge file.
%   seq:       mr.Sequence object
%   filepath:  full output path without extension (e.g. fullfile(outputDir, seqname))
%   sysPGE2:   GE system struct from pge2.opts(...)
%   PNSwt:     PNS direction weights [x y z]
%   pislquant: number of ADC events at scan start for receive gain calibration
%
% Returns ceq (compact sequence representation) for optional downstream use
% (acoustics check, plotting).

ceq = seq2ceq(seq);
S = get_waveforms(ceq, sysPGE2, PNSwt, [1 10]);

% Check for forbidden gradient frequencies on GE MR750 (xrm)
check_grad_acoustics(reshape([S.gx.signal S.gy.signal S.gz.signal], [length(S.gx.signal), 1, 3])/100, 'xrm', [0, 0]);

pge_params = pge2.check(ceq, sysPGE2, 'wt', PNSwt);
pge2.writeceq(ceq, [filepath '.pge'], 'pislquant', pislquant, 'params', pge_params);
end

function W = get_waveforms(ceq, sys, wt, blockRange)
%% get_waveforms  Interpolated gradient waveforms (G/cm) of the first segment(s) of ceq.
% Same loop as pge2.plot (which this replaces), minus the figure: pge2.plot fails
% on sequences with an all-zero gradient axis (e.g. EPIcal has no y encoding)
% because it calls ylim(0*[-1 1]).
W.gx = struct('t', 0, 'signal', 0);
W.gy = W.gx;
W.gz = W.gx;
n = 1;      % row counter in ceq.loop
tseg = 0;   % start time of the current segment instance (sec)
while n < blockRange(2)
    i = ceq.loop(n, 1);                         % segment index
    nb = ceq.segments(i).nBlocksInSegment;
    if n < blockRange(1)
        n = n + nb;
        continue;
    end
    L = ceq.loop(n:(n-1+nb), :);
    S = pge2.getsegmentinstance(ceq, i, sys, L, 'rotate', false, 'interpolate', true, 'wt', wt);
    for g = {'gx', 'gy', 'gz'}
        W.(g{1}).t      = [W.(g{1}).t; tseg + S.(g{1}).t];
        W.(g{1}).signal = [W.(g{1}).signal; S.(g{1}).signal];
    end
    tseg = tseg + S.duration;
    n = n + nb;
end
end
