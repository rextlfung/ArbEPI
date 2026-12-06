function setup(installMissing)
%% setup  Add ArbEPI to the MATLAB path and check (optionally install) dependencies.
%
%   setup          % add paths, report anything missing
%   setup(true)    % also git-clone missing dependencies into ./deps and add them
%
% Requires git on the system path only when installMissing is true.
% Dependencies (clone URLs below). Record the release/commit you tested with in
% the README "Tested versions" table.

if nargin < 1, installMissing = false; end
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'lib'), fullfile(root, 'src'));

% name, probe function (must be on path when installed), repo URL, subfolder to add
deps = {
    'Pulseq',  'mr.opts',           'https://github.com/pulseq/pulseq.git',          'matlab'
    'TOPPE',   'toppe.systemspecs', 'https://github.com/toppeMRI/toppe.git',         ''
    'PulCeq',  'trap4ge',           'https://github.com/HarmonizedMRI/PulCeq.git',   ''   % provides trap4ge, seq2ceq, pge2.* (archived upstream)
    'pge2',    'pge2.opts',         'https://github.com/HarmonizedMRI/PulCeq.git',   ''
};

missing = {};
for i = 1:size(deps, 1)
    if isempty(which(deps{i,2}))
        missing(end+1,:) = deps(i,:); %#ok<AGROW>
    end
end

if ~isempty(missing) && installMissing
    depDir = fullfile(root, 'deps');
    if ~isfolder(depDir), mkdir(depDir); end
    [~, ia] = unique(missing(:,3), 'stable');   % PulCeq appears twice; clone once
    for k = ia.'
        target = fullfile(depDir, repo_name(missing{k,3}));
        if ~isfolder(target)
            fprintf('Cloning %s ...\n', missing{k,3});
            [st, msg] = system(sprintf('git clone --depth 1 "%s" "%s"', missing{k,3}, target));
            if st ~= 0, error('setup:clone', 'git clone failed: %s', msg); end
        end
        addpath(genpath(fullfile(target, missing{k,4})));
    end
    missing = {};
    for i = 1:size(deps, 1)
        if isempty(which(deps{i,2}))
            missing(end+1,:) = deps(i,:); %#ok<AGROW>
        end
    end
end

if isempty(missing)
    fprintf('ArbEPI setup OK: all dependencies found.\n');
else
    fprintf(2, 'Missing dependencies:\n');
    for i = 1:size(missing, 1)
        fprintf(2, '  %-8s (needs %s)  %s\n', missing{i,1}, missing{i,2}, missing{i,3});
    end
    error('setup:missingDeps', ['Install the dependencies above, or run setup(true) ' ...
        'to clone them into %s.'], fullfile(root, 'deps'));
end
end

function n = repo_name(url)
[~, n] = fileparts(regexprep(url, '\.git$', ''));
end
