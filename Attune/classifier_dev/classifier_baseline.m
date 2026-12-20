function B = classifier_baseline(tag, what)
% function B = classifier_baseline(tag, what)
% Classify every held-out run with the current code and save the per-event results,
% so later changes can be compared event by event (classifier_baseline_diff).
%   live       all files of output/live_holdout/holdout_lists.csv (sets T, R, L1, L2):
%              assign_class_v2 with the cruise's beads
%   preserved  all runs of output/discrete/holdout/holdout_lists.csv (2a, 2a_prime,
%              2b, reserve; CHL, PE, pro and SYBR): assign_class_discrete or
%              assign_class_hbac with lab beads, as holdout_review does
% tag   label for the saved file, default the git commit (output/baseline/<tag>_<what>.mat)
% what  'live', 'preserved' or 'both' (default)
% B.runs: file, set, runtype, n, class, flag, syn_type (uint8 per event), error
%
% Nov 2026, classifier review

here = fileparts(mfilename('fullpath'));
addpath(here, fileparts(here), fullfile(here, 'discrete'))
[~, commit] = system(['git -C "' here '" rev-parse --short HEAD']); commit = strtrim(commit);
[~, dirty] = system(['git -C "' here '" status --porcelain --untracked-files=no -- "' here '"']);
if nargin < 1 || isempty(tag), tag = commit; end
if nargin < 2 || isempty(what), what = 'both'; end
if strcmp(what, 'both')
    B = {classifier_baseline(tag, 'live'), classifier_baseline(tag, 'preserved')};
    return
end
od = fullfile(here, 'output', 'baseline'); if ~exist(od, 'dir'), mkdir(od), end
warning('off', 'all')
runs = {};
switch what
    case 'live'
        L = readtable(fullfile(here, 'output', 'live_holdout', 'holdout_lists.csv'), 'TextType', 'string');
        for j = 1:height(L)
            cd0 = char(L.cruisedir(j)); fn = char(L.file(j));
            r = struct('file', string(fn), 'set', L.set(j), 'runtype', "live", 'n', 0, ...
                'class', uint8([]), 'flag', uint8([]), 'syn_type', uint8([]), 'error', "");
            try
                rng(1, 'twister'); % mixtures and GMM starts: same random draws every run, so baselines compare event by event
                P = cruise_paths(cd0);
                cfg = classifier_config(); cfg.cruise = extractAfter(cd0, '_');
                cfg.gl1_is_od2_scatter = strcmpi(attune_config(cfg.cruise).OD2, 'GL1');
                [dat, hdr] = fca_readfcs(fullfile(P.basepath, 'FCS', fn));
                ref = bead_reference(load_beadstat(P.bead_dir), L.time(j), cfg);
                [c, info] = assign_class_v2(dat, hdr, ref, cfg, L.pro_measured(j));
                r = fill(r, c, info);
            catch err
                r.error = string(err.message);
            end
            runs{end + 1} = r; %#ok<AGROW>
            fprintf('live %d/%d %s%s\n', j, height(L), fn, iff(r.error ~= "", [': ' char(r.error)], ''));
        end
    case 'preserved'
        dd = fullfile(here, 'output', 'discrete');
        root = '\\sosiknas1\lab_data\Attune\cruise_data\';
        L = readtable(fullfile(dd, 'holdout', 'holdout_lists.csv'), 'TextType', 'string');
        lab = load(fullfile(dd, 'lab_beadstat.mat')).beadstat;
        for j = 1:height(L)
            cdir = char(L.cruisedir(j)); fn = char(L.file(j)); rt = char(L.runtype(j));
            cr = extractAfter(cdir, '_'); if isempty(cr), cr = cdir; end
            r = struct('file', string(fn), 'set', L.set(j), 'runtype', string(rt), 'n', 0, ...
                'class', uint8([]), 'flag', uint8([]), 'syn_type', uint8([]), 'error', "");
            try
                rng(1, 'twister');
                [dat, hdr] = fca_readfcs(fullfile(root, cdir, 'preserved', 'FCS', fn));
                cfg = discrete_config(); cfg.cruise = cr; cfg.gl1_is_od2_scatter = true;
                ref = discrete_bead_reference(lab, datenum([hdr.date ' ' hdr.starttime]), cfg);
                if strcmp(rt, 'hbac'), [c, info] = assign_class_hbac(dat, hdr, ref, cfg);
                else, [c, info] = assign_class_discrete(dat, hdr, ref, cfg, rt); end
                r = fill(r, c, info);
            catch err
                r.error = string(err.message);
            end
            runs{end + 1} = r; %#ok<AGROW>
            fprintf('preserved %d/%d %s%s\n', j, height(L), fn, iff(r.error ~= "", [': ' char(r.error)], ''));
        end
end
B = struct('tag', tag, 'commit', commit, 'uncommitted_changes', strtrim(dirty) ~= "", ...
    'made', datetime('now'), 'what', what, 'runs', [runs{:}]);
save(fullfile(od, [tag '_' what '.mat']), 'B', '-v7.3')
fprintf('%s baseline %s: %d runs (%d errors) -> %s\n', what, tag, numel(B.runs), sum([B.runs.error] ~= ""), fullfile(od, [tag '_' what '.mat']));
end


function r = fill(r, c, info)
n = numel(c);
r.n = n; r.class = uint8(c(:));
r.flag = zeros(n, 1, 'uint8'); if isfield(info, 'flag') && numel(info.flag) == n, r.flag = uint8(info.flag(:)); end
r.syn_type = zeros(n, 1, 'uint8'); if isfield(info, 'syn_type') && numel(info.syn_type) == n, r.syn_type = uint8(info.syn_type(:)); end
if isfield(info, 'bact_type') && numel(info.bact_type) == n, r.syn_type = uint8(info.bact_type(:)); end % SYBR runs: HNA/LNA in the same slot
end


function o = iff(c, a, b)
if c, o = a; else, o = b; end
end
