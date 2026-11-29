function T = classifier_baseline_labels(fileA, fileB)
% function T = classifier_baseline_labels(fileA, fileB)
% The events whose class differs between two baselines of the same runs
% (classifier_baseline), by reference label: hand gates for preserved runs (sets 2a,
% 2a_prime, 2b; not SYBR), old classes for live runs (sets L1, L2). Tells whether a
% change moves events toward or away from the reference.
% T: one row per (from, to, reference label) with the event count. Reference codes:
%   preserved: 1 hand Euk, 2 hand Syn, 7 hand Pro, 34 hand PE euk, 0 hand none,
%              NaN outside the hand time window
%   live:      old classes 1 Euk, 2 Syn, 34 crypto, 7 Pro, 0 none, NaN no class file
%
% Nov 2026, classifier review

here = fileparts(mfilename('fullpath'));
addpath(here, fileparts(here), fullfile(here, 'discrete'))
A = load(fileA).B; B = load(fileB).B;
fa = [A.runs.file]; fb = [B.runs.file];
[~, ia, ib] = intersect(fa, fb, 'stable');
warning('off', 'all')
acc = zeros(0, 3);
Gc = struct();
for k = 1:numel(ia)
    a = A.runs(ia(k)); b = B.runs(ib(k));
    if a.error ~= "" || b.error ~= "" || a.n ~= b.n, continue, end
    ch = a.class ~= b.class;
    if ~any(ch), continue, end
    try
        switch A.what
            case 'preserved'
                if a.runtype == "hbac" || ~ismember(a.set, ["2a" "2a_prime" "2b"]), continue, end
                L = readtable(fullfile(here, 'output', 'discrete', 'holdout', 'holdout_lists.csv'), 'TextType', 'string');
                cdir = char(L.cruisedir(find(L.file == a.file, 1)));
                root = '\\sosiknas1\lab_data\Attune\cruise_data\';
                key = matlab.lang.makeValidName(cdir);
                if ~isfield(Gc, key)
                    G = load(fullfile(root, cdir, 'preserved', 'outputs', 'Gated_Table.mat')).gated_table;
                    G.Properties.VariableNames = lower(G.Properties.VariableNames); Gc.(key) = G;
                end
                G = Gc.(key); gi = find(strcmp(G.fcslist, a.file), 1);
                hand = double(G.class{gi}(:));
                if all(ismember({'gate_names' 'gate_assignments'}, G.Properties.VariableNames)) && ~isempty(G.gate_assignments{gi})
                    hr = hand_class_rebuild(G.gate_names{gi}, G.gate_assignments{gi}, true);
                    if numel(hr) == numel(hand), hand = hr(:); end
                end
                dat = fca_readfcs(fullfile(root, cdir, 'preserved', 'FCS', char(a.file)));
                h = hand; h(h == 4) = 7; h(ismember(h, [5 6])) = 34; h(h == 3) = 0;
                late = true(size(h)); if any(h ~= 0), late = dat(:, 1) >= min(dat(h ~= 0, 1)); end
                r = nan(a.n, 1); r(late) = h(late);
            case 'live'
                if ~ismember(a.set, ["L1" "L2"]), continue, end
                L = readtable(fullfile(here, 'output', 'live_holdout', 'holdout_lists.csv'), 'TextType', 'string');
                P = cruise_paths(char(L.cruisedir(find(L.file == a.file, 1))));
                r = nan(a.n, 1);
                try, o = double(load_old_class(P, char(a.file))); if numel(o) == a.n, r = o(:); end, catch, end %#ok<CTCH>
                r(ismember(r, [3 4])) = 34;
        end
    catch err
        fprintf('%s: %s\n', a.file, err.message); continue
    end
    acc = [acc; double(a.class(ch)) double(b.class(ch)) r(ch)]; %#ok<AGROW>
end
r = acc(:, 3); r(isnan(r)) = -1;
[u, ~, j] = unique([acc(:, 1:2) r], 'rows');
T = table(u(:, 1), u(:, 2), u(:, 3), accumarray(j, 1), 'VariableNames', {'from' 'to' 'ref' 'events'});
T.ref(T.ref == -1) = NaN;
T = sortrows(T, 'events', 'descend');
end
