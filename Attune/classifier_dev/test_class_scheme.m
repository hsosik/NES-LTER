function ok = test_class_scheme(baselines)
% function ok = test_class_scheme(baselines)
% Checks that class_scheme.m covers every code the classifiers return: the class,
% syn_type and flag codes in classifier baselines (classifier_baseline; default the
% newest live and preserved baselines in output/baseline), the class_rules columns
% (codes 0-11), and that Syn types are given only to Syn-bearing classes.
% Prints each problem; ok is true when there is none.
%
% Classifier review step 5, 30 Nov 2026

here = fileparts(mfilename('fullpath'));
addpath(here, fileparts(here))
CS = class_scheme();
if nargin < 1
    d = dir(fullfile(here, 'output', 'baseline', '*_live.mat')); [~, i] = max([d.datenum]); baselines = {fullfile(d(i).folder, d(i).name)};
    d = dir(fullfile(here, 'output', 'baseline', '*_preserved.mat')); [~, i] = max([d.datenum]); baselines{end + 1} = fullfile(d(i).folder, d(i).name);
end
ok = true;
bad = @(msg) fprintf('  FAIL %s\n', msg);
% class_rules: one column per code 0-11
if ~isequal(CS.class.code', 0:11), bad('class codes are not 0-11 (class_rules columns are code + 1)'); ok = false; end
if numel(unique(CS.class.log_name)) ~= height(CS.class), bad('duplicate log names'); ok = false; end
if size(CS.class.colour, 2) ~= 3 || any(isnan(CS.class.colour(:))), bad('class colours'); ok = false; end
for f = string(baselines)
    B = load(f).B; cls = []; st = []; fl = []; stc = [];
    for k = 1:numel(B.runs)
        r = B.runs(k); if r.error ~= "" || r.n == 0, continue, end
        c = double(r.class(:)); cls = union(cls, unique(c));
        if ~isempty(r.flag), fl = union(fl, unique(double(r.flag(:)))); end
        if ~isempty(r.syn_type)
            s = double(r.syn_type(:));
            if r.runtype == "hbac" %classifier_baseline keeps bact_type in this slot in SYBR runs
                if any(~ismember(unique(s(c == 9)), [0; CS.bact_type.code])) || any(s(c ~= 9) > 0), bad(sprintf('%s: bact_type codes', r.file)); ok = false; end
                continue
            end
            st = union(st, unique(s)); stc = union(stc, unique(c(s > 0)));
        end
    end
    [~, nm] = fileparts(f);
    fprintf('%s: classes %s; syn_type %s on classes %s; flags %s\n', nm, mat2str(cls'), mat2str(st'), mat2str(stc'), mat2str(fl'));
    if any(~ismember(cls, CS.class.code)), bad(sprintf('%s: class codes not in class_scheme: %s', nm, mat2str(setdiff(cls, CS.class.code)'))); ok = false; end
    if any(~ismember(st, [0; CS.syn_type.code])), bad(sprintf('%s: syn_type codes not in class_scheme: %s', nm, mat2str(setdiff(st, [0; CS.syn_type.code])'))); ok = false; end
    if any(~ismember(stc, CS.syn_classes)), bad(sprintf('%s: Syn types on classes that are not Syn-bearing: %s', nm, mat2str(setdiff(stc, CS.syn_classes)'))); ok = false; end
    if any(~ismember(fl, [0; CS.flag.code])), bad(sprintf('%s: flag codes not in class_scheme: %s', nm, mat2str(setdiff(fl, [0; CS.flag.code])'))); ok = false; end
end
if ok, fprintf('class_scheme covers every code\n'), end
end
