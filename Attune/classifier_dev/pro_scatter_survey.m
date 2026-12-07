function pro_scatter_survey(outname, nstd, rows)
% function pro_scatter_survey(outname, nstd, rows)
% rows - optional run indices to process (to split the list between MATLAB sessions)
% Pro scatter vs noise floor and trigger over the hold-out files (Dec 2026):
% every live Pro-capable file (pro_measured 1) in output/live_holdout/holdout_lists.csv,
% every preserved 'pro' run in output/discrete/holdout/holdout_lists.csv, and nstd
% live standard / preserved CHL runs per cruise for comparison. One summary row per
% file (pro_scatter_file) in S; events of Pro (classifier and reference), Syn and a
% sample of the rest in E. Saves output/<outname>.mat
if nargin < 1, outname = 'pro_scatter_survey'; end
if nargin < 2, nstd = 1; end
if nargin < 3, rows = []; end
here = fileparts(mfilename('fullpath')); addpath(here, fullfile(here, '..'), fullfile(here, 'discrete'));
od = fullfile(here, 'output');
diary(fullfile(od, [outname '.log'])); diary on
Ll = readtable(fullfile(od, 'live_holdout', 'holdout_lists.csv'), 'TextType', 'string');
Ld = readtable(fullfile(od, 'discrete', 'holdout', 'holdout_lists.csv'), 'TextType', 'string');
Ld.runtype = string(Ld.runtype);
J = table;
k = Ll.pro_measured == 1;
J = [J; table(repmat("live", sum(k), 1), Ll.cruisedir(k), Ll.file(k), Ll.time(k), string(Ll.pro_measured(k)), 'VariableNames', {'kind' 'cdir' 'file' 't' 'arg'})];
k = Ld.runtype == "pro";
J = [J; table(repmat("preserved", sum(k), 1), Ld.cruisedir(k), Ld.file(k), nan(sum(k), 1), Ld.runtype(k), 'VariableNames', {'kind' 'cdir' 'file' 't' 'arg'})];
% comparison runs: first nstd standard / CHL runs of each cruise
for c = unique(Ll.cruisedir(Ll.pro_measured == 1))'
    i = find(Ll.cruisedir == c & Ll.pro_measured == 0, nstd);
    J = [J; table(repmat("live", numel(i), 1), Ll.cruisedir(i), Ll.file(i), Ll.time(i), string(Ll.pro_measured(i)), 'VariableNames', {'kind' 'cdir' 'file' 't' 'arg'})]; %#ok<AGROW>
end
for c = unique(Ld.cruisedir(Ld.runtype == "pro"))'
    i = find(Ld.cruisedir == c & Ld.runtype == "CHL", nstd);
    J = [J; table(repmat("preserved", numel(i), 1), Ld.cruisedir(i), Ld.file(i), nan(numel(i), 1), Ld.runtype(i), 'VariableNames', {'kind' 'cdir' 'file' 't' 'arg'})]; %#ok<AGROW>
end
% EN720 C07N06 preserved pro run (named in the review; not a hold-out file)
J = [J; table("preserved", "20240906_EN720", "NESLTER_EN720_Sept2024_preserved(2)_phyto_CHL_SSC_pro_C07N06.fcs", NaN, "pro", 'VariableNames', {'kind' 'cdir' 'file' 't' 'arg'})];
J = unique(J, 'stable');
fprintf('%d runs\n', height(J));
if isempty(rows), rows = 1:height(J); end
S = table; E = table;
rng(7, 'twister');
for i = rows(:)'
    t = J.t(i); if isnan(t), t = []; end
    arg = J.arg(i); if J.kind(i) == "live", arg = str2double(arg); else, arg = char(arg); end
    try
        [s, e] = pro_scatter_file(char(J.kind(i)), char(J.cdir(i)), char(J.file(i)), t, arg);
    catch err
        fprintf('%d %s: %s\n', i, J.file(i), err.message); continue
    end
    S = [S; s]; %#ok<AGROW>
    keep = e.class == 7 | e.refpro | ismember(e.class, [1 2]);
    rest = find(~keep); rest = rest(randperm(numel(rest), min(numel(rest), 3000)));
    keep(rest) = true;
    e = e(keep, :); e.fileno = repmat(height(S), height(e), 1);
    E = [E; e]; %#ok<AGROW>
    fprintf('%d/%d %s %s: Pro %d ref %d Syn %d, trig %s %g / %s %g, Pro SSC p50 %.0f rho(SSC,BL3) %.2f rho(SSC,FSC) %.2f\n', i, height(J), J.kind(i), J.file(i), ...
        s.npro, s.ref_n, s.nsyn, s.trigger, s.trigger_level, s.trigger2, s.trigger2_level, s.pro_ssc_p50, s.pro_rho_ssc_bl3, s.pro_rho_ssc_fsc);
    if mod(i, 20) == 0, save(fullfile(od, [outname '.mat']), 'S', 'E', 'J', '-v7.3'); end
end
save(fullfile(od, [outname '.mat']), 'S', 'E', 'J', '-v7.3');
diary off
end
