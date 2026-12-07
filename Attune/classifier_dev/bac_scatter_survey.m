function bac_scatter_survey(outname, nper)
% function bac_scatter_survey(outname, nper)
% Bacteria scatter vs noise floor and trigger (Dec 2026): nper SYBR (hbac) runs per
% cruise from output/discrete/holdout/holdout_lists.csv, spread through each
% cruise's list, through bac_scatter_file. Saves output/<outname>.mat with S (one
% row per run) and E (bacteria, Pro, Syn and a sample of other events).
if nargin < 1 || isempty(outname), outname = 'bac_scatter_survey'; end
if nargin < 2, nper = 4; end
here = fileparts(mfilename('fullpath')); addpath(here, fullfile(here, '..'), fullfile(here, 'discrete'));
od = fullfile(here, 'output');
diary(fullfile(od, [outname '.log'])); diary on
L = readtable(fullfile(od, 'discrete', 'holdout', 'holdout_lists.csv'), 'TextType', 'string');
L = L(string(L.runtype) == "hbac", :);
J = table;
for c = unique(L.cruisedir)'
    k = find(L.cruisedir == c);
    k = k(unique(round(linspace(1, numel(k), min(nper, numel(k))))));
    J = [J; L(k, {'cruisedir' 'file' 'depth_m'})]; %#ok<AGROW>
end
fprintf('%d runs\n', height(J));
S = table; E = table; rng(11, 'twister');
for i = 1:height(J)
    try
        [s, e] = bac_scatter_file(char(J.cruisedir(i)), char(J.file(i)));
    catch err
        fprintf('%d %s: %s\n', i, J.file(i), err.message); continue
    end
    s.depth = J.depth_m(i);
    S = [S; s]; %#ok<AGROW>
    keep = ismember(e.class, [2 7]) | e.hand == 3;
    b = find(e.class == 9); b = b(randperm(numel(b), min(numel(b), 20000))); keep(b) = true;
    r = find(~keep); r = r(randperm(numel(r), min(numel(r), 3000))); keep(r) = true;
    e = e(keep, :); e.fileno = repmat(height(S), height(e), 1);
    E = [E; e]; %#ok<AGROW>
    fprintf('%d/%d %s: SSC %gV %s %g/%s %g WT %g; bac %d median %.0f, %.2f log above trigger, lost %.3f, rho LNA %.2f HNA %.2f\n', i, height(J), J.file(i), ...
        s.hvSSC, s.trigger, s.trigger_level, s.trigger2, s.trigger2_level, s.widththreshold, s.bac_n, s.bac_ssc_p50, s.bac_log_above_trig, s.bac_f_lost, s.lna_rho_ssc_bl1, s.hna_rho_ssc_bl1);
    if mod(i, 20) == 0, save(fullfile(od, [outname '.mat']), 'S', 'E', 'J', '-v7.3'); end
end
save(fullfile(od, [outname '.mat']), 'S', 'E', 'J', '-v7.3');
diary off
end
