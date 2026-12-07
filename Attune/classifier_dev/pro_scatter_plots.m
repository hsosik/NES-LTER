function T = pro_scatter_plots(survey, reps)
% function T = pro_scatter_plots(survey, reps)
% Figures for the Pro scatter study (Dec 2026) from pro_scatter_survey output.
% survey - name of the survey .mat in output/ (default 'pro_scatter_survey')
% reps   - file-name fragments of the representative runs for the event plots
% T      - per-file table: survey summary plus position, SSC trigger in bead units,
%          and the estimated fraction of Pro below the SSC trigger
% Writes output/pro_scatter/*.png and pro_scatter_files.csv
if nargin < 1 || isempty(survey), survey = 'pro_scatter_survey'; end
if nargin < 2 || isempty(reps)
    reps = ["AE2426_08Nov2024_alternating_shelf_pro(7)_Group_day0_Pro(7)" "AR95_19Oct2025_AltPro(14)_Group_day0_Pro(16)" ...
        "AR92_17Aug2025_ProAlt(2)_Group_day0_Pro(26)" "AR38_Sep2019_preserved(1)_phyto_CHL_SSC_pro_C14N03" ...
        "EN720_Sept2024_preserved(2)_phyto_CHL_SSC_pro_C07N06" "HRS2609_altForPro_SummerSyn_15Aug2026(15)_Group_day0_Pro(11)" ...
        "EN627_Feb2019_preserved(1)_phyto_CHL_SSC_pro_C17N08"];
end
here = fileparts(mfilename('fullpath')); addpath(here, fullfile(here, '..'));
od = fullfile(here, 'output'); pd = fullfile(od, 'pro_scatter'); if ~exist(pd, 'dir'), mkdir(pd), end
survey = cellstr(survey);
S = table; E = table; J = table;
for q = 1:numel(survey) % several survey parts: merged, first occurrence of a file kept
    Lq = load(fullfile(od, [survey{q} '.mat']));
    if isempty(Lq.S), continue, end
    if isempty(S), new = (1:height(Lq.S))'; else, new = find(~ismember(Lq.S.file, S.file)); end
    for k = new(:)'
        e = Lq.E(Lq.E.fileno == k, :); e.fileno(:) = height(S) + 1;
        S = [S; Lq.S(k, :)]; E = [E; e]; %#ok<AGROW>
    end
    J = [J; Lq.J]; %#ok<AGROW>
end
L.J = J;
root = '//sosiknas1/lab_data/Attune/cruise_data/';
n = height(S);
S.lat = nan(n, 1); S.lon = nan(n, 1); S.depth = nan(n, 1); S.station = strings(n, 1);
S.trig_bead = log10(S.ssc_trig) - log10(S.ssc_bead_raw);  % SSC trigger on the size scale (1 um bead = 0)
S.bead05_raw = S.ssc_bead_raw / 10^0.84;                   % 0.5 um bead (1/0.5 ratio 0.82-0.86 at 220 V)
[S.pro_mode, S.pro_sd_up, S.pro_f_lost] = deal(nan(n, 1));
[S.ref_mode, S.ref_sd_up, S.ref_f_lost] = deal(nan(n, 1));
[S.syn_f_lost] = nan(n, 1);
pos = struct();
for i = 1:n
    e = E(E.fileno == i, :);
    lt = log10(S.ssc_trig(i));
    [S.pro_mode(i), S.pro_sd_up(i), S.pro_f_lost(i)] = lost(log10(max(e.SSCH(e.class == 7), 1)), lt);
    [S.ref_mode(i), S.ref_sd_up(i), S.ref_f_lost(i)] = lost(log10(max(e.SSCH(e.refpro), 1)), lt);
    [~, ~, S.syn_f_lost(i)] = lost(log10(max(e.SSCH(ismember(e.class, [1 2])), 1)), lt);
    % position: live from the underway match, preserved from the discrete summary table
    cd0 = string(L.J.cdir(find(L.J.file == S.file(i), 1)));
    key = matlab.lang.makeValidName(S.kind(i) + cd0);
    try
        if ~isfield(pos, key)
            if S.kind(i) == "live"
                P = cruise_paths(char(cd0)); uf = fullfile(P.info_dir, 'AttuneTable_uw_match.mat'); if ~exist(uf, 'file'), uf = fullfile(P.old, 'AttuneTable_uw_match.mat'); end; u = load(uf); f = fieldnames(u); u = u.(f{1});
            else
                u = load([root char(cd0) '/preserved/outputs/SummaryTable.mat']).CNTable;
            end
            pos.(key) = u;
        end
        u = pos.(key); v = u.Properties.VariableNames;
        la = v{find(ismember(lower(v), {'latitude' 'dec_lat' 'lat' 'gps_furuno_latitude'}), 1)};
        lo = v{find(ismember(lower(v), {'longitude' 'dec_lon' 'lon' 'gps_furuno_longitude'}), 1)};
        if S.kind(i) == "live"
            j = find(strcmp(cellstr(u.Filename), S.file(i)), 1);
        else
            cn = regexp(S.file(i), 'C(\d+)N(\d+)', 'tokens', 'once');
            j = find(u.Cast == str2double(cn(1)) & u.Niskin == str2double(cn(2)), 1);
            if ~isempty(j), S.depth(i) = u.depth_m(j); S.station(i) = string(u.nearest_station(j)); end
        end
        if ~isempty(j), S.lat(i) = u.(la)(j); S.lon(i) = u.(lo)(j); end
    catch err
        fprintf('%s: no position (%s)\n', S.file(i), err.message);
    end
end
S.offshore = S.lat < 40.2; % south of the shelf break on the NES-LTER transect (~40.0-40.2 N)
S.era = S.OD2 + " OD2"; S.era(S.OD2 == "None") = "no OD2";
T = S;
writetable(S, fullfile(pd, 'pro_scatter_files.csv'));

%% 1. representative runs: SSC vs chl and SSC histograms in raw counts
reps = reps(:)';
ix = zeros(1, numel(reps));
for r = 1:numel(reps)
    k = find(contains(S.file, reps(r)) & (S.npro > 0 | S.ref_n > 0), 1);
    if isempty(k), k = find(contains(S.file, reps(r)), 1); end
    if ~isempty(k), ix(r) = k; end
end
ix = ix(ix > 0);
f = figure('Visible', 'off', 'Position', [20 20 330 * numel(ix) 820], 'Color', 'w');
tl = tiledlayout(2, numel(ix), 'TileSpacing', 'compact', 'Padding', 'compact');
for c = 1:numel(ix)
    i = ix(c); e = E(E.fileno == i, :);
    ls = log10(max(e.SSCH, 1)); lb = log10(max(e.BL3H, 1));
    oth = e.class ~= 7 & ~e.refpro & ~ismember(e.class, [1 2]);
    syn = ismember(e.class, [1 2]);
    nexttile(c); hold on
    scatter(lb(oth), ls(oth), 2, [.75 .75 .75], 'filled')
    scatter(lb(syn), ls(syn), 2, [.2 .6 .2], 'filled', 'MarkerFaceAlpha', .3)
    scatter(lb(e.refpro & e.class ~= 7), ls(e.refpro & e.class ~= 7), 3, [0 0 0], 'filled', 'MarkerFaceAlpha', .4)
    scatter(lb(e.class == 7), ls(e.class == 7), 3, [.85 .1 .1], 'filled', 'MarkerFaceAlpha', .3)
    refl(S(i, :), 'h')
    xlabel('BL3-H (chl), log10 raw'); if c == 1, ylabel('SSC-H, log10 raw'); end
    ylim([1.5 6]); xlim([1.5 6.2]); grid on
    title(sprintf('%s %s\nSSC %gV BL3 %gV, trig %s %g/%s %g', S.kind(i), S.cruise(i), S.hvSSC(i), S.hvBL3(i), ...
        S.trigger(i), S.trigger_level(i), S.trigger2(i), S.trigger2_level(i)), 'FontSize', 7, 'Interpreter', 'none')
    text(0.02, 0.98, sprintf('%s\nPro %d (ref %d) Syn %d\n\\rho(SSC,chl) Pro %.2f ref %.2f Syn %.2f', strrep(shortname(S.file(i)), '_', '\_'), S.npro(i), S.ref_n(i), S.nsyn(i), ...
        S.pro_rho_ssc_bl3(i), S.ref_rho_ssc_bl3(i), S.syn_rho_ssc_bl3(i)), 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 6.5, 'Interpreter', 'tex')
    nexttile(c + numel(ix)); hold on
    ed = 1.5:0.04:5.5;
    h = @(m, col, w) plot(ed(1:end-1) + 0.02, histcounts(ls(m), ed) / max(1, sum(m)), 'Color', col, 'LineWidth', w);
    h(syn, [.2 .6 .2], 1); h(e.refpro, [0 0 0], 1.5); h(e.class == 7, [.85 .1 .1], 1.5);
    refl(S(i, :), 'v')
    xlabel('SSC-H, log10 raw'); if c == 1, ylabel('fraction of group per bin'); end
    xlim([1.5 5.5]); grid on
    text(0.98, 0.98, sprintf('Pro median %.2f log above trigger\nest. lost below trigger %.0f%% (ref %.0f%%)', ...
        S.pro_log_above_trig(i), 100 * S.pro_f_lost(i), 100 * S.ref_f_lost(i)), 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6.5)
end
title(tl, {'Pro scatter in raw counts: red classifier Pro, black reference Pro (hand gates / old classes), green Syn, grey other', ...
    'dashed red: SSC trigger; dotted blue: 0.5 um bead; dash-dot blue: 1 um bead; grey band: no-pulse SSC-H (0 or <100 raw at both 220 and 260 V, 2026 settings runs)'}, 'FontSize', 9)
exportgraphics(f, fullfile(pd, 'pro_scatter_representative.png'), 'Resolution', 150); close(f)

%% 2. survey
has = (S.npro >= 100 | S.ref_n >= 100) & isfinite(S.ssc_trig);
pp = S.npro >= 100; rr = S.ref_n >= 100;
lv = S.kind == "live"; pr = ~lv;
f = figure('Visible', 'off', 'Position', [20 20 2000 900], 'Color', 'w');
tiledlayout(2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
% (a) Pro above trigger vs date
nexttile; hold on
td = datetime(S.trun, 'ConvertFrom', 'datenum');
mk(td, S.pro_log_above_trig, pp, lv, S.hvSSC)
yline(0.2, 'r--'); yline(0, 'r-'); ylabel('Pro median SSC above the SSC trigger (log10)'); grid on; xtickformat('yyyy'); xlabel('run date')
cb = colorbar; cb.Label.String = 'SSC voltage'; title('(a) Pro scatter headroom above the trigger (circles live, diamonds preserved)')
% (b) fraction lost vs headroom
nexttile; hold on
mk(S.pro_log_above_trig, 100 * S.pro_f_lost, pp, lv, S.hvSSC)
xlabel('Pro median SSC above trigger (log10)'); ylabel('estimated % of Pro below the SSC trigger'); grid on
title('(b) truncation: lognormal from the bright side of Pro')
% (c) rho Pro vs Syn
nexttile; hold on
mk(S.syn_rho_ssc_bl3, S.pro_rho_ssc_bl3, pp & S.nsyn >= 100, lv, S.hvSSC)
patch([-0.2 1 1 -0.2], [0 0 0.5 0.5], [0.3 0.4 1], 'FaceAlpha', 0.08, 'EdgeColor', 'none')
plot([-0.2 1], [-0.2 1], 'k:'); xlim([-0.2 1]); ylim([-0.2 1])
xlabel('Syn \rho(SSC, chl)'); ylabel('Pro \rho(SSC, chl)'); grid on
title('(c) SSC tracks chl within Pro? (blue band: identical beads 0-0.5)')
% (d) Pro SSC spread vs headroom
nexttile; hold on
mk(S.pro_log_above_trig, S.pro_ssc_rsd, pp, lv, S.hvSSC)
yline(0.06, 'b:', '0.5 um bead SSC spread (0.035-0.06)'); xlabel('Pro median SSC above trigger (log10)'); ylabel('Pro SSC robust SD (log10)'); grid on
title('(d) Pro SSC spread (truncation narrows it)')
% (e) headroom vs latitude
nexttile; hold on
mk(S.lat, S.pro_log_above_trig, pp, lv, S.hvSSC)
xline(40.2, 'k:', 'shelf break'); yline(0.2, 'r--'); xlabel('latitude (deg N)'); ylabel('Pro median SSC above trigger (log10)'); grid on
title('(e) nearshore (north) vs offshore (south)')
% (f) Pro vs Syn on the size scale, with the trigger
nexttile; hold on
pz = S.pro_log_above_bead1; sz = S.syn_log_above_bead1;
mk(sz, pz, pp, lv, S.hvSSC)
scatter(sz(pp), S.trig_bead(pp), 12, [.85 .1 .1], '_')
plot([-2 -0.5], [-2 -0.5], 'k:'); plot([-2 -0.5], [-2.1 -0.6], 'k--'); plot([-2 -0.5], [-3.1 -1.6], 'k-.')
xlabel('Syn median size (log10 SSC / 1 um bead)'); ylabel('Pro median size'); grid on
title('(f) Pro vs Syn size: limits Syn-0.1 (--) and Syn-1.1 (-.); red dash: SSC trigger')
% (g, h) diel cycle: local solar hour from the run time and longitude (live runs)
hr = mod((S.trun - floor(S.trun)) * 24 + S.lon / 15, 24);
nexttile; hold on
m = pp & lv & isfinite(hr);
scatter(hr(m), S.pro_log_above_bead1(m), 28, [.85 .1 .1], 'filled', 'MarkerEdgeColor', 'k')
scatter(hr(m), S.syn_log_above_bead1(m), 28, [.2 .6 .2], 'filled', 'MarkerEdgeColor', 'k')
xlim([0 24]); xticks(0:6:24); xlabel('local solar hour'); ylabel('median size (log10 SSC / 1 µm bead)'); grid on
title('(g) diel cycle, live runs: Pro red, Syn green')
nexttile; hold on
mk(hr, S.pro_log_above_bead1 - S.syn_log_above_bead1, m, lv, S.hvSSC)
xlim([0 24]); xticks(0:6:24); xlabel('local solar hour'); ylabel('Pro minus Syn median size (log10)'); grid on
yline(-0.1, 'k--', 'pro\_min\_size\_below\_syn'); title('(h) Pro size relative to Syn')
exportgraphics(f, fullfile(pd, 'pro_scatter_survey.png'), 'Resolution', 150); close(f)

%% console summary
grp = {'live' lv; 'preserved' pr};
for g = 1:2
    m = grp{g, 2} & pp;
    fprintf('%s, %d files with >=100 classifier Pro: headroom median %.2f (p10 %.2f), est. lost median %.0f%% (p90 %.0f%%), rho Pro %.2f vs Syn %.2f, Pro SSC rsd %.2f\n', ...
        grp{g, 1}, sum(m), median(S.pro_log_above_trig(m), 'omitnan'), prctile(S.pro_log_above_trig(m), 10), 100 * median(S.pro_f_lost(m), 'omitnan'), ...
        100 * prctile(S.pro_f_lost(m), 90), median(S.pro_rho_ssc_bl3(m), 'omitnan'), median(S.syn_rho_ssc_bl3(m), 'omitnan'), median(S.pro_ssc_rsd(m), 'omitnan'));
end
end

function [md, sdu, fl] = lost(x, lt)
% mode (KDE), upper-side SD and fraction of a lognormal below the trigger lt (log10)
md = NaN; sdu = NaN; fl = NaN;
x = x(isfinite(x));
if numel(x) < 100 || ~isfinite(lt), return, end
md = bead_peak(x);
up = x(x >= md);
sdu = sqrt(mean((up - md) .^ 2)); % half-normal on the bright side
fl = normcdf((lt - md) / sdu);
end

function mk(x, y, m, lv, c)
scatter(x(m & lv), y(m & lv), 28, c(m & lv), 'o', 'filled', 'MarkerEdgeColor', 'k')
scatter(x(m & ~lv), y(m & ~lv), 34, c(m & ~lv), 'd', 'filled', 'MarkerEdgeColor', 'k')
colormap(gca, parula); clim(gca, [200 300])
end

function refl(s, o)
lt = log10(s.ssc_trig); b5 = log10(s.bead05_raw); b1 = log10(s.ssc_bead_raw);
if o == 'h'
    patch([1.5 6.2 6.2 1.5], [1.5 1.5 log10(100) log10(100)], [.5 .5 .5], 'FaceAlpha', .12, 'EdgeColor', 'none')
    if isfinite(lt), yline(lt, 'r--', 'LineWidth', 1.2); end
    yline(b5, 'b:', 'LineWidth', 1.2); yline(b1, 'b-.', 'LineWidth', 1)
else
    yl = ylim; patch([1.5 log10(100) log10(100) 1.5], [0 0 yl(2) yl(2)], [.5 .5 .5], 'FaceAlpha', .12, 'EdgeColor', 'none')
    if isfinite(lt), xline(lt, 'r--', 'LineWidth', 1.2); end
    xline(b5, 'b:', 'LineWidth', 1.2); xline(b1, 'b-.', 'LineWidth', 1)
end
end

function s = shortname(f)
s = regexprep(f, '^NESLTER_|_Group_day0|\.fcs$|_phyto_CHL_SSC', '');
end
