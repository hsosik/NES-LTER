function S = bac_scatter_plots(survey, reps)
% function S = bac_scatter_plots(survey, reps)
% Figures for the bacteria scatter study (Dec 2026) from bac_scatter_survey output.
% reps - file-name fragments of the runs for the event panels (default: a spread)
% Writes output/pro_scatter/bac_scatter_*.png and bac_scatter_files.csv
if nargin < 1 || isempty(survey), survey = 'bac_scatter_survey'; end
here = fileparts(mfilename('fullpath')); addpath(here, fullfile(here, '..'));
od = fullfile(here, 'output'); pd = fullfile(od, 'pro_scatter'); if ~exist(pd, 'dir'), mkdir(pd), end
L = load(fullfile(od, [survey '.mat'])); S = L.S; E = L.E;
S.bead05_raw = S.ssc_bead_raw / 10^0.84;
writetable(S, fullfile(pd, 'bac_scatter_files.csv'));
if nargin < 2 || isempty(reps)
    % lowest and highest headroom, one 220 V run if any, and the median run
    [~, o] = sort(S.bac_log_above_trig);
    o = o(isfinite(S.bac_log_above_trig(o)));
    pick = unique([o(1) o(2) o(round(end / 2)) o(end)]);
    v = find(S.hvSSC ~= 260, 1); if ~isempty(v), pick = unique([pick v]); end
    j = find(contains(S.file, 'EN720') & contains(S.file, 'C07N06'), 1); if ~isempty(j), pick = unique([pick j]); end
else
    pick = arrayfun(@(r) find(contains(S.file, r), 1), string(reps));
end
pick = pick(:)';
%% 1. event panels
f = figure('Visible', 'off', 'Position', [20 20 330 * numel(pick) 820], 'Color', 'w');
tl = tiledlayout(2, numel(pick), 'TileSpacing', 'compact', 'Padding', 'compact');
for c = 1:numel(pick)
    i = pick(c); e = E(E.fileno == i, :);
    ls = log10(max(e.SSCH, 1)); lb = log10(max(e.BL1H, 1));
    lna = e.bact_type == 1; hna = e.bact_type == 2; pro = e.class == 7; syn = e.class == 2;
    oth = ~(lna | hna | pro | syn);
    nexttile(c); hold on
    scatter(lb(oth), ls(oth), 2, [.75 .75 .75], 'filled')
    scatter(lb(lna), ls(lna), 2, [.2 .4 .9], 'filled', 'MarkerFaceAlpha', .25)
    scatter(lb(hna), ls(hna), 2, [.9 .5 .1], 'filled', 'MarkerFaceAlpha', .25)
    scatter(lb(pro), ls(pro), 3, [.85 .1 .1], 'filled', 'MarkerFaceAlpha', .5)
    scatter(lb(syn), ls(syn), 3, [.2 .6 .2], 'filled', 'MarkerFaceAlpha', .5)
    refl(S(i, :), 'h', [1.5 6.2])
    xlabel('BL1-H (SYBR), log10 raw'); if c == 1, ylabel('SSC-H, log10 raw'); end
    xlim([1.5 6.2]); ylim([1.5 6]); grid on
    title(sprintf('%s %s\nSSC %gV, trig %s %g/%s %g', S.cruise(i), regexprep(S.file(i), '^.*_(C\d+N\d+).*$', '$1'), S.hvSSC(i), ...
        S.trigger(i), S.trigger_level(i), S.trigger2(i), S.trigger2_level(i)), 'FontSize', 7, 'Interpreter', 'none')
    text(0.02, 0.98, sprintf('depth %.0f m, bacteria %d\n\\rho(SSC,SYBR) LNA %.2f HNA %.2f', S.depth(i), S.bac_n(i), S.lna_rho_ssc_bl1(i), S.hna_rho_ssc_bl1(i)), ...
        'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 6.5)
    nexttile(c + numel(pick)); hold on
    ed = 1.5:0.04:5.5; x = ed(1:end-1) + 0.02;
    plot(x, histcounts(ls(lna), ed) / max(1, sum(lna)), 'Color', [.2 .4 .9], 'LineWidth', 1.4)
    plot(x, histcounts(ls(hna), ed) / max(1, sum(hna)), 'Color', [.9 .5 .1], 'LineWidth', 1.4)
    plot(x, histcounts(ls(pro), ed) / max(1, sum(pro)), 'Color', [.85 .1 .1], 'LineWidth', 1)
    refl(S(i, :), 'v', [1.5 5.5])
    xlim([1.5 5.5]); grid on; xlabel('SSC-H, log10 raw'); if c == 1, ylabel('fraction of group per bin'); end
    text(0.98, 0.98, sprintf('bacteria median %.2f log above trigger\nest. lost below trigger %.1f%%', S.bac_log_above_trig(i), 100 * S.bac_f_lost(i)), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6.5)
end
title(tl, {'Bacteria scatter in SYBR runs, raw counts. Blue: LNA; orange: HNA; red: Pro; green: Syn; grey: other', ...
    'Dashed red: SSC trigger. Dotted blue: 0.5 um bead. Dash-dot blue: 1 um bead. Grey band: no-pulse SSC-H (0 or <100 raw)'}, 'FontSize', 9)
exportgraphics(f, fullfile(pd, 'bac_scatter_representative.png'), 'Resolution', 150); close(f)
%% 2. survey
m = S.bac_n >= 500;
td = datetime(S.trun, 'ConvertFrom', 'datenum');
f = figure('Visible', 'off', 'Position', [20 20 1700 900], 'Color', 'w');
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; hold on
mk(td, S.bac_log_above_trig, m, S.hvSSC); yline(0, 'r--', 'SSC trigger'); xticks(datetime(year(min(td)):year(max(td)) + 1, 1, 1)); xtickformat('yyyy'); xlabel('run date')
ylabel('bacteria median SSC above the SSC trigger (log10)'); ylim([-0.1 1.6]); grid on; title('(a) headroom above the SSC trigger')
nexttile; hold on
mk(S.bac_log_above_trig, 100 * S.bac_f_lost, m, S.hvSSC); grid on
xlabel('bacteria median SSC above trigger (log10)'); ylabel('estimated % of bacteria below the SSC trigger'); title('(b) truncation')
nexttile; hold on
mk(S.lna_rho_ssc_bl1, S.hna_rho_ssc_bl1, m, S.hvSSC)
patch([0.4 0.75 0.75 0.4], [0.4 0.4 0.75 0.75], [0.3 0.4 1], 'FaceAlpha', 0.08, 'EdgeColor', 'none')
plot([-0.2 1], [-0.2 1], 'k:'); xlim([-0.2 1]); ylim([-0.2 1]); grid on
xlabel('LNA \rho(SSC, SYBR)'); ylabel('HNA \rho(SSC, SYBR)'); title({'(c) \rho(SSC, SYBR) within LNA and HNA: not a test', 'slanted LNA/HNA cut; identical 1 um beads give 0.4-0.7 (box)'})
nexttile; hold on
mk(S.bac_log_above_trig, S.bac_ssc_rsd, m, S.hvSSC); yline(0.06, 'b:', '0.5 um bead spread'); grid on
xlabel('bacteria median SSC above trigger (log10)'); ylabel('bacteria SSC robust SD (log10)'); title('(d) SSC spread')
nexttile; hold on
mk(S.bac_log_above_bead1, -S.depth, m, S.hvSSC); grid on
xlabel('bacteria median size (log10 SSC / 1 um bead)'); ylabel('depth (m, negative)'); title('(e) bacteria size vs depth')
nexttile; hold on
mk(S.bac_log_above_bead1, S.pro_log_above_bead1, m & S.pro_n >= 100, S.hvSSC)
plot([-2.6 -1], [-2.6 -1], 'k:'); grid on
xlabel('bacteria median size'); ylabel('Pro median size (same SYBR run)'); title('(f) Pro vs bacteria size in the same run')
exportgraphics(f, fullfile(pd, 'bac_scatter_survey.png'), 'Resolution', 150); close(f)
%% console
fprintf('%d runs with >=500 bacteria\n', sum(m));
fprintf('headroom median %.2f (min %.2f), lost median %.4f (max %.3f)\n', median(S.bac_log_above_trig(m)), min(S.bac_log_above_trig(m)), median(S.bac_f_lost(m)), max(S.bac_f_lost(m)));
fprintf('rho(SSC,SYBR) all %.2f, LNA %.2f, HNA %.2f, hand %.2f; rho(SSC,FSC) %.2f\n', median(S.bac_rho_ssc_bl1(m), 'omitnan'), median(S.lna_rho_ssc_bl1(m), 'omitnan'), ...
    median(S.hna_rho_ssc_bl1(m), 'omitnan'), median(S.hand_rho_ssc_bl1(m), 'omitnan'), median(S.bac_rho_ssc_fsc(m), 'omitnan'));
fprintf('SSC rsd bacteria %.2f LNA %.2f HNA %.2f; size bacteria %.2f (p5 %.2f p95 %.2f); trigger in bead units %s\n', median(S.bac_ssc_rsd(m)), median(S.lna_ssc_rsd(m), 'omitnan'), ...
    median(S.hna_ssc_rsd(m), 'omitnan'), median(S.bac_log_above_bead1(m)), prctile(S.bac_log_above_bead1(m), 5), prctile(S.bac_log_above_bead1(m), 95), mat2str(unique(round(S.trig_bead(m), 2))'));
disp(groupsummary(S(m, :), {'hvSSC' 'ssc_trig' 'widththreshold'}, 'median', {'bac_log_above_trig' 'bac_f_lost' 'trig_bead' 'bac_ssc_p50' 'bac_f_sscw0'}))
end

function mk(x, y, m, c)
scatter(x(m), y(m), 30, c(m), 'filled', 'MarkerEdgeColor', 'k'); colormap(gca, parula); clim(gca, [200 300])
end

function refl(s, o, lim)
lt = log10(s.ssc_trig); b5 = log10(s.bead05_raw); b1 = log10(s.ssc_bead_raw);
if o == 'h'
    patch([lim(1) lim(2) lim(2) lim(1)], [1.5 1.5 2 2], [.5 .5 .5], 'FaceAlpha', .12, 'EdgeColor', 'none')
    if isfinite(lt), yline(lt, 'r--', 'LineWidth', 1.2); end
    yline(b5, 'b:', 'LineWidth', 1.2); yline(b1, 'b-.', 'LineWidth', 1)
else
    yl = ylim; patch([lim(1) 2 2 lim(1)], [0 0 yl(2) yl(2)], [.5 .5 .5], 'FaceAlpha', .12, 'EdgeColor', 'none')
    if isfinite(lt), xline(lt, 'r--', 'LineWidth', 1.2); end
    xline(b5, 'b:', 'LineWidth', 1.2); xline(b1, 'b-.', 'LineWidth', 1)
end
end
