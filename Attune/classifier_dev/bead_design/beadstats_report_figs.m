function beadstats_report_figs()
% function beadstats_report_figs()
% Figures for BEADSTATS_HANDOFF.md, written to classifier_dev/reports/beadstats/:
%   offsets_timeline.png  FCB - PT offset per channel, 2019-2026, by PT bead lot
%   fall2024_pt_shift.png FCB alone, PT sensitivity and FCB - PT, Jul 2024 - Apr 2025
%   scatter_state.png     scatter index per performance test, early cruises
%   gl3_bead.png          6 vs 0.5 um bead for GL3
% Inputs: output/pt_logs/pt_log_checks.mat (pt_log_checks), output/gl3_bead/
% gl3cmp.mat and syngl3.mat (gl3_bead_compare, syn_gl3_compare).
%
% Dec 2026, bead stats (design/test)

dev = fileparts(fileparts(mfilename('fullpath')));
addpath(dev)
od = fullfile(dev, 'reports', 'beadstats');
if ~exist(od, 'dir'), mkdir(od), end
s = load(fullfile(dev, 'output', 'pt_logs', 'pt_log_checks.mat')); O = s.out.pairs; P = s.out.pt;
cfg = classifier_config();
% PT bead lots in time order, fixed colours (reference categorical slots 1-4) + markers
lots = ["1D74" "08AB" "2975" "7653"];
col = [37 125 224; 244 114 48; 0 184 148; 242 166 0] / 255;
mk = {'o' 's' '^' 'd'};
ink = [0.40 0.40 0.40]; mix = datetime(2024, 12, 11); lay = datetime(2019, 8, 19);

% ---- 1. offsets timeline ----
pan = {'o_BL3_1' 'BL3, 1 µm (chlorophyll)'; 'o_BL1_1' 'BL1, 1 µm'; 'o_GL4_05' 'GL4, 0.5 µm'; ...
    'o_GL3_05' 'GL3, 0.5 µm'; 'o_GL2_05' 'GL2, 0.5 µm (PE)'; 'o_BL2_05' 'BL2, 0.5 µm'; ...
    'o_SSC_1' 'SSC, 1 µm'; 'o_SSC_6' 'SSC, 6 µm'};
fig = figure('visible', 'off', 'position', [0 0 1400 950], 'color', 'w');
for k = 1:size(pan, 1)
    ax = subplot(4, 2, k); hold on
    y = O.(pan{k, 1}); m = median(y(O.layout == "current"), 'omitnan');
    for L = 1:numel(lots)
        w = O.lot == lots(L) & O.layout == "current";
        plot(O.time(w), y(w) - m, mk{L}, 'markersize', 3, 'color', col(L, :), 'markerfacecolor', col(L, :))
    end
    xline(mix, '--', 'color', ink); xline(datetime(2021, 1, 15), ':', 'color', ink)
    yline(0, '-', 'color', [0.85 0.85 0.85])
    ylim([-0.2 0.15]); xlim([datetime(2019, 8, 1) datetime(2026, 12, 31)])
    title(pan{k, 2}, 'fontweight', 'normal', 'fontsize', 9)
    if mod(k, 2) == 1, ylabel('offset − median (log_{10})'), end
    style(ax)
end
legend(subplot(4, 2, 1), [strcat("PT lot ", lots(2:4)) "fresh FCB working stock, 11 Dec 2024" "possible change, early 2021"], ...
    'location', 'northwest', 'fontsize', 7, 'box', 'off')
sgtitle({'FCB bead peak relative to the PT bead, each FCB run paired with the nearest session-last performance test (current filter layout)'; ...
    'Flat = both beads track the instrument alike. A shift within one PT lot = one bead, or how the instrument sees one bead relative to the other, changed'}, 'fontsize', 10)
exportgraphics(fig, fullfile(od, 'offsets_timeline.png'), 'resolution', 110), close(fig)

% ---- 2. fall 2024 ----
% Per FCB-PT pair: offset o = FCB alone f - PT sensitivity, so PT sensitivity = f - o
% on the same pairs. All within PT lot 7653 and the same FCB bead lots.
w0 = datetime(2024, 7, 1); w1 = datetime(2025, 4, 30); bl = datetime(2025, 2, 11);
r1 = datetime(2024, 10, 1); a0 = datetime(2025, 1, 1); % reference Jul-Sep 2024, after Jan-Apr 2025
fig = figure('visible', 'off', 'position', [0 0 1300 820], 'color', 'w');
pan = {'BL3_1' 'BL3 1 µm'; 'BL1_1' 'BL1 1 µm'; 'GL4_05' 'GL4 0.5 µm'; 'GL2_05' 'GL2 0.5 µm'};
row = {'FCB bead alone' col(2, :) 'o'; 'PT sensitivity' col(1, :) 's'; 'FCB − PT offset' col(4, :) 'd'};
w = O.time >= w0 & O.time <= w1 & O.layout == "current";
for k = 1:4
    f = O.(['f_' pan{k, 1}]); o = O.(['o_' pan{k, 1}]); val = {f, f - o, o};
    for r = 1:3
        ax = subplot(3, 4, 4 * (r - 1) + k); hold on
        y = val{r}; m = median(y(w & O.time < r1), 'omitnan'); st = median(y(w & O.time >= a0), 'omitnan') - m;
        plot(O.time(w), y(w) - m, row{r, 3}, 'markersize', 4, 'color', row{r, 2}, 'markerfacecolor', row{r, 2})
        xline(mix, '--', 'color', ink); xline(bl, ':', 'color', ink); yline(0, '-', 'color', [0.85 0.85 0.85]); ylim([-0.25 0.3])
        title(sprintf('%s, %s: %+.2f', row{r, 1}, pan{k, 2}, st), 'fontweight', 'normal', 'fontsize', 8)
        if k == 1, ylabel({row{r, 1}; '(log_{10}, rel. Jul-Sep 2024)'}), end
        style(ax)
    end
end
sgtitle({'Fall 2024, one PT lot (7653) and the same FCB bead lots throughout. Titles: Jan-Apr 2025 minus Jul-Sep 2024'; ...
    'FCB beads (voltage-normalized) rise ~0.06 on every channel; the PT reading rises more and unevenly, so the FCB − PT shift is on the PT side'; ...
    'Dashed: fresh FCB working stock, 11 Dec 2024.  Dotted: PT baseline and software 5.3 → 6.2, 11 Feb 2025'}, 'fontsize', 10)
exportgraphics(fig, fullfile(od, 'fall2024_pt_shift.png'), 'resolution', 110), close(fig)

% ---- 3. scatter state ----
cr = {'EN608' '2018-01-30' '2018-02-05' 'SSC'; 'AR28B' '2018-03-29' '2018-04-13' 'SSC'; 'AR29' '2018-04-16' '2018-04-29' 'SSC'; ...
    'EN617' '2018-07-20' '2018-07-25' 'SSC'; 'AR31A' '2018-10-20' '2018-10-23' 'SSC'; 'TN368 (cal)' '2019-07-05' '2019-07-20' 'SSC'; ...
    'EN627' '2019-02-02' '2019-02-06' 'none'; 'AR34B (cal)' '2019-04-14' '2019-04-25' 'none'; 'RB1904 (cal)' '2019-05-12' '2019-05-31' 'none'};
fig = figure('visible', 'off', 'position', [0 0 1200 450], 'color', 'w');
for g = 1:2
    ax = subplot(1, 2, g); hold on
    st = ["SSC" "none"]; sel = find(strcmp(cr(:, 4), st(g)));
    for j = 1:numel(sel)
        k = sel(j); w = P.time >= datetime(cr{k, 2}) - days(2) & P.time <= datetime(cr{k, 3}) + days(2);
        y = P.scatter(w); if g == 1, y = y(y < 0.5); else, y = y(y > 0.5); end % keep the cruise's OD2 state
        cal = contains(cr{k, 1}, 'cal'); c = col(1, :); if cal, c = [0.45 0.45 0.45]; end
        plot(j + 0.08 * randn(size(y)), y, 'o', 'markersize', 5, 'color', c, 'markerfacecolor', c)
        plot(j + [-0.3 0.3], median(y) * [1 1], '-', 'color', [0.1 0.1 0.1], 'linewidth', 2)
    end
    calv = median(P.scatter(P.time >= datetime(cr{sel(end), 2}) - days(2) & P.time <= datetime(cr{sel(end), 3}) + days(2) & (P.scatter > 0.5) == (g == 2)));
    if g == 1, calv = median(P.scatter(P.time >= datetime(2019, 7, 3) & P.time <= datetime(2019, 7, 22) & P.scatter < 0.5)); end
    yline(calv, ':', 'color', ink);
    set(gca, 'xtick', 1:numel(sel), 'xticklabel', cr(sel, 1)); xlim([0.4 numel(sel) + 0.6])
    if g == 1, title('OD2 on SSC: 2018 cruises vs TN368 calibration', 'fontweight', 'normal', 'fontsize', 9); ylabel({'scatter index (log_{10})'; 'SSC sensitivity relative to BL1–3'})
    else, title('No OD2: EN627 vs AR34B/RB1904 calibration', 'fontweight', 'normal', 'fontsize', 9), end
    style(ax)
end
sgtitle({'Scatter state from the performance tests (dots: tests during each cruise; bar: median; grey: calibration cruises; dotted: calibration level)'; ...
    'The 2018 OD2 cruises sit within ±0.05 of their calibration state; EN627 sits ~0.6 below its own'}, 'fontsize', 10)
exportgraphics(fig, fullfile(od, 'scatter_state.png'), 'resolution', 110), close(fig)

% ---- 4. GL3 bead ----
g = load(fullfile(dev, 'output', 'gl3_bead', 'gl3cmp.mat')); T = g.T(g.T.src == "FCB", :);
r = load(fullfile(dev, 'output', 'gl3_bead', 'syngl3.mat')); R = r.R;
fig = figure('visible', 'off', 'position', [0 0 1300 480], 'color', 'w');
ax = subplot(1, 2, 1); hold on
plot(1:height(T), T.diff, 'o', 'markersize', 5, 'color', col(1, :), 'markerfacecolor', col(1, :))
yline(0.138, ':', 'color', ink); set(gca, 'xtick', 1:height(T), 'xticklabel', T.cruise, 'xticklabelrotation', 90, 'fontsize', 7)
ylabel('6 µm − 0.5 µm GL3 peak (log_{10})'); xlim([0 height(T) + 1])
title({'6 vs 0.5 µm GL3 bead difference by cruise'; 'it varies 0.07–0.22, and used to leak into GL2:GL3 and BL2:GL3 (dotted: median 0.138 = fixed offset now)'}, 'fontweight', 'normal', 'fontsize', 9)
style(ax)
ax = subplot(1, 2, 2); hold on
gq = findgroups(R.cruise); cr6 = splitapply(@median, R.n6, gq); cr5 = splitapply(@median, R.n05, gq) + 0.138; mo = splitapply(@(x) mode(x), R.month, gq);
sumr = ismember(mo, 6:9);
x = [1 2];
for i = 1:numel(cr6)
    c = col(2, :); if ~sumr(i), c = col(1, :); end
    plot(x, [cr6(i) cr5(i)], '-', 'color', [c 0.35]); plot(x, [cr6(i) cr5(i)], 'o', 'color', c, 'markerfacecolor', c, 'markersize', 4)
end
set(gca, 'xtick', x, 'xticklabel', {'GL3 on 6 µm bead' 'GL3 on 0.5 µm bead (+0.138)'}); xlim([0.6 2.4])
ylabel('Syn GL2:GL3, bead-normalized (log_{10}), cruise median')
title({sprintf('Syn spectra by cruise (orange: Jun–Sep cruises, blue: other months)'); ...
    sprintf('between-cruise SD %.3f (6 µm) vs %.3f (0.5 µm); seasons separate with 0.5 µm', std(cr6), std(cr5))}, 'fontweight', 'normal', 'fontsize', 9)
style(ax)
exportgraphics(fig, fullfile(od, 'gl3_bead.png'), 'resolution', 110), close(fig)
fprintf('figures in %s\n', od)
end

function style(ax)
set(ax, 'box', 'off', 'tickdir', 'out', 'xcolor', [0.4 0.4 0.4], 'ycolor', [0.4 0.4 0.4], 'gridcolor', [0.9 0.9 0.9], 'gridalpha', 1)
grid(ax, 'on')
end
