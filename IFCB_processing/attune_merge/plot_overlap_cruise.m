function plot_overlap_cruise(D, file)
% function plot_overlap_cruise(D, file)
% One cruise from overlap_ratio: top, pooled size spectra (dN/dlog10 ESD,
% cells/ml); bottom, IFCB/Attune ratio with 95% bootstrap limits, all IFCB
% instruments pooled and each one separately. Old hand cutoffs as labelled
% vertical lines. Ratios are drawn only where both sides have >= 5 cells.

ink = hex('#191919'); ink2 = hex('#666666'); grid = hex('#e7e7e7');
c_ifcb = hex('#257de0'); c_att = hex('#f47230');
c_inst = {hex('#00b894') hex('#f2a600') hex('#ee7fac') hex('#6a4ce2')};
x = D.centers; S = D.sets(1);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 760 820]);
t = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(t); hold(ax1, 'on')
y = @(c) c./D.dlog;
h = plot(ax1, x, y(S.ifcb_conc), '-', 'Color', c_ifcb, 'LineWidth', 2);
h(2) = plot(ax1, x, y(S.attune_conc), '-', 'Color', c_att, 'LineWidth', 2);
st = {':' '--'}; lab = {};
for j = 1:size(S.extra_conc, 1)
    h(end+1) = plot(ax1, x, y(S.extra_conc(j, :)), st{min(j, 2)}, 'Color', ink2, 'LineWidth', 1); %#ok<AGROW>
    lab{end+1} = sprintf('Attune class %d (not in ratio)', S.extra_classes(j)); %#ok<AGROW>
end
style(ax1); set(ax1, 'YScale', 'log');
ylabel(ax1, 'dN/dlog_{10}ESD (cells mL^{-1})');
legend(ax1, h, [{['IFCB ' strrep(D.ifcb_label, '_', '\_')] ['Attune ' D.attune_label]} lab], ...
    'Location', 'southwest', 'Box', 'off', 'TextColor', ink2, 'FontSize', 8, 'AutoUpdate', 'off');
cutlines(ax1, D.legacy_cut, ink2, false);

ax2 = nexttile(t); hold(ax2, 'on')
yline(ax2, 1, '-', 'Color', hex('#c2c2c2'), 'LineWidth', 1);
ok = S.ifcb_n >= 5 & S.attune_n >= 5 & isfinite(S.ratio_lo);
fill_ci(ax2, x, S.ratio_lo, S.ratio_hi, ok, hex('#d6d6d6'));
r = S.ratio; r(~(S.ifcb_n >= 5 & S.attune_n >= 5)) = NaN;
hh = plot(ax2, x, r, '-', 'Color', ink, 'LineWidth', 2);
lab2 = {sprintf('all (%d samples)', S.n_samples)};
for k = 2:numel(D.sets)
    Sk = D.sets(k);
    rk = Sk.ratio; rk(~(Sk.ifcb_n >= 5 & Sk.attune_n >= 5)) = NaN;
    hh(end+1) = plot(ax2, x, rk, '-', 'Color', c_inst{min(k-1, 4)}, 'LineWidth', 1.25); %#ok<AGROW>
    lab2{end+1} = sprintf('%s (%d)', Sk.name, Sk.n_samples); %#ok<AGROW>
end
style(ax2); set(ax2, 'YScale', 'log'); ylim(ax2, [0.05 20]);
yticks(ax2, [0.1 0.2 0.5 1 2 5 10]);
ylabel(ax2, 'IFCB / Attune'); xlabel(ax2, 'ESD (\mum)');
legend(ax2, hh, lab2, 'Location', 'northwest', 'Box', 'off', 'TextColor', ink2, 'FontSize', 8, 'AutoUpdate', 'off');
cutlines(ax2, D.legacy_cut, ink2, true);
linkaxes([ax1 ax2], 'x'); xlim(ax1, [0.8 60]);

tg = D.classifier_tags; tg(tg == "") = "(none)"; tags = strjoin(cellstr(tg), ', ');
title(t, sprintf('%s   IFCB/Attune overlap   classifier %s%s', strrep(D.cruise, '_', '\_'), tags, iif_stale(D)), ...
    'FontSize', 11, 'Color', ink);
exportgraphics(fig, file, 'Resolution', 130);
close(fig);

    function style(ax)
        set(ax, 'XScale', 'log', 'Box', 'off', 'TickDir', 'out', 'XColor', ink2, 'YColor', ink2, ...
            'GridColor', grid, 'GridAlpha', 1, 'XGrid', 'on', 'YGrid', 'on', 'FontSize', 9, 'Layer', 'top');
        xticks(ax, [1 2 3 5 7 10 15 20 30 50]);
    end
end

function cutlines(ax, cut, c, labels)
if any(isnan(cut)), return, end
xline(ax, cut(1), '--', 'Color', c, 'LineWidth', 1);
xline(ax, cut(2), ':', 'Color', c, 'LineWidth', 1.25);
if labels
    yl = ylim(ax);
    text(ax, cut(1), yl(1)*1.15, sprintf(' old IFCB min %g', cut(1)), 'Color', c, 'FontSize', 8, 'VerticalAlignment', 'bottom');
    text(ax, cut(2), yl(1)*1.6, sprintf(' old Attune max %g', cut(2)), 'Color', c, 'FontSize', 8, 'VerticalAlignment', 'bottom');
end
end

function fill_ci(ax, x, lo, hi, ok, c)
% one polygon per run of contiguous bins with ok true
d = diff([0 ok(:)' 0]);
s0 = find(d == 1); s1 = find(d == -1) - 1;
for k = 1:numel(s0)
    i = s0(k):s1(k);
    fill(ax, [x(i) fliplr(x(i))], [lo(i) fliplr(hi(i))], c, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
end

function s = iif_stale(D)
s = '';
if isfield(D, 'stale') && D.stale, s = sprintf('   STALE (current %s)', D.current_tag); end
if isfield(D, 'old_pipeline') && D.old_pipeline, s = '   OLD PIPELINE (old class codes and calibration)'; end
end

function c = hex(h)
c = sscanf(h(2:end), '%2x')'/255;
end
