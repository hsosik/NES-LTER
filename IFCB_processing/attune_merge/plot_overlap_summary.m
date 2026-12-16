function plot_overlap_summary(Dall, outdir)
% function plot_overlap_summary(Dall, outdir)
% All cruises from run_overlap_diagnostics, one entry per cruise and IFCB
% instrument (overlap_entries; sorted by IFCB, then date):
%   overlap_ratio_grid.png    IFCB/Attune vs ESD, one small panel per entry
%   overlap_ratio_windows.png ratio per size window (rows: entries), log2
%                             colour scale, old hand cutoffs marked
%   overlap_ratio_by_ifcb.png one panel per IFCB, every cruise's ratio curve
%                             overlaid: is the low end the same cruise to
%                             cruise for one instrument?

ink = hex('#191919'); ink2 = hex('#666666'); red = hex('#b42c2d');
E = overlap_entries(Dall);
n = numel(E);
if n == 0, return, end
tag = E(1).current_tag;
okc = @(S) S.ifcb_n >= 5 & S.attune_n >= 5;

% --- grid
nc = ceil(sqrt(n*1.4)); nr = ceil(n/nc);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 230*nc 170*nr]);
t = tiledlayout(fig, nr, nc, 'TileSpacing', 'tight', 'Padding', 'compact');
for k = 1:n
    e = E(k); S = e.S; x = e.centers;
    ax = nexttile(t); hold(ax, 'on')
    yline(ax, 1, '-', 'Color', hex('#c2c2c2'));
    ok = okc(S);
    lo = S.ratio_lo; hi = S.ratio_hi; r = S.ratio;
    d = diff([0 (ok & isfinite(lo)) 0]); s0 = find(d == 1); s1 = find(d == -1) - 1;
    for j = 1:numel(s0)
        i = s0(j):s1(j);
        fill(ax, [x(i) fliplr(x(i))], [lo(i) fliplr(hi(i))], hex('#d6d6d6'), 'EdgeColor', 'none');
    end
    r(~ok) = NaN;
    plot(ax, x, r, '-', 'Color', ink, 'LineWidth', 1.5);
    if all(~isnan(e.legacy_cut))
        xline(ax, e.legacy_cut(1), '--', 'Color', hex('#257de0'), 'LineWidth', 1);
        xline(ax, e.legacy_cut(2), ':', 'Color', hex('#f47230'), 'LineWidth', 1.5);
    end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, ...
        'XColor', ink2, 'YColor', ink2, 'Layer', 'top');
    xlim(ax, [1 50]); ylim(ax, [0.05 20]);
    xticks(ax, [1 2 5 10 20 50]); yticks(ax, [0.1 1 10]);
    lab = sprintf('IFCB%d %s (%d)', e.ifcb, e.id, S.n_samples);
    if e.stale
        st = 'STALE'; if e.old_pipeline, st = 'OLD PIPELINE'; end
        title(ax, [lab ' ' st], 'FontSize', 8, 'FontWeight', 'normal', 'Color', red);
        set(ax, 'Color', hex('#f4f4f4'));
    else
        title(ax, lab, 'FontSize', 8, 'FontWeight', 'normal', 'Color', ink);
    end
end
xlabel(t, 'ESD (\mum)', 'Color', ink2); ylabel(t, 'IFCB / Attune', 'Color', ink2);
title(t, {sprintf('IFCB (%s) / Attune (%s) per IFCB instrument, pooled over matched underway samples, 95%% bootstrap band', ...
    strrep(E(1).ifcb_label, '_', '\_'), E(1).attune_label), ...
    sprintf('old cutoffs (per cruise, not per IFCB): blue dashed = IFCB min, orange dotted = Attune max.   STALE (gray panel) = class files not all made with classifier %s; OLD PIPELINE = old class codes and calibration', tag)}, ...
    'FontSize', 10, 'Color', ink);
exportgraphics(fig, fullfile(outdir, 'overlap_ratio_grid.png'), 'Resolution', 110);
close(fig);

% --- windows heat map
we = E(1).win_edges; nw = numel(we) - 1;
R = nan(n, nw); NA = zeros(n, nw); names = cell(n, 1); cut = nan(n, 2);
for k = 1:n
    W = E(k).S.win;
    R(k, :) = W.ratio; NA(k, :) = min(W.attune_n, W.ifcb_n);
    names{k} = sprintf('%s (%d)', E(k).label, E(k).S.n_samples);
    if E(k).old_pipeline, names{k} = ['\color[rgb]{0.71 0.17 0.18}' names{k} ' old pipeline'];
    elseif E(k).stale, names{k} = ['\color[rgb]{0.71 0.17 0.18}' names{k} ' stale']; end
    cut(k, :) = E(k).legacy_cut;
end
L = log2(R); L(~isfinite(L)) = NaN;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 880 160 + 17*n]);
ax = axes(fig); hold(ax, 'on')
im = imagesc(ax, 1:nw, 1:n, L, [-3 3]);
set(im, 'AlphaData', ~isnan(L));
colormap(ax, diverging());
for k = 1:n
    for w = 1:nw
        if isnan(R(k, w)), continue, end
        s = sprintf('%.2g', R(k, w));
        if NA(k, w) < 50, s = [s '*']; end %#ok<AGROW>
        tc = ink; if abs(L(k, w)) > 2, tc = [1 1 1]; end
        text(ax, w, k, s, 'HorizontalAlignment', 'center', 'FontSize', 7, 'Color', tc);
    end
    % old cutoffs at window boundaries: boundary b sits at x = b - 0.5 for edge we(b)
    if all(~isnan(cut(k, :)))
        b1 = find(we == cut(k, 1)); b2 = find(we == cut(k, 2));
        if ~isempty(b1), plot(ax, [b1 b1] - 0.5, k + [-0.45 0.45], '-', 'Color', hex('#1757ac'), 'LineWidth', 2.5); end
        if ~isempty(b2), plot(ax, [b2 b2] - 0.5, k + [-0.45 0.45], '-', 'Color', red, 'LineWidth', 2.5); end
    end
end
% separators between instruments
b = find(diff([E.ifcb])) + 0.5;
for j = 1:numel(b), plot(ax, [0.5 nw + 0.5], [b(j) b(j)], '-', 'Color', ink, 'LineWidth', 1.5); end
set(ax, 'YDir', 'reverse', 'YTick', 1:n, 'YTickLabel', names, 'XTick', 1:nw, ...
    'XTickLabel', arrayfun(@(a, b) sprintf('%g-%g', a, b), we(1:end-1), we(2:end), 'UniformOutput', false), ...
    'TickLength', [0 0], 'FontSize', 8, 'TickLabelInterpreter', 'tex', 'XColor', ink2, 'YColor', ink2, 'XAxisLocation', 'top');
xlim(ax, [0.5 nw + 0.5]); ylim(ax, [0.5 n + 0.5]);
cb = colorbar(ax); cb.Ticks = -3:3; cb.TickLabels = {'1/8' '1/4' '1/2' '1' '2' '4' '8'};
cb.Label.String = 'IFCB / Attune'; cb.Color = ink2;
xlabel(ax, 'ESD window (\mum)');
title(ax, {'IFCB/Attune per size window, per IFCB instrument (sample count in brackets; * fewer than 50 cells on one side)', ...
    'old cutoffs (per cruise): blue bar = IFCB min (IFCB used to the right), red bar = Attune max (Attune used to the left)', ...
    sprintf('red names: stale class files (not all classifier %s)', tag)}, ...
    'FontSize', 9, 'Color', ink, 'FontWeight', 'normal');
exportgraphics(fig, fullfile(outdir, 'overlap_ratio_windows.png'), 'Resolution', 130);
close(fig);

% --- low end by instrument
u = unique([E.ifcb]); nu = numel(u);
nc = min(nu, 3); nr = ceil(nu/nc);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 420*nc 330*nr]);
t = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
for j = 1:nu
    ax = nexttile(t); hold(ax, 'on')
    yline(ax, 1, '-', 'Color', hex('#c2c2c2')); yline(ax, 0.5, ':', 'Color', hex('#c2c2c2'));
    q = find([E.ifcb] == u(j));
    q = [q([E(q).stale]) q(~[E(q).stale])]; % current cruises drawn last, on top
    ncur = 0; nst = 0;
    for k = q
        S = E(k).S; r = S.ratio; r(~okc(S)) = NaN;
        if E(k).stale
            plot(ax, E(k).centers, r, '-', 'Color', hex('#bdbdbd'), 'LineWidth', 0.75); nst = nst + 1;
        else
            plot(ax, E(k).centers, r, '-', 'Color', hex('#257de0'), 'LineWidth', 1.5); ncur = ncur + 1;
            [~, i] = max(r .* (E(k).centers <= 8)); % label each current curve near its low-end peak
            if ~isnan(r(i)), text(ax, E(k).centers(i), r(i), [' ' E(k).id], 'FontSize', 7, 'Color', ink2, 'VerticalAlignment', 'bottom'); end
        end
    end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'Box', 'off', 'TickDir', 'out', 'FontSize', 8, ...
        'XColor', ink2, 'YColor', ink2, 'Layer', 'top');
    xlim(ax, [1.5 20]); ylim(ax, [0.005 10]);
    xticks(ax, [2 3 4 5 7 10 15 20]); yticks(ax, [0.01 0.1 0.5 1 2 10]);
    title(ax, sprintf('IFCB%d: %d current (blue), %d stale (gray)', u(j), ncur, nst), ...
        'FontSize', 9, 'FontWeight', 'normal', 'Color', ink);
end
xlabel(t, 'ESD (\mum)', 'Color', ink2); ylabel(t, 'IFCB / Attune', 'Color', ink2);
title(t, sprintf('Low end of the overlap by IFCB instrument (current = classifier %s)', tag), 'FontSize', 10, 'Color', ink);
exportgraphics(fig, fullfile(outdir, 'overlap_ratio_by_ifcb.png'), 'Resolution', 120);
close(fig);
end

function m = diverging()
% blue <-> neutral gray <-> red, equal steps per arm
b = hex('#1757ac'); g = hex('#efefef'); r = hex('#b42c2d');
s = linspace(0, 1, 128)';
m = [b + s.*(g - b); g + s(2:end).*(r - g)];
end

function c = hex(h)
c = sscanf(h(2:end), '%2x')'/255;
end
