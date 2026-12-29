function nrow = review_frame(fcsdat, fcshdr, cls, info, old, outfile, R, keep)
% function nrow = review_frame(fcsdat, fcshdr, cls, info, old, outfile, R, keep)
% Write one review image for a sample: a grid of cytogram panels drawn straight into
% pixels (no MATLAB figure), on the fixed axes of review_config. Abundant classes are
% 2D-histogram density images, as are flagged events (class 0, by flag); rare classes
% (crypto, Euk with Syn, Syn on particle, ...) are drawn as points on top, or as a strong
% density layer when a file has more than R.rare_pts_max of them.
%   default: one row, assign_class_v2 classes
%   R.compare_rows true and old given: three rows, old classes / v2 classes / disagreements
% Axes, labels and rule lines are not in the image: the viewer draws them over it.
% keep (optional): events to draw in the cytogram panels (default all); review_sample
% passes ~time-burst events for the page's "hide burst events" frame. The timing panel
% always shows the whole run.
% Returns the number of rows drawn.
%
% Nov 2026, classification review prototype

if nargin < 7 || isempty(R), R = review_config(); end
if nargin < 8 || isempty(keep), keep = true(size(fcsdat, 1), 1); end
F = info.features;
pn = {fcshdr.par.name};
j = find(strcmp(pn, 'FSC-W'), 1);
if isempty(j), F.FSCW = nan(height(F), 1); else, F.FSCW = log10(max(fcsdat(:, j), 1)); end
cls = double(cls(:));
eb = review_euk_line(F, cls);
F.dEuk = F.BL3 - (eb(1) + eb(2) * F.size); % chl relative to the Euk chl-size line (NaN without a fit)
% Pro-colour panels (chl:size, GL2:GL3, chl pulse shape): fill any feature an older attune_features lacks
if ~ismember('chlSSC', F.Properties.VariableNames), F.chlSSC = F.BL3 - F.size; end
if ~ismember('GL2GL3', F.Properties.VariableNames), F.GL2GL3 = F.GL2 - F.GL3; end
if ~ismember('BL3_AH', F.Properties.VariableNames), F.BL3_AH = nan(height(F), 1); end
F.BL2GL2 = F.BL2 - F.GL2; % Syn type excitation ratio (type views)
% crypto panel: BL2:GL3 against the classifier's PE estimate (GL2, from BL2 where GL2
% saturates: rule_ref.pe_est, the PE of the dim/bright split)
F.BL2GL3 = F.BL2 - F.GL3; F.PEest = F.GL2;
if isfield(info, 'rule_ref') && isfield(info.rule_ref, 'pe_est') && numel(info.rule_ref.pe_est) == height(F), F.PEest = info.rule_ref.pe_est(:); end
% SYBR-adjusted crypto positions (sybr_comp, classifier step 31; preserved runs): the classifier's
% crypto split uses BL2c = BL2 - 5.6 x BL1-H, and pe_est is already from BL2c where GL2
% saturates. Default: both axes adjusted. R.crypto_raw: both unadjusted (the page's
% "unadjusted BL2" toggle; the PE estimate's Syn scaling shifted by the Syn's own correction)
if isfield(info, 'sybr_comp') && info.sybr_comp && ismember('BL2c', F.Properties.VariableNames)
    if isfield(R, 'crypto_raw') && R.crypto_raw
        d = F.BL2 - F.BL2c; k = F.PEest ~= F.GL2 & isfinite(F.PEest);
        F.PEest(k) = F.PEest(k) + d(k) - median(d(cls == 2 & isfinite(d)), 'omitnan');
    else
        F.BL2GL3 = F.BL2c - F.GL3;
    end
end
st = zeros(size(cls)); if isfield(info, 'syn_type'), st = double(info.syn_type(:)); end
fl = zeros(size(cls)); if isfield(info, 'flag'), fl = double(info.flag(:)); end

nv = size(R.views, 1); W = R.px; g = R.gap;
% Syn type views: listed in R.type_views (older configs: the last view only)
if isfield(R, 'type_views'), tv = ismember(R.type_views(:)', {'diag' 'vbox'}); else, tv = (1:nv) == nv; end
if isfield(R, 'type_views'), tview = strcmp(R.type_views(:)', 'time'); else, tview = false(1, nv); end % timing panel
% class 12 panel (R.type_views 'c12'): no-PE events of classes 0, 1 and 12 only, class 0 only
% with BL3 (merged chl) at least R.c12_chl_above_floor above its floor (the class 12 candidate
% test; chl-free particles left out). No has_pe trace (older info): all classes 0, 1 and 12
if isfield(R, 'type_views'), c12v = strcmp(R.type_views(:)', 'c12'); else, c12v = false(1, nv); end
if any(c12v)
    nope = true(size(cls)); if isfield(info, 'trace') && isfield(info.trace, 'has_pe') && numel(info.trace.has_pe) == numel(cls), nope = ~info.trace.has_pe(:); end
    fl12 = -Inf; if isfield(info, 'floor') && isfield(info.floor, 'BL3') && isfield(R, 'c12_chl_above_floor'), fl12 = info.floor.BL3 + R.c12_chl_above_floor; end
    c12m = nope & (ismember(cls, [1 12]) | (cls == 0 & F.BL3 > fl12));
end
if isempty(old) || ~R.compare_rows, rows = {'v2'}; else, rows = {'old' 'v2' 'diff'}; end
nrow = numel(rows);
img = ones(nrow * W + (nrow - 1) * g, nv * W + (nv - 1) * g, 3);
if ~isempty(old)
    old = double(old(:)); old(~ismember(old, [0 R.codes])) = 0;
end
for r = 1:nrow
    for v = 1:nv
        lx = R.lim.(R.views{v, 1}); ly = R.lim.(R.views{v, 2});
        if tview(v) % timing panel: event rate against run time (same in every row)
            y0 = (r - 1) * (W + g); x0 = (v - 1) * (W + g);
            img(y0 + (1:W), x0 + (1:W), :) = timing(fcsdat, pn, cls, info, lx, ly, W, R);
            continue
        end
        if isfield(R, 'view_lim') && ~isempty(R.view_lim{v}), lx = R.view_lim{v}(1, :); ly = R.view_lim{v}(2, :); end
        [ix, ok] = binxy(F.(R.views{v, 1}), F.(R.views{v, 2}), lx, ly, W); ok = ok & keep(:);
        am = 0.3; % density opacity of a single event (dens default)
        if c12v(v) % class 12 panel: few events, so no edge piles (they set the density scale) and a strong single-event opacity
            xv = F.(R.views{v, 1}); yv = F.(R.views{v, 2});
            ok = ok & c12m & xv >= lx(1) & xv <= lx(2) & yv >= ly(1) & yv <= ly(2); am = 0.8;
        end
        P = ones(W, W, 3);
        switch rows{r}
            case {'old' 'v2'}
                if strcmp(rows{r}, 'old'), c = old; else, c = cls; end
                if strcmp(rows{r}, 'v2') && tv(v)
                    % Syn type view: all Syn-bearing events (Syn, Euk with Syn, Syn on
                    % particle, Syn clump; class_scheme) coloured by type, everything else light grey beneath
                    synb = ismember(c, R.syn_classes);
                    P = dens(P, ix, ok & ~synb, [.6 .6 .6], .45);
                    P = dens(P, ix, ok & synb & ~ismember(st, 1:size(R.syn_type_cols, 1)), R.syn_untyped_col, .9, .5);
                    [~, o] = sort(arrayfun(@(t) sum(synb & st == t), 1:size(R.syn_type_cols, 1)), 'descend');
                    for t = o, P = dens(P, ix, ok & synb & st == t, R.syn_type_cols(t, :), 1, .6); end
                    y0 = (r - 1) * (W + g); x0 = (v - 1) * (W + g);
                    img(y0 + (1:W), x0 + (1:W), :) = P;
                    continue
                end
                if strcmp(rows{r}, 'v2') && isfield(R, 'show_flags') && R.show_flags
                    % flagged events (class 0) as their own density layers
                    P = dens(P, ix, ok & c == 0 & fl == 0, R.col0, .55);
                    for t = 1:size(R.flag_cols, 1), P = dens(P, ix, ok & c == 0 & fl == t, R.flag_cols(t, :), .8); end
                else
                    if c12v(v) && sum(ok & c == 0) <= R.c12_pts_max, P = pts(P, ix, ok & c == 0, R.col0, 1, false)
                    elseif c12v(v), P = dens(P, ix, ok & c == 0, R.col0, .55); % many unassigned: a light density layer
                    else, P = dens(P, ix, ok & c == 0, R.col0, .55, am); end
                end
                ab = setdiff(R.codes, R.rare, 'stable');
                [~, o] = sort(arrayfun(@(k) sum(c == k), ab), 'descend');
                for k = ab(o)
                    if c12v(v) && sum(ok & c == k) <= R.c12_pts_max % class 12 panel: sparse, diffuse Euks as 3x3 points so they show in the FSC band
                        P = pts(P, ix, ok & c == k, R.cols(R.codes == k, :), 1, false);
                    else
                        P = dens(P, ix, ok & c == k, R.cols(R.codes == k, :), .9, am);
                    end
                end
                % rare classes on top, most numerous first so the rarest stay visible. A rare
                % class with more than R.rare_pts_max events in the file is drawn as a strong
                % density layer (one pixel per event), not squares, so it does not bury the
                % abundant clusters beneath it
                if isfield(R, 'rare_pts_max'), pmax = R.rare_pts_max; else, pmax = Inf; end
                nr = arrayfun(@(k) sum(c == k), R.rare);
                [~, o] = sort(nr, 'descend');
                for k = R.rare(o)
                    if nr(R.rare == k) > pmax
                        P = dens(P, ix, ok & c == k, R.cols(R.codes == k, :), .95, .6);
                    else
                        P = pts(P, ix, ok & c == k, R.cols(R.codes == k, :), R.rare_rad, R.rare_outline);
                    end
                end
            case 'diff'
                P = dens(P, ix, ok & ~(old == cls & old ~= 0), [.6 .6 .6], .35);
                P = dens(P, ix, ok & old == cls & old ~= 0, [.35 .35 .35], .6);
                d = {old == 0 & cls ~= 0, old ~= 0 & cls == 0, old ~= 0 & cls ~= 0 & old ~= cls};
                for t = 1:3, P = pts(P, ix, ok & d{t}, R.diff_cols(t, :), 1, false); end
        end
        y0 = (r - 1) * (W + g); x0 = (v - 1) * (W + g);
        img(y0 + (1:W), x0 + (1:W), :) = P;
    end
end
img = uint8(round(img * 255));
if strcmpi(R.format, 'jpg')
    imwrite(img, outfile, 'Quality', 90)
else
    % indexed colour (no dither) keeps PNGs small; densities need few distinct colours
    [X, map] = rgb2ind(img, R.ncolors, 'nodither');
    imwrite(X, map, outfile)
end
end

function [ix, ok] = binxy(x, y, lx, ly, W)
% pixel index (column-major, row 1 at top) of each event; values outside the axis
% range are clamped to the edge pixel
ok = isfinite(x) & isfinite(y);
c = 1 + floor((x - lx(1)) / diff(lx) * W); c = min(max(c, 1), W);
r = W - floor((y - ly(1)) / diff(ly) * W); r = min(max(r, 1), W);
ix = r + (c - 1) * W;
ix(~ok) = 1;
end

function P = dens(P, ix, m, col, amax, amin)
% composite one class as a density image: opacity rises with log count per pixel,
% from amin * amax for a single event to amax at the densest pixel
if ~any(m), return, end
if nargin < 6, amin = 0.3; end
W = size(P, 1);
n = accumarray(ix(m), 1, [W * W 1]);
a = zeros(W * W, 1); k = n > 0;
a(k) = amax * (amin + (1 - amin) * log1p(n(k)) / log1p(max(n)));
a = reshape(a, W, W);
for ch = 1:3
    P(:, :, ch) = P(:, :, ch) .* (1 - a) + col(ch) * a;
end
end

function P = pts(P, ix, m, col, rad, outline)
% stamp each event as a (2*rad+1)^2 square, with a dark one-pixel outline if asked
if ~any(m), return, end
W = size(P, 1);
[r, c] = ind2sub([W W], unique(ix(m)));
if outline, P = stamp(P, r, c, rad + 1, [.1 .1 .1]); end
P = stamp(P, r, c, rad, col);
end

function P = stamp(P, r, c, rad, col)
W = size(P, 1);
[dr, dc] = meshgrid(-rad:rad);
rr = min(max(r + dr(:)', 1), W); cc = min(max(c + dc(:)', 1), W);
k = rr(:) + (cc(:) - 1) * W;
for ch = 1:3, P(k + (ch - 1) * W * W) = col(ch); end
end

function P = timing(fcsdat, pn, cls, info, lx, ly, W, R)
% timing panel: events per time-burst bin (assign_class_v2 info.time_burst) relative to
% the median bin, log10, against run time as % of acquisition (from info.time_burst.t0:
% acquisition start for preserved runs, whose bins cover only the time gate; the first
% event for live runs). Bars: all events, grey, burst bins in R.burst_col, slow-flow bins in
% R.slow_col; lines: Euk, Syn,
% Pro and unassigned (burst events left out) per bin in their class colours
P = ones(W, W, 3);
tb = struct(); if isfield(info, 'time_burst'), tb = info.time_burst; end
jt = find(strcmp(pn, 'Time'), 1);
if isempty(jt), return, end
tt = double(fcsdat(:, jt));
if isfield(tb, 'edges') && numel(tb.edges) > 1
    be = tb.edges; t0 = be(1); if isfield(tb, 't0'), t0 = tb.t0; end
else
    be = linspace(min(tt), max(tt), 101); t0 = be(1); % pages built before the edges were saved
end
[hc, ~, bi] = histcounts(tt, be);
mh = median(hc); if ~(mh > 0), mh = max(1, mean(hc)); end
bb = []; if isfield(tb, 'bins'), bb = tb.bins(:)'; end
sb = []; if isfield(info, 'slow_flow') && isfield(info.slow_flow, 'bins'), sb = info.slow_flow.bins(:)'; end % slow-flow bins (assign_class_v2 sig.slow_flow), part of the burst bins
scol = [.85 .45 0]; if isfield(R, 'slow_col'), scol = R.slow_col; end
X = @(t) 1 + floor((100 * (t - t0) / max(eps, be(end) - t0) - lx(1)) / diff(lx) * W); % pixel column
Y = @(v) W - floor((v - ly(1)) / diff(ly) * W);                                     % pixel row
nb = numel(hc);
for i = 1:nb
    if hc(i) == 0, continue, end
    c1 = min(max(X(be(i)), 1), W); c2 = min(max(X(be(i + 1)) - 1, c1), W);
    r1 = min(max(Y(log10(hc(i) / mh)), 1), W);
    if ismember(i, sb), col = scol; elseif ismember(i, bb), col = R.burst_col; else, col = [.86 .86 .86]; end
    for ch = 1:3, P(r1:W, c1:c2, ch) = col(ch); end
end
% median line drawn by the viewer; class rates as lines through the bin centres
xc = arrayfun(@(i) (X(be(i)) + X(be(i + 1))) / 2, 1:nb);
ok = bi > 0;
burst = false(size(cls)); if isfield(info, 'trace') && isfield(info.trace, 'time_burst') && numel(info.trace.time_burst) == numel(cls), burst = info.trace.time_burst(:); end
cl = {cls == 0 & ~burst, R.col0 * .7; cls == 1, R.cols(R.codes == 1, :); cls == 2, R.cols(R.codes == 2, :); cls == 7, R.cols(R.codes == 7, :)};
for k = 1:size(cl, 1)
    m = cl{k, 1}(:) & ok;
    if ~any(m), continue, end
    n = accumarray(bi(m), 1, [nb 1])';
    y = nan(1, nb); y(n > 0) = log10(n(n > 0) / mh);
    for i = 1:nb - 1
        if ~isfinite(y(i)) || ~isfinite(y(i + 1)), continue, end
        P = seg(P, xc(i), Y(y(i)), xc(i + 1), Y(y(i + 1)), cl{k, 2});
    end
    if nb == 1 || all(~isfinite(y(2:end))), i = find(isfinite(y), 1); P = seg(P, xc(i) - 1, Y(y(i)), xc(i) + 1, Y(y(i)), cl{k, 2}); end
end
end

function P = seg(P, x1, y1, x2, y2, col)
% one-pixel line from (x1, y1) to (x2, y2), pixel columns and rows
W = size(P, 1);
n = max(1, ceil(max(abs(x2 - x1), abs(y2 - y1))));
c = round(linspace(x1, x2, n + 1)); r = round(linspace(y1, y2, n + 1));
k = c >= 1 & c <= W & r >= 1 & r <= W;
ix = r(k) + (c(k) - 1) * W;
for ch = 1:3, P(ix + (ch - 1) * W * W) = col(ch); end
end
