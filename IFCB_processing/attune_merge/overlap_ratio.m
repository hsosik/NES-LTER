function D = overlap_ratio(I, A, M, cfg)
% function D = overlap_ratio(I, A, M, cfg)
% Layer B diagnostic: pooled IFCB and Attune concentrations per fine bin over
% the matched underway samples, and their ratio (IFCB/Attune) with bootstrap
% confidence limits (resampling matched IFCB samples, so spatial and
% temporal variability is included, not only counting noise).
%
% IFCB: sum of cfg.overlap_ifcb_plus minus cfg.overlap_ifcb_minus groups.
% Attune: sum of classes cfg.overlap_attune_classes. Each IFCB sample is
% paired with the Attune files matched to it (M from match_samples); samples
% with no matched Attune file or no IFCB volume are left out. Pooled
% concentration = summed counts / summed volume; ratio of the two.
%
% D.edges, D.centers (geometric), D.dlog (log10 bin width), D.cruise
% D.sets(k): .name ('all' or 'IFCB<n>'), .n_samples, .ifcb_ml, .attune_ml,
%   .ifcb_n, .attune_n (counts per bin), .ifcb_conc, .attune_conc (per ml),
%   .extra_conc (Attune cfg.overlap_attune_extra classes, rows), .ratio,
%   .ratio_lo, .ratio_hi (2.5/97.5% bootstrap), and the same per summary
%   window in .win (edges cfg.overlap_windows)

if nargin < 4 || isempty(cfg), cfg = merge_config; end
e = I.edges(:)';
keep = e(1:end-1) >= cfg.overlap_range(1) & e(2:end) <= cfg.overlap_range(2);
D.edges = e([keep false] | [false keep]);
D.centers = sqrt(D.edges(1:end-1).*D.edges(2:end));
D.dlog = diff(log10(D.edges));
D.cruise = I.cruise;
D.ifcb_label = strjoin(cfg.overlap_ifcb_plus, ' + ');
if ~isempty(cfg.overlap_ifcb_minus), D.ifcb_label = [D.ifcb_label ' minus ' strjoin(cfg.overlap_ifcb_minus, ', ')]; end
D.attune_label = ['classes ' num2str(cfg.overlap_attune_classes)];
Gw = coarse_bin_matrix(D.edges, cfg.overlap_windows);
D.win_edges = cfg.overlap_windows;

% IFCB counts per matched sample
gi = @(n) find(strcmp(I.groups, n));
Ni = sparse(size(I.count{1}, 1), size(I.count{1}, 2));
for g = cfg.overlap_ifcb_plus, Ni = Ni + I.count{gi(g{1})}; end
for g = cfg.overlap_ifcb_minus, Ni = Ni - I.count{gi(g{1})}; end
rows = M.ifcb_rows;
Ni = full(Ni(rows, keep));
Vi = I.meta.ml_analyzed(rows);

% Attune counts summed over the files matched to each sample
ca = find(ismember(A.classes, cfg.overlap_attune_classes));
Na_f = sparse(size(A.count{1}, 1), size(A.count{1}, 2));
for c = ca, Na_f = Na_f + A.count{c}; end
Na_f = Na_f(:, keep);
cx = arrayfun(@(c) find(A.classes == c), cfg.overlap_attune_extra);
ns = numel(rows); nb = nnz(keep);
Na = zeros(ns, nb); Va = zeros(ns, 1); Nx = zeros(ns, nb, numel(cx));
for s = 1:ns
    r = M.attune_rows{s};
    if isempty(r), continue, end
    Na(s, :) = full(sum(Na_f(r, :), 1));
    Va(s) = sum(A.files.ml(r));
    for j = 1:numel(cx), Nx(s, :, j) = full(sum(A.count{cx(j)}(r, keep), 1)); end
end
ok = Va > 0 & Vi > 0 & ~isnan(Vi);

inst = I.meta.ifcb(rows);
u = unique(inst(ok))';
names = [{'all'} arrayfun(@(x) sprintf('IFCB%d', x), u, 'UniformOutput', false)];
sel = [{ok} arrayfun(@(x) ok & inst == x, u, 'UniformOutput', false)];
rng(1); % reproducible bootstrap
for k = 1:numel(names)
    q = find(sel{k});
    S.name = names{k};
    S.n_samples = numel(q);
    S.ifcb_ml = sum(Vi(q)); S.attune_ml = sum(Va(q));
    S.ifcb_n = sum(Ni(q, :), 1); S.attune_n = sum(Na(q, :), 1);
    S.ifcb_conc = S.ifcb_n/S.ifcb_ml; S.attune_conc = S.attune_n/S.attune_ml;
    S.extra_conc = squeeze(sum(Nx(q, :, :), 1))'/S.attune_ml;
    S.extra_classes = cfg.overlap_attune_extra;
    [S.ratio, S.ratio_lo, S.ratio_hi] = boot_ratio(Ni(q, :), Vi(q), Na(q, :), Va(q), cfg.overlap_nboot);
    W.ifcb_n = S.ifcb_n*Gw; W.attune_n = S.attune_n*Gw;
    [W.ratio, W.ratio_lo, W.ratio_hi] = boot_ratio(Ni(q, :)*Gw, Vi(q), Na(q, :)*Gw, Va(q), cfg.overlap_nboot);
    S.win = W;
    D.sets(k) = S;
end
end

function [r, lo, hi] = boot_ratio(Ni, Vi, Na, Va, nboot)
ns = size(Ni, 1);
r = (sum(Ni, 1)/sum(Vi))./(sum(Na, 1)/sum(Va));
if ns < 2, lo = nan(size(r)); hi = lo; return, end
Wb = zeros(nboot, ns); % multinomial draw counts
for b = 1:nboot, Wb(b, :) = accumarray(randi(ns, ns, 1), 1, [ns 1])'; end
rb = ((Wb*Ni)./(Wb*Vi))./((Wb*Na)./(Wb*Va));
rb(~isfinite(rb)) = NaN;
q = prctile(rb, [2.5 97.5], 1);
lo = q(1, :); hi = q(2, :);
lo(r == 0 | ~isfinite(r)) = NaN; hi(r == 0 | ~isfinite(r)) = NaN;
end
