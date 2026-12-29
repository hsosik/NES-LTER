function [b, B, ball, Sp] = density_basins(x, y, p)
% function [b, B, ball, Sp] = density_basins(x, y, p)
% density basins of the points (x, y) (Dec 2026, no-PE rules prototype): a 2D histogram
% on a p.grid lattice smoothed with a Gaussian of SD p.bw; each cell climbs to its
% highest neighbour until it reaches a peak, so every cell belongs to one peak's basin.
% Basins whose saddle with a neighbour is at least p.merge x the lower peak are merged
% into the higher (shallow valleys are not separate clusters). b: basin of each point
% (0 where the density is below p.floor x its basin's peak; ball: basin of every point);
% B: peak x, y, density, n; Sp: highest saddle between each pair of final basins (0 where they
% do not touch). Moved out of assign_class_v2 (Dec 2026) so the preserved wrapper can use it too
g = p.grid; bw = p.bw; pad = 3 * bw + g;
xe = floor((min(x) - pad) / g) * g:g:ceil((max(x) + pad) / g) * g;
ye = floor((min(y) - pad) / g) * g:g:ceil((max(y) + pad) / g) * g;
H = histcounts2(x, y, xe, ye);
r = ceil(3 * bw / g); k1 = exp(-0.5 * ((-r:r) * g / bw) .^ 2); k1 = k1 / sum(k1);
f = conv2(k1, k1, H, 'same');
[nx, ny] = size(f);
fp = -Inf(nx + 2, ny + 2); fp(2:end - 1, 2:end - 1) = f;
[I, J] = ndgrid(1:nx, 1:ny);
best = f; par = sub2ind([nx ny], I, J);
for di = -1:1
    for dj = -1:1
        if di == 0 && dj == 0, continue, end
        v = fp((2:nx + 1) + di, (2:ny + 1) + dj);
        up = v > best;
        best(up) = v(up);
        ii = min(max(I + di, 1), nx); jj = min(max(J + dj, 1), ny);
        q = sub2ind([nx ny], ii, jj); par(up) = q(up);
    end
end
par = par(:);
while true
    p2 = par(par);
    if isequal(p2, par), break, end
    par = p2;
end
lab = par; %root cell of each cell
% saddles between adjacent basins (4-neighbours)
L = reshape(lab, nx, ny);
pairs = zeros(0, 3);
for d = 1:2
    if d == 1, a = L(1:end - 1, :); c = L(2:end, :); fa = f(1:end - 1, :); fc = f(2:end, :);
    else, a = L(:, 1:end - 1); c = L(:, 2:end); fa = f(:, 1:end - 1); fc = f(:, 2:end); end
    dd = a ~= c;
    pairs = [pairs; double(a(dd)) double(c(dd)) min(fa(dd), fc(dd))]; %#ok<AGROW>
end
root = unique(lab);
rmap = containers.Map('KeyType', 'double', 'ValueType', 'double');
for i = 1:numel(root), rmap(root(i)) = root(i); end
if ~isempty(pairs)
    lohi = sort(pairs(:, 1:2), 2);
    [u, ~, ic] = unique(lohi, 'rows');
    sad = accumarray(ic, pairs(:, 3), [], @max);
    [sad, o] = sort(sad, 'descend'); u = u(o, :);
    for i = 1:size(u, 1)
        ra = findroot(rmap, u(i, 1)); rb = findroot(rmap, u(i, 2));
        if ra == rb, continue, end
        if sad(i) >= p.merge * min(f(ra), f(rb))
            if f(ra) >= f(rb), rmap(rb) = ra; else, rmap(ra) = rb; end
        end
    end
end
fin = zeros(size(lab));
for i = 1:numel(root), fin(lab == root(i)) = findroot(rmap, root(i)); end
pk = unique(fin);
ix = discretize(x, xe); iy = discretize(y, ye);
cix = sub2ind([nx ny], ix, iy);
pb = fin(cix);
[~, b] = ismember(pb, pk); ball = b;
below = f(cix) < p.floor * f(pk(b));
b(below) = 0;
[pki, pkj] = ind2sub([nx ny], pk);
xc = (xe(1:end - 1) + xe(2:end)) / 2; yc = (ye(1:end - 1) + ye(2:end)) / 2;
B = table(xc(pki(:))', yc(pkj(:))', f(pk(:)), accumarray(b(b > 0), 1, [numel(pk) 1]), 'VariableNames', {'x' 'y' 'f' 'n'});
% sad: each final basin's highest saddle with any other final basin (0 if none), so
% sad / f says how clearly the basin stands apart (nope.pro_max_saddle_chl_runs)
B.sad = zeros(height(B), 1); Sp = zeros(height(B));
if ~isempty(pairs)
    [~, pa] = ismember(fin(pairs(:, 1)), pk); [~, pc_] = ismember(fin(pairs(:, 2)), pk);
    dd = pa ~= pc_ & pa > 0 & pc_ > 0;
    if any(dd)
        B.sad = max(accumarray(pa(dd), pairs(dd, 3), [numel(pk) 1], @max), accumarray(pc_(dd), pairs(dd, 3), [numel(pk) 1], @max));
        Sp = accumarray([pa(dd) pc_(dd); pc_(dd) pa(dd)], [pairs(dd, 3); pairs(dd, 3)], [numel(pk) numel(pk)], @max);
    end
end
end

function r = findroot(m, k)
r = m(k);
while r ~= k
    k = r; r = m(k);
end
end
