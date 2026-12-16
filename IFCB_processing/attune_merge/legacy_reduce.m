function L = legacy_reduce(I, A, M, binedges)
% function L = legacy_reduce(I, A, M, binedges)
% Rebuild the variables of the old *_IFCB_Attune_merge_sum_v2.mat files
% (IFCB_Attune_size_merge_group.m) from Layer A spectra, for checking the new
% code against the old. M from match_samples(I, A, cfg, 'legacy').
% Old rules: Syn = class 2; Euk = classes [1 3 4]; Pro = class 7 only in files
% run with Pro settings (Pro_count not NaN), all Pro counts in bin 1, Pro
% carbon 50 fg per cell, volume and surface area summed into bin 1; Attune
% files count only with a class file that has beadSSCmean; attuneml and
% attunemlPro are the summed volumes of the files counted.

if nargin < 4, binedges = [0 2 4 6 8 10 12 14 16 18 20 30 40 50 100 inf]; end
G = coarse_bin_matrix(I.edges, binedges);
nbins = numel(binedges) - 1;
ns = numel(M.ifcb_rows);

cases = {'protist_tricho' 'Detritus' 'Diatom_noDetritus' 'Dinoflagellate' 'Ciliate' 'NanoFlagCocco'};
q = {'count' 'carbon_pg' 'biovol_um3' 'sa_um2'};
qn = {'ifcbHcount' 'ifcbHcarbon' 'ifcbHvol' 'ifcbHsa'};
for c = 1:numel(cases)
    gi = find(strcmp(I.groups, cases{c}));
    for k = 1:4
        L.(qn{k}).(cases{c}) = full(I.(q{k}){gi}(M.ifcb_rows, :)*G);
    end
end
L.ifcbHmeta = I.meta(M.ifcb_rows, :);

ci = @(code) find(A.classes == code);
qa = {'attuneHcount' 'attuneHcarbon' 'attuneHvol' 'attuneHsa'};
for k = 1:4
    L.(qa{k}).Syn = zeros(ns, nbins); L.(qa{k}).Euk = zeros(ns, nbins); L.(qa{k}).Pro = zeros(ns, nbins);
end
L.attuneml = nan(1, ns); L.attunemlPro = nan(1, ns);
F = A.files;
for s = 1:ns
    r = M.attune_rows{s};
    r = r(F.class_file(r) & F.bead_ok(r));
    rp = r(F.pro_settings(r));
    L.attuneml(s) = sum(F.ml(r));
    L.attunemlPro(s) = sum(F.ml(rp));
    for k = 1:4
        L.(qa{k}).Syn(s, :) = full(sum(A.(q{k}){ci(2)}(r, :), 1)*G);
        e = A.(q{k}){ci(1)}(r, :) + A.(q{k}){ci(3)}(r, :) + A.(q{k}){ci(4)}(r, :);
        L.(qa{k}).Euk(s, :) = full(sum(e, 1)*G);
    end
    npro = full(sum(A.count{ci(7)}(rp, :), 'all'));
    L.attuneHcount.Pro(s, 1) = npro;
    L.attuneHcarbon.Pro(s, 1) = npro*50/1000;
    L.attuneHvol.Pro(s, 1) = full(sum(A.biovol_um3{ci(7)}(rp, :), 'all'));
    L.attuneHsa.Pro(s, 1) = full(sum(A.sa_um2{ci(7)}(rp, :), 'all'));
end
L.binedges = binedges;
end
