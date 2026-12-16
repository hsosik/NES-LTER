function R = check_legacy_merge(cruises, ref_dir, cfg)
% function R = check_legacy_merge(cruises, ref_dir, cfg)
% Compare legacy_reduce output (from the saved Layer A fine spectra) with
% *_IFCB_Attune_merge_sum_v2.mat files in ref_dir made by the old
% IFCB_Attune_size_merge_group.m. For an exact check the reference must come
% from the same inputs (same class files and IFCB summaries); against older
% reference files the IFCB side should still match and the Attune side shows
% what changed since. Returns a table: cruise, variable, field, size match,
% max abs difference, max relative difference (to the reference's max).

if nargin < 3, cfg = merge_config; end
cruises = cellstr(cruises);
R = table;
for k = 1:numel(cruises)
    info = attune_cruise_info(cruises{k}, cfg);
    fa = fullfile(cfg.out_root, 'fine', [info.name '_attune_fine.mat']);
    fi = fullfile(cfg.out_root, 'fine', [info.name '_ifcb_fine.mat']);
    S = load(fa, 'A'); A = S.A; S = load(fi, 'I'); I = S.I;
    M = match_samples(I, A, cfg, 'legacy');
    ref = load(fullfile(ref_dir, [info.name '_IFCB_Attune_merge_sum_v2.mat']));
    L = legacy_reduce(I, A, M, ref.binedges);
    R = [R; one_row(info.name, 'pid', '', isequal(cellstr(L.ifcbHmeta.pid), cellstr(ref.ifcbHmeta.pid)), NaN, NaN)]; %#ok<AGROW>
    for v = {'attuneml' 'attunemlPro'}
        R = [R; compare(info.name, v{1}, '', L.(v{1}), ref.(v{1}))]; %#ok<AGROW>
    end
    for v = {'ifcbHcount' 'ifcbHcarbon' 'ifcbHvol' 'ifcbHsa' 'attuneHcount' 'attuneHcarbon' 'attuneHvol' 'attuneHsa'}
        if ~isfield(ref, v{1}), continue, end
        for f = fieldnames(ref.(v{1}))'
            R = [R; compare(info.name, v{1}, f{1}, L.(v{1}).(f{1}), ref.(v{1}).(f{1}))]; %#ok<AGROW>
        end
    end
end
end

function r = compare(cruise, var, field, new, old)
old = real(old);
same_size = isequal(size(new), size(old));
if ~same_size && size(old, 1) <= size(new, 1) && size(old, 2) <= size(new, 2)
    % the old code grew ifcbHsa without preallocating: compare the part it has
    new = new(1:size(old, 1), 1:size(old, 2));
end
if isequal(size(new), size(old))
    d = abs(new - old);
    dabs = max(d(:), [], 'omitnan');
    drel = dabs/max(abs(old(:)), [], 'omitnan');
else
    dabs = NaN; drel = NaN;
end
r = one_row(cruise, var, field, same_size, dabs, drel);
end

function r = one_row(cruise, var, field, same_size, dabs, drel)
r = table(string(cruise), string(var), string(field), same_size, dabs, drel, ...
    'VariableNames', {'cruise' 'variable' 'field' 'same_size' 'max_abs_diff' 'max_rel_diff'});
end
