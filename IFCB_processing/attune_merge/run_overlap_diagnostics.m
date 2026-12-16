function [Dall, Tw] = run_overlap_diagnostics(cruises, cfg)
% function [Dall, Tw] = run_overlap_diagnostics(cruises, cfg)
% IFCB/Attune overlap ratio for each cruise (overlap_ratio) from the Layer A
% fine files, with the old hand cutoffs (cfg.legacy_cutoff_file) drawn for
% comparison. Writes to <out_root>\diagnostics\overlap_ratio\:
%   <cruise>_overlap.png      spectra and ratio vs size, per IFCB instrument
%   overlap_ratio_grid.png    ratio vs size, per cruise and IFCB instrument
%   overlap_ratio_windows.png ratio per size window, per cruise and IFCB
%   overlap_ratio_windows.csv the same as a table, with cell counts
%   overlap_ratio_by_ifcb.png low end per IFCB instrument, all cruises
%   overlap_ratio.mat         Dall, Tw, provenance

if nargin < 2 || isempty(cfg), cfg = merge_config; end
cruises = cellstr(cruises);
outdir = fullfile(cfg.out_root, 'diagnostics', 'overlap_ratio');
if ~exist(outdir, 'dir'), mkdir(outdir); end
fine = fullfile(cfg.out_root, 'fine');
cut = [];
if isfile(cfg.legacy_cutoff_file)
    C = load(cfg.legacy_cutoff_file); f = fieldnames(C); cut = C.(f{1});
end

% current underway classifier tag (Attune/classifier_dev/classifier_version.m)
cv = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Attune', 'classifier_dev');
if isfolder(cv), addpath(cv); end
current_tag = "";
if exist('classifier_version', 'file'), current_tag = classifier_version('assign_class_v2'); end

Dall = {}; inputs = {};
for k = 1:numel(cruises)
    info = attune_cruise_info(cruises{k}, cfg);
    fa = fullfile(fine, [info.name '_attune_fine.mat']);
    fi = fullfile(fine, [info.name '_ifcb_fine.mat']);
    if ~isfile(fa) || ~isfile(fi)
        fprintf('%s: fine files missing, skipped\n', info.name); continue
    end
    load(fa, 'A'); load(fi, 'I');
    % every IFCB instrument is shown: the per-cruise instrument limits in
    % cfg.ifcb_instruments (old hand choices) are for products, not diagnostics
    cfgd = cfg; cfgd.ifcb_instruments = struct('cruise', {{}}, 'ifcb', {{}});
    M = match_samples(I, A, cfgd, 'default');
    D = overlap_ratio(I, A, M, cfg);
    D.classifier_tags = unique(A.files.classifier_tag(A.files.class_file));
    D.current_tag = current_tag;
    D.stale = current_tag ~= "" && ~isequal(D.classifier_tags, current_tag);
    D.old_pipeline = ismember('size_cal', A.files.Properties.VariableNames) && ...
        any(A.files.size_cal == "old_pipeline" & A.files.class_file);
    D.legacy_cut = [NaN NaN];
    if ~isempty(cut)
        j = find(startsWith(cut.cruise, info.name), 1);
        if ~isempty(j), D.legacy_cut = [cut.IFCBmin(j) cut.Attunemax(j)]; end
    end
    if isempty(D.sets) || D.sets(1).n_samples == 0
        fprintf('%s: no matched samples\n', info.name); continue
    end
    plot_overlap_cruise(D, fullfile(outdir, [info.name '_overlap.png']));
    fprintf('%s: %d matched samples\n', info.name, D.sets(1).n_samples);
    Dall{end+1} = D; %#ok<AGROW>
    inputs = [inputs {fa fi}]; %#ok<AGROW>
end
Dall = [Dall{:}];

% window table, one row per cruise and IFCB instrument
we = cfg.overlap_windows; nw = numel(we) - 1;
wn = arrayfun(@(a, b) sprintf('w%g_%g', a, b), we(1:end-1), we(2:end), 'UniformOutput', false);
E = overlap_entries(Dall);
Tw = table();
for k = 1:numel(E)
    S = E(k).S;
    D = Dall(strcmp({Dall.cruise}, E(k).cruise));
    tags = D.classifier_tags; tags(tags == "") = "(none)";
    r = table(string(E(k).cruise), E(k).ifcb, strjoin(tags, ' '), E(k).stale, E(k).old_pipeline, S.n_samples, ...
        E(k).legacy_cut(1), E(k).legacy_cut(2), ...
        'VariableNames', {'cruise' 'ifcb' 'classifier_tags' 'stale' 'old_pipeline' 'n_samples' 'old_IFCBmin' 'old_Attunemax'});
    for w = 1:nw
        r.([wn{w} '_ratio']) = S.win.ratio(w);
        r.([wn{w} '_lo']) = S.win.ratio_lo(w);
        r.([wn{w} '_hi']) = S.win.ratio_hi(w);
        r.([wn{w} '_nIFCB']) = S.win.ifcb_n(w);
        r.([wn{w} '_nAttune']) = S.win.attune_n(w);
    end
    Tw = [Tw; r]; %#ok<AGROW>
end
writetable(Tw, fullfile(outdir, 'overlap_ratio_windows.csv'));
plot_overlap_summary(Dall, outdir);
provenance = provenance_info(cfg, inputs); %#ok<NASGU>
save(fullfile(outdir, 'overlap_ratio.mat'), 'Dall', 'Tw', 'provenance');
end
