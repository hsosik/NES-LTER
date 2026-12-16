function A = extract_attune_spectra(cruise, cfg)
% function A = extract_attune_spectra(cruise, cfg)
% Layer A, Attune side: for every file in the cruise's AttuneTable, count,
% summed carbon (pg), biovolume (um^3) and surface area (um^2) per fine ESD
% bin, for each Attune class separately.
%
% A.files       table, one row per AttuneTable row: Filename, mdate_start,
%               mdate_stop, ml, QC_flag, Review_exclude, Pro_measured,
%               pro_settings (Pro_count not NaN), class_file, bead_ok
%               (beadSSCmean), size_cal (bead, bead_pre2019, old_pipeline or ""),
%               classifier_tag, n_events, n_nonreal_volume, n_unbinned
% A.count, A.carbon_pg, A.biovol_um3, A.sa_um2
%               1 x nclass cells of sparse [files x fine bins]
% A.edges, A.classes, A.class_names, A.cruise, A.provenance

if nargin < 2, cfg = merge_config; end
info = attune_cruise_info(cruise, cfg);
tfile = fullfile(info.table_dir, 'AttuneTable.mat');
T = load(tfile, 'AttuneTable'); T = T.AttuneTable;
nf = height(T);
edges = cfg.fine_edges; nb = numel(edges) - 1;
classes = cfg.attune_classes; nc = numel(classes);

fnames = regexprep(cellstr(T.Filename), '\.fcs$', '.mat');
fpaths = fullfile(info.class_dir, fnames);
R = cell(nf, 1);
if cfg.workers > 0
    parfor k = 1:nf
        R{k} = bin_one_file(fpaths{k}, edges, classes);
    end
else
    for k = 1:nf
        R{k} = bin_one_file(fpaths{k}, edges, classes);
        if ~rem(k, 500), fprintf('  %s Attune %d of %d\n', info.id, k, nf); end
    end
end

files = table;
files.Filename = string(T.Filename);
files.mdate_start = datenum(T.StartDate);
files.mdate_stop = datenum(T.StopDate);
files.ml = T.VolAnalyzed_ml;
files.QC_flag = T.QC_flag;
files.Review_exclude = zeros(nf, 1);
if ismember('Review_exclude', T.Properties.VariableNames), files.Review_exclude = T.Review_exclude; end
files.Pro_measured = nan(nf, 1);
if ismember('Pro_measured', T.Properties.VariableNames), files.Pro_measured = T.Pro_measured; end
files.pro_settings = false(nf, 1); % older tables have no Pro_count: no Pro-setting runs
if ismember('Pro_count', T.Properties.VariableNames), files.pro_settings = ~isnan(T.Pro_count); end
files.class_file = cellfun(@(r) r.exists, R);
files.bead_ok = cellfun(@(r) r.bead_ok, R);
files.size_cal = string(cellfun(@(r) r.size_cal, R, 'UniformOutput', false));
files.classifier_tag = string(cellfun(@(r) r.tag, R, 'UniformOutput', false));
files.n_events = cellfun(@(r) r.n, R);
files.n_nonreal_volume = cellfun(@(r) r.n_nonreal, R);
files.n_unbinned = cellfun(@(r) r.n_unbinned, R);

A.cruise = info.name;
A.table_dir = info.table_dir;
A.files = files;
A.edges = edges;
A.classes = classes;
A.class_names = cfg.attune_class_names;
q = {'count' 'carbon_pg' 'biovol_um3' 'sa_um2'};
for qi = 1:numel(q), A.(q{qi}) = cell(1, nc); end
for ci = 1:nc
    M = cellfun(@(r) r.bins{ci}, R, 'UniformOutput', false);
    rows = repelem((1:nf)', cellfun(@(m) size(m, 1), M));
    m = [zeros(0, 5); vertcat(M{:})];
    for qi = 1:numel(q)
        A.(q{qi}){ci} = sparse(rows, m(:, 1), m(:, qi+1), nf, nb);
    end
end
A.provenance = provenance_info(cfg, {tfile; info.class_dir});
end

function r = bin_one_file(fpath, edges, classes)
nc = numel(classes);
r = struct('exists', false, 'bead_ok', false, 'size_cal', "", 'tag', "", 'n', 0, 'n_nonreal', 0, ...
    'n_unbinned', 0, 'bins', {cell(1, nc)});
if ~isfile(fpath), return, end % never let a missing file reach a reader that opens dialogs
w = warning('off', 'MATLAB:load:variableNotFound');
c = load(fpath, 'class', 'volume_cubic_microns', 'volume', 'beadSSCmean', 'ssc_bdnorm', 'class_meta');
warning(w);
r.exists = true;
r.bead_ok = isfield(c, 'beadSSCmean'); % as the old merge code checked
% size calibration: bead (merge mode, beadSSCmean), bead_pre2019 (SSC-H vs
% 1 um bead, ssc_bdnorm), old_pipeline (class files from before the redesign:
% field volume, old calibration and old class codes)
if isfield(c, 'beadSSCmean'), r.size_cal = "bead";
elseif isfield(c, 'ssc_bdnorm'), r.size_cal = "bead_pre2019";
elseif ~isfield(c, 'volume_cubic_microns') && isfield(c, 'volume'), r.size_cal = "old_pipeline";
end
if ~isfield(c, 'volume_cubic_microns') && isfield(c, 'volume'), c.volume_cubic_microns = c.volume; end
if isfield(c, 'class_meta') && isfield(c.class_meta, 'classifier_tag')
    r.tag = string(c.class_meta.classifier_tag);
end
if ~isfield(c, 'class') || ~isfield(c, 'volume_cubic_microns'), return, end
v = c.volume_cubic_microns(:);
cls = c.class(:);
r.n = numel(cls);
r.n_nonreal = nnz(imag(v) ~= 0);
v = real(v);
v(v <= 0) = NaN; % old-pipeline files can hold negative volumes (negA_ind): unbinned
d = 2*(v*3/pi/4).^(1/3);
b = discretize(d, edges);
r.n_unbinned = nnz(isnan(b));
C = biovol2carbon(v, 0);
sa = pi*d.^2;
nb = numel(edges) - 1;
for ci = 1:nc
    i = cls == classes(ci) & ~isnan(b);
    if ~any(i), continue, end
    n = accumarray(b(i), 1, [nb 1]);
    j = find(n);
    sc = accumarray(b(i), C(i), [nb 1]);
    sv = accumarray(b(i), v(i), [nb 1]);
    ss = accumarray(b(i), sa(i), [nb 1]);
    r.bins{ci} = [j n(j) sc(j) sv(j) ss(j)];
end
end
