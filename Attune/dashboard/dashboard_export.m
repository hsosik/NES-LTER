function info = dashboard_export(cruise, opt)
% function info = dashboard_export(cruise, Name=Value, ...)
% Export one cruise's Attune results for the results dashboard (dashboard\index.html).
% Reads the class files directly (not AttuneTable / DiscreteTable), so the export
% always matches the classes in place, keeps every run of a preserved sample (all run
% types, for run-type comparisons) and adds size distributions by class.
%
% e.g. dashboard_export("EN727")                       % underway and preserved
%      dashboard_export("EN727", Sample="preserved")
%      dashboard_export("EN727", Force=true)           % redo every file
%
% Output, per sample type, in <cruise>\bead_calibrated\dashboard\ (underway) or
% <cruise>\preserved\bead_calibrated\dashboard\ (preserved):
%   samples.parquet  one row per sample file (underway FCS file / preserved run):
%       id, file, sample, runtype, t_start, t_stop, date_sampled, lat, lon, depth_m,
%       cast, niskin, sample_label, repeat, sizefrac, station, temperature, salinity,
%       qc_flag, review_status, slow_frac, slow_exclude, tbreak_frac, tbreak_exclude,
%       default_exclude (1: excluded unless reviewed, as AttuneTable Review_exclude:
%       slow_exclude or tbreak_exclude; class files without the record-break check, tbreak_frac
%       NaN: qc_flag 0 for underway files), vol_ml (volume the counts come from: time-gated for
%       preserved runs), pro_measured, pro_lower_bound, pro_near_trigger_frac,
%       bead_fallback_days, n_events (all events in the file, before the time gate), storage_days, classifier, classifier_tag,
%       class_date (class file time), export_error, then per group g (meta.json
%       "groups"): n_<g> count, bv_<g> summed volume (um^3), pc_<g> summed carbon (pg,
%       biovol2carbon). Groups: classes c0-c11, Syn types per Syn-bearing class
%       (c2_typeA ... c2_type_unusable, same for c5, c8, c11), bacteria types
%       (c9_LNA, c9_HNA), flags (flag1-flag9, counts only). Counts, not
%       concentrations: concentration = n_<g> / vol_ml. Classes are mutually
%       exclusive (sum as needed).
%   sizehist.parquet long format, nonzero bins only: id, group, bin, count. Bins are
%       log10(volume_cubic_microns) from meta.json bin_edges_log10_um3 (1/16 decade, 10^-4.5 to 10^3.5,
%       0-based bin index); volumes outside go to the end bins. Groups: classes and
%       the Syn / bacteria types of classes 2 and 9.
%   meta.json        format version, cruise, sample, export time, bin edges, groups
%       (id, label, class, kind, colour) and the class scheme.
% and the central index <Root>\dashboard\cruises.json (dashboard_index).
%
% Incremental: rows whose class file has not changed since the last export are kept;
% only new or changed class files are read (Force=true: all).
%
% Options
%   Sample    "both" (default), "underway" or "preserved"
%   Force     false (default): reuse rows of unchanged class files
%   Parallel  true/false (default: true when a pool can start)
%   Root      folder of cruise folders (default nas_drive('root'): the share the NAS
%             drive letter is mapped to, \Attune\cruise_data\)
%   OutPath   write here instead of the cruise folders (testing); the index is not updated
%
% Dec 2026, results dashboard

arguments
    cruise (1,1) string
    opt.Sample (1,1) string {mustBeMember(opt.Sample, ["both" "underway" "preserved"])} = "both"
    opt.Force (1,1) logical = false
    opt.Parallel = []
    opt.Root (1,1) string = "" % "": nas_drive('root')
    opt.OutPath (1,1) string = ""
end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here)) % Attune: class_scheme, biovol2carbon, syn_type_current
addpath(fullfile(fileparts(here), 'classifier_dev', 'review')) % review_decisions
if opt.Root == "", opt.Root = string(nas_drive('root')); end % the share the NAS drive letter is mapped to

d = dir(fullfile(opt.Root, "*_" + cruise));
d = d([d.isdir]);
if isempty(d), error('dashboard_export:cruise', 'no folder *_%s in %s', cruise, opt.Root), end
base = fullfile(d(1).folder, d(1).name);
samples = ["underway" "preserved"];
if opt.Sample ~= "both", samples = opt.Sample; end
use_par = opt.Parallel;
if isempty(use_par), use_par = license('test', 'Distrib_Computing_Toolbox'); end

info = struct('sample', {}, 'outdir', {}, 'n_files', {}, 'n_read', {}, 'n_failed', {}, 'seconds', {});
for s = samples
    t0 = tic;
    if s == "underway", outp = fullfile(base, 'bead_calibrated'); else, outp = fullfile(base, 'preserved', 'bead_calibrated'); end
    if isempty(dir(fullfile(outp, 'class', '*.mat'))) || ~exist(fullfile(outp, 'FCSfileinfo.mat'), 'file')
        fprintf('dashboard_export %s %s: no class files, skipped\n', cruise, s); continue
    end
    outdir = fullfile(outp, 'dashboard');
    if opt.OutPath ~= "", outdir = fullfile(opt.OutPath, s); end
    [n, nread, nfail] = export_one(cruise, s, outp, outdir, opt.Force, use_par);
    info(end+1) = struct('sample', s, 'outdir', outdir, 'n_files', n, 'n_read', nread, 'n_failed', nfail, 'seconds', toc(t0)); %#ok<AGROW>
    fprintf('dashboard_export %s %s: %d files (%d read, %d failed) in %.0f s -> %s\n', cruise, s, n, nread, nfail, toc(t0), outdir);
end
if opt.OutPath == "" && ~isempty(info)
    dashboard_index(opt.Root);
end
end

%% one sample type
function [n, nread, nfail] = export_one(cruise, sample, outp, outdir, force, use_par)
D = dashboard_defs();
F = load(fullfile(outp, 'FCSfileinfo.mat'), 'FCSfileinfo'); F = F.FCSfileinfo;
if sample == "underway"
    keep = strcmp(F.file_type, 'sample');
else
    keep = ~strcmp(F.runtype, 'other');
end
F = F(keep, :);
cf = fullfile(outp, 'class', regexprep(F.fcslist, '\.fcs$', '.mat'));
has = cellfun(@(f) exist(f, 'file') == 2, cf);
F = F(has, :); cf = cf(has);
n = height(F);
cdate = NaT(n, 1);
for k = 1:n, dk = dir(cf{k}); cdate(k) = datetime(dk.datenum, 'ConvertFrom', 'datenum'); end

% reuse rows of unchanged class files
old = []; oldH = [];
if ~force && exist(fullfile(outdir, 'samples.parquet'), 'file') && exist(fullfile(outdir, 'meta.json'), 'file')
    try
        m = jsondecode(fileread(fullfile(outdir, 'meta.json')));
        if m.format_version == D.format_version
            old = parquetread(fullfile(outdir, 'samples.parquet'));
            oldH = parquetread(fullfile(outdir, 'sizehist.parquet'));
            % a group added to the class scheme since the saved export (class 13, 26 Dec 2026):
            % the saved rows lack its columns, so read every file again
            nfg = D.groups.kind ~= "flag";
            need = [strcat("n_", D.groups.id); strcat("bv_", D.groups.id(nfg)); strcat("pc_", D.groups.id(nfg))];
            if ~all(ismember(need, string(old.Properties.VariableNames))), old = []; oldH = []; end
        end
    catch ME
        warning('dashboard_export:reuse', 'previous export not reused: %s', ME.message); old = [];
    end
end
redo = true(n, 1); oldidx = zeros(n, 1);
if ~isempty(old)
    [tf, loc] = ismember(string(F.fcslist), old.file);
    same = false(n, 1);
    same(tf) = abs(seconds(old.class_date(loc(tf)) - cdate(tf))) < 1 & old.export_error(loc(tf)) == "";
    redo = ~same; oldidx(same) = loc(same);
end

% read the class files that changed
R = cell(n, 1); H = cell(n, 1); err = strings(n, 1);
idx = find(redo);
Rr = cell(numel(idx), 1); Hr = cell(numel(idx), 1); Er = strings(numel(idx), 1);
cfr = cf(idx);
if use_par && numel(idx) > 20
    parfor j = 1:numel(idx)
        [Rr{j}, Hr{j}, Er(j)] = summarize_file(cfr{j}, D);
    end
else
    for j = 1:numel(idx)
        [Rr{j}, Hr{j}, Er(j)] = summarize_file(cfr{j}, D);
        if ~mod(j, 200), fprintf('  %d of %d files\n', j, numel(idx)); end
    end
end
R(idx) = Rr; H(idx) = Hr; err(idx) = Er;
nread = numel(idx); nfail = sum(err ~= "");
for k = find(err ~= "")', warning('dashboard_export:file', '%s: %s', F.fcslist{k}, err(k)); end

% per-group columns
ok = err == "";
nf = D.groups.kind ~= "flag";
gcols = [strcat("n_", D.groups.id); strcat("bv_", D.groups.id(nf)); strcat("pc_", D.groups.id(nf))];
G = NaN(n, numel(gcols));
mcols = ["vol_ml" "pro_measured" "pro_lower_bound" "pro_near_trigger_frac" "bead_fallback_days" "n_events" "burst_frac" "late_frac" ...
    "slow_frac" "slow_exclude" "tbreak_frac" "tbreak_exclude"];
M = NaN(n, numel(mcols));
ctag = strings(n, 1); cname = strings(n, 1);
for k = find(ok & redo)'
    G(k, :) = R{k}.g; M(k, :) = R{k}.m; ctag(k) = R{k}.tag; cname(k) = R{k}.classifier;
end
% saved rows carry no burst_frac (dropped below once the volume is corrected): reuse only the
% columns the saved table has (AR61B preserved refresh, 13 Dec 2026: 'burst_frac' unrecognized)
oc_ = {}; oj_ = []; % no saved export (old = []): nothing reused, and old.Properties would fail
if ~isempty(old), [oc_, oj_] = intersect(cellstr(mcols), old.Properties.VariableNames, 'stable'); end
for k = find(~redo)'
    o = old(oldidx(k), :);
    G(k, :) = o{1, cellstr(gcols)}; M(k, oj_) = o{1, oc_};
    ctag(k) = o.classifier_tag; cname(k) = o.classifier;
end

% sample metadata
T = table();
T.id = int32((1:n)');
T.file = string(F.fcslist);
T.sample = repmat(sample, n, 1);
T.runtype = repmat("underway", n, 1);
T.t_start = datetime(F.matdate_start, 'ConvertFrom', 'datenum');
T.t_stop = datetime(F.matdate_stop, 'ConvertFrom', 'datenum');
% FCSfileinfo gives a run that crosses midnight the start date on its stop time
wrap = T.t_stop < T.t_start;
T.t_stop(wrap) = T.t_stop(wrap) + days(1);
T.date_sampled = T.t_start;
T.lat = NaN(n, 1); T.lon = NaN(n, 1); T.depth_m = NaN(n, 1);
T.cast = zeros(n, 1); T.niskin = zeros(n, 1); T.sample_label = strings(n, 1);
T.repeat = zeros(n, 1); T.sizefrac = strings(n, 1);
T.station = strings(n, 1); T.temperature = NaN(n, 1); T.salinity = NaN(n, 1);
ts_src = struct('temperature', '', 'salinity', ''); % underway: match-table columns used
if sample == "underway"
    T.depth_m(:) = 5; % nominal intake depth
    [T, ts_src] = join_underway_position(T, outp);
else
    T.cast = double(F.cast); T.niskin = double(F.niskin); T.sample_label = string(F.sample_label);
    T.repeat = double(F.repeat); T.sizefrac = string(F.sizefrac); T.runtype = string(F.runtype);
    T = join_bottles(T, outp);
end
T.qc_flag = double(F.QC_flag);
T.review_status = review_status(T.file, outp);
for j = 1:numel(mcols), T.(mcols(j)) = M(:, j); end
nov = isnan(T.vol_ml); % underway class files carry no volume: FCS $VOL, as AttuneTable
bf = T.burst_frac; bf(isnan(bf)) = 0; % junk-burst share of the run time (class_meta.time_burst_frac), out of the volume
lf = T.late_frac; lf(isnan(lf)) = 0; % run time before a late-arriving sample (class_meta.late_start_frac), out of the volume
T.vol_ml(nov) = F.vol_analyzed(nov) / 1e6 .* (1 - bf(nov) - lf(nov)); T.burst_frac = []; T.late_frac = [];
% default exclude (as review_exclude_column): flow faults over the classifier's cutoff or a
% record break losing over half the run; class files without these checks (tbreak_frac NaN,
% before 24 Dec 2026): the old file-level flow QC, underway only (as before)
T.default_exclude = double(T.slow_exclude == 1 | T.tbreak_exclude == 1);
old_ = isnan(T.tbreak_frac); T.default_exclude(old_) = double(T.sample(old_) == "underway" & T.qc_flag(old_) == 0);
T.storage_days = days(T.t_start - T.date_sampled);
if sample == "underway", T.storage_days(:) = 0; end
T.classifier = cname; T.classifier_tag = ctag;
T.class_date = cdate;
T.export_error = err;
for j = 1:numel(gcols), T.(gcols(j)) = G(:, j); end

% size histograms (long, nonzero bins)
hid = {}; hg = {}; hb = {}; hc = {};
for k = 1:n
    if redo(k)
        if ~ok(k) || isempty(H{k}), continue, end
        [gi, bi, c] = find(H{k});
        hid{end+1} = repmat(int32(k), numel(c), 1); %#ok<AGROW>
        hg{end+1} = D.hist_groups(gi(:)); hb{end+1} = int16(bi(:) - 1); hc{end+1} = int32(c(:)); %#ok<AGROW>
    else
        r = oldH.id == old.id(oldidx(k));
        hid{end+1} = repmat(int32(k), sum(r), 1); %#ok<AGROW>
        hg{end+1} = string(oldH.group(r)); hb{end+1} = int16(oldH.bin(r)); hc{end+1} = int32(oldH.count(r)); %#ok<AGROW>
    end
end
if isempty(hid)
    SH = table(int32([]), strings(0, 1), int16([]), int32([]), 'VariableNames', {'id' 'group' 'bin' 'count'});
else
    SH = table(vertcat(hid{:}), vertcat(hg{:}), vertcat(hb{:}), vertcat(hc{:}), 'VariableNames', {'id' 'group' 'bin' 'count'});
end

% write
if ~exist(outdir, 'dir'), mkdir(outdir); end
parquetwrite(fullfile(outdir, 'samples.parquet'), T);
parquetwrite(fullfile(outdir, 'sizehist.parquet'), SH);
meta = struct('format_version', D.format_version, 'cruise', cruise, 'sample', sample, ...
    'exported', char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), ...
    'source', outp, 'n_samples', n, 'n_failed', nfail, ...
    'bin_edges_log10_um3', D.edges, 'groups', D.groups_json, 'hist_groups', D.hist_groups, ...
    'classes', D.classes_json, 'notes', {D.notes}, 'underway_ts_source', ts_src);
fid = fopen(fullfile(outdir, 'meta.json'), 'w', 'n', 'UTF-8');
fwrite(fid, jsonencode(meta, 'PrettyPrint', true), 'char'); fclose(fid);
end

%% one class file
function [r, H, e] = summarize_file(fn, D)
r = []; H = []; e = "";
try
    w = warning('off', 'MATLAB:load:variableNotFound');
    c = load(fn, 'class', 'syn_type', 'bact_type', 'flag', 'time_gate', 'class_meta', 'volume_cubic_microns');
    warning(w)
    m = c.class_meta;
    cl = double(c.class(:)); ne = numel(cl);
    g = true(ne, 1); if isfield(c, 'time_gate') && numel(c.time_gate) == ne, g = logical(c.time_gate(:)); end
    v = NaN(ne, 1); if isfield(c, 'volume_cubic_microns') && numel(c.volume_cubic_microns) == ne, v = c.volume_cubic_microns(:); end
    st = zeros(ne, 1, 'uint8'); if isfield(c, 'syn_type') && numel(c.syn_type) == ne, st = syn_type_current(c.syn_type(:), m); end
    bt = zeros(ne, 1, 'uint8'); if isfield(c, 'bact_type') && numel(c.bact_type) == ne, bt = c.bact_type(:); end
    fl = zeros(ne, 1, 'uint8'); if isfield(c, 'flag') && numel(c.flag) == ne, fl = c.flag(:); end
    cl = cl(g); v = v(g); st = st(g); bt = bt(g); fl = fl(g);
    v(v <= 0) = NaN;
    pc = real(biovol2carbon(v, 0));
    Gr = D.groups;
    nG = height(Gr); cnt = zeros(nG, 1); bv = NaN(nG, 1); pcs = NaN(nG, 1);
    sel = cell(nG, 1);
    for j = 1:nG
        sel{j} = member(Gr(j, :), cl, st, bt, fl);
        cnt(j) = sum(sel{j});
        if Gr.kind(j) ~= "flag", bv(j) = sum(v(sel{j}), 'omitnan'); pcs(j) = sum(pc(sel{j}), 'omitnan'); end
    end
    nf = Gr.kind ~= "flag";
    r.g = [cnt; bv(nf); pcs(nf)]';
    % sample-level values
    vol = NaN; if isfield(m, 'vol_analyzed_ml'), vol = m.vol_analyzed_ml; end
    plb = NaN;
    if isfield(m, 'runtype')
        if m.runtype == "CHL" && isfield(m, 'pro') && isfield(m.pro, 'lower_bound'), plb = double(m.pro.lower_bound); end
    elseif isfield(m, 'pro_lower_bound')
        plb = double(m.pro_lower_bound);
    end
    bfd = 0;
    if isfield(m, 'bead_fallback_days') && isstruct(m.bead_fallback_days)
        x = struct2cell(m.bead_fallback_days); x = [x{:}]; if ~isempty(x), bfd = max(double(x)); end
    end
    sfr = field_or(m, 'slow_flow_frac', NaN); scut = Inf; try, scut = m.cfg.sig.slow_flow.exclude_file_above; catch, end % flow faults (slow particles, SSC pulse fault)
    tfr = NaN; tex = NaN; if isfield(m, 'time_break_frac'), tfr = double(m.time_break_frac); tex = double(m.time_break_exclude); end % record break (time_break.m); NaN: no check
    r.m = [vol field_or(m, 'pro_measured', NaN) plb field_or(m, 'pro_near_trigger_frac', NaN) bfd ne field_or(m, 'time_burst_frac', 0) field_or(m, 'late_start_frac', 0) ...
        sfr double(isfinite(sfr) && sfr > scut) tfr tex];
    r.tag = string(field_or(m, 'classifier_tag', "")); r.classifier = string(field_or(m, 'classifier', ""));
    % size histograms
    nb = numel(D.edges) - 1;
    b = floor((log10(v) - D.edges(1)) * D.per_decade) + 1;
    okv = isfinite(b); b = min(max(b, 1), nb);
    H = sparse(numel(D.hist_groups), nb);
    for j = 1:numel(D.hist_groups)
        s = sel{Gr.id == D.hist_groups(j)} & okv;
        if any(s), H(j, :) = accumarray(b(s), 1, [nb 1])'; end
    end
catch ME
    e = string(ME.message);
end
end

function sel = member(gr, cl, st, bt, fl)
switch gr.kind
    case "class", sel = cl == gr.class;
    case "syn_type", sel = cl == gr.class & st == gr.code;
    case "bact_type", sel = cl == gr.class & bt == gr.code;
    case "subset", sel = fl == gr.code & (cl == 1 | cl == 12); % long-pulse Euks (flag on Euks)
    otherwise, sel = fl == gr.code & cl == 0; % flag (class 0)
end
end

function v = field_or(s, f, default)
v = default;
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
if isnumeric(v) || islogical(v), v = double(v(1)); end
end

%% metadata joins
function [T, src] = join_underway_position(T, outp)
% position and surface temperature / salinity from the underway match table
% (metadata step). Column names differ by ship; the first candidate with data is used.
src = struct('temperature', '', 'salinity', '');
fn = fullfile(outp, 'AttuneTable_uw_match.mat');
if ~exist(fn, 'file'), warning('dashboard_export:uw', 'no AttuneTable_uw_match.mat: lat/lon NaN (run the metadata step)'); return, end
U = load(fn); f = fieldnames(U); U = U.(f{1});
[tf, loc] = ismember(T.file, string(U.Filename));
if ~any(tf), return, end
vn = U.Properties.VariableNames;
pick = @(cands) cands(find(ismember(cands, vn) & cellfun(@(c) ismember(c, vn) && isnumeric(U.(c)) && any(isfinite(U.(c))), cands), 1));
la = pick({'gps_furuno_latitude' 'dec_lat' 'lat' 'latitude'}); lo = pick({'gps_furuno_longitude' 'dec_lon' 'lon' 'longitude'});
if isempty(la), la = vn(find(contains(vn, 'latitude', 'IgnoreCase', true), 1)); lo = vn(find(contains(vn, 'longitude', 'IgnoreCase', true), 1)); end
if ~isempty(la) && ~isempty(lo), T.lat(tf) = U.(la{1})(loc(tf)); T.lon(tf) = U.(lo{1})(loc(tf)); end
% Endeavor tsg1/tsg2, Armstrong / Atlantis sbe48t (hull temperature) / sbe45s, Sharp
tc = pick({'tsg1_sst' 'tsg2_temperature' 'tsg1_temperature' 'sbe48t' 'sbe45t' 'water_temperature_degree_c'});
sc = pick({'tsg1_salinity' 'tsg2_salinity' 'sbe45s' 'salinity_psu'});
if ~isempty(tc), T.temperature(tf) = U.(tc{1})(loc(tf)); src.temperature = tc{1}; end
if ~isempty(sc), T.salinity(tf) = U.(sc{1})(loc(tf)); src.salinity = sc{1}; end
end

function T = join_bottles(T, outp)
fn = fullfile(outp, 'BottleMetadata.mat');
if ~exist(fn, 'file'), warning('dashboard_export:bottles', 'no BottleMetadata.mat (run the metadata step)'); return, end
B = load(fn, 'M'); B = B.M;
kb = string(B.sample_label) + "|" + string(B.sizefrac);
kt = T.sample_label + "|" + T.sizefrac;
kb(ismissing(kb)) = ""; kt(ismissing(kt)) = "";
[tf, loc] = ismember(kt, kb);
T.date_sampled(~tf) = NaT;
T.date_sampled(tf) = B.date_sampled(loc(tf));
T.lat(tf) = B.latitude(loc(tf)); T.lon(tf) = B.longitude(loc(tf)); T.depth_m(tf) = B.depth_m(loc(tf));
T.station(tf) = string(B.nearest_station(loc(tf)));
if ismember('potemp090c', B.Properties.VariableNames), T.temperature(tf) = B.potemp090c(loc(tf)); end
if ismember('salinity', B.Properties.VariableNames), T.salinity(tf) = B.salinity(loc(tf)); end
end

function s = review_status(files, outp)
s = strings(numel(files), 1);
fn = fullfile(outp, 'review_decisions.csv');
if ~exist(fn, 'file'), return, end
R = review_decisions(fn);
[tf, loc] = ismember(files, string(R.file));
s(tf) = string(R.status(loc(tf)));
end
