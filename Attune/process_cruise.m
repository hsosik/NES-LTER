function p = process_cruise(cruise, opt)
% function p = process_cruise(cruise, Name=Value, ...)
% Process one cruise of Attune data end to end, or any subset of the steps.
% Replaces the copied process_wrapper_* scripts: every per-cruise setting
% comes from attune_cruise_settings (attune_cruise_settings.csv plus
% classifier_dev/attune_config), and every cruise uses the same classifier,
% assign_class_v2.
%
% e.g. process_cruise("EN727")                                   % core steps
%      process_cruise("EN727", Steps=["classify" "volume" "table"])
%      process_cruise("EN727", Steps="classify", Files=8, OutPath="C:\scratch\EN727")
%      process_cruise("EN727", Steps="classify", NewOnly=true)   % at sea: new files only
%
% Steps (run in this order, however they are listed)
%   files     FCS_DateTimeList -> bead_calibrated\FCSfileinfo.mat
%             An existing FCSfileinfo.mat is extended with new files (Force: rebuild);
%             pro_measured comes from attune_pro_measured (trigger settings and voltages).
%   beads     bead table bead_calibrated\beadstat.mat
%             - FCB bead cruises (attune_config fcb_beads): process_beads_PT_adjust_3.
%               It will not overwrite a table made another way (meta.source set)
%               unless Force.
%             - no FCB beads (EN608 to EN627): pt_transfer\make_perf_beadstat.
%               EN627 keeps its PT conversion unless Force.
%             A newly written table (FCB or PT transfer) also gets the bead review
%             (classifier_dev\review\bead_review, page in bead_calibrated\bead_review\;
%             for PT transfer it shows the performance tests) unless Review is false.
%             Runs or tests marked exclude there (bead_review_decisions.csv) are
%             skipped by classify and volume (load_beadstat); after changing
%             exclusions rerun from classify (without NewOnly). When the review is
%             finished, use the page's "mark review complete" button; classify and
%             volume warn (process_cruise:bead_review_incomplete) until it is marked
%             complete for the bead table in place (bead_review_status).
%   classify  assign_class_v2 on every sample file -> bead_calibrated\class\<file>.mat
%             holding class, syn_type, flag, notes, class_meta (see below), and the
%             classification review in bead_calibrated\review\ (unless Review is
%             false): one cytogram frame per file, per-file QC and index.html, a viewer
%             that steps through the cruise, flags unusual files and saves review
%             decisions to bead_calibrated\review_decisions.csv (classifier_dev\review)
%   volume    adds volume_cubic_microns etc. to the class files (volume_file). Run with
%             classify, volumes are computed as each file is classified (each FCS file
%             read once; files classify skips keep their volumes) and mergeTable.mat
%             gets those files' rows. Alone: batch_mergedSSC2volume (underway) or
%             preserved_volume, over every class file
%   table     generate_attune_table -> bead_calibrated\AttuneTable.mat (every file; Review_exclude =
%             1 for files marked exclude in the class review, left out of the EDI tables.
%             After a review: apply_review_excludes(cruise) updates the tables built already).
%             With classify (underway), each classified file's row is made in the classify
%             loop (attune_table_row on the class file contents), so only the class files
%             of files not classified now are read; the numbers are the same
%   metadata  match_Attune_underway_LTER -> bead_calibrated\AttuneTable_uw_match.mat
%   dashboard dashboard\dashboard_export -> bead_calibrated\dashboard\ (samples.parquet,
%             sizehist.parquet, meta.json for the results dashboard) and the central
%             cruise_data\dashboard\cruises.json. Rereads only class files changed since the
%             last export (Force: all). Reads the class files, FCSfileinfo, the class review
%             decisions and, for underway, AttuneTable_uw_match.mat (positions, temperature,
%             salinity), so it runs after metadata. Skipped with OutPath (test runs).
%   voldists  get_cruise_voldists_fromEDItable2, Plot_Voldists_function (optional)
% "core" = files beads classify volume table metadata dashboard; "all" adds voldists. (The movie step was removed on
% 28 Nov 2026: the classification review pages replace the cytogram movies.)
%
% Options (Name=Value, all optional)
%   Steps     step labels, "core" (default) or "all"
%   Sample    "underway" (default) or "preserved": discrete samples from <cruise>\preserved\FCS,
%             output in <cruise>\preserved\bead_calibrated\. Built so far: files (adds
%             cast, niskin, runtype: preserved_fileinfo), beads (lab bead runs:
%             preserved_bead_step, and the bead review page in bead_calibrated\bead_review\
%             unless Review is false; exclusions apply to this cruise), metadata (CTD bottles / event log:
%             preserved_metadata, writes BottleMetadata.mat), classify (by run type:
%             assign_class_discrete for CHL/PE/pro runs, assign_class_hbac for SYBR runs;
%             same-day lab beads, discrete_bead_reference; per-event time_gate mask),
%             volume (preserved_volume: same calibration, beads from class_meta.ref),
%             table (preserved_table: per-Niskin DiscreteTable.mat, each group from one
%             run type; joined with BottleMetadata by the metadata step), dashboard.
%             "discrete_live": cast samples run live at sea, from <cruise>\discrete_live\FCS,
%             output in <cruise>\discrete_live\bead_calibrated\. Processed like underway
%             (cruise configuration, live classifier, underway bead table read from
%             <cruise>\bead_calibrated\, underway volumes, AttuneTable) plus cast,
%             niskin and sample_label from the names (files step) and CTD bottle
%             metadata joined to AttuneTable by cast and niskin (metadata step,
%             discrete_live_metadata). The beads step makes no bead table of its own;
%             no dashboard export or voldists yet.
%   Files     classify only these: a number n (n files spread through the cruise) or a
%             list of FCS names (default: all sample files)
%   NewOnly   true: classify only files without a class file (default false)
%   Force     true: rebuild what steps would otherwise extend or protect: a fresh
%             FCSfileinfo, a bead table replacing one not made from FCB beads, a dashboard
%             export reread from every class file (default false)
%   OutPath   output folder instead of <cruise>\bead_calibrated\ (testing). Steps after
%             files read FCSfileinfo.mat and beadstat.mat from here, so copy them in first.
%   Parallel  true/false: parfor over files in classify (default: true when a pool can start)
%   Workers   most parallel workers (default 12). Each worker keeps the memory of the biggest
%             file it has handled (about 2 GB), so 24 workers on this 31 GB PC swap to disk
%   Review    true (default): build the classification and bead reviews. A run on some
%             files (Files, NewOnly) updates their frames and keeps the rest. The
%             classification review always matches the class files: classify refuses
%             Review=false where a review exists, and review_cruise (no class files)
%             cannot write a cruise's own review.
%   Root      folder of cruise folders (default nas_drive('root'): the share the NAS drive
%             letter, default Z, is mapped to, \Attune\cruise_data\)
% Options kept in a struct s can be passed as c = namedargs2cell(s); process_cruise(cruise, c{:})
%
% Class file variables written by classify (volume loads and re-saves the file, keeping them)
%   class      per event, double (codes, names and table groups in class_scheme.m): 0 unassigned,
%              1 Euk, 2 Syn, 3 low-PE crypto, 4 high-PE crypto, 5 Euk with Syn, 6 Euk with PE
%              channels raised by preservation (own table columns, not in Euk), 7 Pro,
%              8 Syn on particle, 9 heterotrophic bacteria (SYBR runs), 10 low-chl Euk-like
%              cells (identity uncertain), 11 Syn clump. In files run without Pro settings, class 7 is
%              the part of the Pro cluster above the chl trigger: a lower bound
%              (class_meta.pro_lower_bound)
%   syn_type   per event, uint8: 1/2/3/4 Syn type A/B/C/D in order of BL2-GL2 (PUB:PEB
%              lowest / low / mid / high; 3-type files before 26 Nov 2026:
%              read with syn_type_current), from a per-file mixture (class_meta.syn_mix;
%              windows in files with few Syn), 5 type ambiguous (posterior < 0.8),
%              9 Syn-bearing but spectrum not usable, 0 not Syn-bearing (classes 2, 5, 8, 11 only)
%   bact_type  SYBR (hbac) preserved runs only: per event, uint8, 1 LNA, 2 HNA bacteria,
%              0 not bacteria (class 9 only; method and cut in class_meta.hbac.hna)
%   flag       per event, uint8, only on class 0: 1 Syn-pigment particle with low chl
%              (degraded Syn/Euk, grazer, detritus), 2 below the Euk chl gap, 3 trigger-
%              noise pile at the chl edge (pre-2019), 4 Pro-like event in a file without
%              Pro settings (Pro lower bound), 5 Euk below the per-file chl:size cut,
%              6-9 parts of a Syn split by laser dropout (7 = unpaired green part, its own
%              live AttuneTable column)
%   notes      string: (1) class codes, (2) classifier name, (3) date, (4) syn_type codes,
%              (5) flag codes
%   class_meta struct: classifier, date, code version, cruise configuration, bead
%              reference used, classifier settings, mixture components,
%              pro_near_trigger_frac (Pro-setting files: share of Pro within 0.1 log of
%              the SSC or chl trigger edge)
%
% A run holds bead_calibrated\process_cruise.lock (run_lock) while it goes: a second
% run on the same output folder stops with process_cruise:locked. A lock left by a
% process that is gone is taken over with a warning.
% When a run ends, the lab groups (Unix group 60671, ADMIN\SG-Sosiklab) get write on the
% output folder and every folder under it (nas_group_write), so other people's review
% pages can save their decisions.
% Each run appends its settings to bead_calibrated\process_cruise_log.mat, and each step
% adds a record to bead_calibrated\process_state.mat when it finishes (or fails):
% step, start / finish time, ok, code version, options and counts (cruise_status reads it).
% Class files carry class_meta.classifier_tag (classifier_version), class_log the tag,
% code version and time per file.
%
% Nov 2026, processing wrapper redesign (replaces process_wrapper_2024b);
% 19 Nov 2026: Name=Value options and step labels replace step numbers and an opts struct

arguments
    cruise {mustBeTextScalar}
    opt.Steps string = "core"
    opt.Sample (1,1) string {mustBeMember(opt.Sample, ["underway" "preserved" "discrete_live"])} = "underway"
    opt.Files = []
    opt.NewOnly (1,1) logical = false
    opt.Force (1,1) logical = false
    opt.OutPath (1,1) string = ""
    opt.Parallel {mustBeScalarOrEmpty} = []
    opt.Workers (1,1) double {mustBeInteger, mustBePositive} = 12
    opt.Review (1,1) logical = true
    opt.Root (1,1) string = ""
end
steps = step_list(opt.Steps);
pres = opt.Sample == "preserved";
dlive = opt.Sample == "discrete_live"; % live cast samples: underway processing in <cruise>\discrete_live
if pres && any(steps == "voldists")
    error('process_cruise:preserved', 'voldists is not used for preserved samples')
end
if dlive && any(steps == "voldists")
    error('process_cruise:discrete_live', 'voldists is not used for discrete_live samples')
end
if ~(isempty(opt.Files) || (isnumeric(opt.Files) && isscalar(opt.Files)) || iscellstr(opt.Files) || isstring(opt.Files))
    error('process_cruise:files', 'Files must be a number of files or a list of FCS names')
end
opts = struct('root', char(opt.Root), 'outpath', char(opt.OutPath), 'files', {opt.Files}, ...
    'newonly', opt.NewOnly, 'parallel', opt.Parallel, 'workers', opt.Workers, 'force', opt.Force, 'review', opt.Review);
do = @(name) any(steps == name);

here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, 'preserved'), fullfile(here, 'classifier_dev'), fullfile(here, 'classifier_dev', 'pt_transfer'), ...
    fullfile(here, 'classifier_dev', 'review'), fullfile(here, 'classifier_dev', 'discrete'), fullfile(here, 'dashboard'))

%% settings
s = attune_cruise_settings(cruise, opts.root);
c = s.config;
if pres
    % preserved samples are run in the lab after the cruise: current layout, OD2 on GL1
    c = attune_config('LAB');
end
p.cruise = s.cruise;
p.basepath = [s.basepath filesep];
p.fpath = fullfile(s.basepath, 'FCS', filesep);
if pres, p.fpath = fullfile(s.preserved_path, 'FCS', filesep); end
if dlive, p.fpath = fullfile(s.discrete_live_path, 'FCS', filesep); end
if isempty(opts.outpath) && pres
    p.outpath = fullfile(s.preserved_path, 'bead_calibrated', filesep);
elseif isempty(opts.outpath) && dlive
    p.outpath = fullfile(s.discrete_live_path, 'bead_calibrated', filesep);
elseif isempty(opts.outpath)
    p.outpath = fullfile(s.basepath, 'bead_calibrated', filesep);
else
    p.outpath = [regexprep(char(opts.outpath), '[\\/]+$', '') filesep];
end
p.classpath = fullfile(p.outpath, 'class', filesep);
p.beadpath = p.outpath; % bead table (beadstat.mat) and bead review decisions
if dlive, p.beadpath = fullfile(s.basepath, 'bead_calibrated', filesep); end % the underway beads
p.OD2setting = c.OD2;      % read by batch_mergedSSC2volume
p.SSCDIM = 'H';            % batch_mergedSSC2volume: height channels
p.beadfiles2include = {'FCB_bead' 'fcb_bead'};
if pres, p.preserved_bead_runs = s.preserved_bead_runs; end % cruise's own bead runs (AR29), else {}
p.filetype2exclude = s.exclude;
if pres, p.filetype2exclude = s.exclude_preserved; end
if dlive, p.filetype2exclude = s.exclude_discrete_live; end
p.uw_fullname = s.underway;
p.assign_class_function = 'assign_class_v2';
p.config = c;
p.steps = steps;          % step labels
p.sample = opt.Sample;
p.opts = opts;

if pres
    fprintf('%s preserved samples: %s\n', p.cruise, p.fpath)
elseif dlive
    fprintf('%s live cast samples: %s\n  OD2 on %s, layout %s; underway beads from %s\n', p.cruise, p.fpath, c.OD2, c.layout, p.beadpath)
else
    fprintf('%s: %s\n  OD2 on %s, layout %s, FCB beads %d\n', p.cruise, p.basepath, c.OD2, c.layout, c.fcb_beads)
end
if ~isempty(s.notes), fprintf('  note: %s\n', s.notes); end
if ~exist(p.classpath, 'dir'), mkdir(p.classpath); end
% when the run ends (or stops with an error): the lab groups get write on the output
% folder and the folders the steps made, so others' review pages can save there
% (nas_group_write; NAS paths only)
acl_cleanup = onCleanup(@() nas_group_write(p.outpath)); %#ok<NASGU>
% one run at a time per output folder (run_lock: process_cruise.lock, released when
% this function returns or stops with an error)
lock_tok = run_lock('acquire', p.outpath, struct('steps', steps, 'sample', p.sample, 'job', getenv('CRUISE_CONSOLE_JOB')));
lock_cleanup = onCleanup(@() run_lock('release', p.outpath, lock_tok)); %#ok<NASGU>
write_log(p)
% step record (process_state.mat, read by cruise_status): one entry per step run,
% written when the step finishes, or with ok = false when it stops with an error
cur = ""; t0 = NaT;
try

%% files
if do("files")
    cur = "files"; t0 = datetime('now');
    fi = [p.outpath 'FCSfileinfo.mat'];
    if exist(fi, 'file') && ~opts.force
        FCSfileinfo = FCS_DateTimeList(p.fpath, fi); % reads only new files; fills voltages for old rows
    else
        FCSfileinfo = FCS_DateTimeList(p.fpath);
    end
    if pres, FCSfileinfo = preserved_fileinfo(FCSfileinfo, p.cruise); end % cast, niskin (tube-label fixes), runtype...
    if dlive, FCSfileinfo = discrete_live_fileinfo(FCSfileinfo); end % cast, niskin, sample_label; pro_measured from the voltages
    save(fi, 'FCSfileinfo')
    fprintf('files: %d FCS files listed\n', height(FCSfileinfo))
    record_step(p, cur, t0, true, struct('n_files', height(FCSfileinfo)));
end

%% beads
if do("beads"), cur = "beads"; t0 = datetime('now'); end
if do("beads") && pres
    made = preserved_bead_step(p, opts.force); % lab bead runs; exclusions from this cruise's bead review
    if made && opts.review
        try
            bead_review(p.cruise, struct('root', opts.root, 'beaddir', p.outpath));
        catch ME
            warning('process_cruise:bead_review', 'bead review not built: %s', ME.message)
        end
    end
elseif do("beads") && dlive
    made = false; % no bead table of its own: the underway one (underway beads step)
    if ~exist([p.beadpath 'beadstat.mat'], 'file')
        error('process_cruise:discrete_live_beads', 'no underway bead table %sbeadstat.mat: run the underway beads step first', p.beadpath)
    end
    fprintf('beads: using the underway bead table %sbeadstat.mat\n', p.beadpath)
elseif do("beads")
    made = bead_step(p, c, opts.force);
    if made && opts.review
        try
            bead_review(p.cruise, struct('root', opts.root, 'beaddir', p.outpath));
        catch ME
            warning('process_cruise:bead_review', 'bead review not built: %s', ME.message)
        end
    end
end
if do("beads"), record_step(p, cur, t0, true, struct('made', made)); end
% steps that use the bead references: warn unless the bead review is marked
% complete for the bead table now in place (bead_review_status, page button)
if do("classify") || do("volume")
    br = bead_review_status(p.beadpath);
    if br.complete
        fprintf('beads: %s\n', br.message)
    else
        warning('process_cruise:bead_review_incomplete', '%s: %s', p.cruise, br.message)
    end
end

%% classify
vol_done = false; tbl_rows = [];
if do("classify")
    % with the volume step requested too, volumes are computed as each file is
    % classified (one FCS read, one class-file save) and the volume step is skipped
    cur = "classify"; t0 = datetime('now');
    % with the table step requested too, each file's table row is made from the class
    % file contents in the loop (attune_table_row), so the table step reads only the
    % class files of files not classified now
    [ci, tbl_rows] = classify_step(p, c, opts, do("volume"), do("table") && ~pres);
    record_step(p, cur, t0, true, ci);
    vol_done = do("volume");
    if vol_done
        record_step(p, "volume", t0, true, struct('n_files', ci.n_volume, 'n_failed', ci.n_volume_failed, ...
            'with_classify', true));
    end
end

%% volume
if vol_done
    % done in classify
elseif do("volume") && pres
    cur = "volume"; t0 = datetime('now');
    use_par = opts.parallel; if isempty(use_par), use_par = license('test', 'Distrib_Computing_Toolbox'); end
    preserved_volume(p, use_par); % bead reference from class_meta (same-day lab beads)
    record_step(p, cur, t0, true, struct('with_classify', false));
elseif do("volume")
    cur = "volume"; t0 = datetime('now');
    batch_mergedSSC2volume(p)
    record_step(p, cur, t0, true, struct('with_classify', false));
end

%% table
if do("table"), cur = "table"; t0 = datetime('now'); end
if do("table") && pres
    preserved_table(p); % per-Niskin DiscreteTable.mat
elseif do("table")
    generate_attune_table(p.classpath, [p.outpath 'FCSfileinfo.mat'], tbl_rows)
end
if do("table"), record_step(p, cur, t0, true, struct()); end

%% metadata (underway match; bottle match for preserved samples)
if do("metadata"), cur = "metadata"; t0 = datetime('now'); end
if do("metadata") && pres
    preserved_metadata(p, s);
elseif do("metadata") && dlive
    discrete_live_metadata(p, s); % CTD bottles by cast and niskin, joined to AttuneTable
elseif do("metadata")
    match_Attune_underway_LTER([p.outpath 'AttuneTable.mat'], p.uw_fullname);
end
if do("metadata"), record_step(p, cur, t0, true, struct()); end

%% results dashboard export (reads the class files; after metadata for underway positions and T/S)
if do("dashboard") && dlive
    fprintf('dashboard: not built for discrete_live samples yet\n')
elseif do("dashboard") && ~isempty(opts.outpath)
    fprintf('dashboard: skipped (OutPath test run; dashboard_export writes to the cruise folders)\n')
elseif do("dashboard")
    cur = "dashboard"; t0 = datetime('now');
    dargs = {'Sample', p.sample, 'Force', opts.force};
    if ~isempty(opts.root), dargs = [dargs {'Root', string(opts.root)}]; end
    if ~isempty(opts.parallel), dargs = [dargs {'Parallel', logical(opts.parallel)}]; end
    di = dashboard_export(p.cruise, dargs{:});
    if isempty(di), di = struct('n_files', 0, 'n_read', 0, 'n_failed', 0); end
    record_step(p, cur, t0, true, struct('n_files', di(1).n_files, 'n_read', di(1).n_read, 'n_failed', di(1).n_failed));
end

%% volume distributions
if do("voldists")
    cur = "voldists"; t0 = datetime('now');
    get_cruise_voldists_fromEDItable2(p.basepath)
    Plot_Voldists_function(p.basepath, p.outpath)
    record_step(p, cur, t0, true, struct());
end

catch ME
    if cur ~= "", record_step(p, cur, t0, false, struct('message', string(ME.message), 'identifier', string(ME.identifier))); end
    rethrow(ME)
end
end


function made = bead_step(p, c, force)
% made: true when a bead table was written or installed (the bead review is built from it)
made = false;
fn = [p.outpath 'beadstat.mat'];
if c.fcb_beads
    if exist(fn, 'file')
        m = load(fn, 'meta');
        if isfield(m, 'meta') && isfield(m.meta, 'source') && ~force
            fprintf('beads: keeping %s (meta.source "%s"); Force=true to replace it with an FCB table\n', fn, m.meta.source)
            return
        end
    end
    load([p.outpath 'FCSfileinfo.mat'], 'FCSfileinfo')
    B = process_beads_PT_adjust_3(p.basepath, FCSfileinfo, p.beadfiles2include, 'FCB', c.OD2);
    made = height(B) > 0;
else
    try
        info = make_perf_beadstat(regexprep(p.basepath, '[\\/]+$', ''), struct('force', force, 'bead_dir', p.outpath));
        fprintf('beads: PT-transfer bead table from %d performance tests: %s\n', info.ntests, info.installed)
        made = strlength(string(info.installed)) > 0;
    catch ME
        if strcmp(ME.identifier, 'make_perf_beadstat:exists')
            m = load(fn, 'meta');
            fprintf('beads: keeping %s (meta.source "%s")\n', fn, m.meta.source)
        else
            rethrow(ME)
        end
    end
end
end


function [ci, trows] = classify_step(p, c, opts, do_volume, do_table)
% ci: summary for the step record (process_state.mat)
% trows: with do_table, the AttuneTable rows of the files classified now (struct with
% file and row: attune_table_row of each saved class file), for generate_attune_table
if nargin < 4, do_volume = false; end
if nargin < 5, do_table = false; end
trows = struct('file', {cell(0, 1)}, 'row', {cell(0, 1)});
ci = struct('n_files', 0, 'n_failed', 0, 'n_volume', 0, 'n_volume_failed', 0, 'version', "", 'classifier_tag', "", ...
    'files_option', {opts.files}, 'newonly', opts.newonly);
load([p.outpath 'FCSfileinfo.mat'], 'FCSfileinfo')
Fi = FCSfileinfo;
Fi = Fi(~contains(Fi.fcslist, p.filetype2exclude), :);
pres = isfield(p, 'sample') && p.sample == "preserved";
if pres, Fi = Fi(~strcmp(Fi.runtype, 'other'), :); end
Fi = sortrows(Fi, 'matdate_start');
first_time = datetime(min(Fi.matdate_start), 'ConvertFrom', 'datenum'); % volume: bead runs from the cruise's first sample day on
if iscell(opts.files) || isstring(opts.files)
    Fi = Fi(ismember(Fi.fcslist, cellstr(opts.files)), :);
elseif ~isempty(opts.files) && opts.files < height(Fi)
    Fi = Fi(unique(round(linspace(1, height(Fi), opts.files))), :);
end
classfile = strcat(p.classpath, regexprep(Fi.fcslist, '\.fcs$', '.mat'));
if opts.newonly
    have = cellfun(@(x) exist(x, 'file') == 2, classfile);
    Fi = Fi(~have, :); classfile = classfile(~have);
end
if ~pres && ~ismember('trig_BL3_eq340', Fi.Properties.VariableNames) && height(Fi) > 0
    % FCSfileinfo from before Nov 2026: old pro_measured rule, no voltages
    fprintf('classify: FCSfileinfo predates the voltage-based pro_measured rule; recomputing it for these files (rerun the files step to save it)\n')
    Fi = attune_pro_measured(Fi, p.fpath);
end
n = height(Fi);
fprintf('classify: %d files\n', n)
if n == 0, return, end
ctag = strings(n, 1); % classifier_version tag per file
bfall = nan(n, 1); % preserved: days to the furthest lab bead run used (0: same day; class_log, console note)

[bs, bmeta] = load_beadstat(field_or(p, 'beadpath', p.outpath)); % skips runs marked exclude in the bead review
bexcl = bmeta.excluded;
if pres
    % preserved samples: lab runs (current layout, OD2 on GL1), preserved-sample settings
    cfg = discrete_config();
    cfg.cruise = 'LAB'; %bead_reference: attune_config('LAB', t) = OD2 on GL1, current layout (before Aug 2019: v2019, no OD2)
    lc = attune_config('LAB', min(Fi.matdate_start));
    if ~strcmp(lc.OD2, attune_config('LAB', max(Fi.matdate_start)).OD2)
        error('process_cruise:layout', '%s preserved runs span the Aug 2019 filter change', p.cruise)
    end
    cfg.gl1_is_od2_scatter = strcmp(lc.OD2, 'GL1');
    if isfield(bmeta, 'day_window'), cfg.preserved_bead_day_window = bmeta.day_window; end % Inf: cruise's own bead runs
else
    cfg = classifier_config();
    cfg.gl1_is_od2_scatter = strcmp(c.OD2, 'GL1');
    cfg.cruise = p.cruise; %bead_reference: OD2 placement (ref.OD2) and channel map from attune_config
end
[~, h] = system(['git -C "' fileparts(mfilename('fullpath')) '" rev-parse --short HEAD']);
[~, dirty] = system(['git -C "' fileparts(mfilename('fullpath')) '" status --porcelain --untracked-files=no -- classifier_dev']);
version = strtrim(h);
if ~isempty(strtrim(dirty)), version = [version ' + uncommitted classifier_dev changes']; end
src = "FCB beads";
if isfield(bmeta, 'source'), src = string(bmeta.source); end

CS = class_scheme(); codes = CS.notes; ccodes = CS.class.code'; %class codes and their notes (classifier review step 5)
fcsfile = strcat(p.fpath, Fi.fcslist);
names = Fi.fcslist; t = Fi.matdate_start; pro = Fi.pro_measured;
nev = nan(n, 1); ncomp = nan(n, 1); counts = nan(n, numel(ccodes) + 2); err = strings(n, 1);
tgf = 0.8; % preserved: count only the last 80% of acquisition time (as the hand gates)
if pres
    Fi = preserved_label_fixes(Fi, p.cruise); % tube label -> bottle sampled, also for an FCSfileinfo made before the fix
    rt = Fi.runtype; pmeta = table2struct(Fi(:, {'cast' 'niskin' 'sample_label' 'repeat' 'sizefrac' 'vol_analyzed'}));
    codes.class = codes.class + "; in SYBR-stained runs Pro are 7 and heterotrophic bacteria 9";
else
    rt = repmat({''}, n, 1); pmeta = repmat(struct(), n, 1);
end
% classification review: frame and QC per file in the loop, viewer after it
do_review = opts.review; revdir = fullfile(p.outpath, 'review'); R = []; Q = cell(n, 1);
% the review must always match the class files: classifying without updating an
% existing review would leave its frames showing other classes
if ~do_review && exist(fullfile(revdir, 'review_qc.mat'), 'file')
    error('process_cruise:reviewOutOfSync', ['%s has a classification review; classifying with Review=false ' ...
        'would leave it out of sync with the new class files. Run with Review=true.'], revdir);
end
% SYBR (hbac) preserved runs: own panels and QC, on their own page review\hbac\
revdir_h = fullfile(revdir, 'hbac'); Rh = []; Qh = cell(n, 1);
if do_review
    if ~exist(fullfile(revdir, 'frames'), 'dir'), mkdir(fullfile(revdir, 'frames')); end
    R = review_config();
    if pres && any(strcmp(rt, 'hbac'))
        if ~exist(fullfile(revdir_h, 'frames'), 'dir'), mkdir(fullfile(revdir_h, 'frames')); end
        Rh = review_config_hbac();
        Rh.link = struct('href', '../index.html', 'text', 'phytoplankton runs (CHL, PE, Pro)');
    end
end
use_par = opts.parallel;
if isempty(use_par), use_par = license('test', 'Distrib_Computing_Toolbox') && n > 4; end
if use_par && isempty(gcp('nocreate')), parpool(min(opts.workers, parcluster().NumWorkers)); end
M = 0; if use_par, M = opts.workers; end % at most Workers at once, also in a bigger pool already open
% volumes in the same pass (volume step requested too)
V = []; vrow = cell(n, 1); verr = strings(n, 1);
trow = cell(n, 1); % table rows (do_table)
if do_volume, V = volume_setup(p, first_time); end
% progress in the command window: a line every 20 finished files
classify_progress(n);
dq = [];
if use_par, dq = parallel.pool.DataQueue; afterEach(dq, @classify_progress); end
parfor (k = 1:n, M)
    t0 = tic;
    try
        [fcsdat, fcshdr] = fca_readfcs(fcsfile{k});
        if pres
            ref = discrete_bead_reference(bs, t(k), cfg);
            if isempty(ref), error('process_cruise:nobeads', 'no lab bead run on %s', datestr(t(k), 'dd-mmm-yyyy')), end
            if strcmp(rt{k}, 'hbac')
                classifier = "assign_class_hbac"; [cls, info] = assign_class_hbac(fcsdat, fcshdr, ref, cfg);
            else
                classifier = "assign_class_discrete"; [cls, info] = assign_class_discrete(fcsdat, fcshdr, ref, cfg, rt{k});
            end
        else
            ref = bead_reference(bs, t(k), cfg);
            classifier = "assign_class_v2"; [cls, info] = assign_class_v2(fcsdat, fcshdr, ref, cfg, pro(k));
        end
        o = struct();
        o.class = double(cls(:));
        o.syn_type = field_or(info, 'syn_type', zeros(numel(cls), 1, 'uint8'));
        o.flag = field_or(info, 'flag', zeros(numel(cls), 1, 'uint8'));
        o.notes = [codes.class; classifier; string(datetime('now')); codes.syn_type; codes.flag];
        o.class_meta = struct('classifier', classifier, 'date', datetime('now'), 'version', version, ...
            'cruise', p.cruise, 'config', c, 'bead_source', src, 'bead_excluded', bexcl, 'ref', ref, 'cfg', cfg, ...
            'pro_measured', pro(k), 'pro_near_trigger_frac', pro_near_trigger(cls, info, pro(k)), ...
            'ncomp', field_or(info, 'ncomp', NaN), 'comp', field_or(info, 'comp', table), ...
            'trigger_edges', field_or(info, 'trigger_edges', field_or(info, 'edges', struct()))); % hbac: info.edges
        o.class_meta.classifier_tag = classifier_version(classifier); ctag(k) = o.class_meta.classifier_tag; % cruise_status: stale when the tag changes
        o.class_meta.dropout_frac_syn = field_or(info, 'dropout_frac_syn', NaN); % laser-dropout QC: (merged pairs + flag 7) / (Syn + flag 7); high: Syn chl and FSC read low
        sf = field_or(info, 'slow_flow', struct()); o.class_meta.slow_flow_frac = field_or(sf, 'frac_time', NaN); o.class_meta.slow_flow_AH = field_or(sf, 'AH', []); % share of run time in slow-flow bins (assign_class_v2 sig.slow_flow; already inside time_burst_frac): above sig.slow_flow.exclude_file_above the file is excluded by default
        if true % event record broken partway (time_break.m; all classifiers since 24 Dec 2026): lost share of run time, already inside time_burst_frac; absent (older class files): the old FCSfileinfo QC_flag still applies
            tbk = field_or(info, 'time_break', struct('found', false, 'lost', 0, 'exclude', false));
            o.class_meta.time_break = tbk; o.class_meta.time_break_frac = tbk.lost; o.class_meta.time_break_exclude = tbk.exclude;
        end
        o.class_meta.n_split_pairs = field_or(info, 'n_split_pairs', NaN); % split Syn pairs merged (assign_class_v2; SPLIT_SYN.md)
        o.class_meta.greenloss = field_or(info, 'greenloss', false); % green-laser signal loss (assign_class_v2 step 27): blue-only Syn counted as Syn (class 2, type 9) ...
        o.class_meta.greenloss_frac_syn = field_or(info, 'greenloss_frac_syn', 0); % ... their share of class 2 (no green PE: Syn PE and type unknown for them)
        o.class_meta.pro_lower_bound = field_or(info, 'pro_lower_bound', false); % class 7 in a file without Pro settings: Pro above the chl trigger only
        o.class_meta.time_burst_frac = field_or(field_or(info, 'time_burst', struct()), 'frac_time', 0); % share of the run time in junk bursts (assign_class_v2 time_burst; events unassigned): AttuneTable and dashboard take it out of the analyzed volume
        o.class_meta.late_start_frac = field_or(field_or(info, 'late_start', struct()), 'frac_time', 0); % share of the run time before a late-arriving sample (assign_class_v2 late start; events unassigned): AttuneTable and dashboard take it out of the analyzed volume
        o.class_meta.late_start_flag = field_or(field_or(info, 'late_start', struct()), 'flag', 0); % 0 none, 1 late start gated, 2 late start without a plateau (not corrected: review)
        o.class_meta.start_transient_frac = field_or(field_or(info, 'start_transient', struct()), 'frac_time', 0); % share of run time cut as a start-of-run transient (assign_class_v2 sig.start_transient); already inside time_burst_frac
        o.class_meta.start_transient_flag = field_or(field_or(info, 'start_transient', struct()), 'flag', 0); % 0 none, 1 cut, 2 start excess without decay (not cut: review)
        o.class_meta.syn_mix = field_or(info, 'syn_mix', struct()); % Syn typing: method (mixture/windows), kept types, positions, soft counts (classes 2/5/8 x types A-D, all events)
        o.class_meta.class12 = field_or(info, 'class12', struct()); % high-SSC nano-Euk gate (assign_class_v2 class 12): pass, counts, valley, blob centre
        if pres
            o.time_gate = time_gate(fcsdat, fcshdr, tgf);
            o.notes(6) = "time_gate: events in the last " + 100*tgf + "% of acquisition time; " + ...
                "counts per ml use time_gate events and class_meta.vol_analyzed_ml";
            m = pmeta(k);
            o.class_meta.sample = "preserved";
            o.class_meta.runtype = string(rt{k});
            o.class_meta.cast = m.cast; o.class_meta.niskin = m.niskin;
            o.class_meta.sample_label = string(m.sample_label); o.class_meta.repeat = m.repeat;
            o.class_meta.sizefrac = string(m.sizefrac);
            o.class_meta.time_gate_fraction = tgf;
            o.class_meta.vol_analyzed_ml = tgf * m.vol_analyzed / 1e6 * (1 - o.class_meta.time_burst_frac); % junk bursts in the gate (assign_class_v2 time_burst, gate_frac): their share of the gated time is not analyzed
            o.class_meta.bead_fallback_days = field_or(ref, 'fallback', struct());
            o.class_meta.pro = field_or(info, 'pro', struct()); % lower_bound used from CHL runs only (n: Pro count)
            o.class_meta.large_pro = field_or(info, 'large_pro', struct());
            o.class_meta.euk_autofluor = field_or(info, 'euk_autofluor', struct());
            o.class_meta.discrete_cfg = field_or(info, 'discrete_cfg', struct()); % settings used (version tag)
            o.class_meta.sybr_drift = field_or(info, 'sybr_drift', struct()); % SYBR carryover: large-cell BL1 drift over the run (euk, crypto, value), flag (above sybr_comp.flag_min), corrected (crypto BL2 compensation applied)
            if strcmp(rt{k}, 'hbac')
                o.class_meta.hbac = struct('n_core', field_or(info, 'n_core', NaN), ...
                    'chlx', field_or(info, 'chlx', []), 'pex', field_or(info, 'pex', []), 'hna', field_or(info, 'hna', struct()));
                o.bact_type = field_or(info, 'bact_type', zeros(numel(cls), 1, 'uint8'));
                o.notes(7) = codes.bact_type;
            end
        end
        if do_volume
            try
                [o, vrow{k}] = volume_file(o, fcsdat, fcshdr, V, datetime(t(k), 'ConvertFrom', 'datenum'));
            catch ME
                verr(k) = string(ME.message);
                warning('process_cruise:volume', '%s: volume not calculated: %s', names{k}, ME.message)
            end
        end
        save_classfile(classfile{k}, o)
        if do_table
            try
                trow{k} = attune_table_row(o, CS); % the saved class file's numbers
            catch ME
                warning('process_cruise:table_row', '%s: table row not made here (the table step reads the class file): %s', names{k}, ME.message)
            end
        end
        if do_review
            try
                warning('off', 'stats:statrobustfit:IterationLimit')
                if strcmp(rt{k}, 'hbac')
                    Qh{k} = review_sample_hbac(cls, info, cfg, revdir_h, names{k}, t(k), fcshdr, Rh, fcsdat);
                else
                    Q{k} = review_sample(fcsdat, fcshdr, cls, info, [], revdir, names{k}, t(k), pro(k), R);
                end
            catch ME
                warning('process_cruise:review', '%s: review frame failed: %s', names{k}, ME.message)
            end
        end
        nev(k) = numel(cls); ncomp(k) = field_or(info, 'ncomp', NaN);
        if pres, bfall(k) = bead_fallback_days(ref); end
        counts(k, :) = [sum(cls(:) == ccodes, 1) sum(o.flag > 0) sum(o.flag == 7)];
    catch ME
        err(k) = string(ME.identifier) + ": " + string(ME.message);
        warning('process_cruise:classify', '%s: %s', Fi.fcslist{k}, ME.message)
    end
    msg = {names{k}, toc(t0), err(k) ~= ""};
    if isempty(dq), classify_progress(msg); else, send(dq, msg); end
end
L = [table(string(Fi.fcslist), t, pro, nev, ncomp, 'VariableNames', {'file' 'time' 'pro_measured' 'n_events' 'ncomp'}) ...
    array2table(counts, 'VariableNames', [CS.class.log_name' {'n_flagged' 'n_syn_unpaired_green'}]) ...
    table(err, 'VariableNames', {'error'})];
if pres, L.runtype = string(rt); end
L.version = repmat(string(version), n, 1); L.classifier_tag = ctag; L.classified = repmat(datetime('now'), n, 1);
if pres, L.bead_fallback_days = bfall; end % lab beads from another day (cruise console note)
L.classified(err ~= "") = NaT;
% a run on some files (Files, NewOnly) keeps the log rows of the other files
lf = [p.outpath 'class_log.mat'];
if exist(lf, 'file')
    try
        o = load(lf, 'L'); oL = o.L(~ismember(o.L.file, L.file), :);
        if ~isempty(oL)
            for v = setdiff(L.Properties.VariableNames, oL.Properties.VariableNames), oL.(v{1}) = repmat(missing_like(L.(v{1})), height(oL), 1); end
            L = sortrows([oL(:, L.Properties.VariableNames); L], 'time');
        end
    catch ME
        warning('process_cruise:class_log', 'earlier class_log not merged: %s', ME.message)
    end
end
save(lf, 'L')
if do_table
    ok = err == "" & ~cellfun(@isempty, trow);
    trows = struct('file', {names(ok)}, 'row', {trow(ok)});
end
fprintf('classify: %d files classified, %d failed; log in %sclass_log.mat\n', sum(err == ""), sum(err ~= ""), p.outpath)
ci.n_files = sum(err == ""); ci.n_failed = sum(err ~= ""); ci.version = string(version);
ci.classifier_tag = strjoin(unique(ctag(ctag ~= "")), ", ");
if do_volume
    ok = err == "";
    volume_merge_table(p, V, names(ok), datetime(t(ok), 'ConvertFrom', 'datenum'), vrow(ok), true);
    fprintf('volume: computed with classify for %d files, %d without a volume\n', sum(ok & verr == ""), sum(ok & verr ~= ""))
    ci.n_volume = sum(ok & verr == ""); ci.n_volume_failed = sum(ok & verr ~= "");
end
if do_review
    if ~isempty(Rh) || exist(fullfile(revdir_h, 'review_qc.mat'), 'file')
        R.link = struct('href', 'hbac/index.html', 'text', 'SYBR bacteria runs');
    end
    if pres % preserved: cast, niskin, station and depth on the review pages
        Q = review_sample_meta(Q, pmeta, p); Qh = review_sample_meta(Qh, pmeta, p);
    end
    review_step(revdir, Q, R, p, version)
    if ~isempty(Rh), review_step(revdir_h, Qh, Rh, p, version), end
end
end


function Q = review_sample_meta(Q, pmeta, p)
% preserved runs: add cast, niskin, sample label, size fraction and, from
% BottleMetadata.mat (preserved_metadata) when there, depth_m and nearest_station
% to each file's review QC struct, for the review page header
M = [];
mf = fullfile(p.outpath, 'BottleMetadata.mat');
if exist(mf, 'file'), B = load(mf, 'M'); if isfield(B, 'M'), M = B.M; end, end
for k = 1:numel(Q)
    if isempty(Q{k}), continue, end
    m = pmeta(k);
    Q{k}.cast = m.cast; Q{k}.niskin = m.niskin;
    Q{k}.sample_label = char(string(m.sample_label)); Q{k}.sizefrac = char(string(m.sizefrac));
    Q{k}.depth_m = NaN; Q{k}.station = '';
    if ~isempty(M) && all(ismember({'sample_label' 'sizefrac'}, M.Properties.VariableNames))
        j = find(string(M.sample_label) == string(m.sample_label) & string(M.sizefrac) == string(m.sizefrac), 1);
        if ~isempty(j)
            if ismember('depth_m', M.Properties.VariableNames), Q{k}.depth_m = double(M.depth_m(j)); end
            if ismember('nearest_station', M.Properties.VariableNames), st = string(M.nearest_station(j)); if ~ismissing(st), Q{k}.station = char(st); end, end
        end
    end
end
end


function classify_progress(x)
% classify_progress(n) resets the counter for n files; classify_progress({name, seconds, failed})
% counts a finished file and prints a line every 20 files and at the last:
% "classify: k of n files (f failed, hh:mm:ss elapsed)"
persistent k n nf t0
if isnumeric(x), k = 0; n = x; nf = 0; t0 = tic; return, end
k = k + 1; nf = nf + x{3};
if mod(k, 20) == 0 || k == n
    fprintf('classify: %d of %d files (%d failed, %s elapsed)\n', k, n, nf, ...
        char(duration(0, 0, toc(t0), 'Format', 'hh:mm:ss')))
end
end


function review_step(revdir, Q, R, p, version)
% merge this run's review QC into the cruise's (files classified earlier keep theirs if
% their frame is still there) and rewrite the viewer
Q = Q(~cellfun(@isempty, Q));
qf = fullfile(revdir, 'review_qc.mat');
if exist(qf, 'file')
    o = load(qf, 'Q');
    if isfield(o, 'Q') && ~isempty(o.Q)
        oldQ = o.Q(:);
        newf = cellfun(@(q) q.file, Q, 'UniformOutput', false);
        keep = ~ismember(cellfun(@(q) q.file, oldQ, 'UniformOutput', false), newf) ...
            & cellfun(@(q) exist(fullfile(revdir, q.frame), 'file') == 2, oldQ);
        Q = [oldQ(keep); Q(:)];
    end
end
if isempty(Q), return, end
build = [char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')) ' (' version ')'];
decfile = fullfile(p.outpath, 'review_decisions.csv');
err = strings(0, 1); %#ok<NASGU> same variables as review_cruise writes
save(qf, 'Q', 'err', 'build', 'decfile')
review_viewer(revdir, Q, R, p.cruise, decfile, build);
fprintf('classify: review of %d files: %s\n', numel(Q), fullfile(revdir, 'index.html'))
end


function m = missing_like(x)
% a missing value of x's type (for log columns an older class_log lacks)
if isstring(x), m = string(missing); elseif isnumeric(x), m = NaN; elseif isdatetime(x), m = NaT; else, m = {''}; end
end


function g = time_gate(fcsdat, fcshdr, frac)
% preserved samples: events in the last frac of the acquisition time (the hand-gated
% analysis left out the first 20% of each run; ApplyAWSgates_hierarchical)
it = find(strcmpi({fcshdr.par.name}, 'Time'), 1);
if isempty(it), it = 1; end
full = 1000 * etime(datevec([fcshdr.date ' ' fcshdr.stoptime]), datevec([fcshdr.date ' ' fcshdr.starttime]));
g = fcsdat(:, it) <= full & fcsdat(:, it) > full * (1 - frac);
end


function f = pro_near_trigger(cls, info, pro)
% Pro-setting files: fraction of Pro (class 7) within 0.1 log of the SSC or chl (BL3)
% trigger edge, i.e. where the trigger may be cutting off small, dim Pro (a quality
% flag, not a correction). NaN for other files or without Pro
f = NaN;
p = cls == 7;
if ~pro || ~any(p) || ~isfield(info, 'features') || ~isfield(info, 'trigger_edges'), return, end
near = false(sum(p), 1);
for ch = {'SSC' 'BL3'}
    if isfield(info.trigger_edges, ch{1})
        near = near | info.features.(ch{1})(p) - info.trigger_edges.(ch{1}) < 0.1;
    end
end
f = mean(near);
end


function d = bead_fallback_days(ref)
% preserved bead reference: days to the furthest lab bead run used (0 when every
% channel came from same-day runs; discrete_bead_reference ref.fallback per channel,
% or ref.fallback_days for a whole-day fallback)
d = 0;
if isfield(ref, 'fallback') && isstruct(ref.fallback)
    v = struct2cell(ref.fallback); v = [v{:}];
    if ~isempty(v), d = max(d, max(v)); end
end
if isfield(ref, 'fallback_days'), d = max(d, ref.fallback_days); end
end


function v = field_or(s, f, default)
if isfield(s, f), v = s.(f); else, v = default; end
end


function save_classfile(fn, o)
save(fn, '-struct', 'o')
end


function record_step(p, step, t0, ok, info)
% one entry in <outpath>\process_state.mat (variable steps, struct array), read by
% cruise_status: step, sample, started, finished, ok, code version, options, info
fn = [p.outpath 'process_state.mat'];
[~, h] = system(['git -C "' fileparts(mfilename('fullpath')) '" rev-parse --short HEAD']);
r = struct('step', string(step), 'sample', string(p.sample), 'started', t0, 'finished', datetime('now'), ...
    'ok', ok, 'code_version', string(strtrim(h)), 'options', p.opts, 'info', info);
steps = r;
try
    if exist(fn, 'file')
        o = load(fn, 'steps');
        if isfield(o, 'steps'), steps = [o.steps(:); r]; end
    end
catch ME
    warning('process_cruise:process_state', 'earlier process_state.mat not read: %s', ME.message)
end
try
    save(fn, 'steps')
catch ME
    warning('process_cruise:process_state', 'step record not saved: %s', ME.message)
end
end


function write_log(p)
fn = [p.outpath 'process_cruise_log.mat'];
run = struct('date', datetime('now'), 'p', p);
runs = run;
if exist(fn, 'file')
    r = load(fn, 'runs');
    if isfield(r, 'runs'), runs = [r.runs(:); run]; end
end
save(fn, 'runs')
end


function steps = step_list(req)
% step labels in run order; "core" and "all" expand
order = ["files" "beads" "classify" "volume" "table" "metadata" "dashboard" "voldists"];
req = lower(strtrim(req(:)'));
if any(req == "all"), req = [req order]; end
if any(req == "core"), req = [req order(1:7)]; end
req = req(~ismember(req, ["core" "all"]));
bad = setdiff(req, order);
if ~isempty(bad)
    error('process_cruise:steps', 'Unknown step "%s". Steps are: %s, or "core" / "all"', bad(1), strjoin(order, ', '))
end
steps = order(ismember(order, req));
end
