function r = attune_table_row(o, CS)
% function r = attune_table_row(o, CS)
% The per-file numbers of one AttuneTable row, from a class file's contents:
% o = load(classfile), or the struct process_cruise saves as the class file (its
% classify loop builds the rows this way, so the table step need not read the class
% files again). generate_attune_table assembles the rows and adds the FCSfileinfo
% columns, Pro-not-measured masking, review and burst flags, and metadata.
%
% o fields used: class, volume_cubic_microns (NaN when missing: no size calibration
% yet), vol_flag, file_hv, syn_type, flag, class_meta, notes, assign_class_function
% CS  class_scheme() (optional; pass it when calling for many files)
%
% r fields: Count, Biovol, Carbon (1 x 7: Syn, Euk size bins <= 2 3 5 10 20 um, Pro),
% NewCount, NewBiovol, NewCarbon (CS.table.own), Euk_high_SSC_sparse (count, biovolume,
% carbon of a class 12 sparse-tier file), Euk_long_pulse (count, biovolume, carbon of
% long-pulse Euks, CS.table.long_pulse_flag; NaN without flags), SynPart_count, Unassigned_count,
% SynTypeCount, SynTypeSoft, FlagCount, Pro_near_trigger_fraction, ProMeasured,
% Num_particles, Scatter_hv, notes, assign_class_function ('' when not in o)
%
% Dec 2026: split out of generate_attune_table (same numbers)

if nargin < 2 || isempty(CS), CS = class_scheme(); end
EukSizes = [0 2 3 5 10 20]; % as generate_attune_table
newclass = CS.table.own;
syn_classes = CS.syn_classes(:);
syn_codes = CS.syn_type.code(:);
flag_codes = CS.flag.code(:);

cls = o.class;
if isfield(o, 'volume_cubic_microns'), volume = o.volume_cubic_microns; else, volume = NaN .* cls; end
carbon = real(biovol2carbon(volume, 0)); % picograms per cell (real: values came with + 0i)

r = struct();
r.Num_particles = length(volume);
r.Scatter_hv = NaN;
% share of the run time in junk bursts (class_meta.time_burst_frac; 0 for older class files):
% generate_attune_table takes it out of VolAnalyzed_ml
r.TimeBurst_frac = 0;
if isfield(o, 'class_meta') && isfield(o.class_meta, 'time_burst_frac') && isfinite(o.class_meta.time_burst_frac), r.TimeBurst_frac = o.class_meta.time_burst_frac; end
% late start (class_meta.late_start_frac / _flag): share of the run time before the sample
% arrived (events unassigned), also out of VolAnalyzed_ml; flag 2 = late without a plateau
r.LateStart_frac = 0; r.LateStart_flag = 0;
if isfield(o, 'class_meta') && isfield(o.class_meta, 'late_start_frac') && isfinite(o.class_meta.late_start_frac), r.LateStart_frac = o.class_meta.late_start_frac; end
if isfield(o, 'class_meta') && isfield(o.class_meta, 'late_start_flag'), r.LateStart_flag = double(o.class_meta.late_start_flag); end
% slow flow (class_meta.slow_flow_frac, assign_class_v2 sig.slow_flow): share of run time in
% slow-flow bins, already inside TimeBurst_frac; SlowFlow_exclude 1 above the cutoff of the
% classifier settings that made the file (cfg.sig.slow_flow.exclude_file_above): default exclude
r.SlowFlow_frac = 0; r.SlowFlow_exclude = 0;
if isfield(o, 'class_meta') && isfield(o.class_meta, 'slow_flow_frac') && isfinite(o.class_meta.slow_flow_frac)
    r.SlowFlow_frac = o.class_meta.slow_flow_frac;
    cut = Inf; try, cut = o.class_meta.cfg.sig.slow_flow.exclude_file_above; catch, end
    r.SlowFlow_exclude = double(r.SlowFlow_frac > cut);
end
% event record broken partway through the run (class_meta.time_break_frac, time_break.m):
% share of run time lost after the break, already inside TimeBurst_frac; TimeBreak_exclude 1
% when more than the classifier cutoff (0.5) is lost. NaN for class files without the check
% (SYBR runs, older classifier versions): there the old QC_flag still sets the default exclude
r.TimeBreak_frac = NaN; r.TimeBreak_exclude = NaN;
if isfield(o, 'class_meta') && isfield(o.class_meta, 'time_break_frac')
    r.TimeBreak_frac = double(o.class_meta.time_break_frac); r.TimeBreak_exclude = double(o.class_meta.time_break_exclude);
end
if isfield(o, 'file_hv') && isstruct(o.file_hv), r.Scatter_hv = o.file_hv.SSC;
elseif isfield(o, 'file_hv') && isscalar(o.file_hv), r.Scatter_hv = o.file_hv; end % class files before 2023 kept SSC hv as a number (EN644 _test_ runs)

nb = numel(EukSizes) + 1; % Syn, the Euk size bins, Pro
r.Count = NaN(1, nb); r.Biovol = r.Count; r.Carbon = r.Count;
% Syn
r.Count(1) = sum(cls == 2);
r.Biovol(1) = nansum(volume(cls == 2));
r.Carbon(1) = nansum(carbon(cls == 2));
% Euks (class 1) by equivalent spherical diameter
diam = (volume*3/4/pi).^(1/3)*2;
% pre-Aug 2019 no-OD2 cruises: cells beyond the correctable SSC range (vol_flag,
% batch_mergedSSC2volume) carry the largest correctable volume as a lower bound;
% count them as >10 um for the size bins (biovolume/carbon keep the lower bound)
if isfield(o, 'vol_flag') && numel(o.vol_flag) == numel(diam)
    diam(o.vol_flag) = max(diam(o.vol_flag), 10.001);
end
for ii = 1:length(EukSizes)-1
    ind = find(diam <= EukSizes(ii+1) & ismember(cls, CS.table.euk));
    r.Count(ii+1) = size(ind, 1);
    r.Biovol(ii+1) = nansum(volume(ind));
    r.Carbon(ii+1) = nansum(carbon(ind));
end
% Pro
r.Count(nb) = sum(cls == 7);
r.Biovol(nb) = nansum(volume(cls == 7));
r.Carbon(nb) = nansum(carbon(cls == 7));

% single classes, Syn on particle, unassigned
r.NewCount = NaN(1, numel(newclass)); r.NewBiovol = r.NewCount; r.NewCarbon = r.NewCount;
for ii = 1:numel(newclass)
    ind = cls == newclass(ii);
    r.NewCount(ii) = sum(ind);
    r.NewBiovol(ii) = nansum(volume(ind));
    r.NewCarbon(ii) = nansum(carbon(ind));
end
% class 12 sparse tier (class_meta.class12.tier 2: no 2-D group in the file, only the
% high-dS events well below the Euk curve; 19 Dec 2026): own columns Euk_high_SSC_sparse_*,
% not in Euk_high_SSC_*. Class files before the tier: all class 12 in Euk_high_SSC_*
r.Euk_high_SSC_sparse = [0 0 0]; % count, biovolume, carbon
k12 = find(newclass == 12, 1);
if ~isempty(k12) && isfield(o, 'class_meta') && isfield(o.class_meta, 'class12') && isfield(o.class_meta.class12, 'tier') && o.class_meta.class12.tier == 2
    r.Euk_high_SSC_sparse = [r.NewCount(k12) r.NewBiovol(k12) r.NewCarbon(k12)];
    r.NewCount(k12) = 0; r.NewBiovol(k12) = 0; r.NewCarbon(k12) = 0;
end
r.SynPart_count = sum(cls == 8);
r.Euk_high_SSC_size_flag = NaN; % class 12 volume method (volume_file class12_volume): 0 FSC-H as is, 1 pre-2019 anchored, 2 default anchor
if any(cls == 12) && isfield(o, 'class12_volume') && isfield(o.class12_volume, 'flag'), r.Euk_high_SSC_size_flag = o.class12_volume.flag; end
r.Unassigned_count = sum(cls == 0);

% class_meta, syn_type, flag (NaN for class files without them: older classifiers)
r.Pro_near_trigger_fraction = NaN; r.ProMeasured = NaN;
cm = struct(); if isfield(o, 'class_meta'), cm = o.class_meta; end
if isfield(cm, 'pro_near_trigger_frac'), r.Pro_near_trigger_fraction = cm.pro_near_trigger_frac; end
if isfield(cm, 'pro_measured'), r.ProMeasured = double(cm.pro_measured); end
r.SynTypeCount = NaN(1, numel(syn_classes)*numel(syn_codes));
if isfield(o, 'syn_type') && numel(o.syn_type) == numel(cls)
    st = o.syn_type;
    if isfield(o, 'class_meta'), st = syn_type_current(st, o.class_meta); end
    col = 0;
    for ii = 1:numel(syn_classes)
        for jj = 1:numel(syn_codes)
            col = col + 1;
            r.SynTypeCount(col) = sum(cls == syn_classes(ii) & st == syn_codes(jj));
        end
    end
end
r.SynTypeSoft = NaN(1, 4); % class 2 Syn, types A-D: summed mixture posteriors
if isfield(cm, 'syn_mix') && isfield(cm.syn_mix, 'method') && strcmp(cm.syn_mix.method, 'mixture')
    r.SynTypeSoft = cm.syn_mix.soft(1, :);
end
r.FlagCount = NaN(1, numel(flag_codes));
if isfield(o, 'flag') && numel(o.flag) == numel(cls)
    for ii = 1:numel(flag_codes)
        r.FlagCount(ii) = sum(o.flag == flag_codes(ii));
    end
end
% long-pulse Euks (chain-forming diatom index, 22 Dec 2026): Euks of class 1 or 12 with the
% long-pulse flag, a subset of those classes' columns. NaN without a flag vector (older
% classifiers)
r.Euk_long_pulse = NaN(1, 3); % count, biovolume, carbon
if isfield(CS.table, 'long_pulse_flag') && isfield(o, 'flag') && numel(o.flag) == numel(cls)
    ind = o.flag == CS.table.long_pulse_flag & ismember(cls, [CS.table.euk 12]);
    r.Euk_long_pulse = [sum(ind) nansum(volume(ind)) nansum(carbon(ind))];
end

% for table_metadata (from the last file in the table)
r.notes = []; if isfield(o, 'notes'), r.notes = o.notes; end
r.assign_class_function = ''; if isfield(o, 'assign_class_function'), r.assign_class_function = o.assign_class_function; end
end
