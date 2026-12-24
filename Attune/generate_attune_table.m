 %Generates the attune table from Class files and FCSfileinfo.mat only
%slightly different from EDI table
%namely, we have counts of all particles, and piceouks_with_PE < 3

%Saves a table of stats about the fcs files as well as a variable 
%table_metadata which saves date generated and assign class function used

%classpath should end in \

function [] = generate_attune_table(classpath, FCSfileinfopath, rows)
% rows (optional): rows already made by process_cruise's classify loop, struct with
% file (FCS file names) and row (cell, attune_table_row results); files not in it
% are read from their class files. Same numbers either way (Dec 2026)

Attune = load([FCSfileinfopath]);

CS = class_scheme(); %class codes, column names and groups (classifier review step 5)
Euk_celltypes = CS.table.euk; %class 1 only. Class 6 (Euks whose PE channels are raised by preservation) has its own
%Euk_PE_shift columns and is not in the Euk columns, so no event is counted twice (28 Nov 2026; it
%was in both since 27 Nov)

% identify bead run files and determine mean bead SSC-H for cruise
% may need to adjust epsilon and/or minpts depending on cruise

% read in and process Attune data files
%classlist = dir([classpath, '*.mat']); 
filelist = regexprep(Attune.FCSfileinfo.fcslist,'fcs', 'mat'); 
AttuneTable = table(Attune.FCSfileinfo.fcslist, datetime(Attune.FCSfileinfo.matdate_start, 'ConvertFrom', 'datenum'), datetime(Attune.FCSfileinfo.matdate_stop, 'ConvertFrom', 'datenum'), Attune.FCSfileinfo.vol_analyzed/1e6, 'VariableNames', {'Filename' 'StartDate' 'StopDate' 'VolAnalyzed_ml'});

%go ahead and add these to AttuneTable for all cruises. Their purpose is
%information for masking alternating settings. So after that only run
%masking on cruises that sampled with alternating settings.
AttuneTable.trigger1_parameter = Attune.FCSfileinfo.trigger1_parameter;
AttuneTable.trigger1_threshhold = Attune.FCSfileinfo.trigger1_threshhold;
AttuneTable.trigger2_parameter = Attune.FCSfileinfo.trigger2_parameter;
AttuneTable.trigger2_threshhold = Attune.FCSfileinfo.trigger2_threshhold;

% Creating the variables
%Syn, Euk<=2, Euk<=3, Euk<=5, Euk<=10, Euk<=20 (um), Pro. PE-containing Euks are not
%pooled here: low-PE and high-PE crypto and Euk with Syn have their own columns below, so
%no event is counted in two class columns (combined Euk_w_PE columns dropped 28 Nov 2026)

EukSizes = [0 2 3 5 10 20];
%numBins = 1+2*(length(EukSizes)-1);
numBins = 2+length(EukSizes); %Count has numBins-1 columns: Syn, the 5 Euk size bins, Pro
Count = NaN(length(filelist),numBins-1);
Biovol = Count;
Carbon = Count;
rem_ind = [];
Scatter_hv = NaN(length(filelist), 1);
% classes and per-event codes added with assign_class_v2 (Nov 2026):
% count, biovolume, carbon of single classes; Syn-type and flag counts
% (NaN for class files without syn_type / flag, i.e. older classifiers)
newclass = CS.table.own;
newclassnames = strcat(CS.class.column(ismember(CS.class.code, newclass))', 'X'); %6: Euks with PE channels raised by preservation (not in the Euk columns); class 10 dropped 22 Dec 2026 (no longer assigned)
NewCount = NaN(length(filelist), numel(newclass));
NewBiovol = NewCount; NewCarbon = NewCount;
SynPart_count = NaN(length(filelist), 1); %class 8: Syn on particle, count only (not Syn size or carbon)
syntype_classes = [num2cell(CS.syn_classes') CS.class.column(ismember(CS.class.code, CS.syn_classes))]; %2, 5, 8, 11 (11 since classifier review step 5)
syntype_codes = [num2cell(CS.syn_type.code) CS.syn_type.name]; %4 types since 26 Nov 2026 (syn_type_current); 5: per-file mixture, posterior < 0.8
SynTypeCount = NaN(length(filelist), size(syntype_classes, 1)*size(syntype_codes, 1));
SynTypeSoft = NaN(length(filelist), 4); %class 2 Syn, types A-D: summed mixture posteriors (class_meta.syn_mix.soft; ambiguous events shared out), NaN without the mixture
flag_codes = [num2cell(CS.flag.code) CS.flag.column];
%flags 6-9: laser dropout, a Syn recorded as two events. Pairs are merged into one event (flag 6 = the
%merged green part). Flag 7 (unpaired green part) is a separate Syn count, not in Syn_count (Syn total =
%Syn_count + Flag_split_Syn_unpaired_green_part_count); flags 6, 8 and 9 are not counted
Pro_near_trigger_fraction = NaN(length(filelist), 1); %class_meta.pro_near_trigger_frac (Pro-setting files)
ProMeasured = NaN(length(filelist), 1); %class_meta.pro_measured: the setting the file was classified with
Euk_long_pulse = NaN(length(filelist), 3); %long-pulse Euks (flag CS.table.long_pulse_flag on class 1 or 12): count, biovolume, carbon; a subset of the Euk columns
Euk_high_SSC_sparse = NaN(length(filelist), 3); %class 12 sparse tier (class_meta.class12.tier 2): count, biovolume, carbon; not in Euk_high_SSC_*
Euk_high_SSC_size_flag = NaN(length(filelist), 1); %class 12 volumes: 0 FSC-H calibration as is, 1 pre-Aug 2019 per-cruise FSC anchor (higher uncertainty), 2 no anchor for the cruise (default shift); NaN no class 12
FlagCount = NaN(length(filelist), size(flag_codes, 1));
Num_particles= NaN(length(filelist), 1); 
Unassigned_count = NaN(length(filelist), 1); %class 0 (flagged events included): detritus-burst check
TimeBurst_frac = zeros(length(filelist), 1); %share of run time in junk bursts (assign_class_v2 time_burst): out of VolAnalyzed_ml
TimeBreak_frac = nan(length(filelist), 1); TimeBreak_exclude = nan(length(filelist), 1); %event record broken partway (time_break.m; lost time inside TimeBurst_frac); NaN: no such check, old QC_flag applies
SlowFlow_frac = zeros(length(filelist), 1); SlowFlow_exclude = zeros(length(filelist), 1); %slow-flow bins (assign_class_v2 sig.slow_flow; inside TimeBurst_frac); exclude 1: above the classifier's cutoff, default exclude
LateStart_frac = zeros(length(filelist), 1); LateStart_flag = zeros(length(filelist), 1); %run time before a late-arriving sample (assign_class_v2 late start): out of VolAnalyzed_ml; flag 2 = no plateau, not corrected

% per-file numbers (attune_table_row): rows the classify loop already made (rows),
% otherwise from the class file
if nargin < 3 || isempty(rows), rows = struct('file', {cell(0, 1)}, 'row', {cell(0, 1)}); end
[have, loc] = ismember(Attune.FCSfileinfo.fcslist, cellstr(rows.file));
n_read = 0; meta_row = [];
for count = 1:length(filelist) %go through each of the files in the FCSfileinfo
    if have(count)
        r = rows.row{loc(count)};
    else
        filename = [classpath filelist{count}]; %load class file
        if ~exist(filename, 'file')
            rem_ind = [rem_ind count]; %indeces to remove from final table
            disp(['skipped ', filelist{count}])
            continue
        end
        n_read = n_read + 1;
        if ~rem(n_read, 10), disp([num2str(count) ' of ' num2str(length(filelist))]), end
        r = attune_table_row(load(filename), CS);
    end
    Count(count,:) = r.Count; Biovol(count,:) = r.Biovol; Carbon(count,:) = r.Carbon;
    NewCount(count,:) = r.NewCount; NewBiovol(count,:) = r.NewBiovol; NewCarbon(count,:) = r.NewCarbon;
    SynPart_count(count) = r.SynPart_count; Unassigned_count(count) = r.Unassigned_count;
    SynTypeCount(count,:) = r.SynTypeCount; SynTypeSoft(count,:) = r.SynTypeSoft; FlagCount(count,:) = r.FlagCount;
    Pro_near_trigger_fraction(count) = r.Pro_near_trigger_fraction; ProMeasured(count) = r.ProMeasured;
    if isfield(r, 'Euk_high_SSC_size_flag'), Euk_high_SSC_size_flag(count) = r.Euk_high_SSC_size_flag; end
    if isfield(r, 'Euk_high_SSC_sparse'), Euk_high_SSC_sparse(count,:) = r.Euk_high_SSC_sparse; end
    if isfield(r, 'Euk_long_pulse'), Euk_long_pulse(count,:) = r.Euk_long_pulse; end
    Num_particles(count) = r.Num_particles; Scatter_hv(count) = r.Scatter_hv;
    if isfield(r, 'TimeBurst_frac'), TimeBurst_frac(count) = r.TimeBurst_frac; end
    if isfield(r, 'LateStart_frac'), LateStart_frac(count) = r.LateStart_frac; LateStart_flag(count) = r.LateStart_flag; end
    if isfield(r, 'SlowFlow_frac'), SlowFlow_frac(count) = r.SlowFlow_frac; SlowFlow_exclude(count) = r.SlowFlow_exclude; end
    if isfield(r, 'TimeBreak_frac'), TimeBreak_frac(count) = r.TimeBreak_frac; TimeBreak_exclude(count) = r.TimeBreak_exclude; end
    meta_row = r;
end
if any(have), fprintf('table: %d rows made in the classify loop, %d class files read\n', sum(have), n_read), end



%define column names
classnames = {'SynX'};
for ii = 2:length(EukSizes)
    classnames = [classnames; ['Euk_without_PE_leq' num2str(EukSizes(ii)) 'umX']]; 
end

classnames = [classnames; {'ProX'}];

AttuneTable = [AttuneTable array2table(Count, 'VariableNames', regexprep(classnames, 'X', '_count'))];
AttuneTable = [AttuneTable array2table(Biovol, 'VariableNames', regexprep(classnames, 'X', '_biovolume'))];
AttuneTable = [AttuneTable array2table(Carbon, 'VariableNames', regexprep(classnames, 'X', '_carbon'))];
% pro_measured: as the file was classified (class_meta, process_cruise), else from
% FCSfileinfo (older class files; older FCSfileinfo files lack it)
pm = ProMeasured;
if ismember('pro_measured', Attune.FCSfileinfo.Properties.VariableNames)
    fpm = double(Attune.FCSfileinfo.pro_measured);
    pm(isnan(pm)) = fpm(isnan(pm));
end
if any(~isnan(pm))
    % Pro not measured: Pro columns empty, and the lower bound is the Pro above the chl
    % trigger that v2 calls class 7 there (assign_class_v2, pro_in_euk_runs) plus the
    % remaining Pro-like events (flag 4); in Pro-setting files the lower bound is empty
    % (Nov 2026)
    nopro = pm == 0;
    pro_eukrun = AttuneTable.Pro_count; pro_eukrun(isnan(pro_eukrun)) = 0;
    AttuneTable.Pro_count(nopro) = NaN;
    AttuneTable.Pro_biovolume(nopro) = NaN;
    AttuneTable.Pro_carbon(nopro) = NaN;
    AttuneTable.Pro_lower_bound_count = FlagCount(:, 4) + pro_eukrun;
    AttuneTable.Pro_lower_bound_count(~nopro) = NaN;
    AttuneTable.Pro_measured = pm;
else
    AttuneTable.Pro_lower_bound_count = NaN(height(AttuneTable), 1);
    AttuneTable.Pro_measured = pm;
end
AttuneTable.Pro_near_trigger_fraction = Pro_near_trigger_fraction;
AttuneTable.Euk_high_SSC_size_flag = Euk_high_SSC_size_flag;

AttuneTable = [AttuneTable array2table(NewCount, 'VariableNames', regexprep(newclassnames, 'X', '_count'))];
AttuneTable = [AttuneTable array2table(NewBiovol, 'VariableNames', regexprep(newclassnames, 'X', '_biovolume'))];
AttuneTable = [AttuneTable array2table(NewCarbon, 'VariableNames', regexprep(newclassnames, 'X', '_carbon'))];
AttuneTable = [AttuneTable array2table(Euk_high_SSC_sparse, 'VariableNames', {'Euk_high_SSC_sparse_count' 'Euk_high_SSC_sparse_biovolume' 'Euk_high_SSC_sparse_carbon'})];
AttuneTable = [AttuneTable array2table(Euk_long_pulse, 'VariableNames', {'Euk_long_pulse_count' 'Euk_long_pulse_biovolume' 'Euk_long_pulse_carbon'})];
AttuneTable.Syn_on_particle_count = SynPart_count;
stnames = {};
for ii = 1:size(syntype_classes, 1)
    for jj = 1:size(syntype_codes, 1)
        stnames{end+1} = [syntype_classes{ii,2} '_' syntype_codes{jj,2} '_count'];
    end
end
AttuneTable = [AttuneTable array2table(SynTypeCount, 'VariableNames', stnames)];
AttuneTable = [AttuneTable array2table(SynTypeSoft, 'VariableNames', {'Syn_typeA_soft' 'Syn_typeB_soft' 'Syn_typeC_soft' 'Syn_typeD_soft'})];
kf = [flag_codes{:,1}] ~= CS.table.long_pulse_flag; %the long-pulse flag is counted in Euk_long_pulse_count instead
AttuneTable = [AttuneTable array2table(FlagCount(:, kf), 'VariableNames', strcat(flag_codes(kf,2)', '_count'))];

AttuneTable.Num_particles = Num_particles; 
AttuneTable.Unassigned_count = Unassigned_count;
AttuneTable.QC_flag = Attune.FCSfileinfo.QC_flag;
AttuneTable.QC_flowrates = Attune.FCSfileinfo.QC_flowrates; 
AttuneTable.QC_dataintegrity = Attune.FCSfileinfo.QC_dataintegrity;
% final post-review flag (Nov 2026): 1 = marked exclude in the class review
% (bead_calibrated\review_decisions.csv). Every row is kept here; the EDI tables leave
% these out. After a later review, update with apply_review_excludes(cruise)
AttuneTable.SlowFlow_frac = SlowFlow_frac; AttuneTable.SlowFlow_exclude = SlowFlow_exclude;
AttuneTable.TimeBreak_frac = TimeBreak_frac; AttuneTable.TimeBreak_exclude = TimeBreak_exclude;
AttuneTable.Review_exclude = review_exclude_column(AttuneTable.Filename, fullfile(classpath, '..', 'review_decisions.csv'), AttuneTable.QC_flag, AttuneTable.SlowFlow_exclude, AttuneTable.TimeBreak_exclude);

AttuneTable.Scatter_hv = Scatter_hv; 
% junk bursts (assign_class_v2 time_burst, Dec 2026): their share of the run time is not
% analyzed (events unassigned), so it comes out of the volume; TimeBurst_frac keeps it
AttuneTable.TimeBurst_frac = TimeBurst_frac;
% late start (assign_class_v2, Dec 2026): run time before the sample arrived, events
% unassigned, also out of the volume; LateStart_flag 2 = late without a plateau (not corrected)
AttuneTable.LateStart_frac = LateStart_frac;
AttuneTable.LateStart_flag = LateStart_flag;
AttuneTable.VolAnalyzed_ml = AttuneTable.VolAnalyzed_ml .* (1 - TimeBurst_frac - LateStart_frac);

AttuneTable(rem_ind,:) = []; 
AttuneTable = sortrows(AttuneTable, 'StartDate');
% detritus bursts (Dec 2026): unassigned events per ml >= 3x the median of the neighbouring
% files with the same Pro setting (detritus_burst). The burst's upper tail reaches the small
% Euks, so their counts can be too high; rows are kept, flag only
[AttuneTable.Unassigned_burst_ratio, AttuneTable.Detritus_burst] = detritus_burst(AttuneTable.StartDate, ...
    AttuneTable.Unassigned_count ./ AttuneTable.VolAnalyzed_ml, AttuneTable.Pro_measured);

%notes(2) is where assign_class_function should be saved, sometimes saved
%as its own variable in class files
if isempty(meta_row), meta_row = struct('notes', {[]}, 'assign_class_function', ''); end
notes = meta_row.notes; assign_class_function = meta_row.assign_class_function;
if ~isempty(assign_class_function)
    table_metadata = {assign_class_function; classpath; string(datetime())};
else 
    table_metadata = {notes(2); classpath; string(datetime())};
    if numel(notes) >= 5 %assign_class_v2 class files: class, syn_type and flag code descriptions
        table_metadata = [table_metadata; {notes(1); notes(4); notes(5); ...
            'Crypto_lowPE/Crypto_highPE = classes 3/4; Euk_PE_shift = class 6 (Euks whose PE channels are raised by preservation; not in the Euk columns: Euk total = Euk_without_PE_leq20um + Euk_PE_shift for cells up to 20 um); Euk_with_Syn = class 5; Syn_on_particle = class 8 (not in Syn_count); Euk_long_pulse = Euks (class 1 or 12) with a very long side-scatter pulse (SSC log10 A/H more than 0.45 above the file''s Euk median, flag 10): an index of chain-forming diatoms, a subset already in the Euk and Euk_high_SSC columns (not added to them); biovolume and carbon from the usual Euk sizing, which is rough for chains; live runs only; Syn_clump = class 11 (Syn-type PE spectrum and PE:chl, several Syns'' worth of pigment, much larger than Syn; not in Syn_count); Euk_high_SSC = class 12 (high side-scatter nano-Euks, possible coccolithophores; biovolume from FSC-H, not SSC; not in the Euk columns; Euk_high_SSC_size_flag 1/2 = pre-Aug 2019 FSC anchored, higher size uncertainty; Euk_high_SSC_sparse = class 12 in files with no compact class 12 group, only the high side-scatter events well below the Euk chl-size curve, at least 3: a conservative low-abundance estimate with a floor of ~0.2-0.5 cells/ml, not in Euk_high_SSC); Syn type counts by class (Syn, Euk_with_Syn, Syn_on_particle, Syn_clump; type_ambiguous: the per-file mixture gives no type a posterior of 0.8); Syn_typeX_soft = class 2 Syn by summed mixture posteriors, ambiguous events shared out (NaN where the file had too few Syn and fixed windows were used); flags are class 0 events'; ...
            'Pro_count/biovolume/carbon NaN in files run without Pro settings; Pro_lower_bound_count = class 7 (Pro above the chl trigger) plus Pro-like events (flag 4) there, NaN in Pro-setting files; Pro_near_trigger_fraction = share of Pro within 0.1 log of the SSC or chl trigger edge (Pro-setting files)'; ...
            'TimeBurst_frac = share of the run time in junk bursts (many times the usual event rate; their events unassigned), already taken out of VolAnalyzed_ml'; ...
            'LateStart_frac = share of the run time before a late-arriving sample (run starting with particle-free fluid; those events unassigned), already taken out of VolAnalyzed_ml; LateStart_flag = 1 corrected that way, 2 late start whose cell rate never levels off (not corrected; review)'; ...
            'SlowFlow_frac = share of the run time in flow-fault bins (per 2% time bin: median FSC A/H of fluorescent events above 3, slow particles; or median SSC A/H above 1.5 in at least 3 adjacent bins, SSC pulse fault): those events unassigned and their time already inside TimeBurst_frac; SlowFlow_exclude = 1 above the classifier cutoff (0.3), where the rest of the run is biased too'; ...
            'TimeBreak_frac = share of the run time lost after the event record breaks (values offset from one event on, so event times step backwards): events after the break unassigned, their time already inside TimeBurst_frac; TimeBreak_exclude = 1 when more than half the run is lost; NaN where the classifier has no such check (SYBR runs, older class files)'; ...
            'QC_flag = file-level flow QC from FCSfileinfo (SSC A/H median < 1.5, std < 2, event times never backwards); kept for reference, sets the default exclude only where TimeBreak_frac is NaN'; ...
            'Review_exclude = 1: file marked exclude in the class review (review_decisions.csv), or with no review status and SlowFlow_exclude 1 or TimeBreak_exclude 1 (or QC_flag 0 where TimeBreak_frac is NaN) (default exclude); rows kept here, left out of the EDI tables'; ...
            'Unassigned_count = class 0 events (flagged events included); Unassigned_burst_ratio = unassigned per ml over the median of up to 10 files each side with the same Pro setting within 6 h (NaN with fewer than 4); Detritus_burst = 1 when that ratio is 3 or more: a burst of small detritus-like particles whose upper tail reaches the small Euks, so Euk counts may be too high (detritus_burst)'}];
    end
end

save([classpath '..\AttuneTable'],'AttuneTable', 'table_metadata')
disp(['Result file saved:'])
disp([classpath '..\AttuneTable'])

end

