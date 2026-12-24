function T = preserved_table(p)
% function T = preserved_table(p)
% Per-Niskin table of preserved (discrete) samples: process_cruise table step
% with Sample="preserved". One row per sample (cast, niskin, sizefrac; underway
% discretes by sample label). Each group comes from one run of that sample:
%
%   group                                          run used       if missing
%   Syn (2), Syn on particle (8), Syn clump (11),  PE             CHL
%     with their Syn types
%   Euk (1, by size), low-PE/high-PE crypto (3/4),     CHL            PE
%     Euk with Syn (5) with its Syn types
%   Pro (7)                                        pro            CHL, only where its Pro count is
%                                                                 not a lower bound (class_meta.pro.
%                                                                 lower_bound false); otherwise the
%                                                                 CHL count is pro_lower_bound_*
%   heterotrophic bacteria (9), Pro in SYBR runs   hbac
%     bacteria LNA / HNA (class file bact_type)
%
% Where a sample has several runs of one type (repeats), a run whose label is
% marked 'use' (AR61B C11N16use, AT46 C13N06use) is used, else the last one;
% and n_<type>_runs says how many there were. Runs marked exclude in the class
% review (bead_calibrated\review_decisions.csv) are left out first. Counts use only events in the
% time gate (class file time_gate) and class_meta.vol_analyzed_ml (0.8 x run
% volume). Classes stay separate; bacteria_incl_pro_cells_per_ml (7 + 9 in
% the SYBR run) is an explicit sum for comparison with the older product.
% Concentrations: cells per ml; biovolume cubic microns per ml; carbon
% micrograms per litre (biovol2carbon, pg per cell). Euk size classes are
% equivalent spherical diameter from volume_cubic_microns (volume step);
% without volumes, biovolume and carbon are NaN and size classes empty.
%
% Saved as <outpath>\DiscreteTable.mat (T, table_metadata); sampling metadata
% from BottleMetadata.mat (metadata step) is joined when it exists.
%
% Nov 2026, process_cruise preserved mode

d = dir(fullfile(p.classpath, '*.mat'));
% class files of runs now excluded by name (e.g. flagged bubble, software_problem)
if isfield(p, 'filetype2exclude') && ~isempty(d)
    d = d(~contains({d.name}, p.filetype2exclude));
end
wl = warning('off', 'MATLAB:load:variableNotFound'); % bact_type: SYBR runs only
S = struct('file', {}, 'key', {}, 'runtype', {}, 'vol', {}, 'stats', {}, 'pro_lb', {}, 'hna_method', {}, 'meta', {}, 'tbreak_ex', {});
for k = 1:numel(d)
    c = load(fullfile(d(k).folder, d(k).name), 'class', 'syn_type', 'bact_type', 'time_gate', 'class_meta', 'volume_cubic_microns');
    if ~isfield(c, 'class_meta') || ~isfield(c.class_meta, 'sample') || c.class_meta.sample ~= "preserved", continue, end
    m = c.class_meta;
    g = true(size(c.class)); if isfield(c, 'time_gate'), g = c.time_gate(:); end
    cl = c.class(:); cl = cl(g);
    st = zeros(size(cl), 'uint8'); if isfield(c, 'syn_type') && numel(c.syn_type) == numel(g), st = syn_type_current(c.syn_type(:), c.class_meta); st = st(g); end
    bt = []; if isfield(c, 'bact_type') && numel(c.bact_type) == numel(g), bt = c.bact_type(:); bt = bt(g); end
    hm = ""; if isfield(m, 'hbac') && isfield(m.hbac, 'hna') && isfield(m.hbac.hna, 'method'), hm = string(m.hbac.hna.method); end
    v = NaN(size(cl)); if isfield(c, 'volume_cubic_microns') && numel(c.volume_cubic_microns) == numel(g), v = c.volume_cubic_microns(:); v = v(g); end
    lb = true; if isfield(m, 'pro') && isfield(m.pro, 'lower_bound'), lb = logical(m.pro.lower_bound); end
    if m.cast > 0, key = sprintf('%d_%d_%s', m.cast, m.niskin, m.sizefrac); else, key = sprintf('0_0_%s_%s', m.sample_label, m.sizefrac); end
    meta = struct('cast', m.cast, 'niskin', m.niskin, 'sample_label', string(m.sample_label), 'sizefrac', string(m.sizefrac));
    S(end+1) = struct('file', regexprep(d(k).name, '\.mat$', '.fcs'), 'key', key, 'runtype', char(m.runtype), ...
        'vol', m.vol_analyzed_ml, 'stats', file_stats(cl, st, bt, v, c12_tier(m)), 'pro_lb', lb, 'hna_method', hm, 'meta', meta, ...
        'tbreak_ex', double(isfield(m, 'time_break_exclude') && m.time_break_exclude)); %#ok<AGROW>
end
warning(wl)
if isempty(S), error('preserved_table:none', 'no preserved class files in %s (run classify first)', p.classpath), end
% Runs marked exclude in the class review (review_decisions.csv, e.g. EN668 BL3-voltage
% tests) are left out, so a sample's regular run is used and n_<type>_runs counts only kept runs.
% So are runs whose event record breaks before half the time gate (class_meta.time_break_exclude,
% time_break.m; TN368 5 runs, volume 0) unless the review gives them a status
ex = review_exclude_column({S.file}', fullfile(p.outpath, 'review_decisions.csv'), [], [], [S.tbreak_ex]');
if any(ex), fprintf('preserved_table: %d run(s) excluded in the class review or by a record break left out\n', sum(ex)); end
S = S(~ex);
if isempty(S), error('preserved_table:none', 'every preserved class file in %s is marked exclude', p.classpath), end
% Tube labels that do not match the bottle sampled (sample-log review,
% label_lookup_table_Attune_cruise.csv): use the bottle's cast and niskin, from the
% file name so class files written before the fix are corrected too
L = struct2table([S.meta], 'AsArray', true);
L = preserved_label_fixes(L, p.cruise);
for i = 1:numel(S)
    S(i).meta.cast = L.cast(i); S(i).meta.niskin = L.niskin(i); S(i).meta.label_fix = L.label_fix(i);
    if L.label_fix(i) ~= ""
        S(i).key = sprintf('%d_%d_%s', L.cast(i), L.niskin(i), S(i).meta.sizefrac);
    end
end
if any(L.label_fix ~= "")
    fprintf('preserved_table: relabelled %s\n', strjoin(unique(L.label_fix(L.label_fix ~= "")), ', '))
end
F = load([p.outpath 'FCSfileinfo.mat'], 'FCSfileinfo'); F = F.FCSfileinfo;
[~, ia] = ismember({S.file}, F.fcslist);
tstart = F.matdate_start(ia);

keys = unique({S.key}, 'stable');
rows = cell(numel(keys), 1);
for i = 1:numel(keys)
    q = find(strcmp({S.key}, keys{i}));
    r = struct2table(S(q(1)).meta, 'AsArray', true);
    pick = @(rt) last_run(q, S, tstart, rt);
    [iPE, nPE] = pick('PE'); [iCHL, nCHL] = pick('CHL'); [iPRO, nPRO] = pick('pro'); [iHB, nHB] = pick('hbac');
    r.n_CHL_runs = nCHL; r.n_PE_runs = nPE; r.n_pro_runs = nPRO; r.n_hbac_runs = nHB;
    % Syn
    j = iPE; if isempty(j), j = iCHL; end
    r = add_group(r, 'syn', S, j, [{'syn'} type_cols('syn') {'syn_on_particle'} type_cols('syn_on_particle') {'syn_clump'} type_cols('syn_clump')], {'syn'});
    % Euks
    j = iCHL; if isempty(j), j = iPE; end
    r = add_group(r, 'euk', S, j, [{'euk' 'euk_leq2um' 'euk_leq3um' 'euk_leq5um' 'euk_leq10um' 'euk_leq20um' 'crypto_lowpe' 'crypto_highpe' 'euk_with_syn'} type_cols('euk_with_syn') {'euk_pe_shift' 'euk_high_ssc' 'euk_high_ssc_sparse'}], ...
        {'euk' 'euk_leq2um' 'euk_leq3um' 'euk_leq5um' 'euk_leq10um' 'euk_leq20um' 'crypto_lowpe' 'crypto_highpe' 'euk_with_syn' 'euk_pe_shift' 'euk_high_ssc' 'euk_high_ssc_sparse'});
    % Pro
    lbj = [];
    if ~isempty(iPRO), j = iPRO; src = "pro run";
    elseif ~isempty(iCHL) && ~S(iCHL).pro_lb, j = iCHL; src = "CHL run (complete)";
    else, j = []; src = ""; lbj = iCHL;
    end
    r = add_group(r, 'pro', S, j, {'pro'}, {'pro'});
    r.pro_source = src;
    if ~isempty(lbj)
        r.pro_lower_bound_cells_per_ml = S(lbj).stats.pro / S(lbj).vol;
        r.pro_lower_bound_filename = string(S(lbj).file);
    else
        r.pro_lower_bound_cells_per_ml = NaN; r.pro_lower_bound_filename = "";
    end
    % SYBR run: heterotrophic bacteria and Pro
    r = add_group(r, 'hbac', S, iHB, {'bacteria' 'bacteria_LNA' 'bacteria_HNA' 'pro_sybr' 'bacteria_incl_pro'}, {});
    r.bacteria_hna_method = ""; if ~isempty(iHB), r.bacteria_hna_method = S(iHB).hna_method; end
    rows{i} = r;
end
T = vertcat(rows{:});
T.cruise = repmat(string(p.cruise), height(T), 1);
T = movevars(T, 'cruise', 'Before', 1);
T = sortrows(T, {'cast' 'niskin'});
if exist([p.outpath 'BottleMetadata.mat'], 'file'), T = preserved_join_metadata(T, p); end

table_metadata = {"process_cruise preserved table (preserved_table)"; string(datetime('now')); p.classpath; ...
    "cells_per_ml: cells per ml; biovolume_concentration: cubic microns per ml; carbon_concentration: micrograms per litre"; ...
    "counts from events in the time gate (last 80% of acquisition) / class_meta.vol_analyzed_ml"; ...
    "syn_*: PE run (CHL if none); euk_*, crypto_*, euk_with_syn: CHL run (PE if none); euk = Euk without PE (class 1), all sizes; euk_leqXum: class 1 by ESD; crypto low-PE/high-PE = classes 3/4 (<= 20 um); euk_with_syn = class 5 (<= 20 um); euk_pe_shift = class 6, Euks whose PE channels are raised by preservation (all sizes; not in euk); euk_high_ssc = class 12, high side-scatter nano-Euks, possible coccolithophores (all sizes; volume from FSC-H, not SSC; not in euk); euk_high_ssc_sparse = class 12 in runs with no compact class 12 group, only high side-scatter events well below the Euk chl-size curve, at least 3 (conservative; not in euk_high_ssc)"; ...
    "<class>_typeA ... _type_unusable: Syn types (class file syn_type) of syn (2), euk_with_syn (5, <= 20 um), syn_on_particle (8) and syn_clump (11); each set sums to its class"; ...
    "pro_*: pro run, or CHL run where its Pro cluster is complete; otherwise NaN and pro_lower_bound_cells_per_ml from the CHL run"; ...
    "bacteria = heterotrophic bacteria (class 9) in the SYBR run; pro_sybr = Pro (7) in the SYBR run; bacteria_incl_pro = 7 + 9"; ...
    "bacteria_LNA / bacteria_HNA: class 9 split by bact_type (sum = bacteria); bacteria_hna_method 'valley' = cut at the run's SYBR density valley, 'fixed' = no valley (HNA and LNA merged), split nominal"; ...
    "volumes: live size calibration applied as is (no preservation correction); class 12 from the live FSC-H culture calibration"; ...
    "<group>_storage_days: run start minus collection time (days) for the run used; treat Pro from long-stored reruns as uncertain"; ...
    "label_fix: tube label corrected to the bottle sampled (label_lookup_table_Attune_cruise.csv, from the Dec 2023 sample-log review), e.g. 'C05N01 -> C06N01'; cast and niskin are the corrected ones, sample_label is the file's"};
save([p.outpath 'DiscreteTable.mat'], 'T', 'table_metadata')
fprintf('table: %d samples -> %sDiscreteTable.mat\n', height(T), p.outpath)
end


function t = c12_tier(m)
% class 12 tier of the file (class_meta.class12.tier; 1 = 2-D group, 2 = sparse tier; files
% before the tier: 1)
t = 1; if isfield(m, 'class12') && isfield(m.class12, 'tier'), t = m.class12.tier; end
end


function s = file_stats(cl, st, bt, v, tier12)
% counts, biovolume and carbon (pg) per group for one file, time-gated events
esd = (v * 3 / 4 / pi).^(1/3) * 2;
C = real(biovol2carbon(v, 0));
grp = struct();
grp.syn = cl == 2; grp.euk = cl == 1; %class 6 (Euks with PE channels raised by preservation) only in euk_pe_shift (28 Nov 2026)
grp.syn_on_particle = cl == 8; grp.syn_clump = cl == 11; %class 11: Syn clumps (not in syn)
for e = [2 3 5 10 20]
    grp.(sprintf('euk_leq%dum', e)) = cl == 1 & esd <= e;
end
grp.crypto_lowpe = cl == 3 & ~(esd > 20); grp.crypto_highpe = cl == 4 & ~(esd > 20); grp.euk_with_syn = cl == 5 & ~(esd > 20);
% Syn types of every Syn-bearing class (class_scheme; classes 5, 8 and 11 since classifier review
% step 5), within the class's own count (Euk with Syn up to 20 um)
CS = class_scheme();
for q = 1:numel(CS.syn_classes)
    stem = syn_stem(CS.syn_classes(q)); m = grp.(stem);
    for t = 1:height(CS.syn_type)
        grp.([stem '_' CS.syn_type.name{t}]) = m & st == CS.syn_type.code(t);
    end
end
grp.euk_pe_shift = cl == 6; %class 6, all sizes: Euks whose PE channels are raised by preservation (matched live files show no PE); not in euk
grp.euk_high_ssc = cl == 12 & tier12 ~= 2; grp.euk_high_ssc_sparse = cl == 12 & tier12 == 2; %class 12 sparse tier (19 Dec 2026): own columns
%class 12, all sizes: high side-scatter nano-Euks, possible coccolithophores (volume from FSC-H); not in euk
grp.pro = cl == 7; grp.bacteria = cl == 9;
nobt = isempty(bt); if nobt, bt = zeros(size(cl), 'uint8'); end %class file without bact_type: LNA/HNA NaN
grp.bacteria_LNA = cl == 9 & bt == 1; grp.bacteria_HNA = cl == 9 & bt == 2; grp.pro_sybr = cl == 7; grp.bacteria_incl_pro = cl == 7 | cl == 9;
s = struct();
for f = fieldnames(grp)'
    x = grp.(f{1});
    s.(f{1}) = sum(x); s.([f{1} '_biovol']) = sum(v(x), 'omitnan'); s.([f{1} '_carbon']) = sum(C(x), 'omitnan');
    if all(isnan(v)), s.([f{1} '_biovol']) = NaN; s.([f{1} '_carbon']) = NaN; end
end
if nobt, s.bacteria_LNA = NaN; s.bacteria_HNA = NaN; end
if all(isnan(v)) % no volumes yet: no size classes
    for e = [2 3 5 10 20], s.(sprintf('euk_leq%dum', e)) = NaN; end
end
end


function [j, n] = last_run(q, S, tstart, rt)
i = q(strcmp({S(q).runtype}, rt));
n = numel(i); j = [];
if n == 0, return, end
use = ~cellfun(@isempty, regexp({S(i).file}, 'N\d{1,3}use(\(\d+\))?\.fcs$', 'once'));
if any(use), i = i(use); end % runs marked 'use' in their names win
[~, b] = max(tstart(i));
j = i(b);
end


function r = add_group(r, prefix, S, j, names, withbio)
% <name>_cells_per_ml (+ biovolume/carbon for names in withbio); <prefix>_filename, _volume_analyzed_ml
for k = 1:numel(names)
    nm = names{k};
    if isempty(j)
        r.([nm '_cells_per_ml']) = NaN;
        if ismember(names{k}, withbio), r.([nm '_biovolume_concentration']) = NaN; r.([nm '_carbon_concentration']) = NaN; end
        continue
    end
    s = S(j).stats; vol = S(j).vol;
    r.([nm '_cells_per_ml']) = s.(names{k}) / vol;
    if ismember(names{k}, withbio)
        r.([nm '_biovolume_concentration']) = s.([names{k} '_biovol']) / vol;
        r.([nm '_carbon_concentration']) = s.([names{k} '_carbon']) / vol / 1000;
    end
end
if isempty(j), r.([prefix '_filename']) = ""; r.([prefix '_volume_analyzed_ml']) = NaN;
else, r.([prefix '_filename']) = string(S(j).file); r.([prefix '_volume_analyzed_ml']) = S(j).vol;
end
end


function c = type_cols(stem)
% Syn-type column names for one Syn-bearing class (e.g. syn_typeA ... syn_type_unusable)
CS = class_scheme();
c = strcat(stem, '_', CS.syn_type.name)';
end


function stem = syn_stem(code)
% DiscreteTable column stem of a Syn-bearing class
switch code
    case 2, stem = 'syn';
    case 5, stem = 'euk_with_syn';
    case 8, stem = 'syn_on_particle';
    case 11, stem = 'syn_clump';
end
end
