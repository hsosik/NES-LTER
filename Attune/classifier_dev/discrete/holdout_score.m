function H = holdout_score(setname, rtonly, gmm_cache)
% function H = holdout_score(setname, rtonly, gmm_cache)
% Score one set of the held-out check (holdout_draw) with the frozen classifier
% (tag v2-holdout-test): assign_class_discrete for phytoplankton runs (CHL, PE, pro),
% assign_class_hbac for SYBR runs, against the hand gates, inside the hand gates'
% time window. Same class mapping as score_discrete / score_hbac. All preserved
% samples were run in the lab on the current layout, so gl1_is_od2_scatter = true
% for every file (score_discrete took it from the cruise-time config, which is
% wrong for the pre-2020 cruises EN617, EN627, TN368).
% setname - '2a', '2a_prime', '2b', 'reserve' (rows of holdout_lists.csv), or
%           'tuning' (the tuning score sample, re-scored with the same metric code)
% rtonly  - optional run type ('CHL', 'PE', 'pro', 'hbac'): score only those runs,
%           saved as score_<setname>_<rtonly>.mat
% gmm_cache - optional: folder for the assign_class_v2 fit cache (cfg.gmm_cache_dir),
%           or true for the default folder (gmm_cache_folder); omitted or empty: no
%           cache. Same classes either way; re-runs skip the main mixture fit
%           (README 'Fit cache for test runs')
% Saves output/discrete/holdout/score_<setname>.mat (H: one row per run)
%
% Nov 2026, discrete-sample classifier development

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here), fileparts(fileparts(here)))
od = fullfile(fileparts(here), 'output', 'discrete');
root = '\\sosiknas1\lab_data\Attune\cruise_data\'; if ~isempty(getenv('ATTUNE_DATA_ROOT')), root = getenv('ATTUNE_DATA_ROOT'); end %local test-bed mirror (Dec 2026)
lab =load(fullfile(od, 'lab_beadstat.mat')).beadstat;
if strcmp(setname, 'tuning')
    L = tuning_list(root);
else
    L = readtable(fullfile(od, 'holdout', 'holdout_lists.csv'), 'TextType', 'string');
    L = L(L.set == setname, :);
end
if nargin > 1 && ~isempty(rtonly), L = L(L.runtype == rtonly, :); else, rtonly = ''; end
if nargin < 3, gmm_cache = []; end
gc = gmm_cache_folder(gmm_cache);
H = table; Gc = struct();
for i = 1:height(L)
    cdir = char(L.cruisedir(i)); fn = char(L.file(i)); r = L.runtype(i);
    cr = extractAfter(cdir, '_'); if isempty(cr), cr = cdir; end
    key = matlab.lang.makeValidName(cdir);
    if ~isfield(Gc, key)
        G = load(fullfile(root, cdir, 'preserved', 'outputs', 'Gated_Table.mat')).gated_table;
        G.Properties.VariableNames = lower(G.Properties.VariableNames); Gc.(key) = G;
    end
    G = Gc.(key);
    gi = find(strcmp(G.fcslist, fn), 1);
    % Pro runs gated with the CHL run's workspace (awsfilename phyto_CHL_SSC/...): the CHL
    % polygons miss the Pro run's populations (EN712 C10N06: 78 of ~1,800 Syn inside the
    % Syn gate); not a valid hand reference (workspace_mismatch.csv, 22 Nov 2026)
    if r == "pro" && contains(fn, ["EN712_Feb2024_preserved(1)_phyto_CHL_SSC_pro_C10N06" "EN627_Feb2019_preserved(1)_phyto_CHL_SSC_pro_C17N08"]), continue, end
    % stained sample on Pro settings, hand gates wrong (user call 27 Dec 2026): TN368 preserved(4)
    % C59N12_stained. Stain puts GL2 on one diagonal with chl; the real Pro are the off-diagonal
    % group hand-gated Euk, and the hand Pro polygon is stained junk
    if contains(fn, "TN368_Jul2019_preserved(4)_phyto_CHL_SSC_pro_C59N12_stained"), continue, end
    % suspect sample, left out (9 Dec 2026): EN644 C09N18 (L8, 4.7 m), a dense cloud of
    % no-PE events between Syn and the Euks down to the chl trigger, PE not tracking chl,
    % 61% hand-unassigned (other near-surface EN644 CHL runs ~20%, same cast at 15 m 22%);
    % no other EN644 run looks like it. Debris or a preservation problem
    if contains(fn, "EN644_Aug2019_preserved(1)_phyto_") && contains(fn, "C09N18"), continue, end
    % runs with no hand-labelled events (deep, nearly empty Niskin 2 bottles: EN706 C10N02
    % 445 m, EN695 C05N02, EN720 pro C08N02); left out of scoring (user, 11 Dec 2026)
    if contains(fn, ["EN706_Aug2023_preserved(1)_phyto_CHL_SSC_C10N02" "EN695_Jan2023_preserved(1)_phyto_CHL_SSC_C05N02" "EN720_Sept2024_preserved(2)_phyto_CHL_SSC_pro_C08N02"]), continue, end
    % check the file first: fca_readfcs opens a dialog for a missing file, or in batch mode
    % returns an empty header (6 MVCO CHL files missing from the test bed, 12 Dec 2026)
    ffn = fullfile(root, cdir, 'preserved', 'FCS', fn);
    if ~isfile(ffn), fprintf('%s: file not found, skipped\n', fn); continue, end
    try
        [dat, hdr] = fca_readfcs(ffn);
    catch err
        fprintf('%s: read failed (%s)\n', fn, err.message); continue
    end
    % bead reference as process_cruise builds it for preserved runs: cruise 'LAB' (current layout, OD2 on GL1).
    % With the cruise name, attune_config put OD2 on SSC/none for pre-Aug 2019 cruises and size lost GL1 (Dec 2026:
    % EN608 preserved(2) C030N09 CHL scored with Syn on real Syn, production took the crypto cluster as Syn)
    cfg = discrete_config(); cfg.cruise = 'LAB'; cfg.gl1_is_od2_scatter = true; cfg.gmm_cache_dir = gc;
    ref = discrete_bead_reference(lab, datenum([hdr.date ' ' hdr.starttime]), cfg);
    if isempty(ref), fprintf('%s: no same-day lab beads\n', fn); continue, end
    hand = double(G.class{gi}(:));
    % hand classes rebuilt from the gate memberships with the wider gate-name map
    % (hand_class_rebuild: SYN_all / Syn_plus Syn gates were dropped by the exact-name map)
    if all(ismember({'gate_names' 'gate_assignments'}, G.Properties.VariableNames)) && ~isempty(G.gate_assignments{gi})
        hr = hand_class_rebuild(G.gate_names{gi}, G.gate_assignments{gi}, true);
        if numel(hr) == numel(hand), hand = hr(:); end
    end
    try
        if r == "hbac"
            [auto, info] = assign_class_hbac(dat, hdr, ref, cfg);
        else
            [auto, info] = assign_class_discrete(dat, hdr, ref, cfg, char(r));
        end
    catch err
        fprintf('%s: classify failed (%s)\n', fn, err.message); continue
    end
    if numel(hand) ~= numel(auto), fprintf('%s: hand/auto length differ\n', fn); continue, end
    if r == "hbac"
        h = class_scheme().score_hand_hbac(hand); h(~ismember(h, [1 2 97])) = 0;
        a = class_scheme().score_auto_hbac(auto); a(~ismember(a, [1 2 97])) = 0;
        % EN688 and HB1907 SYBR runs (other workspace: No_SYN_Euk_Pro, MysteryPE gates): the
        % hand Euk gate is mostly the unstained-particle band (PE:chl on the bacteria's SYBR
        % spectrum), 1.3-44x the Euks per mL of the same sample's CHL run (EN688 C11N01 507 m:
        % 10,512 vs 241); Euks are left out of both labellings there (23 Nov 2026)
        if contains(fn, ["EN688" "HB1907"]), h(h == 1) = 0; a(a == 1) = 0; end
    else
        CS = class_scheme(); h = CS.score_hand(hand); %hand 4 Pro, 5/6 PE euk, 3 none (class_scheme)
        if contains(fn, 'EN727') && contains(fn, ["_C19N13" "_C19N02" "_C09N01" "_C06N06"]), h(h == 7) = 0; end
        % EN687 C16N19 and C15N05 CHL (2.7-2.8 m): the hand "Pro" (size -1, BL3 0.2, GL2
        % -1.7) are the population hand-gated Euk in the same sample's pro run; real Pro
        % (BL3 ~ -1.2 to -1.4) are below the CHL trigger (user OK 23 Nov 2026)
        if contains(fn, ["EN687_Aug2022_preserved(1)_phyto_CHL_SSC_C16N19" "EN687_Aug2022_preserved(1)_phyto_CHL_SSC_C15N05"]), h(h == 7) = 0; end
        a = class_scheme().score_auto(auto); %3/4/5 PE euk, 6 Euk (class_scheme)
        % EN687 pro_C05N08 and pro_C10N10 (tuning): the hand Pro gate is a band along the
        % trigger floor (BL3 -1.1 to -0.5) running from size -2 to +0.5, well past Syn size;
        % C05N08's compact Pro clump at size ~-1.8 is a small part of it; C10N10's ~3200-event
        % group at Syn size has chl:size 0.03-1.28 (median 0.65), half below the Pro floor.
        % Not usable for quantifying Pro: Pro left out of both labellings (user, 25 Nov 2026)
        if contains(fn, ["EN687_Aug2022_preserved(2)_phyto_CHL_SSC_pro_C05N08" "EN687_Aug2022_preserved(2)_phyto_CHL_SSC_pro_C10N10"]), h(h == 7) = 0; a(a == 7) = 0; end
        % TN368 (7) pro C114N18: the hand Pro gate is a particle group at the trigger (size -1.62,
        % BL3 -0.98, chl:size 0.69); the real Pro is the Syn-sized no-PE group 0.4 log below Syn
        % in chl, hand-unassigned (size -1.17, BL3 -0.11, chl:size 1.09). Pro left out of both
        % labellings (user, 26 Dec 2026)
        if contains(fn, "TN368_Jul2019_preserved(7)_phyto_CHL_SSC_pro_C114N18"), m = h == 7 | a == 7; h(m) = 0; a(m) = 0; end
        % EN644 pro C08N02: the hand Pro gate (312 events) is a diffuse patch at size -1 to 0,
        % BL3 ~ -0.3, GL2 ~ -2.1, mixed into the noise; not Pro (cast 8 N08 and N10 have none,
        % N13/N15/N21 abundant). Pro left out of both labellings (user, 27 Dec 2026)
        if contains(fn, "EN644_Aug2019_preserved_phyto_CHL_SSC_pro_C08N02"), m = h == 7 | a == 7; h(m) = 0; a(m) = 0; end
        % TN368 pro C16N14 and C13N13: no hand Pro gate; the hand Euk gate takes a compact no-PE
        % group below Syn (C16N14 size -1.3 to -1.0, chl -0.5 to 0, ~580; C13N13 size ~-1.5,
        % chl ~-0.5, GL2 ~-2, ~880) that is Pro. Pro and Euk left out of both labellings
        % (user, 11 and 27 Dec 2026)
        if contains(fn, ["TN368_Jul2019_preserved(3)_phyto_CHL_SSC_pro_C16N14" "TN368_Jul2019_preserved(2)_phyto_CHL_SSC_pro_C13N13"]), m = h == 7 | h == 1 | a == 7 | a == 1; h(m) = 0; a(m) = 0; end
        % EN668 C014N03 CHL (L9, 96 m, high-salinity offshore water; EN668 has no Pro runs):
        % the hand "Euk" cluster (size -0.93, chl 0.21, chl:size 1.17, PE:chl -1.89, GL2:GL3
        % 0.04) matches hand deep Pro in HB1907 C04N02 and EN720 C07N02 within ~0.1 in every
        % spectral ratio, not small Euks (chl:size 1.7-2.0, GL2:GL3 +0.2-0.4): deep Pro gated
        % Euk. Pro and Euk left out of both labellings (user, 9 Dec 2026)
        if contains(fn, "EN668_July2021_preserved_phyto_CHL_SSC_C014N03"), h(h == 7 | h == 1) = 0; a(a == 7 | a == 1) = 0; end
        % EN668 C008N13 CHL (35.5 m): gated in a workspace with no Pro gate (Euk, Euk_sub1,
        % HighP/LowP_Euk, LowP_Euk_plus, Phyto, Syn); its dense Pro cluster (3,797 events, peak
        % 6.7) is hand-unassigned, while the same cast's C008N15/N11/N08 have 8,000/3,000/1,500
        % hand Pro. Pro left out of both labellings (user, 9 Dec 2026)
        if contains(fn, "EN668_July2021_preserved(2)_phyto_CHL_SSC_C008N13"), m = h == 7 | a == 7; h(m) = 0; a(m) = 0; end
        % EN687 (2) C01N15 PE: the hand Syn gate runs into the small end of the Euk cloud; 412
        % hand Syn (size -0.9, BL3 +0.45, PE:chl -1.0, on the Euk PE-vs-chl line, beside the
        % Euks) are a small-Euk group, not Syn. No hand Euk gate in this run. Syn left out of
        % both labellings (user, 14 Dec 2026)
        if contains(fn, "EN687_Aug2022_preserved(2)_phyto_PE_SSC_C01N15"), m = h == 2 | a == 2; h(m) = 0; a(m) = 0; end
        % CHL runs with a paired Pro run (same cast/niskin): Pro is counted from the Pro run, and
        % gaters often left the CHL run's Pro (its bright tail above the chl trigger) ungated or
        % in Euk/unassigned (TN368 C81N18 30 m: 853 rule Pro at the trigger edge = top of the Pro
        % run's 9,827 hand Pro). Events either labelling calls Pro are left out of both (user, 9 Dec 2026)
        if r == "CHL" && has_pro_pair(fn, G.fcslist)
            m = h == 7 | a == 7; h(m) = 0; a(m) = 0;
        end
    end
    if any(h ~= 0)
        late = dat(:, 1) >= min(dat(h ~= 0, 1)); h(~late) = 0; a(~late) = 0;
    end
    either = h ~= 0 | a ~= 0;
    row = table(string(setname), string(cr), r, string(fn), L.depth_m(i), sum(either), sum(h == a & h ~= 0) / sum(either), ...
        'VariableNames', {'set' 'cruise' 'runtype' 'file' 'depth_m' 'n_either' 'agreement'});
    for c = [1 2 7 34 97]
        row.(sprintf('hand_%d', c)) = sum(h == c); row.(sprintf('auto_%d', c)) = sum(a == c);
    end
    row.auto_8 = sum(a == 8);
    row.pro_lower_bound = NaN;
    if isfield(info, 'pro') && isstruct(info.pro), row.pro_lower_bound = double(info.pro.lower_bound); end
    H = [H; row]; %#ok<AGROW>
    fprintf('%s %s %s agr %.3f Euk %d/%d Syn %d/%d Pro %d/%d PEeuk %d/%d bact %d/%d\n', setname, cr, r, row.agreement, row.hand_1, row.auto_1, ...
        row.hand_2, row.auto_2, row.hand_7, row.auto_7, row.hand_34, row.auto_34, row.hand_97, row.auto_97);
end
if isempty(rtonly), save(fullfile(od, 'holdout', ['score_' setname '.mat']), 'H')
else, save(fullfile(od, 'holdout', ['score_' setname '_' rtonly '.mat']), 'H'), end
end

function L = tuning_list(root)
% the tuning score sample: score_discrete / score_hbac pick 6 runs per run type per
% cruise with linspace (AR92 empty-gate Pro runs left out, as in score_discrete)
tuning = {'20200201_EN649' '20200725_EN655' '20210203_EN661' '20210716_EN668' '20211108_AR61B' '20220729_EN687' ...
    '20230111_EN695' '20230807_EN706' '20240503_EN715' '20240906_EN720' '20250124_EN727' '20250814_AR92'};
ar92_empty = ["_C01N15" "_C02N01" "_C02N10" "_C06N03" "_C07N04" "_C07N08" "_C12N12" "_C14N02" "_C15N02" "_C16N02" ...
    "_C17N14" "_C21N08" "_C21N12" "_C22N05" "_C22N09" "_C22N13" "_C25N04"];
L = table;
for ci = 1:numel(tuning)
    G = load(fullfile(root, tuning{ci}, 'preserved', 'outputs', 'Gated_Table.mat')).gated_table;
    G.Properties.VariableNames = lower(G.Properties.VariableNames);
    dep = NaN(height(G), 1); if ismember('depth_m', G.Properties.VariableNames), dep = double(G.depth_m(:)); end
    f = string(G.fcslist(:)); ne = ~cellfun(@isempty, G.class);
    rt = repmat("other", numel(f), 1);
    rt(contains(f, 'phyto_CHL')) = "CHL"; rt(contains(f, 'phyto_CHL') & contains(f, 'pro', 'IgnoreCase', true)) = "pro";
    rt(contains(f, 'phyto_PE')) = "PE"; rt(contains(f, 'hbac')) = "hbac";
    for r = ["CHL" "PE" "pro" "hbac"]
        if r == "hbac", ix = find(rt == r & ne & ~contains(f, ["skip" "test" "badly" "virus"]));
        else, ix = find(rt == r & ne); end
        ix = ix(unique(round(linspace(1, numel(ix), min(6, numel(ix))))));
        if r == "pro" && contains(tuning{ci}, 'AR92'), ix = ix(~contains(f(ix), ar92_empty)); end
        L = [L; table(repmat("tuning", numel(ix), 1), repmat(string(tuning{ci}), numel(ix), 1), f(ix), repmat(r, numel(ix), 1), dep(ix), ...
            'VariableNames', {'set' 'cruisedir' 'file' 'runtype' 'depth_m'})]; %#ok<AGROW>
    end
end
end

function tf = has_pro_pair(fn, fcslist)
% true when the cruise has a Pro run for the same cast/niskin as CHL run fn
tag = regexp(fn, 'C\d+N\d+(?=(\(\d+\))?\.fcs$)', 'match', 'once', 'ignorecase'); %also C12N07(1).fcs
tf = ~isempty(tag) && any(~cellfun(@isempty, regexpi(cellstr(fcslist), ['pro_' tag '(\(\d+\))?\.fcs$'], 'once')));
end
