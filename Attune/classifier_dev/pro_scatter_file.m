function [S, E] = pro_scatter_file(kind, cruisedir, fn, t, runarg, gmm_cache)
% function [S, E] = pro_scatter_file(kind, cruisedir, fn, t, runarg, gmm_cache)
% Pro scatter vs the instrument noise floor for one run (Pro scatter study, Dec 2026).
% Reads the FCS file (only if it exists: fca_readfcs opens a file chooser
% otherwise), classifies it (assign_class_v2 live, assign_class_discrete preserved)
% and summarises raw scatter of Pro (7), Syn (1 / 2) and background (0) events.
%
% kind      - 'live' or 'preserved'
% cruisedir - e.g. '20241106_AE2426'
% fn        - FCS file name
% t         - datenum of the run (live: from the hold-out list; preserved: [] = header)
% runarg    - live: pro_measured (0/1); preserved: run type ('pro', 'CHL')
% S         - one-row table of summary numbers
% E         - event table (raw H/A/W of SSC, FSC, BL3, GL1; features; class)
%
% Raw "not detected" level: the Attune floors heights at 0; values <= 10 raw are
% treated as not detected by attune_features (cfg.floor_raw). SSC-W below 30 raw is
% no real blue scatter pulse (assign_class_v2 noblue_max_SSCW; Syn ~200).

if nargin < 6, gmm_cache = true; end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, '..'), fullfile(here, 'discrete'));
root = '\\sosiknas1\lab_data\Attune\cruise_data\';
cr = extractAfter(cruisedir, '_');
if strcmp(kind, 'live')
    P = cruise_paths(cruisedir);
    ff = fullfile(P.basepath, 'FCS', fn);
else
    ff = fullfile(root, cruisedir, 'preserved', 'FCS', fn);
end
if ~exist(ff, 'file'), error('pro_scatter_file:missing', 'no file %s', ff); end
[dat, hdr] = fca_readfcs(ff);
trun = datenum([hdr.date ' ' hdr.starttime]); %#ok<DATNM>
if strcmp(kind, 'live')
    cfg = classifier_config(); cfg.cruise = cr; cfg.gmm_cache_dir = gmm_cache_folder(gmm_cache);
    cfg.gl1_is_od2_scatter = strcmpi(attune_config(cfg.cruise).OD2, 'GL1');
    if isempty(t), t = trun; end
    ref = bead_reference(load_beadstat(P.bead_dir), t, cfg);
    [cl, info] = assign_class_v2(dat, hdr, ref, cfg, runarg);
    pro = cl == 7; syn = ismember(cl, [1 2]);
else
    cfg = discrete_config(); cfg.cruise = cr; cfg.gl1_is_od2_scatter = true; cfg.gmm_cache_dir = gmm_cache_folder(gmm_cache);
    lab = load(fullfile(here, 'output', 'discrete', 'lab_beadstat.mat')).beadstat;
    ref = discrete_bead_reference(lab, trun, cfg);
    [cl, info] = assign_class_discrete(dat, hdr, ref, cfg, char(runarg));
    pro = cl == 7; syn = ismember(cl, [1 2]);
end
% reference Pro: hand gates (preserved, Gated_Table) or the old classifier (live)
refpro = false(size(cl(:)));
try
    if strcmp(kind, 'live')
        o = load_old_class(P, fn); refpro = class_scheme().score_old(double(o(:))) == 7;
    else
        G = load(fullfile(root, cruisedir, 'preserved', 'outputs', 'Gated_Table.mat')).gated_table;
        G.Properties.VariableNames = lower(G.Properties.VariableNames);
        gi = find(strcmp(G.fcslist, fn), 1);
        hand = double(G.class{gi}(:));
        if all(ismember({'gate_names' 'gate_assignments'}, G.Properties.VariableNames)) && ~isempty(G.gate_assignments{gi})
            hr = hand_class_rebuild(G.gate_names{gi}, G.gate_assignments{gi}, true);
            if numel(hr) == numel(hand), hand = hr(:); end
        end
        refpro = class_scheme().score_hand(hand) == 7;
    end
catch err
    fprintf('%s: no reference classes (%s)\n', fn, err.message);
end
if numel(refpro) ~= numel(cl), refpro = false(size(cl(:))); end
F = info.features;
pn = {hdr.par.name};
col = @(nm) find(strcmp(pn, nm), 1);
raw = @(nm) getcol(dat, col(nm));
hv = @(nm) gethv(hdr, col(nm));
% OD2 placement when the run was made (preserved runs are made in the lab later)
if trun < datenum(2019, 2, 1), od2 = "SSC"; %#ok<DATNM>
elseif trun < datenum(2019, 7, 4), od2 = "None"; %#ok<DATNM>
elseif trun < datenum(2019, 8, 16), od2 = "SSC"; %#ok<DATNM>
else, od2 = "GL1";
end
E = table(raw('SSC-H'), raw('SSC-A'), raw('SSC-W'), raw('FSC-H'), raw('FSC-A'), raw('BL3-H'), raw('GL1-H'), ...
    F.SSC, F.size, F.BL3, F.FSC, double(cl(:)), refpro, 'VariableNames', ...
    {'SSCH' 'SSCA' 'SSCW' 'FSCH' 'FSCA' 'BL3H' 'GL1H' 'SSC' 'size' 'BL3' 'FSC' 'class' 'refpro'});
if strcmp(od2, "SSC") || strcmp(od2, "None"), E.GL1H(:) = NaN; end %no green scatter then
bg = cl == 0;
% the 1 um bead SSC position in raw counts at this run's SSC voltage
ssc_bead_raw = 10.^(ref.bead_log.SSC + ref.k.SSC * log10(hv('SSC-H') / ref.bead_hv.SSC));
fsc_bead_raw = 10.^(ref.bead_log.FSC + ref.k.FSC * log10(hv('FSC-H') / ref.bead_hv.FSC));
tr2p = ""; tr2l = NaN;
if isfield(hdr, 'tr2_par') && ~isempty(hdr.tr2_par), tr2p = hdr.tr2_par; tr2l = hdr.tr2_level; end
edge = NaN; if isfield(info, 'trigger_edges') && isfield(info.trigger_edges, 'BL3'), edge = info.trigger_edges.BL3; end
S = table(string(kind), string(cr), string(fn), trun, string(runarg), od2, hv('SSC-H'), hv('FSC-H'), hv('BL3-H'), ...
    string(hdr.tr1_par), hdr.tr1_level, string(tr2p), tr2l, height(E), sum(pro), sum(syn), sum(bg), ssc_bead_raw, fsc_bead_raw, edge, ...
    'VariableNames', {'kind' 'cruise' 'file' 'trun' 'runarg' 'OD2' 'hvSSC' 'hvFSC' 'hvBL3' 'trigger' 'trigger_level' 'trigger2' 'trigger2_level' ...
    'n' 'npro' 'nsyn' 'nbg' 'ssc_bead_raw' 'fsc_bead_raw' 'bl3_edge'});
S = [S summarise(E, pro, 'pro') summarise(E, refpro, 'ref') summarise(E, syn, 'syn') summarise(E, bg, 'bg')];
% scatter trigger (AND_SSC / OR_SSC in Pro runs): how close Pro and Syn sit to it
sscT = NaN;
if contains(S.trigger, 'SSC'), sscT = S.trigger_level; elseif contains(S.trigger2, 'SSC'), sscT = S.trigger2_level; end
S.ssc_trig = sscT;
S.pro_log_above_trig = log10(S.pro_ssc_p50) - log10(sscT);
S.pro_f_near_trig = mean(log10(max(E.SSCH(pro), 1)) < log10(sscT) + 0.2);
S.ref_log_above_trig = log10(S.ref_ssc_p50) - log10(sscT);
S.ref_f_near_trig = mean(log10(max(E.SSCH(refpro), 1)) < log10(sscT) + 0.2);
S.syn_log_above_trig = log10(S.syn_ssc_p50) - log10(sscT);
% events with no real blue scatter pulse (SSC-W < 30 raw): the scatter noise level
nz = E.SSCW < 30;
S.f_noise_events = mean(nz); S.noise_ssc_p50 = median(E.SSCH(nz)); S.noise_ssc_p90 = prctile(E.SSCH(nz), 90);
S.pro_log_above_bead1 = log10(S.pro_ssc_p50) - log10(S.ssc_bead_raw);
S.ref_log_above_bead1 = log10(S.ref_ssc_p50) - log10(S.ssc_bead_raw);
S.syn_log_above_bead1 = log10(S.syn_ssc_p50) - log10(S.ssc_bead_raw);
end

function x = getcol(d, j)
if isempty(j), x = nan(size(d, 1), 1); else, x = double(d(:, j)); end
end

function v = gethv(h, j)
if isempty(j), v = NaN; else, v = h.par(j).hv; end
end

function T = summarise(E, m, p)
% per-group raw scatter summary: medians, fraction not detected, rank correlations
s = E.SSCH(m); w = E.SSCW(m); f = E.FSCH(m); b = E.BL3H(m); a = E.SSCA(m);
q = @(x, pp) prctile(x, pp);
ok = s > 10 & b > 10;
rho = @(x, y, k) spear(x(k), y(k));
T = table(sum(m), q(s, 10), q(s, 50), q(s, 90), mean(s <= 10), mean(s <= 100), mean(w < 30), ...
    q(f, 50), mean(f <= 10), rho(log10(max(s, 1)), log10(max(b, 1)), ok), ...
    rho(log10(max(s, 1)), log10(max(f, 1)), ok & f > 10), rho(log10(max(s, 1)), log10(max(a, 1)), ok & a > 0), ...
    q(w, 50), mad(log10(s(s > 10)), 1) * 1.4826, ...
    'VariableNames', strcat(p, '_', {'n' 'ssc_p10' 'ssc_p50' 'ssc_p90' 'f_ssc_nd' 'f_ssc_le100' 'f_sscw_lt30' ...
    'fsc_p50' 'f_fsc_nd' 'rho_ssc_bl3' 'rho_ssc_fsc' 'rho_sscH_A' 'sscw_p50' 'ssc_rsd'}));
end

function r = spear(x, y)
if numel(x) < 20, r = NaN; else, r = corr(x, y, 'type', 'Spearman'); end
end
