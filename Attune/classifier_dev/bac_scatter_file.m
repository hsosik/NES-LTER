function [S, E] = bac_scatter_file(cruisedir, fn, gmm_cache)
% function [S, E] = bac_scatter_file(cruisedir, fn, gmm_cache)
% Bacteria scatter vs the noise floor and the SSC trigger for one SYBR (hbac)
% preserved run (Dec 2026, companion to pro_scatter_file). Reads the FCS file only
% if it exists (fca_readfcs opens a file chooser otherwise), classifies it with
% assign_class_hbac and summarises raw SSC of bacteria (class 9; LNA and HNA from
% info.bact_type), hand-gated bacteria (hand class 3), Pro (7) and Syn (2).
%
% S - one-row table: settings (SSC hv, triggers, width threshold), per group the
%     raw SSC percentiles, fraction with no SSC pulse width, rank correlation of
%     SSC with SYBR (BL1) and with FSC, robust SD; headroom above the SSC trigger
%     and the estimated fraction below it (lognormal from the bright side)
% E - event table (raw SSC-H/W, BL1-H, FSC-H; features; class; hand; bact_type)
if nargin < 3, gmm_cache = true; end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, '..'), fullfile(here, 'discrete'));
root = '\\sosiknas1\lab_data\Attune\cruise_data\';
cr = extractAfter(cruisedir, '_'); if isempty(cr), cr = cruisedir; end
ff = fullfile(root, cruisedir, 'preserved', 'FCS', fn);
if ~exist(ff, 'file'), error('bac_scatter_file:missing', 'no file %s', ff); end
[dat, hdr] = fca_readfcs(ff);
trun = datenum([hdr.date ' ' hdr.starttime]); %#ok<DATNM>
cfg = discrete_config(); cfg.cruise = cr; cfg.gl1_is_od2_scatter = true; cfg.gmm_cache_dir = gmm_cache_folder(gmm_cache);
lab = load(fullfile(here, 'output', 'discrete', 'lab_beadstat.mat')).beadstat;
ref = discrete_bead_reference(lab, trun, cfg);
[cl, info] = assign_class_hbac(dat, hdr, ref, cfg);
cl = double(cl(:));
bt = zeros(size(cl)); if isfield(info, 'bact_type'), bt = double(info.bact_type(:)); end
hand = zeros(size(cl));
try
    G = load(fullfile(root, cruisedir, 'preserved', 'outputs', 'Gated_Table.mat')).gated_table;
    G.Properties.VariableNames = lower(G.Properties.VariableNames);
    gi = find(strcmp(G.fcslist, fn), 1);
    h = double(G.class{gi}(:));
    if all(ismember({'gate_names' 'gate_assignments'}, G.Properties.VariableNames)) && ~isempty(G.gate_assignments{gi})
        hr = hand_class_rebuild(G.gate_names{gi}, G.gate_assignments{gi}, true);
        if numel(hr) == numel(h), h = hr(:); end
    end
    if numel(h) == numel(cl), hand = h; end
catch err
    fprintf('%s: no hand classes (%s)\n', fn, err.message);
end
F = info.features;
pn = {hdr.par.name};
col = @(nm) find(strcmp(pn, nm), 1);
raw = @(nm) getcol(dat, col(nm));
hv = @(nm) gethv(hdr, col(nm));
E = table(raw('SSC-H'), raw('SSC-W'), raw('BL1-H'), raw('FSC-H'), F.SSC, F.BL1, cl, hand, bt, ...
    'VariableNames', {'SSCH' 'SSCW' 'BL1H' 'FSCH' 'SSC' 'BL1' 'class' 'hand' 'bact_type'});
ssc_bead_raw = 10.^(ref.bead_log.SSC + ref.k.SSC * log10(hv('SSC-H') / ref.bead_hv.SSC));
tr2p = ""; tr2l = NaN;
if isfield(hdr, 'tr2_par') && ~isempty(hdr.tr2_par), tr2p = string(hdr.tr2_par); tr2l = hdr.tr2_level; end
sscT = NaN;
if contains(string(hdr.tr1_par), 'SSC'), sscT = hdr.tr1_level; elseif contains(tr2p, 'SSC'), sscT = tr2l; end
S = table(string(cr), string(fn), trun, hv('SSC-H'), hv('BL1-H'), string(hdr.tr1_par), hdr.tr1_level, tr2p, tr2l, ...
    widththreshold(ff), height(E), ssc_bead_raw, sscT, log10(sscT) - log10(ssc_bead_raw), ...
    'VariableNames', {'cruise' 'file' 'trun' 'hvSSC' 'hvBL1' 'trigger' 'trigger_level' 'trigger2' 'trigger2_level' ...
    'widththreshold' 'n' 'ssc_bead_raw' 'ssc_trig' 'trig_bead'});
grp = {'bac', cl == 9; 'lna', bt == 1; 'hna', bt == 2; 'hand', hand == 3; 'pro', cl == 7; 'syn', cl == 2};
for g = 1:size(grp, 1)
    S = [S summarise(E, grp{g, 2}, grp{g, 1}, sscT, ssc_bead_raw)]; %#ok<AGROW>
end
end

function T = summarise(E, m, p, sscT, b1)
s = E.SSCH(m); w = E.SSCW(m); f = E.FSCH(m); b = E.BL1H(m);
q = @(x, pp) prctile(x, pp);
ls = log10(max(s, 1)); lt = log10(sscT);
ok = s > 10 & b > 10;
[md, ~, fl] = lost(ls, lt);
T = table(sum(m), q(s, 10), q(s, 50), q(s, 90), log10(q(s, 50)) - lt, log10(q(s, 50)) - log10(b1), mean(ls < lt + 0.2), fl, md - lt, ...
    mean(w <= 0), spear(ls(ok), log10(b(ok))), spear(ls(ok & f > 10), log10(f(ok & f > 10))), 1.4826 * mad(ls(s > 10), 1), ...
    'VariableNames', strcat(p, '_', {'n' 'ssc_p10' 'ssc_p50' 'ssc_p90' 'log_above_trig' 'log_above_bead1' 'f_near_trig' 'f_lost' ...
    'mode_above_trig' 'f_sscw0' 'rho_ssc_bl1' 'rho_ssc_fsc' 'ssc_rsd'}));
end

function [md, sdu, fl] = lost(x, lt)
% mode (KDE), bright-side SD and fraction of a lognormal below the trigger (log10)
md = NaN; sdu = NaN; fl = NaN;
x = x(isfinite(x));
if numel(x) < 100 || ~isfinite(lt), return, end
md = bead_peak(x);
up = x(x >= md);
sdu = sqrt(mean((up - md) .^ 2));
fl = normcdf((lt - md) / sdu);
end

function v = widththreshold(ff)
% #WIDTHTHRESHOLD from the FCS TEXT segment (fca_readfcs does not return it)
v = NaN;
fid = fopen(ff, 'r'); if fid < 0, return, end
c = onCleanup(@() fclose(fid));
h = fread(fid, 58, '*char')';
t0 = str2double(h(11:18)); t1 = str2double(h(19:26));
fseek(fid, t0, 'bof'); t = fread(fid, t1 - t0 + 1, '*char')';
k = regexp(t, '#WIDTHTHRESHOLD.(\d+)', 'tokens', 'once');
if ~isempty(k), v = str2double(k{1}); end
end

function r = spear(x, y)
if numel(x) < 20, r = NaN; else, r = corr(x, y, 'type', 'Spearman'); end
end

function x = getcol(d, j)
if isempty(j), x = nan(size(d, 1), 1); else, x = double(d(:, j)); end
end

function v = gethv(h, j)
if isempty(j), v = NaN; else, v = h.par(j).hv; end
end
