function [c, row] = volume_file(c, fcsdat, fcshdr, V, filetime)
% function [c, row] = volume_file(c, fcsdat, fcshdr, V, filetime)
% Cell volumes for one FCS file, added to its class-file struct c
% (volume_cubic_microns, vol_notes and the scatter values used). row: the file's
% fields for mergeTable (preserved samples: the scatter voltages only).
%
% fcsdat, fcshdr  from fca_readfcs
% V               volume_setup
% filetime        datetime of the file start (underway, before Aug 2019: bead_reference)
%
% Errors when no bead position can be found (e.g. no bead run at the file's SSC
% voltage in 'merge' mode); the caller decides whether to skip the file.
%
% Nov 2026, split from batch_mergedSSC2volume and preserved_volume

row = struct();
switch V.mode
    case 'merge'
        [c, row] = merge_volume(c, fcsdat, fcshdr, V);
    case '488_2019'
        [c, row] = volume_488_2019(c, fcsdat, fcshdr, V, filetime);
    case 'preserved'
        c = preserved_file(c, fcsdat, fcshdr, V);
        row.SSC_hv = c.file_hv.SSC; row.GL1_hv = c.file_hv.GL1;
    otherwise
        error('volume_file:mode', 'unknown volume mode "%s"', V.mode)
end
c = class12_volume(c, fcsdat, fcshdr, V); %preserved: lab beads, current layout, no FSC shift
end


function c = class12_volume(c, fcsdat, fcshdr, V)
% class 12 (high side-scatter nano-Euks, assign_class_v2): volume from FSC-H, not SSC,
% whose 10-30x excess is the cells' defining trait (user calls 17 Dec 2026). FSC in 1 um
% bead units from the class file's bead reference (as the classifier), shifted by the
% per-cruise anchor before Aug 2019 (class12_fsc_anchor), then the July 2026 culture
% FSC-H calibration (classifier_dev/pt_transfer/fsc_sizecal_2026.m: 11 cultures,
% Syn 8113 left out as FSC noise; refit 21 Dec 2026 with log-space 1 um bead modes,
% AttuneSummary_saved_19Dec2026; was 1.0048 x^2 - 0.0785 x + 0.3864):
% log10 V = 1.0036 x^2 - 0.0663 x + 0.3825, held at its vertex below x = 0.03. Class 12 FSC is ~1.0-1.6, below the calibration's top
% (T. weissflogii 1.77) and the FSC-H ceiling (~1.8); FSC-H flattens with size there
% (+-0.1 log FSC ~ +-21% diameter)
if ~isfield(c, 'class') || ~isfield(c, 'class_meta') || ~isfield(c.class_meta, 'ref') || isempty(c.class_meta.ref), return, end
k = c.class(:, 1) == 12;
if ~any(k), return, end
F = attune_features(fcsdat, fcshdr, c.class_meta.ref);
d = 0; flag = 0; note = "class 12 volume: FSC-H culture calibration (July 2026)";
if isfield(V, 'fsc_anchor'), d = V.fsc_anchor; flag = V.fsc_anchor_flag; note = V.fsc_anchor_note; end
x = max(F.FSC(k) + d, 0.03);
c.volume_cubic_microns(k) = 10.^(1.0036 * x.^2 - 0.0663 * x + 0.3825);
c.class12_volume = struct('method', "FSC-H culture calibration July 2026 (fsc_sizecal_2026)", 'coef', [1.0036 -0.0663 0.3825], ...
    'x_min', 0.03, 'fsc_anchor', d, 'flag', flag, 'n', sum(k));
c.vol_notes{end + 1} = char(note);
end


function [c, row] = merge_volume(c, fcsdat, fcshdr, V)
% underway, Aug 2019 on: SSC merged with GL1 in 1 um bead units, Attune_SC2vol
SSCAmin = 500; %use SSC-H below this value
GL1_merge_bead = V.GL1_merge_bead; % SSC below, GL1 above, continuous blend between (classifier_config cfg.gl1_merge_bead)
sscstr = strcat("SSC-", V.SSCDIM);
gl1str = strcat("GL1-", V.SSCDIM);
beadSSCmean = V.beadSSCmean; beadGL1mean = V.beadGL1mean;
fcsdat = array2table(fcsdat, 'VariableNames', {fcshdr.par.name});
file_hv = array2table([NaN [fcshdr.par.hv]], 'VariableNames', {fcshdr.par.name});
row.SSC_hv = file_hv.(sscstr);
row.GL1_hv = file_hv.(gl1str);
% 1 um bead position at the file's voltage, per channel. With no bead run at that
% voltage (e.g. Pro-setting cast runs, SSC 260 V, beads at 220 V), the nearest bead
% voltage is scaled by (hv / hv0)^k, the classifier's voltage exponent (cfg.k, 8.5;
% EN644 beads at 220 and 260 V SSC: 8.7). User OK 22 Dec 2026.
[bSSCH, row.SSC_bead_hv] = bead_at_hv(beadSSCmean.SSC_hv, beadSSCmean.mean_SSCH_1micron, row.SSC_hv, V.cfg.k.SSC, 'SSC');
[bSSCA, ~] = bead_at_hv(beadSSCmean.SSC_hv, beadSSCmean.mean_SSCA_1micron, row.SSC_hv, V.cfg.k.SSC, 'SSC');
[bGL1H, row.GL1_bead_hv] = bead_at_hv(beadGL1mean.GL1_hv, beadGL1mean.mean_GL1H_1micron, row.GL1_hv, V.cfg.k.GL1, 'GL1');
[bGL1A, ~] = bead_at_hv(beadGL1mean.GL1_hv, beadGL1mean.mean_GL1A_1micron, row.GL1_hv, V.cfg.k.GL1, 'GL1');
if V.SSCDIM == 'A'
    ssc_bdnorm = fcsdat.(sscstr) ./ bSSCA;
    gl1_bdnorm = fcsdat.(gl1str) ./ bGL1A;
else
    fcsdat.(sscstr)(fcsdat.(sscstr) == 0) = 1;
    ssc_bdnorm = fcsdat.(sscstr) ./ bSSCH;
    gl1_bdnorm = fcsdat.(gl1str) ./ bGL1H;
end
sscmerge_bdnorm = merge_linear(ssc_bdnorm, gl1_bdnorm, GL1_merge_bead);
itemp = gl1_bdnorm > GL1_merge_bead(1) & gl1_bdnorm <= GL1_merge_bead(2);
itemp = itemp & fcsdat.("SSC-H") ./ fcsdat.("BL3-H") < 100; %stats without non-chl triggers with odd SSC-GL1 relationship
row.mean_SSCA2GL1A_overlap = mean(fcsdat.("SSC-A")(itemp) ./ fcsdat.("GL1-A")(itemp));
row.median_SSCA2GL1A_overlap = median(fcsdat.("SSC-A")(itemp) ./ fcsdat.("GL1-A")(itemp));
row.mean_SSCH2GL1H_overlap = mean(fcsdat.("SSC-H")(itemp) ./ fcsdat.("GL1-H")(itemp));
row.median_SSCH2GL1H_overlap = median(fcsdat.("SSC-H")(itemp) ./ fcsdat.("GL1-H")(itemp));
row.mean_SSCA2SSCH_overlap = mean(fcsdat.("SSC-A")(itemp) ./ fcsdat.("SSC-H")(itemp));
row.median_SSCA2SSCH_overlap = median(fcsdat.("SSC-A")(itemp) ./ fcsdat.("SSC-H")(itemp));
row.mean_GL1A2GL1H_overlap = mean(fcsdat.("GL1-A")(itemp) ./ fcsdat.("GL1-H")(itemp));
row.median_GL1A2GL1H_overlap = median(fcsdat.("GL1-A")(itemp) ./ fcsdat.("GL1-H")(itemp));
row.n_overlap = numel(itemp);
volume_cubic_micron = NaN(size(sscmerge_bdnorm));
ii = sscmerge_bdnorm > 0;
[volume_cubic_micron(ii), vol_func_string] = Attune_SC2vol(sscmerge_bdnorm(ii), strcat('SSC-', V.SSCDIM), 0);
if V.SSCDIM == 'A'
    ii = fcsdat.(sscstr) < SSCAmin; %for small signals use SSC-H instead (A goes negative)
    volume_cubic_micron(ii) = Attune_SC2vol(fcsdat.("SSC-H")(ii) ./ bSSCH, strcat('SSC-H'), 0);
end
c.vol_notes = {strcat('calibrated: ', string(datetime())); strcat(' using SSC-', V.SSCDIM); vol_func_string; ...
    sprintf('SSC/GL1 merge window %g-%g x 1 um bead (GL1)', GL1_merge_bead)};
if row.SSC_bead_hv ~= row.SSC_hv || row.GL1_bead_hv ~= row.GL1_hv
    c.vol_notes{end + 1} = sprintf('no bead run at the file''s voltage: 1 um bead scaled from SSC %g V, GL1 %g V by (hv/hv0)^k, k SSC %g, GL1 %g', ...
        row.SSC_bead_hv, row.GL1_bead_hv, V.cfg.k.SSC, V.cfg.k.GL1);
end
c.ssc_merge_bdnorm = sscmerge_bdnorm; c.beadSSCmean = beadSSCmean; c.beadGL1mean = beadGL1mean;
c.file_hv.SSC = row.SSC_hv; c.file_hv.GL1 = row.GL1_hv;
c.volume_cubic_microns = volume_cubic_micron;
end


function [b, hv0] = bead_at_hv(bead_hv, bead_val, hv, k, ch)
% 1 um bead position at voltage hv: the bead mean at hv if there is one, else the
% mean at the nearest bead voltage hv0 scaled by (hv / hv0)^k
j = find(bead_hv == hv, 1);
if ~isempty(j), b = bead_val(j); hv0 = hv; return, end
ok = isfinite(bead_hv) & bead_hv > 0 & isfinite(bead_val) & bead_val > 0;
if ~any(ok) || ~(hv > 0)
    error('volume_file:nobeads', 'no QC''d 1 um bead run for %s (file at %g V)', ch, hv)
end
bh = bead_hv(ok); bv = bead_val(ok);
[~, j] = min(abs(log(bh / hv)));
hv0 = bh(j); b = bv(j) * (hv / hv0)^k;
end


function [c, row] = volume_488_2019(c, fcsdat, fcshdr, V, filetime)
% Volumes for cruises before the Aug 2019 layout change (Nov 2026,
% classifier_dev/pt_transfer/README.md):
%   - SSC-H relative to the 1 um bead at the file's time and voltage
%     (bead_reference, as the classifier; beadstat may be FCB runs or the PT
%     performance-test transfer, whose voltages differ from the samples')
%   - OD2setting 'None' (AR34B, RB1904, EN627): decompress large-particle
%     SSC first (ssc_decompress, at the file's SSC voltage). Beyond the
%     invertible range the volume is a lower bound and vol_flag is true.
%   - OD2setting 'SSC': SSC with OD2 is linear for these signals
%   - volume: Attune_SC2vol(..., 'SSC-H_488_2019') (March/April 2019 cultures)
if V.SSCDIM ~= 'H'
    warning('batch_mergedSSC2volume:SSCDIM', 'pre-Aug 2019 calibration is for SSC-H; using SSC-H')
end
ws = warning('off', 'bead_reference:noQC'); % no GL1 scatter channel before Aug 2019
j = strcmp({fcshdr.par.name}, 'SSC-H');
hv = fcshdr.par(j).hv;
ref = bead_reference(V.beadstat, datenum(filetime), V.cfg);
warning(ws);
beadpos = ref.bead_log.SSC + ref.k.SSC * log10(hv / ref.bead_hv.SSC);
raw = fcsdat(:, j);
s = log10(max(raw, 1)) - beadpos; % log10 SSC-H / 1 um bead
flag = false(size(s));
t = s;
if V.decomp
    [t, flag, ~, tmax] = ssc_decompress(s, hv);
    t(flag) = tmax; % lower bound
end
volume_cubic_micron = NaN(size(s));
ii = raw > 0;
[volume_cubic_micron(ii), vol_func_string] = Attune_SC2vol(10.^t(ii), 'SSC-H_488_2019', 0);
row.SSC_hv = hv;
row.n_vol_flag = sum(flag);
c.vol_notes = {strcat('calibrated: ', string(datetime())); ' using SSC-H, pre-Aug 2019 488 nm calibration'; vol_func_string; ...
    sprintf('OD2 %s; decompression %s', V.OD2setting, string(V.decomp)); ...
    sprintf('1 um bead (bead_reference): log10 SSC-H %.3f at %g V', ref.bead_log.SSC, ref.bead_hv.SSC); V.cruise_note};
c.ssc_bdnorm = 10.^s;
c.ssc_linear_bdnorm = 10.^t;
c.vol_flag = flag; % true: SSC beyond the decompression range, volume is a lower bound
c.file_hv = struct('SSC', hv);
c.volume_cubic_microns = volume_cubic_micron;
end


function c = preserved_file(c, fcsdat, fcshdr, V)
% preserved samples: same calibration as underway (bead-relative SSC-H merged
% with GL1-H, Attune_SC2vol 'SSC-H'), 1 um bead from the class file's bead
% reference (class_meta.ref, same-day lab beads) moved to the file's voltages
if ~isfield(c, 'class_meta') || ~isfield(c.class_meta, 'ref') || isempty(c.class_meta.ref)
    error('volume_file:noref', 'no bead reference')
end
ref = c.class_meta.ref;
W = V.GL1_merge_bead;
pn = {fcshdr.par.name};
is = strcmp(pn, 'SSC-H'); ig = strcmp(pn, 'GL1-H');
hvS = fcshdr.par(is).hv; hvG = fcshdr.par(ig).hv;
bS = 10.^(ref.bead_log.SSC + ref.k.SSC * log10(hvS / ref.bead_hv.SSC)); % 1 um bead SSC-H at hvS
bG = 10.^(ref.bead_log.GL1 + ref.k.GL1 * log10(hvG / ref.bead_hv.GL1));
ssc = fcsdat(:, is); ssc(ssc == 0) = 1;
s = ssc / bS; g = fcsdat(:, ig) / bG;
m = merge_linear(s, g, W);
v = NaN(size(m)); ii = m > 0;
[v(ii), vf] = Attune_SC2vol(m(ii), 'SSC-H', 0);
c.volume_cubic_microns = v;
c.ssc_merge_bdnorm = m;
c.file_hv = struct('SSC', hvS, 'GL1', hvG);
c.vol_notes = {"calibrated: " + string(datetime('now')); "using SSC-H merged with GL1-H"; string(vf); ...
    sprintf('SSC/GL1 merge window %g-%g x 1 um bead (GL1)', W); ...
    sprintf('1 um bead from class_meta.ref (lab beads): log10 SSC-H %.3f at %g V, GL1-H %.3f at %g V', ...
    ref.bead_log.SSC, ref.bead_hv.SSC, ref.bead_log.GL1, ref.bead_hv.GL1); ...
    "preserved sample: live size calibration applied as is (no preservation correction)"};
end

function m = merge_linear(s, g, W)
% SSC and GL1 relative to their 1 um bead (linear units) merged as in assign_class_v2
% (merge_scatter_size: SSC below W, GL1 above, continuous blend between, Dec 2026)
m = s;
k = g > W(1);
m(k) = 10.^merge_scatter_size(log10(max(s(k), eps)), log10(g(k)), W);
end
