function [beadstat, meta] = make_pt_transfer_lab_rows(do_save)
% function [beadstat, meta] = make_pt_transfer_lab_rows(do_save)
% PT-transfer bead rows for preserved-sample days in spring 2021 that have no
% FCB bead run (EN655 preserved 13 Mar 2021, TN368 preserved 22 Mar 2021).
%
% The nearest FCB bead runs are the lab runs of 23 and 27 Apr 2021; the
% nearest performance test before the sample days is 8 Mar 2021 14:51 (lot
% 08AB, session-last PT test). Per channel and bead population:
%   offset = log10 FCB peak - (log10 PT MFI + k log10(hv_FCB / PMTV))
% from the two April lab runs paired with the 23 Apr 13:35 PT test (median;
% QC'd populations only), then for the sample day
%   log10 peak = log10 PT MFI(8 Mar) + k log10(hv / PMTV(8 Mar)) + offset
% at the template run's voltages (23 Apr lab run), so hv stays a normal lab
% setting. Area channels (SSC_A, GL1_A) and medians scale with their H
% channel; n, QC, why and rsd are copied from the template.
%
% Check (Dec 2026, BEADSTATS_HANDOFF.md): the FCB-PT offset on fluorescence
% is the same at EN661 (Feb 2021), 23/27 Apr and 22-24 Jun 2021 to within
% 0.02 log, one PT lot (08AB) throughout; SSC stepped about +0.05 between
% Feb and Apr (probably at the 22 Feb re-baseline), so the April offsets are
% used. 8 Mar matches 23 Apr on SSC and blue PT voltages; green moved +0.02
% at the 12 Apr re-baseline, after both sample days.
%
% do_save - write pt_transfer_beadstat.mat next to lab_beadstat.mat (default false)
%
% Dec 2026, PT transfer for preserved samples
if nargin < 1, do_save = false; end
here = fileparts(mfilename('fullpath')); dev = fileparts(here);
addpath(dev)
cfg = classifier_config();
outdir = ['\' '\sosiknas2\Lab_data\Attune\cruise_data\beads\FCB_bead_mix_experiment_settings\between_cruises\outputs\'];
L = load([outdir 'lab_beadstat.mat'], 'beadstat'); L = L.beadstat;

% performance tests (bead_design/parse_pt_results.py output)
T = readtable(fullfile(dev, 'output', 'pt_logs', 'pt_results.csv'), 'TextType', 'string');
if ~isdatetime(T.date_run), T.date_run = datetime(T.date_run, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss'); end
T = T(T.type == "PT" & T.flowrate == 100, :);
pick = @(t) T(abs(T.date_run - t) < minutes(1), :);
Pm = pick(datetime(2021, 3, 8, 14, 51, 0)); Pa = pick(datetime(2021, 4, 23, 13, 35, 0));
assert(height(Pm) == 1 && height(Pa) == 1, 'PT test not found')

% FCB runs paired with the 23 Apr test
ia = find(L.time >= datetime(2021, 4, 23) & L.time < datetime(2021, 4, 28));
assert(numel(ia) == 2, 'expected the 23 and 27 Apr lab runs')
tmpl = L(ia(1), :); % 23 Apr 13:23, 12 min before the PT test

ch = {'FSC' 'SSC' 'BL1' 'BL2' 'BL3' 'GL1' 'GL2' 'GL3' 'GL4'};
pops = {'05' '1' '6'};
off = nan(numel(pops), numel(ch)); shift = off;
for ip = 1:numel(pops)
    p = pops{ip};
    for c = 1:numel(ch)
        h = ch{c}; k = cfg.k.(h);
        o = nan(numel(ia), 1);
        for r = 1:numel(ia)
            v = L.(['peak' p]).([h '_H'])(ia(r)); hv = L.hv.(h)(ia(r));
            if L.(['QC' p])(ia(r)) && v > 0 && hv > 0
                o(r) = log10(v) - (log10(Pa.([h '_MeasuredMFI'])) + k * log10(hv / Pa.([h '_PMTV'])));
            end
        end
        off(ip, c) = median(o, 'omitnan');
        hv = tmpl.hv.(h);
        new = log10(Pm.([h '_MeasuredMFI'])) + k * log10(hv / Pm.([h '_PMTV'])) + off(ip, c);
        shift(ip, c) = new - log10(tmpl.(['peak' p]).([h '_H']));
    end
end

days_ = [datetime(2021, 3, 13, 12, 0, 0) datetime(2021, 3, 22, 12, 0, 0)];
beadstat = [tmpl; tmpl];
for r = 1:2
    beadstat.filename(r) = "PT_transfer_8Mar2021_for_" + string(datetime(days_(r), 'Format', 'dMMMyyyy')) + ".fcs";
    beadstat.time(r) = days_(r);
    for ip = 1:numel(pops)
        p = pops{ip};
        for c = 1:numel(ch)
            h = ch{c}; f = 10 ^ shift(ip, c);
            if ~isfinite(f), continue, end
            beadstat.(['peak' p]).([h '_H'])(r) = tmpl.(['peak' p]).([h '_H']) * f;
            beadstat.(['med' p]).([h '_H'])(r) = tmpl.(['med' p]).([h '_H']) * f;
            if any(strcmp(h, {'SSC' 'GL1'}))
                beadstat.(['peak' p]).([h '_A'])(r) = tmpl.(['peak' p]).([h '_A']) * f;
                beadstat.(['med' p]).([h '_A'])(r) = tmpl.(['med' p]).([h '_A']) * f;
            end
        end
    end
end

O = array2table(off, 'VariableNames', ch, 'RowNames', strcat('pop', pops));
S = array2table(shift, 'VariableNames', ch, 'RowNames', strcat('pop', pops));
meta = struct();
meta.source = "PT performance test transfer";
meta.pt_test = "2021-03-08T14:51 PT, lot 08AB, Attune software 4.2.1627.1 (session-last PT test of 8 Mar)";
meta.pt_pair = "2021-04-23T13:35 PT, lot 08AB, paired with lab runs of 23 Apr 13:23 and 27 Apr 13:59";
meta.template = tmpl.filename + " (" + string(tmpl.time) + ")";
meta.offsets = O; % log10 FCB peak - (log10 PT MFI + k log10(hv/PMTV)), median of the April runs
meta.shift_from_template = S; % log10 change applied to the template's peaks and medians
meta.notes = ["Rows for preserved-sample days without an FCB bead run: EN655 13 Mar 2021, TN368 22 Mar 2021."
    "Peaks = PT MFI(8 Mar) scaled to the template voltages with cfg.k + April FCB-PT offset; area channels and medians scale with their H channel; n, QC, why, rsd copied from the template (23 Apr lab run)."
    "Offset stability: fluorescence within 0.02 log Feb (EN661) - Apr - Jun 2021, one PT lot; SSC stepped about +0.05 between Feb and Apr, April side used. Expected error about +-0.02 log."
    "Built by classifier_dev/pt_transfer/make_pt_transfer_lab_rows.m."];
meta.processed = datetime('now');
meta.code = "make_pt_transfer_lab_rows (Dec 2026)";

disp(O), disp(S)
if do_save
    f = [outdir 'pt_transfer_beadstat.mat'];
    save(f, 'beadstat', 'meta')
    fprintf('saved %s\n', f)
end
end
