function [beadstat, meta] = make_pt_transfer_ar29_preserved(do_save)
% function [beadstat, meta] = make_pt_transfer_ar29_preserved(do_save)
% PT-transfer bead rows for the AR29 preserved samples, run in the lab on
% 21-27 Mar 2019: before the lab bead checks (23 Apr 2021) and with no FCB
% bead-mix run nearby.
%
% One row per run day, from the performance test each day's sample files
% followed (#PTDATE in their headers; the 27 Mar runs start 14:15, after the
% 13:29 test and before the 20:12 one):
%   21, 22 Mar <- 20 Mar 2019 13:31, GetFinalStats_FlowRate100Iteration1 (160)
%   25, 26 Mar <- 25 Mar 2019 15:22, (161)
%   27 Mar     <- 27 Mar 2019 13:29, (162)
% Peaks are built as in perf_beadstats (early-cruise PT transfer):
%   log10 FCB peak (channel, population) = PT test peak (pt_perf_table) + offset
% offset = the "v2019/None" FCB - PT offsets of validate_perf_transfer: FCB
% bead runs paired with performance tests on RB1904 and AR34B (13 Apr -
% 24 May 2019), the same filter layout, no OD2, PT lot 1D74 and Attune
% software as the March tests, and no PT re-baseline between them.
% hv = the performance test's own voltages; bead_reference /
% discrete_bead_reference scale to the sample voltages with cfg.k as for any
% bead row. Channel names are the logical (current-layout) ones: GL1 (green
% scatter) does not exist in the v2019 layout and stays NaN; PE is GL2.
% med and rsd are NaN; n = the test's singlet count.
%
% Uncertainty: per channel and population, the scatter of single paired runs
% about the offset (meta.offsets.rsd) is 0.004-0.03 log, and RB1904 and AR34B
% differ by up to 0.02 log (cruise_range); the March tests are 3-9 weeks
% before the pairs, the voltages of the tests move 0-4 V over that time.
% Expected error about +-0.02 log on fluorescence and SSC.
%
% do_save - write pt_transfer_AR29_preserved_Mar2019.mat to the lab bead
%           outputs folder (default false)
%
% Dec 2026, PT transfer for AR29 preserved samples
if nargin < 1, do_save = false; end
here = fileparts(mfilename('fullpath')); dev = fileparts(here);
addpath(dev, fileparts(dev))
s = load(fullfile(dev, 'output', 'pt_perf.mat'), 'R'); R = s.R;
s = load(fullfile(dev, 'output', 'perf_transfer_validation.mat'), 'V');
S = s.V.Properties.CustomProperties.summary;
state = "v2019/None";
S = S(S.state == state, :);

pts = ["GetFinalStats_FlowRate100Iteration1 (160).fcs" "GetFinalStats_FlowRate100Iteration1 (161).fcs" ...
    "GetFinalStats_FlowRate100Iteration1 (162).fcs"];
day_pt = [1 1 2 2 3]; % run day -> test
days_ = datetime(2019, 3, [21 22 25 26 27], 12, 0, 0)';

chans = {'FSC' 'SSC' 'BL1' 'BL2' 'BL3' 'GL1' 'GL2' 'GL3' 'GL4'};
names = [strcat(chans, '_H') {'SSC_A' 'GL1_A'}];
P = {'05' '1' '6'};
beadstat = table;
for r = 1:numel(days_)
    q = R(R.file == pts(day_pt(r)), :);
    assert(height(q) == 1 && q.ok && q.layout == "v2019" && q.od2 == "None", 'test %s not found or not v2019/None', pts(day_pt(r)))
    x = table;
    x.filename = "PT_transfer_" + string(datetime(q.time, 'Format', 'dMMMyyyy_HHmm')) + "_for_AR29_" + string(datetime(days_(r), 'Format', 'dMMMyyyy')) + ".fcs";
    x.time = days_(r);
    hv = struct();
    for c = chans, hv.(c{1}) = q.(['hv_' c{1}]); end
    x.hv = struct2table(hv);
    for ip = 1:3
        pk = nan(1, numel(chans));
        for k = 1:numel(chans)
            o = S.offset(S.chan == chans{k} & S.pop == P{ip});
            if ~isempty(o), pk(k) = q.(['pk_' chans{k}]) + o; end
        end
        x.(['n' P{ip}]) = q.nsing;
        x.(['QC' P{ip}]) = isfinite(pk(2));
        x.(['why' P{ip}]) = "";
        x.(['peak' P{ip}]) = array2table(10 .^ [pk NaN NaN], 'VariableNames', names);
        x.(['med' P{ip}]) = array2table(nan(1, numel(names)), 'VariableNames', names);
        x.(['rsd' P{ip}]) = array2table(nan(1, numel(names)), 'VariableNames', names);
    end
    beadstat = [beadstat; x]; %#ok<AGROW>
end

sig = bead_signature();
meta = struct();
meta.source = "PT performance test transfer";
meta.config = attune_config('LAB', datenum(days_(1)));
meta.signature = sig; % no FCS runs to re-gate; for the bead review's QC display
meta.nshift = array2table(zeros(1, 3), 'VariableNames', strcat('b', P));
meta.offsets = S;
meta.pt_tests = pts(:);
meta.run_day_test = table(days_, pts(day_pt)', 'VariableNames', {'run_day' 'pt_test'});
meta.notes = ["AR29 preserved samples (lab, 21-27 Mar 2019): one row per run day from the PT test its files followed (#PTDATE)."
    "Peaks = PT test peak (pt_perf_table, singlets) + FCB-PT offset for v2019/None (validate_perf_transfer: RB1904 and AR34B pairs, 13 Apr - 24 May 2019; PT lot 1D74, no re-baseline in between)."
    "hv = the PT test's voltages; scaled to sample voltages with cfg.k downstream. GL1 (no green scatter in v2019) NaN; med, rsd NaN."
    "Expected error about +-0.02 log (paired-run scatter 0.004-0.03, RB1904 vs AR34B up to 0.02)."
    "Built by classifier_dev/pt_transfer/make_pt_transfer_ar29_preserved.m."];
meta.processed = datetime('now');
meta.code = "make_pt_transfer_ar29_preserved (Dec 2026)";

disp(beadstat(:, {'filename' 'time'})), disp(beadstat.hv)
for ip = 1:3, fprintf('pop %s log10 peaks:\n', P{ip}); disp(varfun(@log10, beadstat.(['peak' P{ip}])(:, 1:9))), end
if do_save
    f = fullfile(nas_drive('root'), 'beads', 'FCB_bead_mix_experiment_settings', 'between_cruises', 'outputs', 'pt_transfer_AR29_preserved_Mar2019.mat');
    save(f, 'beadstat', 'meta')
    fprintf('saved %s\n', f)
end
end
