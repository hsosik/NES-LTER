function out = pt_log_checks(outdir)
% function out = pt_log_checks(outdir)
% Checks of the PT-transfer bead tables against the full Attune performance-test
% record (service_PT_logs, parsed by parse_pt_results.py into
% output/pt_logs/pt_results.csv; one row per test and flow rate).
%
% A performance test sets each detector's voltage (PMTV) so the PT bead reaches
% a fixed intensity (MeasuredMFI ~ TargetMFI), so log10(MFI) at PMTV is the
% channel's sensitivity point. Tests are grouped into sessions (gaps < 4 h) and
% only the last test of each session is used (repeated tests with cleaning in
% between: the last is usually the good one), preferring one that passed.
%
% 1. FCB-PT offset over 2019-2026: every FCB bead run (cruise beadstat.mat with
%    FCB source, and the lab table) paired with the nearest session-last test
%    within 1 day:  offset = log10 FCB peak - (log10 MFI + k log10(hv_run / PMTV)),
%    per physical channel, for the bead the classifier uses there (SSC also 0.5
%    and 6 um). Summaries by PT bead lot, optical state and year.
% 2. Scatter state: per session-last test, SSC sensitivity relative to the blue
%    fluorescence channels, -k log10(PMTV_SSC) + mean(k log10(PMTV_BL1..3)),
%    2018-2026, with the early cruises and the 2019 calibration marked.
% 3. Dec 2024 (fresh FCB working stock, same bead lots): offsets and PT
%    sensitivity just before and after 11 Dec 2024.
%
% Dec 2026, bead stats (design/test)

dev = fileparts(fileparts(mfilename('fullpath')));
addpath(dev, fullfile(dev, '..'), fullfile(dev, 'review'))
warning('off', 'all')
if nargin < 1 || isempty(outdir), outdir = fullfile(dev, 'output', 'pt_logs'); end
cfg = classifier_config();
root = '\\sosiknas1\lab_data\Attune\cruise_data\';
phys = {'SSC' 'BL1' 'BL2' 'BL3' 'GL1' 'GL2' 'GL3' 'GL4'};

% ---- performance tests ----
T = readtable(fullfile(outdir, 'pt_results.csv'), 'TextType', 'string', 'Delimiter', ',');
T = T(T.flowrate == 100, :);
if isdatetime(T.date_run), T.time = T.date_run; T.time.Format = 'yyyy-MM-dd HH:mm:ss';
else, T.time = datetime(extractBefore(T.date_run + ".", "."), 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss'); end
T.lot = string(T.lot);
T = sortrows(T, 'time');
T.lot = extractBefore(T.lot, 5);
gap = [Inf; hours(diff(T.time))];
T.session = cumsum(gap > 4);
% session-last test, preferring one that passed
keep = false(height(T), 1);
for s = unique(T.session)'
    k = find(T.session == s); p = k(T.passed(k) == 1);
    if ~isempty(p), keep(p(end)) = true; else, keep(k(end)) = true; end
end
fprintf('%d tests in %d sessions; using the last of each (%d passed)\n', height(T), max(T.session), sum(keep & T.passed == 1))
P = T(keep, :);
% physical-channel sensitivity point per test: log10 MFI at PMTV
for c = phys
    P.(['V_' c{1}]) = nan(height(P), 1); P.(['M_' c{1}]) = nan(height(P), 1);
end
for i = 1:height(P)
    conf = attune_config('', datenum(P.time(i)));
    for c = phys
        nm = conf.chan.(c{1}); if isempty(nm), continue, end
        f = extractBefore(nm, '-');
        v = P.([f '_PMTV'])(i); m = P.([f '_MeasuredMFI'])(i);
        if v > 0 && m > 0, P.(['V_' c{1}])(i) = v; P.(['M_' c{1}])(i) = log10(m); end
    end
end

% ---- FCB bead runs (cruise FCB tables and the lab table) ----
D = dir([root '20*_*']); D = D([D.isdir]); Fr = table;
for i = 1:numel(D)
    fn = fullfile(root, D(i).name, 'bead_calibrated', 'beadstat.mat');
    if ~isfile(fn), continue, end
    s = load(fn, 'beadstat', 'meta');
    if isfield(s.meta, 'source'), continue, end % FCB pipeline tables only
    Fr = [Fr; fcb_rows(s.beadstat, string(extractAfter(D(i).name, '_')))]; %#ok<AGROW>
end
s = load([root 'beads\FCB_bead_mix_experiment_settings\between_cruises\outputs\lab_beadstat.mat'], 'beadstat');
Fr = [Fr; fcb_rows(s.beadstat, "lab")];
fprintf('%d FCB bead runs\n', height(Fr))

% ---- pair and offsets ----
pairs = {'SSC' '1'; 'SSC' '05'; 'SSC' '6'; 'BL1' '1'; 'BL2' '05'; 'BL3' '1'; 'GL1' '1'; 'GL2' '05'; 'GL3' '05'; 'GL4' '05'};
O = table;
for i = 1:height(Fr)
    [dt, j] = min(abs(P.time - Fr.time(i)));
    if dt > days(1), continue, end
    conf = attune_config(Fr.cruise(i), datenum(Fr.time(i)));
    r = table(Fr.cruise(i), Fr.time(i), P.time(j), hours(dt), P.lot(j), string(conf.layout), string(conf.OD2), ...
        'VariableNames', {'cruise' 'time' 'pt_time' 'dt_h' 'lot' 'layout' 'OD2'});
    for k = 1:size(pairs, 1)
        ch = pairs{k, 1}; b = pairs{k, 2};
        v = Fr.(['pk' b '_' ch])(i); q = Fr.(['QC' b])(i); hv = Fr.(['hv_' ch])(i);
        o = NaN; f = NaN;
        if q && v > 0 && hv > 0, f = log10(v) - cfg.k.(ch) * log10(hv / 1000); end %FCB bead alone, at 1000 V
        if isfinite(f) && isfinite(P.(['V_' ch])(j))
            o = log10(v) - (P.(['M_' ch])(j) + cfg.k.(ch) * log10(hv / P.(['V_' ch])(j)));
        end
        r.(['o_' ch '_' b]) = o; r.(['f_' ch '_' b]) = f;
    end
    O = [O; r]; %#ok<AGROW>
end
O.state = O.layout + "/OD2 " + O.OD2;
O.year = year(O.time);
out.pairs = O; out.pt = P;
fprintf('\n%d FCB runs paired with a session-last PT test within 1 day\n', height(O))
vn = O.Properties.VariableNames(startsWith(O.Properties.VariableNames, 'o_'));
fprintf('\n== FCB - PT offset by PT lot and optical state (median, robust SD, n)\n%-28s', 'lot / state'); fprintf('%14s', vn{:}); fprintf('\n');
[g, gl, gs] = findgroups(O.lot, O.state);
for k = 1:max(g)
    fprintf('%-28s', gl(k) + " " + gs(k));
    for v = vn, x = O.(v{1})(g == k); x = x(isfinite(x)); fprintf('  %6.3f %4.3f %2d', median(x), 1.4826 * mad(x, 1), min(numel(x), 99)); end
    fprintf('\n');
end
fprintf('\n== by year, current layout only (median)\n%-6s', 'year'); fprintf('%10s', vn{:}); fprintf('\n');
cur = O.layout == "current";
for y = unique(O.year(cur))'
    fprintf('%-6d', y); for v = vn, x = O.(v{1})(cur & O.year == y); fprintf('%10.3f', median(x, 'omitnan')); end, fprintf('\n');
end

% ---- 2. scatter state ----
P.scatter = -cfg.k.SSC * log10(P.V_SSC) + mean(cfg.k.BL1 * log10([P.V_BL1 P.V_BL2 P.V_BL3]), 2);
out.pt = P;
cr = {'EN608' '2018-01-30' '2018-02-05'; 'AR28B' '2018-03-29' '2018-04-13'; 'AR29' '2018-04-16' '2018-04-29'; ...
    'EN617' '2018-07-20' '2018-07-25'; 'AR31A' '2018-10-20' '2018-10-23'; 'EN627' '2019-02-01' '2019-02-06'; ...
    'cal AR34B' '2019-04-14' '2019-04-25'; 'cal RB1904' '2019-05-12' '2019-05-31'; 'cal TN368' '2019-07-05' '2019-07-20'};
fprintf('\n== scatter index (SSC sensitivity relative to BL1-3), lot 1D74 period; higher = SSC relatively more sensitive\n');
for k = 1:size(cr, 1)
    w = P.time >= datetime(cr{k, 2}) - days(2) & P.time <= datetime(cr{k, 3}) + days(2);
    fprintf('%-11s n %2d  median %7.3f  range %7.3f to %7.3f\n', cr{k, 1}, sum(w), median(P.scatter(w), 'omitnan'), min(P.scatter(w)), max(P.scatter(w)));
end

% ---- 3. Dec 2024 ----
t0 = datetime(2024, 12, 11);
pre = O.time >= t0 - days(60) & O.time < t0; post = O.time >= t0 & O.time < t0 + days(60);
fprintf('\n== Dec 2024 (fresh FCB working stock): FCB - PT offset, 60 d before (n %d) vs after (n %d)\n', sum(pre), sum(post));
for v = vn
    fprintf('%-10s %7.3f -> %7.3f  (step %+.3f)\n', v{1}, median(O.(v{1})(pre), 'omitnan'), median(O.(v{1})(post), 'omitnan'), median(O.(v{1})(post), 'omitnan') - median(O.(v{1})(pre), 'omitnan'));
end
wp = P.time >= t0 - days(60) & P.time < t0; wq = P.time >= t0 & P.time < t0 + days(60);
fprintf('PT sensitivity (-k log10 PMTV), before vs after, sessions %d / %d:\n', sum(wp), sum(wq));
for c = phys
    a = -cfg.k.(c{1}) * log10(P.(['V_' c{1}])); fprintf('  %-4s step %+.3f\n', c{1}, median(a(wq), 'omitnan') - median(a(wp), 'omitnan'));
end
fprintf('PT lots in those windows: before %s, after %s\n', strjoin(unique(P.lot(wp)), ','), strjoin(unique(P.lot(wq)), ','));

save(fullfile(outdir, 'pt_log_checks.mat'), 'out')
plots(O, P, cr, vn, outdir)
end

function R = fcb_rows(B, cruise)
R = table;
R.cruise = repmat(cruise, height(B), 1);
R.time = B.time;
for c = {'SSC' 'BL1' 'BL2' 'BL3' 'GL1' 'GL2' 'GL3' 'GL4'}
    R.(['hv_' c{1}]) = B.hv.(c{1});
    for b = {'05' '1' '6'}, R.(['pk' b{1} '_' c{1}]) = B.(['peak' b{1}]).([c{1} '_H']); end
end
x = false(height(B), 1); if ismember('excluded', B.Properties.VariableNames), x = B.excluded; end
for b = {'05' '1' '6'}, R.(['QC' b{1}]) = B.(['QC' b{1}]) & ~x; end
end

function plots(O, P, cr, vn, outdir)
lots = unique(P.lot); col = lines(numel(lots));
fig = figure('visible', 'off', 'position', [0 0 1500 1000]);
for k = 1:numel(vn)
    subplot(4, 3, k), hold on
    for L = 1:numel(lots)
        w = O.lot == lots(L); plot(O.time(w), O.(vn{k})(w), '.', 'color', col(L, :), 'markersize', 6)
    end
    xline(datetime(2019, 8, 19), 'k:'); xline(datetime(2024, 12, 11), 'k--')
    title(strrep(vn{k}, '_', ' '), 'fontsize', 8), grid on
end
subplot(4, 3, 11), hold on
for L = 1:numel(lots), w = P.lot == lots(L); plot(P.time(w), P.scatter(w), '.', 'color', col(L, :)), end
for k = 1:size(cr, 1), xline(datetime(cr{k, 2}), ':', cr{k, 1}, 'fontsize', 6), end
title('scatter index (SSC vs BL1-3 sensitivity)', 'fontsize', 8), grid on
subplot(4, 3, 12), axis off
text(0, 0.8, ["colours: PT bead lots " + strjoin(lots, ', '); "dotted: Aug 2019 layout change"; "dashed: 11 Dec 2024 fresh FCB working stock"], 'fontsize', 8)
exportgraphics(fig, fullfile(outdir, 'pt_log_checks.png'), 'resolution', 70)
close(fig)
end
