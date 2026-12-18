function R = fsc_sizecal_2026()
% function R = fsc_sizecal_2026()
% FSC-H -> cell volume from the July/Aug 2026 cultures, for cells whose side
% scatter does not follow size (class 12, high side-scatter nano-Euks, possible
% coccolithophores: ~10-30x the side scatter of Euks with the same FSC and chl).
% Same culture rows, bead normalization and mode method as the 14 Nov 2026 SSC-H
% fit (plot_mode_comparison_2026.m): one row per culture (Micromonas(2), the
% T. weissflogii CCMP replicates and the unpooled Nano runs dropped; T. weissflogii
% pooled kept; I. galbana/Isochrysis averaged), Attune mode = KDE peak of log10
% FSC-H (bead_peak) over the gated events, 1 um bead = that day's mean FSC-H,
% Coulter mode per log diameter (CCSummary_saved_14Nov2026).
% Syn 8113 (1.1 um) is left out: its FSC-H (median ~3,400 raw) is near the
% background that non-scattering events read on FSC-H (~2,400 raw;
% scatter_study/PRO_HBAC_SCATTER_SUMMARY.md), so its mode is mostly noise.
% Fits log10 V = q1 x^2 + q2 x + q3 (x = log10 FSC-H / 1 um bead) and, for
% comparison, a line; quadratic because FSC flattens with size above ~4 um.
% Valid only well above the FSC noise (x above ~0.5); never for Syn, Pro or bacteria.
% Draws output/pt_transfer/fsc_cal_2026.png. R: per-culture table with
% R.Properties.UserData.quad / .lin (coefficients) and rms.
%
% Dec 2026, class 12 sizing (see CALIBRATION_SUMMARY.md section 8)

here = fileparts(mfilename('fullpath'));
dev = fileparts(here);
addpath(dev, fileparts(dev))
od = fullfile(dev, 'output', 'pt_transfer');
p26 = ['\' '\sosiknas1\Lab_data\Attune\size_calibration_July2026\'];
gd = fullfile(p26, 'Attune', 'Gated_FCS');
s = load(fullfile(p26, 'AttuneSummary_saved_11Sep2026.mat'), 'AttuneMode'); A = s.AttuneMode;
c1 = load(fullfile(p26, 'CCSummary_saved_14Nov2026.mat'), 'CCMode'); CC = c1.CCMode;

ibd = contains(A.Row, 'bead');
MT = A(~ibd, :);
bt = removevars(A(contains(A.label, '1_um'), :), {'label'});
bd = groupsummary(bt, 'run_date', {'mean'});
[~, ib] = ismember(MT.run_date, bd.run_date); bm = bd(ib, :);
use = ~contains(MT.Row, {'Micromonas(2)' 'T_weissflogii_CCMP' 'Iso' '28-Jul-2026_I_gal'}) & ...
    ~(contains(MT.Row, 'Nano') & ~contains(MT.Row, 'pooled')) & ismember(MT.label, CC.Row);
ig = contains(MT.Row, {'Isochrysis_Isochrysis' '28-Jul-2026_I_galbana'});
rows = find(use | ig);
kF = nan(height(MT), 1); medF = kF;
for r = rows'
    stem = MT.Row{r};
    if contains(stem, 'pooled'), L = dir(fullfile(gd, [extractBefore(stem, '_pooled') '*.fcs'])); else, L = dir(fullfile(gd, [stem '.fcs'])); end
    L = L(~contains({L.name}, 'pooled'));
    v = [];
    for k = 1:numel(L)
        [d, h] = fca_readfcs(fullfile(gd, L(k).name));
        v = [v; d(:, strcmp({h.par.name}, 'FSC-H'))]; %#ok<AGROW>
    end
    kF(r) = 10^bead_peak(log10(v(v > 0))); medF(r) = median(v);
end
x = log10(kF ./ bm.("mean_FSC-H"));
vol = nan(height(MT), 1);
[ok, j] = ismember(MT.label, CC.Row); vol(ok) = pi / 6 * CC.diameter_mode(j(ok)).^3;
fr = use & ~ig;
X = [x(fr); mean(x(ig))]; Y = [log10(vol(fr)); log10(mean(vol(ig)))];
lab = [string(MT.label(fr)); "I galbana/Isochrysis"]; medraw = [medF(fr); mean(medF(ig))];
noise = contains(lab, '8113');
q = polyfit(X(~noise), Y(~noise), 2); l = polyfit(X(~noise), Y(~noise), 1);
rq = sqrt(mean((polyval(q, X(~noise)) - Y(~noise)).^2)); rl = sqrt(mean((polyval(l, X(~noise)) - Y(~noise)).^2));
R = table(lab, X, Y, 10.^((Y - log10(pi / 6)) / 3), medraw, noise, 'VariableNames', {'culture', 'log_fsc_bd', 'log_vol', 'esd', 'fsc_h_median_raw', 'left_out'});
R.resid_quad = Y - polyval(q, X);
R.Properties.UserData = struct('quad', q, 'lin', l, 'rms_quad', rq, 'rms_lin', rl, 'vertex', -q(2) / (2 * q(1)));
disp(R)
fprintf('quadratic: log10 V = %.4f x^2 + %.4f x + %.4f  rms %.3f log V (n %d), vertex x = %.2f\n', q, rq, sum(~noise), -q(2) / (2 * q(1)))
fprintf('linear:    log10 V = %.4f x + %.4f  rms %.3f log V\n', l, rl)

f = figure('visible', 'off', 'position', [0 0 780 700]); hold on
xx = linspace(-1.2, 1.9, 200);
plot(X(~noise), Y(~noise), 'k.', 'markersize', 18, 'DisplayName', 'cultures (log-space FSC-H modes)')
plot(X(noise), Y(noise), 'ko', 'markersize', 7, 'DisplayName', 'Syn 8113: at FSC noise, not fit')
plot(xx(xx >= R.Properties.UserData.vertex), polyval(q, xx(xx >= R.Properties.UserData.vertex)), 'b-', 'linewidth', 2, ...
    'DisplayName', sprintf('quadratic, rms %.3f log V', rq))
plot(xx, polyval(l, xx), 'b--', 'DisplayName', sprintf('linear, rms %.3f log V', rl))
text(X + 0.04, Y - 0.06, strrep(lab, '_', ' '), 'fontsize', 8)
text(-1.1, 3.6, sprintf('y = %.4f x^2 + %.4f x + %.4f', q), 'color', 'b', 'fontsize', 11)
axis([-1.2 1.9 -0.5 4]); axis square; grid on
xlabel('log10 [Attune FSC-H, 1 \mum bead normalized]'); ylabel('log10 [Coulter Counter volume (\mum^3)]')
legend('location', 'southeast'); title('July/Aug 2026 FSC-H volume calibration (class 12 sizing)')
exportgraphics(f, fullfile(od, 'fsc_cal_2026.png'), 'Resolution', 120)
end
