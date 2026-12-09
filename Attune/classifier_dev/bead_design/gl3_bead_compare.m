warning('off','all'); addpath('C:\work\Github_repositories\NES-LTER2\Attune\classifier_dev','C:\work\Github_repositories\NES-LTER2\Attune\classifier_dev\review','C:\work\Github_repositories\NES-LTER2\Attune')
root = ['\' '\sosiknas1\lab_data\Attune\cruise_data\']; D = dir([root '20*_*']); cfg = classifier_config();
fprintf('%-8s %4s | %4s %4s | %6s %6s | %7s %6s | %6s %6s | %s\n','cruise','runs','QC05','QC6','SDw05','SDw6','6-05','SDdiff','fb05','fb6','src');
rows = [];
for i=1:numel(D)
  bp = fullfile(root, D(i).name, 'bead_calibrated');
  try, [B,M] = load_beadstat(bp); catch, continue, end
  if height(B) < 2, continue, end
  src = "FCB"; if isfield(M,'source'), src = string(M.source); end
  hv = B.hv.GL3; h0 = mode(hv(hv>0)); c = cfg.k.GL3*log10(hv/h0);
  g05 = log10(B.peak05.GL3_H) - c; g6 = log10(B.peak6.GL3_H) - c;
  q5 = B.QC05 & isfinite(g05); q6 = B.QC6 & isfinite(g6); qb = q5 & q6;
  % sample files with no QC'd run within the bead window (bead_reference falls back to the nearest run)
  fb = [NaN NaN];
  if isfile(fullfile(bp,'FCSfileinfo.mat'))
    F = load(fullfile(bp,'FCSfileinfo.mat')); fn = fieldnames(F); Fi = F.(fn{1});
    t = Fi.matdate_start(~contains(Fi.fcslist, {'bead','Bead'}) & isfinite(Fi.matdate_start)); bt = datenum(B.time);
    for k = 1:2, q = {q5, q6}; q = q{k}; if ~any(q), fb(k) = 1; continue, end
      d = min(abs(t - bt(q)'), [], 2); fb(k) = mean(d > cfg.bead_window_days); end
  end
  r = struct('cruise', string(extractAfter(D(i).name,'_')), 'n', height(B), 'q5', sum(q5), 'q6', sum(q6), ...
    'sd5', std(g05(q5)), 'sd6', std(g6(q6)), 'diff', median(g6(qb)-g05(qb)), 'sddiff', std(g6(qb)-g05(qb)), 'fb5', fb(1), 'fb6', fb(2), 'src', src, 'year', str2double(D(i).name(1:4)));
  rows = [rows; r];
  fprintf('%-8s %4d | %4d %4d | %6.3f %6.3f | %7.3f %6.3f | %6.2f %6.2f | %s\n', r.cruise, r.n, r.q5, r.q6, r.sd5, r.sd6, r.diff, r.sddiff, r.fb5, r.fb6, src);
end
T = struct2table(rows); save('gl3cmp.mat','T');
f = T.src=="FCB";
fprintf('\nFCB cruises (%d): runs %d, QC05 %d, QC6 %d\n', sum(f), sum(T.n(f)), sum(T.q5(f)), sum(T.q6(f)));
fprintf('median within-cruise SD of GL3 peak: 0.5 um %.3f, 6 um %.3f\n', median(T.sd5(f),'omitnan'), median(T.sd6(f),'omitnan'));
fprintf('6-0.5 GL3 between cruises: median %.3f, SD %.3f, range %.3f to %.3f; within-cruise SD median %.3f\n', median(T.diff(f),'omitnan'), std(T.diff(f),'omitnan'), min(T.diff(f)), max(T.diff(f)), median(T.sddiff(f),'omitnan'));
fprintf('sample files using a fallback run: 0.5 um %.3f, 6 um %.3f (mean over cruises)\n', mean(T.fb5(f),'omitnan'), mean(T.fb6(f),'omitnan'));
