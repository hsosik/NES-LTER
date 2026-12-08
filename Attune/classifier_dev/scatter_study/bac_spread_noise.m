% Bacteria SSC spread corrected for measurement noise (Dec 2026 scatter study).
% Needs output/bac_scatter_survey.mat (bac_scatter_survey). Noise model and result:
% the bacteria section of scatter_study/PRO_HBAC_SCATTER_SUMMARY.md.
% Noise-corrected bacteria SSC spread. Noise in linear raw units at 260 V:
% var = (cv0^2 * I0) * I + se^2, photon term scaled from the 0.5 um bead
% (I0 = its 260 V SSC, cv0 = its whole spread, an upper bound) plus electronic se.
here = fileparts(fileparts(mfilename('fullpath'))); cd(here);
L = load('output/bac_scatter_survey.mat'); S = L.S; E = L.E;
I0 = 7800 * 10^(8.5*log10(260/220));  % 0.5 um bead at 260 V
fprintf('0.5 um bead at 260 V ~ %.0f raw\n', I0);
cases = {'electronic only (se 150)', 0, 150; 'photon bound + se 150', 0.034/0.4343, 150; 'photon bound + se 250', 0.045/0.4343, 250};
rng(3); rs = @(x) 1.4826*mad(x,1);
for c = 1:size(cases,1)
  cv0 = cases{c,2}; se = cases{c,3}; res = nan(height(S),4);
  for i = 1:height(S)
    x = E.SSCH(E.fileno == i & E.class == 9); x = x(x > 10); lx = log10(x); obs = rs(lx);
    % noise-only spread for particles all at the run median, and at the run 10th percentile
    for q = [50 10]
      I = prctile(x, q); y = I + sqrt(cv0^2*I0*I + se^2) * randn(2e4,1);
      if q == 50, nm = rs(log10(max(y,1))); else, n10 = rs(log10(max(y,1))); end
    end
    % deconvolve: true lognormal sd s such that simulated observed rsd matches
    mu = log10(median(x)); f = @(s) simobs(mu, s, cv0, I0, se, rs) - obs;
    if f(0) >= 0, s = 0; else, s = fzero(f, [0 1]); end
    res(i,:) = [obs nm n10 s];
  end
  fprintf('%-26s observed %.2f | noise alone at median %.3f (max %.3f), at p10 %.3f (max %.3f) | corrected spread %.2f (range %.2f-%.2f), real share of variance %.0f%%\n', cases{c,1}, ...
    median(res(:,1)), median(res(:,2)), max(res(:,2)), median(res(:,3)), max(res(:,3)), median(res(:,4)), min(res(:,4)), max(res(:,4)), 100*median(res(:,4).^2./res(:,1).^2));
end
function o = simobs(mu, s, cv0, I0, se, rs)
rng(5); t = 10.^(mu + s*randn(2e4,1)); y = t + sqrt(cv0^2*I0*t + se^2) .* randn(2e4,1);
y = y(y > 100);  % SSC trigger
o = rs(log10(y));
end
