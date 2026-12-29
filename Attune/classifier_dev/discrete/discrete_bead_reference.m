function ref = discrete_bead_reference(lab, t, cfg)
% function ref = discrete_bead_reference(lab, t, cfg)
% Bead reference for a preserved (discrete) run made in the lab at time t
% (datenum): bead_reference on the lab bead runs from the same day only.
% A channel whose bead population failed QC in every same-day run takes that
% population from the nearest lab run (any day) where it passed, and is
% flagged. (Populations that passed on failed days sit within ~0.03 log10 of
% the nearest good run; compare_failed_bead_days, Nov 2026.)
%
% A day with no lab bead run at all uses the runs of the nearest day within
% cfg.preserved_bead_day_window days (default 1; AR77 19 Mar 2025: the 18 Mar
% runs, same voltages, PT tests of 18 and 19 Mar within 0.01 log), and every
% channel is flagged with that day offset.
%
% lab - lab bead table (lab_beadstat.mat)
% ref - as bead_reference, plus
%       ref.fallback.(ch)  - 0 when from same-day runs, else days to the run used
%       ref.any_fallback   - true if any channel used a fallback
%       ref.fallback_days  - whole days to the bead day used (0 = same day)
%       Empty ([]) when there is no lab bead run that day or within the
%       window: the run is not normalized (skip it).
%
% Nov 2026, discrete-sample classifier development; day fallback Dec 2026

lday = floor(datenum(lab.time));
[same, dday] = bead_day(lday, datenum(lab.time), t, day_window(cfg));
if ~any(same), ref = []; return, end
w = warning('off', 'bead_reference:noQC');
ref = bead_reference(lab(same, :), t, cfg);
P = {'05' '1' '6'};
ref.any_fallback = dday > 0;
ref.fallback_days = dday;
for c = cfg.chans
    ch = c{1};
    ref.fallback.(ch) = dday;
    if ref.ntimes.(ch) > 0, continue, end
    p = P{cfg.bead_pop.(ch)};
    good = find(lab.(['QC' p]) & lab.(['peak' p]).([ch '_H']) > 0 & lab.hv.(ch) > 0);
    if ismember('excluded', lab.Properties.VariableNames), good = good(~lab.excluded(good)); end
    if isempty(good), continue, end
    [d, j] = min(abs(datenum(lab.time(good)) - t));
    r = bead_reference(lab(good(j), :), t, cfg);
    ref.bead_log.(ch) = r.bead_log.(ch); ref.bead_hv.(ch) = r.bead_hv.(ch);
    ref.k.(ch) = r.k.(ch); ref.ntimes.(ch) = r.ntimes.(ch); ref.runs.(ch) = r.runs.(ch); ref.bead_pos.(ch) = r.bead_pos.(ch);
    ref.fallback.(ch) = max(d, dday);
    ref.any_fallback = true;
end
warning(w)
end


function n = day_window(cfg)
n = 1;
if isfield(cfg, 'preserved_bead_day_window'), n = cfg.preserved_bead_day_window; end
end


function [use, dday] = bead_day(lday, ltime, t, window)
% lab runs to use for a sample run at t: that day's, else those of the nearest
% day within window days (ties: the day whose runs are closest in time to t)
dday = 0;
use = lday == floor(t);
if any(use) || window < 1, return, end
dd = abs(lday - floor(t));
cand = dd >= 1 & dd <= window;
if ~any(cand), return, end
dmin = min(dd(cand));
c = find(cand & dd == dmin);
[~, j] = min(abs(ltime(c) - t));
use = lday == lday(c(j));
dday = dmin;
end
