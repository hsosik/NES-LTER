function [ratio, flag] = detritus_burst(t, conc, setting, opt)
% function [ratio, flag] = detritus_burst(t, conc, setting, Name=Value, ...)
% Detritus bursts in underway files: unassigned events (class 0) per ml far above
% those of the neighbouring files.
%
% In a burst (e.g. EN727 25Jan2025(5) Sample(27): 12,107 unassigned events where
% its neighbours have 1,500-3,500) the cloud of small, dim, chl-triggered particles
% grows until its upper tail reaches the small Euks, and no event-level signal
% separates the two (FSC relative to SSC comes closest; Dec 2026). So Euk counts in
% these files can be too high, and the file is flagged instead. Over 23 underway
% cruises, 252 of ~27,000 files had ratio >= 3; their Euk counts were > 15% above
% the neighbours' in 27% of them (8% of files with ratio < 1.5).
%
% t        file start times (datetime or datenum)
% conc     unassigned events per ml
% setting  run setting (e.g. pro_measured): files are compared only with files of
%          the same setting (NaN matches NaN)
% Neighbours as in the class review (review_viewer_template.html): up to Half files
% on each side with the same setting, within Hours, excluding the file; files with
% fewer than MinNeighbours get ratio NaN and flag 0.
% ratio    (conc + 1/ml) / (neighbours' median + 1/ml)
% flag     ratio >= RatioMin
arguments
    t
    conc double
    setting double = zeros(size(conc))
    opt.RatioMin (1,1) double = 3
    opt.Half (1,1) double = 10
    opt.Hours (1,1) double = 6
    opt.MinNeighbours (1,1) double = 4
end
if isdatetime(t), t = datenum(t); end
t = t(:); conc = conc(:); setting = setting(:);
n = numel(t); ratio = NaN(n, 1);
[ts, o] = sort(t); c = conc(o); s = setting(o); lim = opt.Hours / 24;
same = @(a, b) a == b | (isnan(a) & isnan(b));
r = NaN(n, 1);
for i = 1:n
    nb = [];
    for j = i-1:-1:1
        if numel(nb) >= opt.Half || abs(ts(j) - ts(i)) > lim, break; end
        if same(s(j), s(i)) && isfinite(c(j)), nb(end+1) = j; end %#ok<AGROW>
    end
    n1 = numel(nb);
    for j = i+1:n
        if numel(nb) >= n1 + opt.Half || abs(ts(j) - ts(i)) > lim, break; end
        if same(s(j), s(i)) && isfinite(c(j)), nb(end+1) = j; end %#ok<AGROW>
    end
    if numel(nb) >= opt.MinNeighbours && isfinite(c(i))
        r(i) = (c(i) + 1) / (median(c(nb)) + 1);
    end
end
ratio(o) = r;
flag = double(ratio >= opt.RatioMin);
end
