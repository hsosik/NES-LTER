function f = flow_qc(fcsdat, fcshdr)
% function f = flow_qc(fcsdat, fcshdr)
% Per-file flow and data QC for one Attune FCS file (as FCSfileinfo QC_flowrates,
% QC_dataintegrity and QC_flag; FCS_DateTimeList and the review pages use this).
%   f.AH_median, f.AH_std  median and std of SSC-A/SSC-H for events with both > 200
%                          (pulse shape: area over height rises when flow slows or
%                          the stream is disturbed); NaN without SSC-A and SSC-H
%   f.dataintegrity        smallest step between successive event times
%                          (negative: event times run backwards)
%   f.flag                 1 (good) when AH_median < 1.5, AH_std < 2 and
%                          dataintegrity >= 0, else 0
%
% Heidi M. Sosik, WHOI (FCS_DateTimeList, 2021); own function Dec 2026

f = struct('AH_median', NaN, 'AH_std', NaN, 'dataintegrity', NaN, 'flag', NaN);
if isempty(fcsdat), return, end
pn = {fcshdr.par.name};
ia = find(strcmp(pn, 'SSC-A'), 1); ih = find(strcmp(pn, 'SSC-H'), 1);
if ~isempty(ia) && ~isempty(ih)
    t = fcsdat(:, ih) > 200 & fcsdat(:, ia) > 200;
    q = fcsdat(t, ia) ./ fcsdat(t, ih);
    f.AH_median = median(q); f.AH_std = std(q);
end
if size(fcsdat, 1) > 1, f.dataintegrity = min(diff(fcsdat(:, 1))); end
f.flag = double(f.AH_std < 2 && f.AH_median < 1.5 && f.dataintegrity >= 0);
end
