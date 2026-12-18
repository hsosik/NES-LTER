function [d, flag, note] = class12_fsc_anchor(cruise, first_time)
% function [d, flag, note] = class12_fsc_anchor(cruise, first_time)
% FSC shift for class 12 volumes (volume_file class12_volume). The FSC-H culture
% calibration (classifier_dev/pt_transfer/fsc_sizecal_2026.m, July 2026 cultures) is
% for the Aug 2019 optical layout. Before Aug 2019 the bead-relative FSC of the same
% cells reads higher by a per-cruise offset (the 2019 FSC-H culture fit, tried first,
% sized ordinary Euks 1.4-1.9x too large), so FSC is shifted by d (log10) per cruise:
% d makes the median FSC volume of the cruise's ordinary 4-8 um no-PE Euks (dS < 0.5,
% FSC > 0.5) equal their SSC volume (user call 17 Dec 2026; CALIBRATION_SUMMARY.md
% section 8). Per-file d varies little (IQR 0.05-0.12).
%
% d     log10 FSC shift added to FSC (1 um bead units) before the calibration
% flag  0 no shift needed (Aug 2019 on), 1 per-cruise anchor, 2 no anchor for this
%       pre-2019 cruise: median of the anchored cruises (higher uncertainty still)
% note  text for the class file's vol_notes
%
% Anchors from 40 evenly spaced regular runs per cruise (Dec 2026 cross-cruise scan).
% Pre-2019 cruises without one yet: SR1812, AR32, AL, RB1904, TN368, HB1907

A = struct('EN608', -0.25, 'AR28B', -0.25, 'AR29', -0.21, 'EN617', -0.30, 'AR31A', -0.15, 'EN627', -0.03, 'AR34B', -0.13);
d = 0; flag = 0; note = "class 12 volume: FSC-H culture calibration (July 2026), no FSC shift";
if nargin > 1 && ~isempty(first_time) && first_time >= datetime(2019, 8, 19)
    return
end
cruise = char(cruise);
if isfield(A, cruise)
    d = A.(cruise); flag = 1;
    note = sprintf('class 12 volume: FSC-H culture calibration (July 2026) with the %s FSC anchor %+.2f log10 (pre-Aug 2019; higher size uncertainty)', cruise, d);
else
    v = struct2array(A); d = median(v); flag = 2;
    note = sprintf('class 12 volume: FSC-H culture calibration (July 2026); no FSC anchor for %s, median of the pre-Aug 2019 anchors %+.2f log10 (higher size uncertainty)', cruise, d);
end
end
