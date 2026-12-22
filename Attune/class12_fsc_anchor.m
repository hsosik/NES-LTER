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
% Anchors from 40 evenly spaced regular runs per cruise: EN608-AR34B from the Dec 2026
% cross-cruise scan (existing class files); RB1904 and TN368 from v2 2026-12-17b run on
% the files (AR34B the same way: -0.11, within 0.02 of the scan's -0.13; per-file IQR
% 0.05-0.13). SR1812, AR32, AL and HB1907 have preserved samples only (no class 12)

% 21 Dec 2026: recomputed for the refit FSC-H quadratic (volume_file; 1.0036 x^2 - 0.0663 x
% + 0.3825): EN608-AR34B rerun on the saved scan data, RB1904 and TN368 shifted by the
% curve change over their Euks' FSC (-0.004; event data not saved). Each moved by -0.004.
A = struct('EN608', -0.253, 'AR28B', -0.249, 'AR29', -0.216, 'EN617', -0.307, 'AR31A', -0.151, 'EN627', -0.038, 'AR34B', -0.130, ...
    'RB1904', -0.129, 'TN368', -0.162);
d = 0; flag = 0; note = "class 12 volume: FSC-H culture calibration (July 2026), no FSC shift";
if nargin > 1 && ~isempty(first_time) && first_time >= datetime(2019, 8, 19)
    return
end
cruise = char(cruise);
if isfield(A, cruise)
    d = A.(cruise); flag = 1;
    note = sprintf('class 12 volume: FSC-H culture calibration (July 2026) with the %s FSC anchor %+.3f log10 (pre-Aug 2019; higher size uncertainty)', cruise, d);
else
    v = struct2array(A); d = median(v); flag = 2;
    note = sprintf('class 12 volume: FSC-H culture calibration (July 2026); no FSC anchor for %s, median of the pre-Aug 2019 anchors %+.3f log10 (higher size uncertainty)', cruise, d);
end
end
