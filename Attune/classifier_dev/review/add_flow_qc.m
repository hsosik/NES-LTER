function q = add_flow_qc(q, fcsdat, fcshdr)
% function q = add_flow_qc(q, fcsdat, fcshdr)
% Adds the file's flow QC (flow_qc: as FCSfileinfo QC_flowrates, QC_dataintegrity,
% QC_flag) to a review QC struct:
%   q.flow_AH_median, q.flow_AH_std  SSC-A/SSC-H median and std (QC limits 1.5, 2)
%   q.flow_time_back                 1 when event times run backwards, else 0
%   q.flow_qc_flag                   1 good, 0 failed (NaN without events)
%
% Dec 2026, classification review

f = flow_qc(fcsdat, fcshdr);
q.flow_AH_median = f.AH_median;
q.flow_AH_std = f.AH_std;
q.flow_time_back = double(f.dataintegrity < 0); if isnan(f.dataintegrity), q.flow_time_back = NaN; end
q.flow_qc_flag = f.flag; if isempty(fcsdat), q.flow_qc_flag = NaN; end
end
