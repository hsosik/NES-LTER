function T = discrete_live_fileinfo(T)
% function T = discrete_live_fileinfo(T)
% Add the cast-sample columns to an FCSfileinfo table of live cast samples
% (FCS_DateTimeList on <cruise>\discrete_live\FCS): sample_label, cast, niskin,
% repeat, runtype and sizefrac parsed from the names as for preserved samples
% (preserved_fileinfo; no tube-label fixes, these were not stored tubes).
% pro_measured stays the voltage rule (attune_pro_measured), as for underway runs:
% these samples were run live with the cruise's settings, not the lab's.
%
% Dec 2026, process_cruise discrete_live mode
pm = [];
if ismember('pro_measured', T.Properties.VariableNames), pm = T.pro_measured; end
T = preserved_fileinfo(T);
if ~isempty(pm), T.pro_measured = pm; end
if ismember('pro_measured_trigger', T.Properties.VariableNames)
    T = removevars(T, 'pro_measured_trigger');
end
end
