function T = preserved_fileinfo(T, cruise)
% function T = preserved_fileinfo(T, cruise)
% Add the preserved-sample columns to an FCSfileinfo table (FCS_DateTimeList
% on <cruise>\preserved\FCS), from the file names:
%   sample_label  last name token without the repeat suffix, e.g. 'C01N05',
%                 'C01N05A', 'Ex12345' (underway discretes), 'B01'
%   cast, niskin  from _CxxNyy (or _xxNyy); 0 when the name has none (underway
%                 or other discretes, matched to the event log by preserved_metadata)
%   repeat        n from a '(n)' right after the sample label (a rerun of the same
%                 sample and run type), 0 when none
%   runtype       'CHL' (phyto_CHL_SSC, and phyto runs triggered on chl OR PE), 'PE' (phyto_PE_SSC),
%                 'pro' (phyto_CHL_SSC_pro), 'hbac' (hbac_SYBR_SSC), or 'other'
%   sizefrac      'total', 'less5', 'less20' when in the name (DY131), else ''
%   pro_measured  1 for pro and hbac runs (SYBR-stained Pro are class 7), else 0.
%                 Replaces the voltage rule (attune_pro_measured), which gives 0
%                 for hbac runs (AND_SSC + AND_BL1) although they count Pro.
%                 The rule's value is kept as pro_measured_trigger.
%   label_fix     with cruise given: tube labels that do not match the bottle
%                 sampled get the bottle's cast and niskin (preserved_label_fixes);
%                 e.g. "C05N01 -> C06N01", else ""
%
% Nov 2026, process_cruise preserved mode

n = height(T);
name = string(T.fcslist);
stem = regexprep(name, '\.fcs$', '', 'ignorecase');

rep = regexp(stem, '\((\d+)\)$', 'tokens', 'once');
T.repeat = zeros(n, 1);
has = ~cellfun(@isempty, rep);
T.repeat(has) = cellfun(@(x) str2double(x{1}), rep(has));
stem = regexprep(stem, '\(\d+\)$', '');
lab = strings(n, 1);
for i = 1:n
    t = split(stem(i), '_'); lab(i) = t(end);
end
% the CxxNyy token can be followed by more text (EN657 ..._C12N18_medium)
% or by a repeat '(n)' (TN368 ..._C15N24(1)_C16maybe); niskins can have 3 digits (C09N011)
cnt = regexp(stem, '(?<=_)C?\d{1,3}N\d{1,3}[A-Za-z]?(?=_|$|\()', 'match', 'once');
hascn = strlength(string(cnt)) > 0;
% a label run into a note (TN368 software_problemC107N12, AR61B C11N16use): C required
cnt2 = regexp(stem, '(?<=[_a-z])C\d{1,3}N\d{1,3}(?=[a-z]*(_|$|\())', 'match', 'once');
h1 = ~hascn & strlength(string(cnt2)) > 0;
cnt(h1) = cnt2(h1); hascn = hascn | h1;
lab(hascn) = string(cnt(hascn));
% repeat right after a mid-name label (C15N24(1)_C16maybe)
for i = find(hascn & T.repeat == 0)'
    r = regexp(stem(i), [char(lab(i)) '\((\d+)\)'], 'tokens', 'once');
    if ~isempty(r), T.repeat(i) = str2double(r{1}); end
end
T.sample_label = cellstr(lab);

% AR29 (Mar 2019) names end _C10_N11 (<project>_C10_C10_N11): label C10N11
cn2 = regexp(stem, '(?<=_)C(\d{1,3})_N(\d{1,2})$', 'tokens', 'once');
h2 = ~hascn & ~cellfun(@isempty, cn2);
lab(h2) = string(cellfun(@(x) sprintf('C%sN%s', x{1}, x{2}), cn2(h2), 'UniformOutput', false));
T.sample_label = cellstr(lab);
cn = regexp(lab, '^C?(\d{1,3})N(\d{1,3})[A-Za-z]?$', 'tokens', 'once');
T.cast = zeros(n, 1); T.niskin = zeros(n, 1);
ok = ~cellfun(@isempty, cn);
T.cast(ok) = cellfun(@(x) str2double(x{1}), cn(ok));
T.niskin(ok) = cellfun(@(x) str2double(x{2}), cn(ok));
if nargin > 1 && ~isempty(cruise), T = preserved_label_fixes(T, cruise); end

rt = repmat("other", n, 1);
rt(contains(name, "phyto_CHL", 'IgnoreCase', true)) = "CHL";
rt(contains(name, "phyto_PE", 'IgnoreCase', true)) = "PE";
rt(contains(name, "phyto_CHL_SSC_pro", 'IgnoreCase', true)) = "pro";
% phyto runs triggered on chl OR PE (EN655, TN368 C128 'phyto_PE_CHL', trigger OR_BL3 + OR_GL2) hold
% every chl-triggered event of a CHL run: classified and tabled as CHL runs (Pro assigned; as PE
% runs no Pro, and their Pro became Euk; user review 30 Dec 2026)
if all(ismember({'trigger1_parameter' 'trigger2_parameter'}, T.Properties.VariableNames))
    orchl = startsWith(string(T.trigger1_parameter), "OR") & any([string(T.trigger1_parameter) string(T.trigger2_parameter)] == "OR_BL3", 2);
    rt(orchl & contains(name, "phyto", 'IgnoreCase', true) & rt == "PE") = "CHL";
end
rt(contains(name, "hbac", 'IgnoreCase', true)) = "hbac";
% names without a run type: the cruise's preserved_runtype (attune_cruise_settings; AR29 CHL)
if nargin > 1 && ~isempty(cruise) && any(rt == "other")
    s = attune_cruise_settings(cruise);
    if ~isempty(s.preserved_runtype), rt(rt == "other") = string(s.preserved_runtype); end
end
T.runtype = cellstr(rt);

sf = strings(n, 1);
for f = ["total" "less5" "less20"]
    sf(contains(name, f, 'IgnoreCase', true)) = f;
end
T.sizefrac = cellstr(sf);

if ismember('pro_measured', T.Properties.VariableNames)
    T.pro_measured_trigger = T.pro_measured;
end
T.pro_measured = double(ismember(rt, ["pro" "hbac"]));
T = movevars(T, {'sample_label' 'cast' 'niskin' 'repeat' 'runtype' 'sizefrac'}, 'After', 'fcslist');
end
