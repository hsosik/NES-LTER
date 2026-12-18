function T = preserved_label_fixes(T, cruise, lookup)
% function T = preserved_label_fixes(T, cruise, lookup)
% Correct the cast and niskin of preserved samples whose tube label does not
% match the bottle that was sampled. The fixes come from the manual sample-log
% review (Emily Peacock, Dec 2023; Compare_attune_files_to_samplelog_EP_edit_manual.csv),
% kept as label_lookup_table_Attune_cruise.csv: e.g. AR61B files labelled cast 5
% are cast 6, EN644 "C19" is cast 17 (there was no cast 19), TN368 C09N23 did not
% fire and is N22.
%
% T      - table with sample_label, cast, niskin (FCSfileinfo after
%          preserved_fileinfo, the metadata table, or the per-file list of
%          preserved_table)
% cruise - cruise name, e.g. 'AR61B'
% lookup - optional path of the lookup csv (default: in the cruise_data root,
%          nas_drive('root'))
%
% The match is on the cast and niskin read from sample_label (the file name),
% so applying it twice changes nothing. Only rows with flag 3 and a new cast and
% niskin are used: the last row of the csv (EN668 C21N16 / files C020N16) has
% no flag and is not a relabel. Adds label_fix: "" or e.g. "C05N01 -> C06N01".
%
% Dec 2026, preserved processing

if nargin < 3 || isempty(lookup)
    if ~exist('nas_drive', 'file'), addpath(fileparts(fileparts(mfilename('fullpath')))), end % Attune
    lookup = fullfile(char(nas_drive('root')), 'label_lookup_table_Attune_cruise.csv');
end
n = height(T);
if ~ismember('label_fix', T.Properties.VariableNames), T.label_fix = strings(n, 1); end
if n == 0, return, end
F = fix_table(lookup, cruise);
if isempty(F), return, end

lab = string(T.sample_label);
cn = regexp(lab, '^C?(\d{1,3})N(\d{1,2})[A-Za-z]?$', 'tokens', 'once');
if ~iscell(cn), cn = {cn}; end
for i = 1:n
    if isempty(cn{i}), continue, end
    c = str2double(cn{i}{1}); k = str2double(cn{i}{2});
    j = find(F.cast == c & F.niskin == k, 1);
    if isempty(j), continue, end
    T.cast(i) = F.new_cast(j); T.niskin(i) = F.new_niskin(j);
    T.label_fix(i) = sprintf('C%02dN%02d -> C%02dN%02d', c, k, F.new_cast(j), F.new_niskin(j));
end
end


function F = fix_table(lookup, cruise)
persistent cache path
if isempty(cache) || ~strcmp(path, lookup)
    if ~isfile(lookup)
        warning('preserved_label_fixes:missing', 'no label lookup table (%s); no relabels applied', lookup)
        cache = table; path = lookup;
    else
        cache = readtable(lookup, 'TextType', 'string', 'Delimiter', ',');
        path = lookup;
    end
end
F = cache;
if isempty(F), return, end
keep = upper(strtrim(F.cruisename)) == upper(string(cruise)) & F.flag == 3 & ~isnan(F.new_cast) & ~isnan(F.new_niskin);
F = F(keep, {'cast' 'niskin' 'new_cast' 'new_niskin'});
end
