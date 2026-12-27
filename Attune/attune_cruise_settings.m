function s = attune_cruise_settings(cruise, root)
% function s = attune_cruise_settings(cruise, root)
% Per-cruise processing settings for process_cruise: folder names, underway
% source and extra exclusion patterns from attune_cruise_settings.csv, with
% the optical configuration (OD2 placement, FCB beads or not, filter layout,
% channel map) from classifier_dev/attune_config.
%
% cruise - cruise name, e.g. 'EN727' (case-insensitive)
% root   - optional, folder that holds the <yyyymmdd>_<CRUISE> cruise folders
%          (default nas_drive('root'): <share the NAS drive letter is mapped
%          to>\Attune\cruise_data\, e.g. \\sosiknas2\Lab_data\Attune\cruise_data\)
%
% s.cruise, s.folder, s.basepath
% s.underway   - underway source: blank in the csv means the NES-LTER API
% s.exclude    - cellstr; FCS files whose names contain any of these are not
%                classified (defaults plus the csv's exclude_extra, ';'-separated)
% s.notes      - csv notes (printed by process_cruise)
% Preserved (discrete) samples, process_cruise(..., Sample="preserved"):
% s.preserved_path    - <basepath>\preserved
% s.exclude_preserved - cellstr of FCS name patterns not processed (defaults plus
%                       the csv's exclude_extra_preserved)
% s.bottle_format     - reader for the CTD bottle data: 'api' (default, NES-LTER API),
%                       'exports', 'tn368', 'hb1907', 'ar43' (see preserved_bottles)
% s.bottle_source     - bottle file or URL (default: NES-LTER API ctd/bottles)
% s.elog_source       - event log file or URL, for underway discretes (default: API events)
% s.preserved_runtype - run type for preserved files whose names carry none ('CHL',
%                       'PE', 'pro', 'hbac'; AR29: transect names only), else ''
% s.preserved_bead_runs - cellstr of bead run FCS files (csv: ';'-separated, paths under
%                       the NAS share) used as this cruise's preserved bead runs in place
%                       of the lab bead table, for any run day (AR29, Mar 2019: before
%                       the lab bead checks), else {}
% Live cast samples, process_cruise(..., Sample="discrete_live"):
% s.discrete_live_path    - <basepath>\discrete_live
% s.exclude_discrete_live - s.exclude without the patterns cast-sample names carry
%                           ('discrete', 'Cast', 'cast'), plus dock and MilliQ tests
% s.config     - attune_config(cruise)
%
% To add a cruise: add a row to attune_cruise_settings.csv; check that
% attune_config handles its OD2 placement and FCB beads.
%
% Nov 2026, processing wrapper redesign

if nargin < 2 || isempty(root)
    root = nas_drive('root'); % the share the NAS drive letter (default Z) is mapped to
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'classifier_dev'))

opts = detectImportOptions(fullfile(here, 'attune_cruise_settings.csv'), 'TextType', 'string', 'Delimiter', ',');
opts = setvartype(opts, 'string');
T = readtable(fullfile(here, 'attune_cruise_settings.csv'), opts);
T = fillmissing(T, 'constant', "");

cruise = upper(string(cruise));
i = find(upper(T.cruise) == cruise, 1);
s.cruise = char(cruise);
if isempty(i)
    % not in the table yet: find the folder by name
    d = dir(fullfile(root, ['*_' char(cruise)]));
    d = d([d.isdir]);
    if numel(d) ~= 1
        error('attune_cruise_settings:folder', 'no unique cruise folder %s*_%s; add a row to attune_cruise_settings.csv', root, cruise)
    end
    warning('attune_cruise_settings:notInTable', '%s is not in attune_cruise_settings.csv; using defaults', cruise)
    s.folder = d.name;
    row = struct('underway_source', "", 'exclude_extra', "", 'notes', "", 'bottle_format', "", ...
        'bottle_source', "", 'elog_source', "", 'exclude_extra_preserved', "", ...
        'preserved_runtype', "", 'preserved_bead_runs', "");
else
    s.folder = char(T.folder(i));
    row = table2struct(T(i, :));
end
s.basepath = fullfile(root, s.folder);
if ~exist(s.basepath, 'dir')
    error('attune_cruise_settings:folder', 'cruise folder not found: %s', s.basepath)
end

if strlength(row.underway_source) > 0
    s.underway = on_nas(row.underway_source);
else
    s.underway = ['https://nes-lter-api.whoi.edu/api/underway/' lower(char(cruise)) '.csv'];
end

s.exclude = {'fcb_bead' 'FCB_bead' 'bead' 'Bead' 'Cast' 'cast' '(lab test)' 'Dockwater' 'discrete' ...
    'Rinses' 'Filter config' 'Cultures' 'test'};
if strlength(row.exclude_extra) > 0
    s.exclude = [s.exclude cellstr(strtrim(split(row.exclude_extra, ';')))'];
end
s.notes = char(row.notes);

s.preserved_path = fullfile(s.basepath, 'preserved');
s.discrete_live_path = fullfile(s.basepath, 'discrete_live');
s.exclude_discrete_live = [setdiff(s.exclude, {'discrete' 'Cast' 'cast'}, 'stable') {'dockwater' 'miliQ' 'milliQ' 'MilliQ'}];
s.exclude_preserved = {'Rinses' 'skip' 'xxx' 'qwater' 'badlystained' ...
    'bubble' 'software_problem' 'rinse_before' 'maybe' ... % runs flagged bad in their names (user call 23 Dec 2026)
    '_stained'}; % stained phyto runs: the stain puts GL2 on one diagonal with chl, junk swamps the cells
    %(TN368 preserved(4) pro C59N12_stained, the only one; the bottle's unstained CHL and Pro runs are counted; user call 27 Dec 2026)
if isfield(row, 'exclude_extra_preserved') && strlength(row.exclude_extra_preserved) > 0
    s.exclude_preserved = [s.exclude_preserved cellstr(strtrim(split(row.exclude_extra_preserved, ';')))'];
end
api = 'https://nes-lter-api.whoi.edu/api/';
s.bottle_format = 'api'; s.bottle_source = [api 'ctd/bottles/' lower(char(cruise)) '.csv'];
s.elog_source = [api 'events/' lower(char(cruise)) '.csv'];
if isfield(row, 'bottle_format') && strlength(row.bottle_format) > 0, s.bottle_format = char(row.bottle_format); end
if isfield(row, 'bottle_source') && strlength(row.bottle_source) > 0, s.bottle_source = on_nas(row.bottle_source); end
if isfield(row, 'elog_source') && strlength(row.elog_source) > 0, s.elog_source = on_nas(row.elog_source); end
s.preserved_runtype = '';
if isfield(row, 'preserved_runtype') && strlength(row.preserved_runtype) > 0, s.preserved_runtype = char(row.preserved_runtype); end
s.preserved_bead_runs = {};
if isfield(row, 'preserved_bead_runs') && strlength(row.preserved_bead_runs) > 0
    f = cellstr(strtrim(split(row.preserved_bead_runs, ';')))';
    s.preserved_bead_runs = cellfun(@(x) fullfile(nas_drive('share'), x), f, 'UniformOutput', false);
end
s.config = attune_config(s.cruise);
end


function f = on_nas(f)
% NAS paths in the csv (\\sosiknas1\Lab_data\...) on the share in use now
% (nas_drive('unc')); the path as written when the file is not there
f = char(f);
g = nas_drive('unc', f);
if ~strcmp(g, f) && (isfile(g) || isfolder(g)), f = g; end
end
