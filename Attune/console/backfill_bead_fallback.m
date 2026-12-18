function T = backfill_bead_fallback(cruises, dryrun)
% function T = backfill_bead_fallback(cruises, dryrun)
% Adds bead_fallback_days to preserved class_log.mat files made before process_cruise
% recorded it (Dec 2026): per file, the days to the furthest lab bead run its bead
% reference used (class_meta.bead_fallback_days, per channel; 0 = same day). The
% cruise console's "bead fallback" note reads that column. Cruises whose output
% folder holds a live process_cruise lock are skipped; class_logs that already have
% the column are left alone.
%
% cruises  names (default: every cruise in attune_cruise_settings.csv)
% dryrun   true: report only, nothing written (default false)
% T        table: cruise, n_files, n_fallback, max_days, note
%
% Dec 2026, cruise console

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here))
if nargin < 2, dryrun = false; end
if nargin < 1 || isempty(cruises)
    C = readtable(fullfile(fileparts(here), 'attune_cruise_settings.csv'), 'TextType', 'string', 'Delimiter', ',');
    cruises = C.cruise(C.cruise ~= "");
end
cruises = string(cruises);
T = table('Size', [0 5], 'VariableTypes', {'string' 'double' 'double' 'double' 'string'}, ...
    'VariableNames', {'cruise' 'n_files' 'n_fallback' 'max_days' 'note'});
for c = cruises(:)'
    try
        s = attune_cruise_settings(c);
    catch ME
        T(end+1, :) = {c, NaN, NaN, NaN, "settings: " + ME.message}; %#ok<AGROW>
        continue
    end
    op = fullfile(s.preserved_path, 'bead_calibrated');
    lf = fullfile(op, 'class_log.mat');
    if ~isfile(lf), continue, end
    o = load(lf, 'L'); L = o.L;
    if ismember('bead_fallback_days', L.Properties.VariableNames)
        T(end+1, :) = {c, height(L), sum(L.bead_fallback_days > 0), max([0; L.bead_fallback_days]), "already has the column"}; %#ok<AGROW>
        continue
    end
    K = run_lock('check', op);
    if K.exists && K.alive
        T(end+1, :) = {c, height(L), NaN, NaN, "skipped: " + K.message}; %#ok<AGROW>
        continue
    end
    fb = nan(height(L), 1);
    for k = 1:height(L)
        cf = fullfile(op, 'class', regexprep(char(L.file(k)), '\.fcs$', '.mat'));
        if ~isfile(cf), continue, end
        try
            m = load(cf, 'class_meta');
            if isfield(m.class_meta, 'bead_fallback_days') && isstruct(m.class_meta.bead_fallback_days)
                v = struct2cell(m.class_meta.bead_fallback_days); v = [v{:}];
                fb(k) = 0; if ~isempty(v), fb(k) = max(v); end
            end
        catch
        end
    end
    L.bead_fallback_days = fb;
    nfb = sum(fb > 0); mx = max([0; fb(fb > 0)]);
    if ~dryrun
        K = run_lock('check', op); % a run may have started meanwhile
        if K.exists && K.alive
            T(end+1, :) = {c, height(L), nfb, mx, "not written: " + K.message}; %#ok<AGROW>
            continue
        end
        save(lf, 'L')
    end
    T(end+1, :) = {c, height(L), nfb, mx, iif(dryrun, "dry run", "written")}; %#ok<AGROW>
end
end


function v = iif(c, a, b)
if c, v = a; else, v = b; end
end
