function idx = dashboard_index(root, publish)
% function idx = dashboard_index(root, publish)
% Rebuild the results dashboard's cruise index <root>\dashboard\cruises.json from the
% exports in place (<cruise>\bead_calibrated\dashboard\meta.json and
% <cruise>\preserved\bead_calibrated\dashboard\meta.json), and copy the page
% (index.html, dashboard.js, dashboard.css from this folder) there unless publish is
% false. Paths in the index are relative to <root>, so the page works when <root> is
% served, e.g. python -m http.server 8770 --directory <root>, then
% http://localhost:8770/dashboard/
%
% Dec 2026, results dashboard

if nargin < 1 || isempty(root) || root == ""
    addpath(fileparts(fileparts(mfilename('fullpath')))) % Attune: nas_drive
    root = string(nas_drive('root')); % the share the NAS drive letter is mapped to
end
if nargin < 2, publish = true; end
root = char(root);
d = dir(root); d = d([d.isdir] & ~startsWith({d.name}, '.'));
idx = struct('cruise', {}, 'folder', {}, 'sample', {}, 'path', {}, 'exported', {}, 'n_samples', {}, 'start', {}, 'stop', {});
for k = 1:numel(d)
    for s = ["underway" "preserved"]
        if s == "underway", rel = fullfile(d(k).name, 'bead_calibrated', 'dashboard'); else, rel = fullfile(d(k).name, 'preserved', 'bead_calibrated', 'dashboard'); end
        mf = fullfile(root, rel, 'meta.json');
        if ~exist(mf, 'file'), continue, end
        m = jsondecode(fileread(mf));
        if m.n_samples == 0, continue, end
        idx(end+1) = struct('cruise', m.cruise, 'folder', d(k).name, 'sample', s, 'path', strrep(rel, '\', '/'), ...
            'exported', m.exported, 'n_samples', m.n_samples, 'start', d(k).name(1:8), 'stop', ''); %#ok<AGROW>
    end
end
out = fullfile(root, 'dashboard');
if ~exist(out, 'dir'), mkdir(out); end
fid = fopen(fullfile(out, 'cruises.json'), 'w', 'n', 'UTF-8');
fwrite(fid, jsonencode(struct('built', char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), 'exports', idx), 'PrettyPrint', true), 'char');
fclose(fid);
if publish
    here = fileparts(mfilename('fullpath'));
    for f = ["dashboard.js" "dashboard.css"]
        if exist(fullfile(here, f), 'file'), copyfile(fullfile(here, f), fullfile(out, f)); end
    end
    % index.html asks for the script and style with ?v=<their latest change>, so a
    % browser fetches them again after they change instead of using a cached copy
    L = [dir(fullfile(here, 'dashboard.js')); dir(fullfile(here, 'dashboard.css'))];
    v = char(datetime(max([L.datenum]), 'ConvertFrom', 'datenum', 'Format', 'yyyyMMddHHmmss'));
    html = fileread(fullfile(here, 'index.html'));
    html = strrep(html, 'href="dashboard.css"', ['href="dashboard.css?v=' v '"']);
    html = strrep(html, 'src="dashboard.js"', ['src="dashboard.js?v=' v '"']);
    fid = fopen(fullfile(out, 'index.html'), 'w', 'n', 'UTF-8'); fwrite(fid, unicode2native(html, 'UTF-8')); fclose(fid);
end
fprintf('dashboard_index: %d exports -> %s\n', numel(idx), fullfile(out, 'cruises.json'));
end
