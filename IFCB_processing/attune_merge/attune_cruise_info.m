function info = attune_cruise_info(cruise, cfg)
% function info = attune_cruise_info(cruise, cfg)
% Attune folders for a cruise given as 'EN727' or '20250124_EN727'.
% info.name (folder name), info.id (cruise ID), info.table_dir (folder with
% AttuneTable.mat), info.class_dir.

d = dir(fullfile(cfg.attune_root, ['*' cruise]));
d = d([d.isdir]);
d = d(endsWith({d.name}, ['_' cruise]) | strcmp({d.name}, cruise));
if numel(d) > 1 % prefer the dated cruise folder (e.g. 20221117_AR70B over AR70B)
    d = d(~cellfun(@isempty, regexp({d.name}, ['^\d{8}_' cruise '$'])));
end
if numel(d) ~= 1
    error('attune_cruise_info: %d Attune folders match %s', numel(d), cruise);
end
info.name = d.name;
parts = split(d.name, '_');
info.id = parts{end};
sub = cfg.attune_subdir_default;
if ismember(info.id, cfg.attune_ifcb_calibrated) || ...
        ~isfile(fullfile(cfg.attune_root, d.name, sub, 'AttuneTable.mat'))
    sub = 'ifcb_calibrated';
end
info.table_dir = fullfile(cfg.attune_root, d.name, sub);
info.class_dir = fullfile(info.table_dir, 'class');
info.project = cfg.ifcb_project_default;
k = find(strcmp(cfg.ifcb_project.cruise, info.id), 1);
if ~isempty(k), info.project = cfg.ifcb_project.project{k}; end
end
