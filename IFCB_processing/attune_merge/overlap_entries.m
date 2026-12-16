function E = overlap_entries(Dall)
% function E = overlap_entries(Dall)
% One entry per cruise and IFCB instrument from overlap_ratio output (the
% IFCB low-end sensitivity depends on each instrument's configuration, so the
% overlap is judged per instrument), sorted by IFCB number, then date.
% E(k): .cruise (folder name), .id, .date (yyyymmdd), .ifcb (number), .label,
% .S (the instrument's set from D.sets), .centers, .win_edges, .stale,
% .old_pipeline, .legacy_cut, .current_tag

E = struct('cruise', {}, 'id', {}, 'date', {}, 'ifcb', {}, 'label', {}, 'S', {}, ...
    'centers', {}, 'win_edges', {}, 'stale', {}, 'old_pipeline', {}, 'legacy_cut', {}, 'current_tag', {}, 'ifcb_label', {}, 'attune_label', {});
for k = 1:numel(Dall)
    D = Dall(k);
    nm = split(D.cruise, '_');
    for j = 2:numel(D.sets) % sets(1) is all instruments pooled
        S = D.sets(j);
        e.cruise = D.cruise; e.id = nm{end}; e.date = nm{1};
        e.ifcb = sscanf(S.name, 'IFCB%d');
        e.label = sprintf('IFCB%d %s %s', e.ifcb, e.id, e.date(1:6));
        e.S = S; e.centers = D.centers; e.win_edges = D.win_edges;
        e.stale = D.stale; e.old_pipeline = D.old_pipeline;
        e.legacy_cut = D.legacy_cut; e.current_tag = D.current_tag;
        e.ifcb_label = D.ifcb_label; e.attune_label = D.attune_label;
        E(end+1) = e; %#ok<AGROW>
    end
end
if isempty(E), return, end
[~, o] = sortrows([[E.ifcb]' str2double({E.date})']);
E = E(o);
end
