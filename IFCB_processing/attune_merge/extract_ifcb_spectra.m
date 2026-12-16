function I = extract_ifcb_spectra(cruises, cfg)
% function I = extract_ifcb_spectra(cruises, cfg)
% Layer A, IFCB side: for every IFCB sample of each cruise (all sample types;
% selection happens in match_samples), count, summed carbon (cellC, pg),
% biovolume (um^3) and surface area (um^2) per fine ESD bin for each group in
% the IFCB lists_group summary. Yearly summaries are loaded once for all
% cruises that need them; the years come from the cruise's Attune file dates.
%
% I{k}.meta (IFCB meta_data rows), I{k}.mdate, I{k}.groups,
% I{k}.count/carbon_pg/biovol_um3/sa_um2 (1 x ngroup cells of sparse
% [samples x fine bins]), I{k}.edges, I{k}.cruise, I{k}.provenance

if nargin < 2, cfg = merge_config; end
cruises = cellstr(cruises);
nk = numel(cruises);
info = cell(nk, 1); years = cell(nk, 1);
for k = 1:nk
    info{k} = attune_cruise_info(cruises{k}, cfg);
    T = load(fullfile(info{k}.table_dir, 'AttuneTable.mat'), 'AttuneTable');
    years{k} = unique(year([T.AttuneTable.StartDate; T.AttuneTable.StopDate]))';
    years{k} = years{k}(~isnan(years{k}));
end
keys = {};
for k = 1:nk
    for y = years{k}, keys{end+1} = sprintf('%s|%d', info{k}.project, y); end %#ok<AGROW>
end
keys = unique(keys);
parts = cell(nk, 1); % per cruise, cell of per-year pieces
inputs = cell(nk, 1);
edges = cfg.fine_edges;
for kk = 1:numel(keys)
    s = split(keys{kk}, '|'); proj = s{1}; y = str2double(s{2});
    root = cfg.ifcb_root;
    r = find(strcmp(cfg.ifcb_project_root.project, proj), 1);
    if ~isempty(r), root = cfg.ifcb_project_root.root{r}; end
    p = fullfile(root, proj, 'summary');
    f1 = fullfile(p, sprintf('summary_biovol_allHDF_min20_%d.mat', y));
    f2 = fullfile(p, sprintf('summary_biovol_allHDF_min20_%dlists_group.mat', y));
    if ~isfile(f1) || ~isfile(f2), warning('extract_ifcb_spectra: missing %s summary for %d', proj, y); continue, end
    fprintf('loading IFCB %s %d...\n', proj, y);
    S = load(f1, 'meta_data', 'mdate');
    L = load(f2, 'groupFeaList', 'groupFeaList_variables', 'group2use', 'filelist');
    if ~isequal(cellstr(S.meta_data.pid), cellstr(L.filelist))
        error('extract_ifcb_spectra: %s %d summary and lists_group samples differ', proj, y);
    end
    vars = L.groupFeaList_variables;
    col = [find(strcmp(vars, 'ESD')) find(strcmp(vars, 'cellC')) ...
        find(strcmp(vars, 'summedBiovolume')) find(strcmp(vars, 'summedSurfaceArea'))];
    for k = 1:nk
        if ~strcmp(info{k}.project, proj) || ~ismember(y, years{k}), continue, end
        id = info{k}.id;
        cr = cellstr(S.meta_data.cruise);
        if ismember(id, cfg.ifcb_exact_cruise), sel = strcmp(cr, id); else, sel = startsWith(cr, id); end
        sel = find(sel);
        if isempty(sel), continue, end
        P.meta = S.meta_data(sel, :);
        P.mdate = S.mdate(sel); P.mdate = P.mdate(:);
        P.groups = L.group2use;
        ng = numel(P.groups);
        q = {'count' 'carbon_pg' 'biovol_um3' 'sa_um2'};
        for gi = 1:ng
            fea = L.groupFeaList.(P.groups{gi})(sel);
            [P.count{gi}, P.carbon_pg{gi}, P.biovol_um3{gi}, P.sa_um2{gi}] = bin_samples(fea, col, edges);
        end
        parts{k}{end+1} = P; %#ok<AGROW>
        inputs{k} = [inputs{k}; {f1; f2}];
        clear P
    end
    clear S L
end
I = cell(nk, 1);
for k = 1:nk
    if isempty(parts{k}), warning('extract_ifcb_spectra: no IFCB samples for %s', cruises{k}); continue, end
    X = parts{k}{1};
    for j = 2:numel(parts{k})
        Y = parts{k}{j};
        if ~isequal(X.groups, Y.groups), error('extract_ifcb_spectra: IFCB groups differ between years'); end
        X.meta = [X.meta; Y.meta]; X.mdate = [X.mdate; Y.mdate];
        for gi = 1:numel(X.groups)
            X.count{gi} = [X.count{gi}; Y.count{gi}]; X.carbon_pg{gi} = [X.carbon_pg{gi}; Y.carbon_pg{gi}];
            X.biovol_um3{gi} = [X.biovol_um3{gi}; Y.biovol_um3{gi}]; X.sa_um2{gi} = [X.sa_um2{gi}; Y.sa_um2{gi}];
        end
    end
    X.cruise = info{k}.name;
    X.edges = edges;
    X.provenance = provenance_info(cfg, inputs{k});
    I{k} = X;
end
end

function [N, C, V, SA] = bin_samples(fea, col, edges)
ns = numel(fea); nb = numel(edges) - 1;
rows = cell(ns, 1); M = cell(ns, 1);
for s = 1:ns
    x = double(fea{s}); % features are stored as single: sum in double
    if isempty(x), continue, end
    b = discretize(x(:, col(1)), edges);
    i = ~isnan(b);
    if ~any(i), continue, end
    n = accumarray(b(i), 1, [nb 1]); j = find(n);
    c = accumarray(b(i), x(i, col(2)), [nb 1]);
    v = accumarray(b(i), x(i, col(3)), [nb 1]);
    a = accumarray(b(i), x(i, col(4)), [nb 1]);
    rows{s} = repmat(s, numel(j), 1);
    M{s} = [j n(j) c(j) v(j) a(j)];
end
r = [zeros(0, 1); vertcat(rows{:})]; m = [zeros(0, 5); vertcat(M{:})];
N = sparse(r, m(:, 1), m(:, 2), ns, nb);
C = sparse(r, m(:, 1), m(:, 3), ns, nb);
V = sparse(r, m(:, 1), m(:, 4), ns, nb);
SA = sparse(r, m(:, 1), m(:, 5), ns, nb);
end
