function D = dashboard_defs()
% function D = dashboard_defs()
% Groups, size bins and notes of the results dashboard export (dashboard_export),
% built from class_scheme so new classes or types appear without code changes.
%   D.groups       table: id, label, kind (class / syn_type / bact_type / flag / subset),
%                  class, code, colour (hex)
%   D.hist_groups  group ids with size histograms
%   D.edges        log10(um^3) bin edges, D.per_decade bins per decade
% Bump D.format_version when the columns or their meaning change (an export of an
% older version is redone in full).
%
% Dec 2026, results dashboard

D.format_version = 2; % 2: class 10 dropped, long-pulse Euk subset with biovolume and carbon (22 Dec 2026)
CS = class_scheme();
hex = @(c) sprintf('#%02x%02x%02x', round(255*min(max(c, 0), 1)));
L = cell(0, 6); % rows: id, label, kind, class, code, colour
for j = 1:height(CS.class)
    c = CS.class.code(j);
    if isfield(CS, 'retired') && ismember(c, CS.retired), continue, end
    L(end+1, :) = {"c" + c, string(CS.class.name{j}), "class", c, c, string(hex(CS.class.colour(j, :)))};
end
for c = CS.syn_classes
    cname = string(CS.class.name{CS.class.code == c});
    for t = 1:height(CS.syn_type)
        tn = string(CS.syn_type.name{t});
        cc = CS.syn_type.colour(t, :);
        L(end+1, :) = {"c" + c + "_" + tn, cname + " " + strrep(tn, "_", " "), "syn_type", c, CS.syn_type.code(t), string(hex(cc))};
    end
end
bcol = {[.1 .45 .75] [.85 .35 .1]};
for t = 1:height(CS.bact_type)
    tn = string(CS.bact_type.name{t});
    L(end+1, :) = {"c9_" + tn, "bacteria " + tn, "bact_type", 9, CS.bact_type.code(t), string(hex(bcol{t}))};
end
% long-pulse Euks (chain-forming diatom index): Euks of class 1 or 12 with the long-pulse flag,
% a subset of those classes (not exclusive), with biovolume and carbon like a class
lpf = CS.table.long_pulse_flag;
L(end+1, :) = {"lp_euk", "long-pulse Euk (chain index, part of Euk)", "subset", 0, lpf, "#1f7a5c"};
for t = 1:height(CS.flag)
    if CS.flag.code(t) == lpf, continue, end
    cc = CS.flag.colour(t, :); if any(isnan(cc)), cc = [.5 .5 .5]; end
    L(end+1, :) = {"flag" + CS.flag.code(t), "flag " + CS.flag.code(t) + ": " + string(CS.flag.name{t}), "flag", 0, CS.flag.code(t), string(hex(cc))};
end
D.groups = cell2table(L, 'VariableNames', {'id' 'label' 'kind' 'class' 'code' 'colour'});
for v = ["id" "label" "kind" "colour"], D.groups.(v) = string(D.groups.(v)); end
D.groups_json = table2struct(D.groups);
D.hist_groups = [D.groups.id(D.groups.kind == "class"); D.groups.id(D.groups.kind == "syn_type" & D.groups.class == 2); ...
    D.groups.id(D.groups.kind == "bact_type")];
D.per_decade = 16;
D.edges = -4.5:1/D.per_decade:3.5; % 0.00003 to 3000 um^3 (SSC-based volumes of bacteria reach below 0.001)
cl = CS.class(:, {'code' 'name' 'column' 'note'});
cl.colour = string(arrayfun(@(k) hex(CS.class.colour(k, :)), (1:height(CS.class))', 'UniformOutput', false));
D.classes_json = table2struct(cl);
D.notes = {'Counts and sums per sample file; concentration = n_<group> / vol_ml (cells per ml); bv_ / vol_ml = um^3 per ml; pc_ / vol_ml / 1000 = ug C per L'; ...
    'Classes are mutually exclusive: no class is part of another class total. lp_euk (long-pulse Euks, chain-forming diatom index; live runs only) is a subset of classes 1 and 12, not added to them'; ...
    'Preserved runs: counts from time-gated events only (class file time_gate); vol_ml = class_meta.vol_analyzed_ml'; ...
    'Underway lat/lon, temperature and salinity from AttuneTable_uw_match (metadata step; columns used in underway_ts_source); depth_m nominal 5 m'; ...
    'pro_lower_bound: underway class_meta.pro_lower_bound; preserved CHL runs class_meta.pro.lower_bound (meaningful for CHL runs only)'; ...
    'sizehist: bin = floor((log10(volume) - edges(1)) * 16), 0-based, clamped to the end bins'};
end
