function M = discrete_live_metadata(p, s)
% function M = discrete_live_metadata(p, s)
% CTD bottle metadata for live cast samples: process_cruise metadata step with
% Sample="discrete_live". Samples with a cast in the name (cast > 0) are matched
% by cast and niskin to the bottle data (preserved_bottles: date sampled, lat,
% lon, depth, potential temperature, salinity, nearest station). Samples without
% one (cast 0) stay unmatched.
%
% Writes <outpath>\BottleMetadata.mat (M, unmatched) and adds to AttuneTable.mat
% (table step) the columns sample_label, cast, niskin, repeat, runtype and the
% bottle columns, by file name.
%
% Dec 2026, process_cruise discrete_live mode
load([p.outpath 'FCSfileinfo.mat'], 'FCSfileinfo')
F = FCSfileinfo(~contains(FCSfileinfo.fcslist, p.filetype2exclude), :);
if ~ismember('cast', F.Properties.VariableNames)
    error('discrete_live_metadata:fileinfo', 'FCSfileinfo has no cast column: run the files step')
end
[~, i] = unique(F(:, {'cast' 'niskin'}), 'rows', 'stable');
M = F(i, {'cast' 'niskin' 'sample_label' 'fcslist'});
M = renamevars(M, 'fcslist', 'example_file');
M = M(M.cast > 0, :);
B = preserved_bottles(s);
M = outerjoin(M, B, 'Keys', {'cast' 'niskin'}, 'MergeKeys', true, 'Type', 'left');
M.source = repmat("bottle", height(M), 1);
M.source(isnat(M.date_sampled) & isnan(M.latitude)) = "";
unmatched = M(M.source == "", {'cast' 'niskin' 'sample_label' 'example_file'});
nocast = F(F.cast == 0, {'fcslist'});
save([p.outpath 'BottleMetadata.mat'], 'M', 'unmatched', 'nocast')
fprintf('metadata: %d casts/niskins, %d matched to bottles, %d unmatched, %d files without a cast in the name -> %sBottleMetadata.mat\n', ...
    height(M), sum(M.source == "bottle"), height(unmatched), height(nocast), p.outpath)
if ~isempty(unmatched), fprintf('  unmatched: %s\n', strjoin(string(unmatched.sample_label), ', ')), end

tf = [p.outpath 'AttuneTable.mat'];
if ~exist(tf, 'file'), fprintf('metadata: no AttuneTable.mat yet (table step), bottle metadata not joined\n'), return, end
D = load(tf, 'AttuneTable', 'table_metadata');
T = D.AttuneTable;
keep = intersect({'sample_label' 'cast' 'niskin' 'repeat' 'runtype'}, FCSfileinfo.Properties.VariableNames, 'stable');
T = removevars(T, intersect(T.Properties.VariableNames, [keep setdiff(B.Properties.VariableNames, {'cast' 'niskin'})]));
FI = FCSfileinfo(:, [{'fcslist'} keep]);
FI = renamevars(FI, 'fcslist', 'Filename');
T = outerjoin(T, FI, 'Keys', 'Filename', 'MergeKeys', true, 'Type', 'left');
T = outerjoin(T, B, 'Keys', {'cast' 'niskin'}, 'MergeKeys', true, 'Type', 'left');
T = sortrows(T, 'StartDate');
T = movevars(T, keep, 'After', 'Filename');
AttuneTable = T; %#ok<NASGU>
table_metadata = D.table_metadata;
table_metadata(end+1, 1) = {'discrete_live: live cast samples (run at sea with the cruise settings); sample_label, cast, niskin, repeat and runtype from the file names; date_sampled, latitude, longitude, depth_m, potemp090c, salinity, nearest_station, r2r_event from the CTD bottle data by cast and niskin (blank for files without a cast in the name)'}; %#ok<NASGU>
save(tf, 'AttuneTable', 'table_metadata')
fprintf('metadata: bottle columns added to %s\n', tf)
end
