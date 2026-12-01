function T = compare_gl3_bead(cruisedirs, nfiles, outfile)
% function T = compare_gl3_bead(cruisedirs, nfiles, outfile)
% Classify the same sample files with the GL3 bead reference from the 6 um bead
% (bead_pop.GL3 = 3, no offset: the setting before Dec 2026) and from the 0.5 um
% bead + cfg.bead_offset.GL3 (classifier_config now). Reports, per file, the
% GL3 reference shift, the events whose class changes, and agreement with the
% old class files for both settings (same file choice as score_agreement).
%
% Dec 2026, bead stats (design/test)

dev = fileparts(fileparts(mfilename('fullpath')));
addpath(dev, fullfile(dev, '..'))
warning('off', 'all')
if nargin < 2 || isempty(nfiles), nfiles = 15; end
root = '\\sosiknas1\lab_data\Attune\cruise_data\';
rows = {};
for ic = 1:numel(cruisedirs)
    cd_ = cruisedirs{ic};
    cfgN = classifier_config();
    cfgN.cruise = extractAfter(cd_, '_');
    cfgN.gl1_is_od2_scatter = strcmpi(attune_config(cfgN.cruise).OD2, 'GL1');
    cfgO = cfgN; cfgO.bead_pop.GL3 = 3; cfgO.bead_offset = struct();
    P = cruise_paths(cd_, Root=root);
    bs = load_beadstat(P.bead_dir);
    load(fullfile(P.info_dir, 'FCSfileinfo.mat'), 'FCSfileinfo')
    Fi = FCSfileinfo(FCSfileinfo.QC_flag == 1 & ~contains(FCSfileinfo.fcslist, {'bead' 'Bead' 'test' 'Rinses' 'discrete'}), :);
    Fi = Fi(cellfun(@(c) exist(fullfile(P.old_class, regexprep(c, '\.fcs$', '.mat')), 'file') == 2, Fi.fcslist), :);
    Fi = sortrows(Fi, 'matdate_start');
    if ~ismember('pro_measured', Fi.Properties.VariableNames), Fi.pro_measured = zeros(height(Fi), 1); end
    pick = unique(round(linspace(1, height(Fi), min(nfiles, height(Fi)))));
    for k = pick
        fn = Fi.fcslist{k};
        [d, h] = fca_readfcs(fullfile(P.basepath, 'FCS', fn));
        rO = bead_reference(bs, Fi.matdate_start(k), cfgO);
        rN = bead_reference(bs, Fi.matdate_start(k), cfgN);
        cO = assign_class_v2(d, h, rO, cfgO, Fi.pro_measured(k));
        cN = assign_class_v2(d, h, rN, cfgN, Fi.pro_measured(k));
        old = load_old_class(P, fn); old(~ismember(old, [0 1 2 3 4 7])) = 0;
        ag = @(c) sum(old == c & old ~= 0) / sum(old ~= 0 | c ~= 0);
        ph = cO ~= 0 | cN ~= 0;
        x = struct('cruise', string(cfgN.cruise), 'file', string(fn), 'dGL3ref', rN.bead_log.GL3 - rO.bead_log.GL3 ...
            + 8.5 * log10(rO.bead_hv.GL3 / rN.bead_hv.GL3), 'nphyto', sum(ph), 'nchanged', sum(cO ~= cN), ...
            'frac_changed', sum(cO ~= cN) / max(sum(ph), 1), 'agree_old6', ag(cO), 'agree_new05', ag(cN));
        for c = [1 2 3 4 5 6 8], x.(sprintf('n%d_6', c)) = sum(cO == c); x.(sprintf('n%d_05', c)) = sum(cN == c); end
        rows{end+1, 1} = x; %#ok<AGROW>
    end
    fprintf('%s done\n', cd_)
end
T = struct2table([rows{:}]');
if nargin > 2 && ~isempty(outfile), save(outfile, 'T'), end
end
