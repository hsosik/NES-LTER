warning('off','all'); addpath('C:\work\Github_repositories\NES-LTER2\Attune\classifier_dev','C:\work\Github_repositories\NES-LTER2\Attune\classifier_dev\review','C:\work\Github_repositories\NES-LTER2\Attune')
root = ['\' '\sosiknas1\lab_data\Attune\cruise_data\']; D = dir([root '20*_*']); cfg = classifier_config();
cr = {'RB1904','TN368','EN644','EN649','EN655','EN657','EN668','AR61B','AT46','EN688','EN695','EN706','AR78','EN712','EN715','EN720','AE2426','EN727','AR88','AR92','AR95','AR99','HRS2601','HRS2609'};
cfg05 = cfg; cfg05.bead_pop.GL3 = 1; R = [];
for i=1:numel(cr)
  d = D(endsWith({D.name}, ['_' cr{i}])); bp = fullfile(root, d.name, 'bead_calibrated'); conf = attune_config(cr{i});
  B = load_beadstat(bp); F = dir(fullfile(root, d.name, 'FCS', '*.fcs'));
  F = F(~contains({F.name}, {'bead','Bead','test','Test','rinse','Rinse','blank','Blank'}) & [F.bytes] > 5e5); [~,o] = sort([F.datenum]); F = F(o);
  for k = unique(round(linspace(1, numel(F), 10)))
    try, [x,h] = fca_readfcs(fullfile(F(k).folder, F(k).name)); catch, continue, end
    n = {h.par.name}; col = @(c) find(strcmp(n, conf.chan.(c)), 1); if isempty(col('GL3')), continue, end
    L = @(j) log10(max(x(:,j),1)); ss = L(col('SSC')); pe = L(col('GL2')); chl = L(col('BL3')); g3 = L(col('GL3'));
    cand = pe > chl + 0.3 & pe > 3 & ss > 1 & g3 > 2.5; if sum(cand) < 100, continue, end
    e1 = 1:0.05:6.1; e2 = 3:0.05:6.1; H = conv2(histcounts2(ss(cand), pe(cand), e1, e2), ones(3)/9, 'same'); [~,im] = max(H(:)); [i1,i2] = ind2sub(size(H), im);
    g = cand & abs(ss - e1(i1) - 0.025) < 0.25 & abs(pe - e2(i2) - 0.025) < 0.3; if sum(g) < 50 || any(pe(g) > 5.9), continue, end
    t = datenum(datetime([h.date ' ' h.starttime])); r6 = bead_reference(B, t, cfg); r5 = bead_reference(B, t, cfg05);
    hvf = @(c) h.par(col(c)).hv;
    bp_ = @(r,c) r.bead_log.(c) + cfg.k.(c)*log10(hvf(c)/r.bead_hv.(c));
    raw = bead_peak(pe(g) - g3(g));
    R = [R; table(string(cr{i}), month(datetime(t,'ConvertFrom','datenum')), raw, raw - (bp_(r6,'GL2') - bp_(r6,'GL3')), raw - (bp_(r5,'GL2') - bp_(r5,'GL3')), 'VariableNames', {'cruise','month','raw','n6','n05'})];
  end
end
save('syngl3.mat','R'); g = findgroups(R.cruise); u = splitapply(@(x) x(1), R.cruise, g);
T = table(u, splitapply(@(x) mode(x), R.month, g), splitapply(@median, R.raw, g), splitapply(@median, R.n6, g), splitapply(@median, R.n05, g), 'VariableNames', {'cruise','month','raw','norm6','norm05'});
[~,o] = ismember(cr, T.cruise); T = T(o(o>0),:); disp(T)
fprintf('between-cruise SD of cruise medians: raw %.3f, 6 um norm %.3f, 0.5 um norm %.3f (0.5 um norm minus median offset 0.138 for scale)\n', std(T.raw), std(T.norm6), std(T.norm05));
