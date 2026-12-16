function M = match_samples(I, A, cfg, mode)
% function M = match_samples(I, A, cfg, mode)
% Layer B: IFCB samples to Attune files (underway, by time).
% IFCB samples: sample_type in cfg.ifcb_sample_types, not skip, and the
% per-cruise instrument subset in cfg.ifcb_instruments.
% Attune files: start time within +/- cfg.match_window_min of the IFCB sample
% time (strict, as in IFCB_Attune_size_merge_group.m), and
%   mode 'default': QC_flag == 1 (cfg.attune_require_qc), Review_exclude ~= 1
%                   (cfg.attune_drop_review_exclude), class file present and,
%                   if cfg.attune_require_bead, size calibrated (files.size_cal not
%                   empty: beadSSCmean, ssc_bdnorm or old-pipeline volume)
%   mode 'legacy':  QC_flag == 1 only; legacy_reduce applies the class-file
%                   and bead checks the old code made per file
% M.ifcb_rows   rows of I.meta used
% M.attune_rows cell, Attune file rows matched to each of them
% M.mode, M.window_min

if nargin < 3 || isempty(cfg), cfg = merge_config; end
if nargin < 4, mode = 'default'; end
meta = I.meta;
cruise_id = split(I.cruise, '_'); cruise_id = cruise_id{end};
ok = ismember(cellstr(meta.sample_type), cfg.ifcb_sample_types) & ~(meta.skip == 1);
k = find(strcmp(cfg.ifcb_instruments.cruise, cruise_id), 1);
if ~isempty(k), ok = ok & ismember(meta.ifcb, cfg.ifcb_instruments.ifcb{k}); end
M.ifcb_rows = find(ok);

F = A.files;
use = F.QC_flag == 1;
if strcmp(mode, 'default')
    if ~cfg.attune_require_qc, use = true(height(F), 1); end
    if cfg.attune_drop_review_exclude, use = use & ~(F.Review_exclude == 1); end
    use = use & F.class_file;
    if cfg.attune_require_bead
        if ismember('size_cal', F.Properties.VariableNames), use = use & F.size_cal ~= "";
        else, use = use & F.bead_ok; end
    end
elseif ~strcmp(mode, 'legacy')
    error('match_samples: unknown mode %s', mode);
end
cand = find(use);
t = F.mdate_start(cand);
w = cfg.match_window_min/60/24;
M.attune_rows = cell(numel(M.ifcb_rows), 1);
for s = 1:numel(M.ifcb_rows)
    m = I.mdate(M.ifcb_rows(s));
    M.attune_rows{s} = cand(t > m - w & t < m + w);
end
M.mode = mode;
M.window_min = cfg.match_window_min;
end
