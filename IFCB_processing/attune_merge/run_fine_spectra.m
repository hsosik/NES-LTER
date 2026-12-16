function out = run_fine_spectra(cruises, cfg, parts)
% function out = run_fine_spectra(cruises, cfg, parts)
% Layer A for a list of cruises: extract Attune and IFCB fine-bin spectra and
% save them as <out_root>\fine\<cruise folder>_attune_fine.mat (variable A)
% and _ifcb_fine.mat (variable I). parts: {'attune' 'ifcb'} (default both);
% the IFCB side loads yearly IFCB summaries (over 1 GB each). Returns the
% saved paths.

if nargin < 2 || isempty(cfg), cfg = merge_config; end
if nargin < 3, parts = {'attune' 'ifcb'}; end
cruises = cellstr(cruises);
outdir = fullfile(cfg.out_root, 'fine');
if ~exist(outdir, 'dir'), mkdir(outdir); end
out = struct('cruise', {}, 'attune_file', {}, 'ifcb_file', {});
for k = 1:numel(cruises)
    info = attune_cruise_info(cruises{k}, cfg);
    out(k).cruise = info.name;
    out(k).attune_file = fullfile(outdir, [info.name '_attune_fine.mat']);
    out(k).ifcb_file = fullfile(outdir, [info.name '_ifcb_fine.mat']);
end
if ismember('ifcb', parts)
    Ic = extract_ifcb_spectra(cruises, cfg);
    for k = 1:numel(cruises)
        if isempty(Ic{k}), continue, end
        I = Ic{k}; %#ok<NASGU>
        save(out(k).ifcb_file, 'I', '-v7.3');
        fprintf('%s: IFCB fine spectra saved\n', out(k).cruise);
    end
    clear Ic I
end
if ismember('attune', parts)
    for k = 1:numel(cruises)
        t0 = tic;
        A = extract_attune_spectra(cruises{k}, cfg); %#ok<NASGU>
        save(out(k).attune_file, 'A', '-v7.3');
        fprintf('%s: Attune fine spectra saved (%.0f s)\n', out(k).cruise, toc(t0));
    end
end
end
