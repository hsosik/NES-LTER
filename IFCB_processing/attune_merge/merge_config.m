function cfg = merge_config(varargin)
% function cfg = merge_config(name, value, ...)
% Settings for the Attune-IFCB merge pipeline (see README.md). Every saved
% output keeps the cfg it was made with. Name/value pairs override fields.

cfg.ifcb_root = '\\vast\proj\sosiklab\ifcb_products\'; % + project + \summary\
% projects not (yet) on vast: their own root
cfg.ifcb_project_root = struct('project', {{'SPIROPA' 'OTZ'}}, ...
    'root', {{'\\sosiknas1\IFCB_products\' '\\sosiknas1\IFCB_products\'}});
cfg.attune_root = '\\sosiknas2\Lab_data\Attune\cruise_data\';
cfg.out_root = '\\sosiknas2\Lab_data\Attune\cruise_data\IFCB_Attune_merge\pipeline\';

% IFCB summary project for each cruise (default NESLTER_transect)
cfg.ifcb_project_default = 'NESLTER_transect';
cfg.ifcb_project = struct('cruise', {{'AR29' 'RB1904' 'TN368' 'AR43' 'EN688' 'HB1907'}}, ...
    'project', {{'SPIROPA' 'SPIROPA' 'SPIROPA' 'OTZ' 'OTZ' 'OTZ'}});

% IFCB sample selection exceptions (from IFCB_Attune_size_merge_group.m):
% exact cruise-name match (OTZ) instead of startsWith, and instrument subsets
cfg.ifcb_exact_cruise = {'HB1907' 'AR43' 'EN688'};
cfg.ifcb_instruments = struct('cruise', {{'AR29' 'EN661'}}, 'ifcb', {{127 102}});

% Attune tables: bead_calibrated when it has an AttuneTable, else
% ifcb_calibrated. Cruises listed here always use ifcb_calibrated (the old merge
% code used it for EN608 EN617 AR28 AR29 AR31; pass that list to reproduce it).
cfg.attune_subdir_default = 'bead_calibrated';
cfg.attune_ifcb_calibrated = {};

% Attune classes (mutually exclusive codes, 28 Nov 2026)
% (class 12, high-SSC nano-Euk, added 22 Dec 2026: sized from FSC-H, its own
% column; before that its events were left out of the Attune spectra)
cfg.attune_classes = 0:12;
cfg.attune_class_names = {'unassigned' 'Euk_noPE' 'Syn' 'Crypto_dim' 'Crypto_bright' ...
    'Euk_with_Syn' 'Euk_PE_shift' 'Pro' 'Syn_on_particle' 'Hbac' 'Euk_like_lowchl' 'Syn_clump' ...
    'Euk_high_SSC'};

cfg.fine_edges = fine_bin_edges();

% Matching
cfg.match_window_min = 12; % Attune file start within +/- this of IFCB sample time
cfg.ifcb_sample_types = {'underway'};
cfg.attune_require_qc = true; % QC_flag == 1
cfg.attune_drop_review_exclude = true; % Review_exclude == 1 left out
cfg.attune_require_bead = true; % class file size calibrated (see extract_attune_spectra size_cal)

% Overlap diagnostics (IFCB/Attune ratio per size bin)
% IFCB: protist_tricho, the exact sum of Diatom_noDetritus, Dinoflagellate,
% Ciliate, Other_phyto and NanoFlagCocco. Ciliates stay in: many are
% mixotrophs with chl fluorescence. They are <1% of IFCB counts below 10 um,
% ~4% at 10-15 um and ~10-16% (up to 30-54%) above 15 um (median over
% cruises, Dec 2026), so the choice matters only at the large end.
cfg.overlap_ifcb_plus = {'protist_tricho'};
cfg.overlap_ifcb_minus = {};
cfg.overlap_attune_classes = [1 3 4 5 6 12]; % Euk no PE, cryptos, Euk with Syn, Euk PE shift, Euk high SSC
cfg.overlap_attune_extra = [0 10]; % shown alongside, not in the ratio
cfg.overlap_windows = [2 3 4 5 7 10 15 20 30 50]; % summary windows (um)
cfg.overlap_nboot = 500; % bootstrap over matched IFCB samples
cfg.overlap_range = [0.5 100]; % ESD range kept in diagnostics (um)
cfg.legacy_cutoff_file = '\\sosiknas1\Lab_data\Attune\cruise_data\IFCB_Attune_merge\summary_files\cutoffTable_bycruise.mat'; % drawn for comparison only

cfg.workers = 0; % >0: parfor over Attune class files on the current pool

for k = 1:2:numel(varargin)
    if ~isfield(cfg, varargin{k}), error('merge_config: unknown field %s', varargin{k}); end
    cfg.(varargin{k}) = varargin{k+1};
end
end
