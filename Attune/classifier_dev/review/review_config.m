function R = review_config()
% function R = review_config()
% Settings for the per-sample review frames (review_frame) and the cruise viewer
% (review_viewer). Axis limits are fixed per channel in bead-relative log10 units,
% so frames are comparable across a cruise (and across cruises).
%
% Nov 2026, classification review prototype

% views: x channel, y channel, x label, y label (same as plot_class_cytograms)
% chl: BL3, from GL4 where BL3 saturates (assign_class_v2 sig.chl_fill, merged chl; the viewer
% marks the BL3 ceiling); size: SSC merged with OD2 green scatter (GL1) for large particles
R.views = {'size' 'BL3' 'size (SSC + GL1 merged)' 'chl (BL3 + GL4 merged)'; ...
    'BL3' 'GL2' 'chl (BL3)' 'PE (GL2)'; ...
    'GL3' 'GL2' 'GL3' 'PE (GL2)'; ...
    'size' 'PEchl' 'size' 'PE:chl (GL2/BL3, log10)'; ...
    'BL3' 'BL2' 'chl (BL3)' 'PE (BL2, blue laser)'; ...
    'GL3' 'BL2' 'GL3' 'PE (BL2, blue laser)'; ...
    'size' 'dEuk' 'size' 'chl / Euk chl-size line (log10)'; ...
    'chlSSC' 'GL2GL3' 'chl:size (BL3/size, log10)' 'GL2:GL3'; ...      % Pro colour: Pro low in both, small Euks high (large Pro vs Euk)
    'BL3' 'BL3_AH' 'chl (BL3)' 'chl pulse shape log10(A/H)'; ...  % Pro wide-pulse cut; trigger-floor debris
    'BL2GL3' 'PEest' 'BL2:GL3 (BL2/GL3, log10)' 'PE (GL2; from BL2 where GL2 saturates)'; ... % crypto: spectrum (crypto vs Euk with Syn, red cut) against PE (dim vs bright)
    'GL2' 'BL2' 'PE (GL2, green laser)' 'PE (BL2, blue laser)'; ...       % Syn type view: brightness (explains untyped)
    'BL2GL2' 'PEchl' 'BL2:GL2 (PE excitation ratio, log10)' 'PE:chl (GL2/BL3, log10)'}; % Syn type view: types along the ratio
% Syn type views: Syn-bearing events coloured by type (review_frame) and the type rules drawn
% over them (viewer): 'diag' type edges as diagonals y = x + e (GL2 vs BL2) plus the type-A
% boundary (first edge for BL2 and GL2 at least syn_typeA_min_above_floor above their floors,
% moving left by syn_typeA_dim_slope per log10 for dimmer Syn),
% 'vbox' as vertical lines x = e (BL2-GL2 vs PE:chl)
R.type_views = repmat({''}, size(R.views, 1), 1);
R.type_views{end - 1} = 'diag'; R.type_views{end} = 'vbox';
% fixed axis limits per channel; events outside are drawn on the panel edge
R.lim = struct('size', [-2.6 2.8], 'BL3', [-1.3 3.2], 'GL2', [-3.5 1.7], 'GL3', [-2.5 2.8], ...
    'PEchl', [-4.4 1.8], 'BL2', [-2.5 2.3], 'FSCW', [1.0 2.8], 'dEuk', [-3 2], ...
    'chlSSC', [-1 3], 'GL2GL3', [-2.5 1.5], 'BL3_AH', [-0.8 0.8], 'BL2GL2', [-1.0 1.1], ...
    'BL2GL3', [-1.8 1.2], 'PEest', [-3.5 2.5]); % PEest: BL2-estimated PE of GL2-saturated high-PE cryptos runs past GL2's range (AR99 C03N01 to 2.1)
% per-view limits that override R.lim: the Syn type view is zoomed on the Syn region
R.view_lim = cell(size(R.views, 1), 1);
R.view_lim{end - 1} = [-2.2 1.8; -1.7 2.3]; % GL2 vs BL2: [x; y], equal spans so type edges (y = x + e) run at 45 degrees; low enough to show dim Syn and the type-A brightness limit (floor + 2, about GL2 -1.5, BL2 -1.0)
R.view_lim{end} = [-1.0 1.1; -1.3 1.5];      % BL2-GL2 vs PE:chl: Syn region (preserved B core near PE:chl +0.2)
% timing panel (Dec 2026): event rate against run time, in the time-burst bins of
% assign_class_v2 (sig.time_burst): all events per bin grey, burst bins magenta, Euk / Syn /
% Pro / unassigned rates as lines in their class colours; y = log10(events per bin / median
% bin of all events). The viewer marks the median and, for preserved runs, the time gate
R.views(end + 1, :) = {'runtime' 'rate' 'run time (% of acquisition)' 'events per time bin / median bin (log10)'};
R.type_views{end + 1} = 'time'; R.view_lim{end + 1} = [];
R.lim.runtime = [0 100]; R.lim.rate = [-2.5 2];
% PE-triggered runs (preserved phyto_PE): no chl trigger, so chl runs down to about -2.2 (the
% no-chl particle pile and dim Syn); the chl axis starts lower there than in chl-triggered runs,
% where -1.3 is at the trigger. review_sample applies it per file; the viewer reads the file's lim
R.lim_pe = struct('BL3', [-2.3 3.2]);
% class 12 panel (Dec 2026), second panel: size against FSC for no-PE events of classes 0, 1 and
% 12 with chl above the Euk floor (review_frame). Class 12 (high-SSC nano-Euk) has the FSC and chl
% of ~4-6 um Euks but 10-30x their side scatter, so it sits above the Euk FSC-size diagonal at the
% same FSC. The viewer marks the classifier's candidate FSC window (classifier_config sig.class12.fsc)
R.views = [R.views(1, :); {'FSC' 'size' 'FSC (FSC-H, log10 rel. 1 um bead)' 'size (SSC + GL1 merged)'}; R.views(2:end, :)];
R.type_views = [R.type_views(1); {'c12'}; R.type_views(2:end)];
R.view_lim = [R.view_lim(1); {[0.4 2.0; 0 2.2]}; R.view_lim(2:end)];
R.lim.FSC = [0.4 2.0];
cc = classifier_config(); R.c12_fsc = cc.sig.class12.fsc;
R.c12_chl_above_floor = cc.sig.class12.chl_above_floor; % no-PE class 0 events shown: BL3 this far above its floor (the class 12 candidate test)
% panel order (user, 28 Dec 2026): the crypto panel (BL2:GL3 vs PE) moves from 11th to 8th
o = 1:size(R.views, 1); k = find(strcmp(R.views(:, 1), 'BL2GL3') & strcmp(R.views(:, 2), 'PEest'));
o(k) = []; o = [o(1:7) k o(8:end)];
% and the timing panel to 12th, so the two Syn type views sit side by side in the page's 4-column grid
t = o(strcmp(R.type_views(o), 'time')); o(o == t) = []; o = [o(1:11) t o(12:end)];
R.views = R.views(o, :); R.type_views = R.type_views(o); R.view_lim = R.view_lim(o);
R.burst_col = [.85 0 .65]; % burst bins
R.slow_col = [.85 .45 0]; % slow-flow bins (assign_class_v2 sig.slow_flow: particles crossing far slower than usual; handled as burst bins)
R.px = 240;       % panel width and height in pixels
R.gap = 4;        % white pixels between panels
R.compare_rows = false; % true: add old-class and disagreement rows when old classes are given
R.format = 'png'; % 'png' (indexed colour) or 'jpg'
R.ncolors = 128; % colours in an indexed PNG

% classes: code, name, colour; abundant ones drawn as density, rare ones as points
% (from class_scheme, classifier review step 5; class 9 is drawn by review_config_hbac)
CS = class_scheme(); ph = ~ismember(CS.class.code, [0 9]);
R.codes = CS.class.code(ph)';
R.names = CS.class.name(ph)';
R.cols = CS.class.colour(ph, :);
R.rare = CS.class.code(ph & CS.class.rare)';
R.col0 = CS.class.colour(CS.class.code == 0, :); % unassigned
R.syn_classes = CS.syn_classes;                  % Syn-bearing classes (Syn type views)
R.rare_rad = 1;          % rare-class points: (2*rad+1)^2 pixel squares
R.rare_outline = false;  % dark outline round rare-class points
R.rare_pts_max = 150;    % a rare class with more events than this in a file: drawn as density, not points
% Syn type views (R.type_views): Syn, Euk with Syn and Syn on particle coloured by type A/B/C/D
% (in order of BL2-GL2; A = lowest PUB:PEB), untyped dark grey,
% everything else light grey. B/C/D keep the colours of the former A/B/C
R.syn_type_cols = CS.syn_type.colour(1:4, :);
R.syn_untyped_col = CS.syn_type.colour(CS.syn_type.code == 9, :);
% show_flags: draw unassigned events in their flag colours below (true) or all in
% plain grey (false, default: fewer colours to read; the flag counts stay in the QC
% metrics and table)
R.show_flags = false;
% unassigned events by assign_class_v2 flag (density layers, class 0): 1 Syn-pigment
% particle, 2 below the Euk chl gap, 3 trigger-noise pile at the chl edge (pre-2019),
% 4 Pro-like event in a file without Pro settings (Pro lower bound), 5 Euk below the
% per-file chl:size cut. Flags 6-9 (split-Syn parts) are not drawn
R.flag_cols = CS.flag.colour(1:5, :);
R.flag_names = CS.flag.name(1:5)';
R.diff_cols = [.85 0 0; 0 .3 1; .55 0 .75];        % v2 adds, v2 drops, relabelled
end
