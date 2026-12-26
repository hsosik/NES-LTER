function S = class_scheme()
% function S = class_scheme()
% The Attune class scheme: one place for the class, Syn-type, bacteria-type and flag
% codes, their names and colours, how the tables group them and how scoring pools
% them. Read by the classifiers' labels, process_cruise, the AttuneTable and
% DiscreteTable builders, the review pages and the scoring scripts
% (classifier review step 5, 30 Nov 2026). test_class_scheme checks that every code
% the classifiers return is here.
%
% S.class        table, one row per class code:
%   code         0-13
%   name         short display name
%   column       table/column stem ('' for classes without their own column)
%   log_name     class_log count column (process_cruise)
%   colour       RGB for plots and review pages
%   rare         drawn as points (true) rather than density on review pages
%   syn_bearing  carries a Syn (typed by class_labels; Syn-type counts in both tables)
%   score        phyto score group for automated classes (1 Euk, 2 Syn, 7 Pro,
%                34 PE euk, 0 none; others keep their own code)
%   note         description for the class files' notes
% S.syn_classes  codes of the Syn-bearing classes
% S.table        table groups: euk (Euk columns), syn (Syn columns), own (classes with
%                their own count/biovolume/carbon columns in the live AttuneTable),
%                long_pulse_flag (flag of the Euk_long_pulse subset columns)
% S.syn_type     table: code, name (column part), colour (types A-D), note
% S.bact_type    table: code, name, note
% S.flag         table: code, column, name, colour (flags 1-5 drawn on review pages), note
% S.notes        strings stored in class files: class, syn_type, bact_type, flag
% Score maps (functions of a code vector): S.score_auto, S.score_hand (preserved hand
% gates), S.score_old (live old classes), S.score_auto_hbac, S.score_hand_hbac

c = {
%  code name                        column              log_name               colour           rare  synb  score note
    0  'unassigned'                 ''                  'n0'                   [.45 .45 .45]    false false 0   'unassigned'
    1  'Euk'                        'Euk'               'n1_euk'               [0 .6 0]         false false 1   'Euk (no PE)'
    2  'Syn'                        'Syn'               'n2_syn'               [1 .55 0]        false true  2   'Syn'
    3  'low-PE crypto'              'Crypto_lowPE'      'n3_crypto_lowPE'      [0 .75 .9]       true  false 34  'low-PE crypto (PE euk: red-shifted PE spectrum at any PE, or main-spectrum PE under ~10x Syn; was "dim crypto", Crypto_dim, before 2 Dec 2026)'
    4  'high-PE crypto'             'Crypto_highPE'     'n4_crypto_highPE'     [.95 0 .75]      true  false 34  'high-PE crypto (PE euk, PE above ~10x Syn or GL2 saturated; was "bright crypto", Crypto_bright, before 2 Dec 2026)'
    5  'Euk with Syn'               'Euk_with_Syn'      'n5_euk_syn'           [.45 .1 .75]     true  true  34  'Euk with Syn (Syn-like PE, possible grazer; own table column, not in Euk or Syn)'
    6  'Euk, PE shift (preserved)'  'Euk_PE_shift'      'n6_peeuk_cluster'     [.55 .3 .1]      true  false 1   'Euk with PE channels raised by preservation (a compact group with GL2:GL3 above Syn and PE in proportion to chl; matched live samples show ordinary Euks; own table column, not in Euk)'
    7  'Pro'                        'Pro'               'n7_pro'               [0 .35 1]        false false 7   'Pro'
    8  'Syn on particle'            'Syn_on_particle'   'n8_syn_particle'      [.85 0 0]        true  true  8   'Syn on particle (counted separately, not in Syn abundance, size or carbon)'
    9  'bacteria'                   'bacteria'          'n9_bact'              [0 .6 .6]        false false 9   'heterotrophic bacteria (SYBR runs)'
   10  'low-chl Euk-like'           'Euk_like_low_chl'  'n10_lowchl_euklike'   [.6 .75 .1]      false false 10  'low-chl Euk-like cells (no PE, 0.25-1 log larger than Syn, chl:size below 0.8; identity uncertain; own table column, not in Euk)'
   11  'Syn clump'                  'Syn_clump'         'n11_syn_clump'        [.55 .55 .55]    true  true  11  'Syn clump (Syn PE spectrum and PE:chl, several Syn''s worth of PE and chl, much larger than Syn; not in Syn counts)'
   12  'high-SSC nano-Euk'          'Euk_high_SSC'      'n12_euk_high_ssc'     [.9 .75 0]       true  false 12  'high side-scatter nano-Euk, possible coccolithophore (no PE, FSC and chl of ~4-6 um Euks, 10-30x their side scatter; volume from FSC-H, not SSC; own table column, not in Euk)'
   13  'very-low-PE Euk'            'Euk_low_PE'        'n13_euk_low_pe'       [.95 .5 .5]      true  false 13  'very-low-PE Euk (live only): a compact cluster of Euk-sized cells with Euk-like chl:SSC, a Syn/Euk PE spectrum and PE ~1-1.5 log below Syn, separated in PE from low-chl particles at the same size and chl (AR28B, AR29 Apr 2018); identity unknown; own table column, not in Euk'
};
S.class = cell2table(c, 'VariableNames', {'code' 'name' 'column' 'log_name' 'colour' 'rare' 'syn_bearing' 'score' 'note'});
S.class.colour = vertcat(c{:, 5});
S.syn_classes = S.class.code(S.class.syn_bearing)';

% table groups
S.table.euk = 1;                %Euk columns: class 1 only (6 and 12 have their own columns; 10 is no longer assigned)
S.table.syn = 2;                %Syn columns: class 2 only (8 and 11 counted apart; flag 7 its own live column)
S.table.own = [3 4 5 6 11 12 13];  %live AttuneTable: own count, biovolume and carbon columns (class 10 dropped 22 Dec 2026: off since 12 Dec, columns all zero)
S.table.long_pulse_flag = 10;   %live AttuneTable: Euk_long_pulse_count/biovolume/carbon = Euks (class 1 or 12) with this flag; a subset of the Euk columns, not added to them
S.retired = 10;                 %classes no longer assigned (kept so older class files read; left out of the dashboard)
S.table.syn_part = 8;           %live AttuneTable: count only (SynPart_count)

c = {
    1 'typeA'          [0 .6 .3]   'type A (lowest PUB:PEB)'
    2 'typeB'          [.9 .45 0]  'type B (low PUB:PEB)'
    3 'typeC'          [.8 0 .3]   'type C (mid)'
    4 'typeD'          [.15 .35 .85] 'type D (high PUB:PEB)'
    5 'type_ambiguous' [.2 .2 .2]  'type ambiguous (per-file mixture, posterior < 0.8; class_meta.syn_mix)'
    9 'type_unusable'  [.2 .2 .2]  'spectrum not usable'
};
S.syn_type = cell2table(c, 'VariableNames', {'code' 'name' 'colour' 'note'});
S.syn_type.colour = vertcat(c{:, 3});

S.bact_type = cell2table({1 'LNA' 'LNA'; 2 'HNA' 'HNA'}, 'VariableNames', {'code' 'name' 'note'});

c = {
    1 'Flag_lowchl_Syn_pigment'            'Syn-pigment particle'    [.6 .4 .2]    'Syn-pigment particle with low chl (degraded Syn/Euk, grazer, detritus)'
    2 'Flag_below_Euk_chl_gap'             'below Euk chl gap'       [.75 .68 .45] 'below the Euk chl gap'
    3 'Flag_chl_edge_noise'                'chl-edge noise pile'     [.45 .65 .85] 'trigger-noise pile at the chl edge (pre-2019 files)'
    4 'Flag_Pro_like'                      'Pro lower bound'         [.62 .58 .95] 'Pro-like (no PE, no larger than Syn) in a file run without Pro settings: Pro lower bound'
    5 'Flag_Euk_chl_size_cut'              'Euk below chl:size cut'  [.6 .8 .5]    'Euk left out by the per-file Euk chl:size cut'
    6 'Flag_split_Syn_merged_green_part'    'split Syn, merged green' [NaN NaN NaN] 'green part of a Syn recorded as two events (laser dropout), merged into the preceding blue part (that event carries both): not counted'
    7 'Flag_split_Syn_unpaired_green_part'  'split Syn, unpaired green' [NaN NaN NaN] 'unpaired green part of a split Syn (Syn-like PE under green, no SSC/chl pulse): a separate Syn count in the live AttuneTable, not in class 2 (Syn total = class 2 + flag 7)'
    8 'Flag_split_Syn_unpaired_blue_part'   'split Syn, unpaired blue' [NaN NaN NaN] 'unpaired blue part of a split Syn (no green-laser PE): not counted'
    9 'Flag_split_other_green_part'         'split, other green'      [NaN NaN NaN] 'unpaired green part, not Syn-like: not counted'
    10 'Flag_long_pulse_Euk'               'long-pulse Euk'          [NaN NaN NaN] 'Euk (class 1 or 12, counted there) with a very long side-scatter pulse (SSC log10 A/H > 0.45 above the file''s Euk median): chain-forming diatom index (live only)'
};
S.flag = cell2table(c, 'VariableNames', {'code' 'column' 'name' 'colour' 'note'});
S.flag.colour = vertcat(c{:, 4});

% notes stored in class files (process_cruise)
S.notes.class = "class: " + strjoin(compose("%d = %s", S.class.code, string(S.class.note)), ", ") + ...
    "; in files run without Pro settings, 7 = Pro above the chl trigger only (a lower bound); cell volume in cubic microns";
S.notes.syn_type = "syn_type (classes " + strjoin(string(S.syn_classes), ", ") + "): " + ...
    strjoin(compose("%d = %s", S.syn_type.code, string(S.syn_type.note)), ", ") + ", 0 = not Syn-bearing";
S.notes.bact_type = "bact_type (SYBR runs, class 9 only): 1 = LNA, 2 = HNA (low / high nucleic acid; cut on BL1 - slope*(SSC+2), " + ...
    "class_meta.hbac.hna: method 'fixed' = no SYBR valley, split nominal), 0 = not bacteria";
S.notes.flag = "flag (class 0, except 10 on Euks): " + strjoin(compose("%d = %s", S.flag.code, string(S.flag.note)), ", ") + ", 0 = none";

% score maps
S.score_auto = @(x) score_map(x, S.class.code, S.class.score);
S.score_hand = @(h) score_map(h, [0 1 2 3 4 5 6], [0 1 2 0 7 34 34]);   %hand gates: 3 none, 4 Pro, 5/6 PE euk
S.score_old = @(o) score_map(o, [0 1 2 3 4 7], [0 1 2 34 34 7]);        %old live classes: 3/4 crypto
S.score_auto_hbac = @(x) score_map(x, [7 9], [97 97]);                  %SYBR runs: Pro and bacteria pooled
S.score_hand_hbac = @(h) score_map(h, [3 4], [97 97]);
end

function y = score_map(x, from, to)
% codes in from become to; codes not listed keep their value (NaN stays NaN)
y = double(x);
[in, k] = ismember(y, from);
y(in) = to(k(in));
end
