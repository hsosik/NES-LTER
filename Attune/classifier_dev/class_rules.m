function M = class_rules(F, G, sig)
% function M = class_rules(F, G, sig)
% The conditions an event must meet to hold each class, whichever route gave it the class
% (mixture components and main rules, Syn-check rejects, the PE-euk step, the catch-all,
% later post-steps, the preserved wrapper). M(i, k + 1) is true when event i meets the
% rules of class k (codes 0-13; 0 and 9 always true). Each class's conditions are those
% of its main-rule route, written once, so a route that skips a check is caught here
% (classifier review step 1, Nov 2026; CLASSIFIER_REVIEW.md).
%
% F   - info.features (event features)
% G   - info.rule_ref: the file's references and event masks, set in assign_class_v2
%       just before the catch-all (when every reference is settled)
% sig - cfg.sig
%
% Rules by class (references are this file's, as the main rules use them):
%  every class: not a split-Syn part, not the capped trigger-noise pile
%  1  Euk: pigment present (has_chl); no smaller than Syn - euk_min_size_below_syn; not
%     Pro-like (small, dim, no PE); no Syn-like PE (PE:chl within syn_PEchl_tol of Syn);
%     chl:size above the file's Euk cut; not below the Euk chl gap
%  2  Syn: has_chl; inside the Syn-check window (PE:chl, size, GL2:GL3 where GL3 is
%     usable); PE at or above the Syn PE floor; not detritus (chl:size, relative to the
%     Syn cluster); not larger than the Syn-on-particle size cut and below the Syn chl trend
%  3, 4  crypto: has_chl and PE detected; passes the PE-euk test (PE above the large-Euk
%     spillover trend, larger than Syn + peeuk_size_above_syn, chl:size above detritus,
%     PE:chl below Syn or a crypto-type spectrum); crypto-type spectrum by the main rule
%  5  Euk with Syn: has_chl; PE detected (has_pe) where euksyn_need_pe (preserved runs);
%     larger than Syn + peeuk_size_above_syn; chl:size above
%     detritus; within euksyn_max_chl_below_euk of the Euk chl-size line; and either the
%     PE-euk test with a non-crypto spectrum, or the Syn-reject route (Syn-like PE
%     spectrum, PE:chl above the Euks' and below Syn - peeuk_PEchl_below_syn)
%  6  Euk, PE raised by preservation: has_chl; PE detected; chl:size above detritus; no
%     smaller than Syn - euk_min_size_below_syn (the population test stays where it is;
%     preserved runs also take class 5 above every Syn spectrum, euksyn_pe_shift)
%  7  Pro: pigment present or chl at the trigger edge; no PE (GL2 at or below the file's
%     Pro ceiling, or PE not detected); chl pulse not wide; not detritus (Pro's own cut,
%     detritus_max_chlSSC_pro, and relative to the Pro cluster)
%  8  Syn on particle: the Syn-on-particle rule (none in runs without a chl trigger edge)
%  10 low-chl Euk-like: the Euk rules, no PE, inside the class-10 size and chl:size box
%  11 Syn clump: has_chl; PE detected; larger than Syn + peeuk_size_above_syn; chl:size
%     above detritus; Syn-type BL2:GL3 (at or above the crypto cut) and PE:chl within
%     syn_PEchl_tol of Syn; PE (pe_est) no more than syn_clump_max_PE_above_syn above the
%     file's Syn median GL2
%
% Nov 2026, classifier review

n = height(F);
M = false(n, 14);
M(:, [1 10]) = true; % 0 unassigned, 9 bacteria (SYBR runs only)
det = sig.detritus_max_chlSSC;
base = G.valid & ~G.pile_ev;
cell = base & G.has_chl;
big = F.size > G.syn_size + sig.peeuk_size_above_syn;
notdet = F.chlSSC > det;

% 1 Euk
synpe_lo = G.syn_PEchl - sig.syn_PEchl_tol; if isfield(G, 'euk_synpe_lo'), synpe_lo = G.euk_synpe_lo; end %low-cloud valley where that bound applied
euk = cell & F.size > G.syn_size - sig.euk_min_size_below_syn & ~G.euk_prolike & ...
    ~(G.has_pe & F.PEchl > synpe_lo) & F.chlSSC > G.euk_cut & ~G.euk_below_gap;
M(:, 2) = euk;

% 2 Syn
s = G.syn_check;
syn = cell & F.PEchl >= s.PEchl_lo & F.PEchl <= s.PEchl_hi & F.size >= s.size_lo & F.size <= s.size_hi & ...
    ~(G.gl3ok & (F.GL2GL3 < s.GL2GL3_lo | F.GL2GL3 > s.GL2GL3_hi)) & F.GL2 >= G.syn_PE_floor & ...
    ~(F.chlSSC < det & F.chlSSC < G.syn_det_rel) & ~(F.size > G.synpart_cut & G.below_trend);
M(:, 3) = syn;

% 3, 4 crypto
cr = cell & G.has_pe & G.pe_euk & G.crypto_spec;
M(:, 4) = cr; M(:, 5) = cr;

% 5 Euk with Syn
line5 = euk_line_ok(F, G, sig);
M(:, 6) = cell & (G.has_pe | ~G.euksyn_need_pe) & big & notdet & line5 & ((G.pe_euk & ~G.crypto_spec) | G.pe_syn_rej);

% 6 Euk, PE raised by preservation
M(:, 7) = cell & F.GL2 > G.pe_min & notdet & F.size > G.syn_size - sig.euk_min_size_below_syn;

% 7 Pro
M(:, 8) = base & (G.has_chl | G.at_edge) & (F.GL2 <= G.pro_GL2_max | ~G.has_pe) & ~G.pro_wide_pulse & ...
    ~(F.chlSSC < sig.detritus_max_chlSSC_pro & F.chlSSC < G.pro_det_rel);

% 8 Syn on particle
M(:, 9) = base & G.synpart_ok;

% 10 low-chl Euk-like
if sig.dim_euk_class && isfield(sig, 'nope') && sig.nope.on
    % no-PE density rules (Dec 2026 prototype): class 10 is a density basin, bounded by the
    % file's valley, so only its peak meets the window and chl:size limit
    M(:, 11) = euk & ~G.has_pe & F.size > G.syn_size & notdet;
elseif sig.dim_euk_class
    M(:, 11) = euk & ~G.has_pe & F.size >= G.syn_size + sig.dim_euk_size_above(1) & F.size <= G.syn_size + sig.dim_euk_size_above(2) & ...
        notdet & F.chlSSC < sig.dim_euk_max_chlSSC;
end

% 11 Syn clump
% PE no more than syn_clump_max_PE_above_syn above the file's Syn (Dec 2026): EN644
% 23Aug2019f Sample(22), 16 catch-all events with crypto neighbours at ~65 Syns' PE and
% ~100 Syns' chl, BL2:GL3 just above the crypto cut, took class 11
M(:, 12) = cell & G.has_pe & big & notdet & G.okB & G.dBc >= G.crypto_dB_cut & abs(F.PEchl - G.syn_PEchl) < sig.syn_PEchl_tol & ...
    ~(G.pe_est > G.syn_GL2 + sig.syn_clump_max_PE_above_syn);
M(:, 13) = base & ~G.has_pe; % 12 high side-scatter nano-Euk: no PE; its own 2-D gate (assign_class_v2 class 12) is the rule, below the detritus cut included
M(:, 14) = cell & G.has_pe & big; % 13 very-low-PE Euk: PE detected, larger than Syn + peeuk_size_above_syn; its cluster test (assign_class_v2 step 35) is the rule
end


function ok = euk_line_ok(F, G, sig)
% chl within euksyn_max_chl_below_euk of the Euk chl-size line (true where there is no line)
ok = true(height(F), 1);
if (isfield(G, 'euk_ref') && ~isempty(G.euk_ref)) || ~isempty(G.euk_line) %step 45 (1 Jan 2027): local Euk reference (straight line as fallback)
    R = []; if isfield(G, 'euk_ref'), R = G.euk_ref; end
    chl = F.BL3; if isfield(G, 'chl_test') && numel(G.chl_test) == height(F), chl = G.chl_test; end %step 47 (1 Jan 2027): saturated chl filled ahead
    ok = ~euk_local_below(R, G.euk_line, F.size, chl, sig);
end
end
