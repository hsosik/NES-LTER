function [class, info] = class_labels(class, info, sig)
% function [class, info] = class_labels(class, info, sig)
% Labels that follow from the final classes: the Syn spectral subtype (info.syn_type)
% and the flag of unassigned events (info.flag), with the split-Syn counts. Called at
% the end of assign_class_v2 and again by the preserved wrapper after it changes
% classes (classifier review step 2, Nov 2026), so the labels always match the classes.
% info.trace.euksyn_lowchl marks flag 1 (both rule checks add to it). info.label_ref (set
% by assign_class_v2) holds the other per-event masks and values:
%   split parts: noblue, nogreen, mergedg (set to class 0 here, before typing)
%   flag masks: euk_below_gap (2), pile_cut and pro_eukrun_pile (3),
%     prolike (4: only in files run without Pro settings), euk_chl_low (5; the wrapper
%     adds its own Euk chl:size cut)
%   typing: usable, ex (BL2-GL2), shortfall (dim type-A edge), bmx (brightness)
%   GL2, GL2GL3: for the unpaired green parts with a Syn-type spectrum (flag 7)
%
% Syn type: 1/2/3/4 = types A/B/C/D in order of BL2-GL2, 5 = ambiguous (mixture),
% 9 = Syn-bearing event (classes 2, 5, 8, 11) whose spectrum is not usable, 0 = other.
% Fixed windows on BL2-GL2, the same in every file; for Syn whose BL2 or GL2 is less
% than syn_typeA_min_above_floor above its floor the type-A edge moves left by
% syn_typeA_dim_slope per log10 of shortfall (dim Syn spread type B below the first
% edge). Where there are enough typed class-2 Syn a per-file mixture
% (syn_type_mixture) replaces the windows: types the file does not need are not used,
% events whose type is not clear (posterior < syn_mix.pmin) get 5. Fitted to class 2;
% classes 5, 8 and 11 take posteriors from that fit. info.syn_mix.soft: summed
% posteriors per class 2/5/8/11 x type A-D.
%
% Flags (class stays 0; the first that applies, in this order):
%   1 Syn-pigment particle with low chl (Euk-with-Syn-like but far below the Euk
%     chl-size line: detritus or grazers with partly degraded Syn and/or Euks)
%   2 faint particle below the chl gap at the bottom of the Euks
%   3 trigger-noise pile at the chl edge (capped files, pre-2019; or the pile found by
%     the Pro-in-Euk-run test)
%   5 Euk left out by the Euk chl:size cut (low chl for its size)
%   4 Pro-like event in a file run without Pro settings: no PE, chl at or above the chl
%     trigger edge, no larger than the file's Syn (peak size); a lower bound for Pro
%   split-Syn parts (always, replacing the above): 6 green part merged into the
%   preceding event (not counted); 7 unpaired green part with a Syn-type spectrum
%   (GL2:GL3 above syn_min_GL2GL3, PE no brighter than the file's Syn by more than
%   noblue_syn_GL2_above), a separate Syn count (Syn total = class 2 + flag 7); 8 unpaired
%   blue part, not counted; 9 other unpaired green parts, not counted.
%   Green-loss Syn (label_ref.greenloss_syn, assign_class_v2 step 27) are class 2, type 9.
%   10 (Euks, class 1 or 12, which keep their class): very long side-scatter pulse, SSC
%   log10(A/H) more than long_pulse.min_excess above the median of the file's reference Euks
%   (label_ref.lp_ok: unsaturated chl above min_chl_H; at least min_ref of them). Chain-forming
%   diatoms (and colonial pennates): 11 cruises vs IFCB, partial r 0.39-0.86 holding Euk
%   abundance fixed; an index, not a count (0.15-10x the IFCB chains). Live only (19 Dec 2026)
% Flag 5 comes before flag 4 (review §2: small no-PE Euks cut for low chl got flag 4),
% and flag 3 from the Pro-in-Euk-run pile no longer overwrites flags 1, 2 and 5.
%
% Nov 2026, classifier review step 2

L = info.label_ref;
n = numel(class);
class(L.noblue | L.nogreen | L.mergedg) = 0;

% Syn type (settings in BL2 590/40 units for runs in that period: syn_type_590)
sig = syn_type_sig(sig, L);
info.syn_type_names = sig.syn_type_names; info.syn_type_edges = sig.syn_type_edges;
info.syn_typeA_min_above_floor = sig.syn_typeA_min_above_floor; info.syn_typeA_dim_slope = sig.syn_typeA_dim_slope;
info.syn_type_bl2_590 = isfield(L, 'bl2_590') && L.bl2_590;
st = zeros(n, 1, 'uint8');
CS = class_scheme(); synlike = ismember(class, CS.syn_classes); %2, 5, 8, 11
st(synlike) = 9;
typed = synlike & L.usable;
st(typed) = 1 + sum(L.ex(typed) >= sig.syn_type_edges(:)', 2);
dimA = typed & st == 1 & L.ex >= sig.syn_type_edges(1) - sig.syn_typeA_dim_slope * L.shortfall;
st(dimA) = 2;
scl = CS.syn_classes; %rows of syn_mix.soft
info.syn_mix = struct('method', 'windows', 'n_fit', sum(typed & class == 2), 'keep', true(1, 4), 'mu', nan(1, 4), 's', nan(1, 4), ...
    'path', {cell(0, 2)}, 'soft', nan(numel(scl), 4), 'n_ambiguous', 0);
if sig.syn_mix.on && sum(typed & class == 2) >= sig.syn_mix.min_n
    it = find(typed);
    [stm, Mx] = syn_type_mixture(L.ex(it), L.bmx(it), class(it) == 2, sig.syn_mix);
    st(it) = stm;
    soft = zeros(numel(scl), 4);
    for c = 1:numel(scl), soft(c, :) = sum(Mx.post(class(it) == scl(c), :), 1); end
    info.syn_mix = struct('method', 'mixture', 'n_fit', Mx.n_fit, 'keep', Mx.keep, 'mu', Mx.mu, 's', Mx.s, ...
        'path', {Mx.path}, 'soft', soft, 'n_ambiguous', sum(stm == 5));
end
info.syn_type = st;

% flags
fl = zeros(n, 1, 'uint8');
u = class == 0;
if isfield(info.trace, 'euksyn_lowchl'), fl(u & info.trace.euksyn_lowchl) = 1; end
fl(u & fl == 0 & L.euk_below_gap) = 2;
fl(u & fl == 0 & (L.pile_cut | L.pro_eukrun_pile)) = 3;
fl(u & fl == 0 & L.euk_chl_low) = 5;
fl(u & fl == 0 & L.prolike) = 4;
syn_g = class == 2; if isfield(L, 'greenloss_syn'), syn_g = syn_g & ~L.greenloss_syn; end  % green-loss Syn have no green PE
if any(syn_g), gl2s = median(L.GL2(syn_g)); else, gl2s = Inf; end
syn_noblue = L.noblue & L.GL2GL3 > sig.syn_min_GL2GL3 & L.GL2 < gl2s + sig.noblue_syn_GL2_above;
fl(L.mergedg) = 6; fl(L.noblue) = 9; fl(syn_noblue) = 7; fl(L.nogreen) = 8;
info.n_long_pulse = 0; info.long_pulse_ref_median = NaN;
if isfield(L, 'lp_ok') && numel(L.lp_ok) == n && isfield(sig, 'long_pulse')
    eref = ismember(class, [1 12]) & L.lp_ok & fl == 0;
    if sum(eref) >= sig.long_pulse.min_ref
        info.long_pulse_ref_median = median(L.lp_ssc_ah(eref));
        lp = eref & L.lp_ssc_ah > info.long_pulse_ref_median + sig.long_pulse.min_excess;
        fl(lp) = 10; info.n_long_pulse = sum(lp);
    end
end
info.flag = fl;
info.n_noblue = sum(L.noblue);
info.n_syn_noblue = sum(syn_noblue);
info.n_syn_nogreen = sum(L.nogreen);
info.dropout_frac_syn = (info.n_merged + info.n_syn_noblue) / max(1, sum(class == 2) + info.n_syn_noblue);
end

function sig = syn_type_sig(sig, L)
% Syn-type settings in BL2 590/40 units (runs before 1 Jul 2018, L.bl2_590 from assign_class_v2):
% positions and edges x590 = (x - a) / b, position windows and intrinsic widths / b; band noise
% (measurement noise of the ratio as measured) and the dim type-A bend unchanged (classifier_config,
% syn_type_590). Applied after the preserved +0.06 shift, which is in 575/36 units
if ~isfield(L, 'bl2_590') || ~L.bl2_590 || ~isfield(sig, 'syn_type_590') || ~sig.syn_type_590.on, return, end
a = sig.syn_type_590.a; b = sig.syn_type_590.b;
sig.syn_type_edges = (sig.syn_type_edges - a) / b;
m = sig.syn_mix;
m.mu0 = (m.mu0 - a) / b; m.win = m.win / b; m.sgrid = m.sgrid / b; m.bg_mu = (m.bg_mu - a) / b;
sig.syn_mix = m;
end
