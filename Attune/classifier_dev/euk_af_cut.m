function [cut, s] = euk_af_cut(F, sig, runtype)
% function [cut, s] = euk_af_cut(F, sig, runtype)
% PE detected = PE:chl above the file's Euk autofluorescence (has_pe's PE:chl cut): the
% Euks form the main low mode of PE:chl among cell-like events (chl:size above the
% detritus cut); the cut is that mode + sig.euk_af_above_mode. Without a clear Euk mode,
% sig.pe_min_PEchl. Used by assign_class_discrete (preserved, all runs) and by
% assign_class_v2 for live files (sig.euk_af_in_v2; Dec 2026). F: attune_features.
% runtype 'pro' or 'PE': mode among events larger than euk_af_min_size first.
% Preserved: CHL-run mode ~ -2.05, cut ~ -1.3; PE-triggered runs record only the brightest
% Euks (EN668 C002N17: mode ~ -1.2, which the fixed cut called Syn).
% Live (300 held-out files, Dec 2026): mode -3.86 to -3.04 (5-95%), found in 292; against
% the old classes, mode + 0.75 put 2,370 Euks above and 2,502 PE euks at or below the cut,
% the fixed -2.2 545 and 4,843 (PE euks to 5th percentile -2.69 in some files); no Syn
% below either. In Pro runs Pro can far outnumber the Euks, and preserved Pro carry more
% green autofluorescence (TN368 C38N24 hi: Pro -0.84, Euks -1.38), so their peak was taken
% for the Euk mode; in PE runs the Syn (SSC ~ -1.3) swamped the Euk peak (AR92 C16N08). Not
% in CHL runs: small Euk-poor runs lost all Euks (EN668 C015N02, EN715 C14N02)
s = struct('mode', NaN, 'n', 0, 'size_restricted', false, 'near_syn', NaN); m = NaN;
cut = sig.pe_min_PEchl;
pechl = F.GL2 - F.BL3;
cell_like = F.BL3 - F.SSC > sig.detritus_max_chlSSC & isfinite(pechl) & F.BL3 > prctile(F.BL3, 10);
if ismember(runtype, {'pro' 'PE'})
    [m, n] = af_mode(pechl(cell_like & F.SSC > sig.euk_af_min_size), sig);
    s.size_restricted = isfinite(m);
end
if ~isfinite(m)
    [m, n] = af_mode(pechl(cell_like), sig);
end
% live (sig.euk_af_near_syn_mode): a mode this close to Syn means Syn swamped the Euk
% peak under the 10%-of-highest threshold; search again with the threshold taken against
% the highest peak below euk_af_max_mode (AR92 14Aug2025(9)/(11) Sample(41): modes -1.38
% and -1.00 put 2,204 and 3,581 Syn below the cut; -2.8 and -3.3 without Syn). 230
% held-out live files: at -1.6 changes only these two (at -2.0 also 8 AR39B, whose
% mode -1.9 was the Pro peak: the new cut fell below Pro)
if isfield(sig, 'euk_af_near_syn_mode') && isfinite(m) && m > sig.euk_af_near_syn_mode
    s.near_syn = m;
    m2 = af_mode(pechl(cell_like), sig, true);
    if isfinite(m2), m = m2; s.size_restricted = false; end
end
s.n = n;
if ~isfinite(m), return, end
s.mode = m;
cut = s.mode + sig.euk_af_above_mode;
end

function [m, n] = af_mode(x, sig, below_only)
% Euk PE:chl mode among cell-like events x; NaN without a clear one. Grid from -4.5 (live
% Euk modes reach -3.9; a grid from -3.5 put 5% of live files on its edge)
m = NaN; n = numel(x);
if n < sig.euk_af_min_n, return, end
g = linspace(-4.5, 1, 276);
d = ksdensity(x, g, 'bandwidth', 0.08);
pk = find(d(2:end-1) > d(1:end-2) & d(2:end-1) >= d(3:end)) + 1;
% below_only: threshold against the highest peak below euk_af_max_mode (Syn left out)
if nargin > 2 && below_only
    pk = pk(g(pk) < sig.euk_af_max_mode);
    if isempty(pk), return, end
    pk = pk(d(pk) >= sig.euk_af_min_peak * max(d(pk)));
else
    pk = pk(d(pk) >= sig.euk_af_min_peak * max(d) & g(pk) < sig.euk_af_max_mode);
end
if isempty(pk), return, end
% the Euk mode: the strongest qualifying peak within euk_af_above_mode of the lowest one
% (AT46 C17N02: a minor bump at -2.36 put the cut inside the main Euk mode at -1.8)
w = pk(g(pk) < g(pk(1)) + sig.euk_af_above_mode);
[~, b] = max(d(w));
m = g(w(b));
end
