function [class, info] = assign_class_v2(fcsdat, fcshdr, ref, cfg, pro_measured)
% function [class, info] = assign_class_v2(fcsdat, fcshdr, ref, cfg, pro_measured)
% Prototype cruise-independent classifier.
%  1. put all channels on the bead-relative scale (attune_features)
%  2. drop events with no chlorophyll signal above the trigger edge
%  3. fit a Gaussian mixture to chlorophyll-containing events in
%     [SSC, BL3, PE:chl, GL2:GL3] and pick the number of components by BIC
%  4. name each component from its mean using pigment signatures that are
%     the same across cruises and seasons (cfg.sig)
%  5. events far from their component (Mahalanobis) are left as 0
% Class codes (names, colours and table groups in class_scheme.m at the Attune root):
%  0 = unassigned, 1 = Euk without PE, 2 = Syn,
%  3 = low-PE crypto (less PE, more red-shifted PE spectrum), 4 = high-PE crypto,
%  5 = Euk with Syn (Syn-like PE, ~one Syn's worth; possible grazers),
%  6 = Euk with PE channels raised by preservation (preserved runs), 7 = Pro,
%  8 = Syn on particle (Syn on or inside a larger particle, ~1 Syn per event;
%      counted separately: not in Syn abundance, size or carbon),
%  10 = low-chl Euk-like cells (identity uncertain),
%  11 = Syn clump (Syn-type PE spectrum and Syn PE:chl, PE and chl several Syn's worth
%      on the Syn line, much larger than Syn; from the catch-all)
%  12 = high side-scatter nano-Euk, 13 = very-low-PE Euk (live; step 35)
%  (9 = heterotrophic bacteria: SYBR runs, assign_class_hbac)
% Rules by class as they stand: CLASSIFIER_RULES.md; removed rules: RETIRED_RULES.md
%
% ref - from bead_reference; cfg - from classifier_config
%
% Nov 2026, classifier redesign prototype

% laser dropout, split Syn (Nov 2026): in EN661 5-6 Feb 2021 (while #LASER2DELAY was 305, with
% slow flow) and single files of EN649 and EN668 the instrument often recorded one Syn as two
% events with the same Time stamp: the blue-laser part (FSC, SSC, BL channels; no green-laser PE)
% and right after it the green-laser part (GL channels; no SSC/chl pulse). Unmerged, the green
% parts were a tiny, chl-poor cluster below the chl trigger (named Syn, or setting the Syn
% reference) and the blue parts were Euks (+34% old classes, +51% v2 over neighbouring files).
% A pair = a blue part (bright PE under blue with Syn-like PE:chl under blue, GL2 far below BL2,
% narrow GL2 pulse) followed within dropout_pair_dt Time units by an event with PE under green
% well above PE under blue (65% of blue parts in the EN661 episode). The pair is merged into the
% blue part's row before anything else: blue-laser channels from the blue part, green-laser
% channels from the green part; the green part's row is then left out (flag 6). Merged blue parts
% have SSC within ~7% of whole Syn in neighbouring files, chl ~23% lower (off-core passage).
% Only in files with at least dropout_min_split pairs: elsewhere the tests flagged real Syn under
% other PE gains (AR92, HRS2609) and preserved runs had blue-only events with no green parts
sig = cfg.sig; n = size(fcsdat, 1);
mergedg = false(n, 1); noblue = false(n, 1); nogreen = false(n, 1); info.n_split_pairs = 0; info.nogreen_min_BL2 = NaN;
pn = {fcshdr.par.name};
% time break (sig.time_break, Dec 2026; time_break.m): event records that go wrong partway
% through the run (Time steps back). Classify the events before the break only; the rest are
% unassigned and their share of the run time comes out of the volume
if isfield(sig, 'time_break') && sig.time_break.on && ~(isfield(sig, 'time_break_inner') && sig.time_break_inner)
    gf_ = 1; if isfield(sig, 'time_burst') && isfield(sig.time_burst, 'gate_frac'), gf_ = sig.time_burst.gate_frac; end
    tbk = time_break('find', fcsdat, fcshdr, sig.time_break, gf_);
    if tbk.found
        cfg.sig.time_break_inner = true;
        if tbk.keep_n >= 100
            [class, info] = assign_class_v2(fcsdat(1:tbk.keep_n, :), fcshdr, ref, cfg, pro_measured);
            [~, class, info] = time_break('pad', tbk, class, info, n);
        else % almost nothing before the break: all unassigned
            class = zeros(n, 1); info = struct('time_break', tbk, 'syn_type', zeros(n, 1, 'uint8'), 'flag', zeros(n, 1, 'uint8'));
            info.time_burst = struct('n', n, 'bins', [], 'median', NaN, 'frac_time', 1);
        end
        return
    end
end
% pre_drop: events known beforehand to be junk, left out of split-Syn pairing, green-loss tests and
% euk_af_cut (set by the retired burst_first pass; time_drop now classifies the kept events only)
pdrop = false(n, 1); if isfield(sig, 'pre_drop') && numel(sig.pre_drop) == n, pdrop = logical(sig.pre_drop(:)); end
fcsdat0 = fcsdat; %as read (split-Syn merging below rewrites green-laser columns): the time_drop run on the kept events starts from it
% PE under green is read from the file parameter of physical GL2 (575/36): file GL2 from
% Aug 2019, file GL1 before (layout 'v2019', ref.chan from attune_config; file GL2 was 620/15)
pea = 'GL2-A';
if isfield(ref, 'chan') && isfield(ref.chan, 'GL2') && ~isempty(ref.chan.GL2), pea = strrep(ref.chan.GL2, '-H', '-A'); end
pew = strrep(pea, '-A', '-W');
if sig.noblue_on && all(ismember({pea 'BL2-A' 'BL3-A' 'SSC-W' 'BL3-W' pew 'Time'}, pn))
    lc = @(d, s) log10(max(d(:, find(strcmp(pn, s), 1)), 1)); wc = @(d, s) d(:, find(strcmp(pn, s), 1));
    % before Aug 2019 (PE on file GL1; split_v2019, Dec 2026) the blue-part PE floor is
    % split_v2019.BL2_below_syn below the median raw BL2-A of the file's green-PE Syn when that
    % is below nogreen_min_BL2 (EN617, RB1904, TN368 Syn BL2-A ~2.3-2.9: at 3.5 only 223 of
    % ~3,000 blue parts of the EN617 24Jul2018A Sample(228) split passed), and pairs must be at
    % least split_v2019.min_pair_frac of the blue parts (split files 0.5-0.9; with the lower
    % floor, dense RB1904 and TN368 files reach 20 chance pairs at 0.05-0.45) and green parts at
    % most split_v2019.max_green_per_pair times the pairs (split files 0.4-8; PE-triggered
    % TN368 10-14 Jul 2019 files with 22-151 pairs: 235-1,770, real Syn dim under blue taken
    % as green parts, 26,000-47,000 per file). Current layout
    % unchanged (lower floors there flagged real Syn under other PE gains: AR92, HRS2609)
    rg = lc(fcsdat, pea); rb = lc(fcsdat, 'BL2-A'); r3 = lc(fcsdat, 'BL3-A');
    min_BL2 = sig.nogreen_min_BL2; min_frac = 0; max_gpp = Inf;
    if ~strcmp(pea, 'GL2-A') && isfield(sig, 'split_v2019')
        gsb = rg > sig.split_min_GL2 & rg - rb > sig.greenloss.syn_min_GL2BL2 & rb - r3 > sig.nogreen_min_BL2BL3 & r3 > 1 & ~pdrop;
        if sum(gsb) >= sig.min_ref_n, min_BL2 = min(min_BL2, median(rb(gsb)) - sig.split_v2019.BL2_below_syn); end
        min_frac = sig.split_v2019.min_pair_frac; max_gpp = sig.split_v2019.max_green_per_pair;
    end
    info.nogreen_min_BL2 = min_BL2;
    blue_part = @(d) lc(d, 'BL2-A') > min_BL2 & lc(d, 'BL2-A') - lc(d, 'BL3-A') > sig.nogreen_min_BL2BL3 & ...
        lc(d, pea) - lc(d, 'BL2-A') < -sig.noblue_min_GL2BL2 & wc(d, pew) < sig.nogreen_max_GL2W;
    green_part = @(d) lc(d, pea) - lc(d, 'BL2-A') > sig.noblue_min_GL2BL2 & wc(d, 'SSC-W') < sig.noblue_max_SSCW & ...
        wc(d, 'BL3-W') < sig.noblue_max_BL3W & lc(d, pea) > sig.split_min_GL2;
    bp = blue_part(fcsdat) & ~pdrop; tm = wc(fcsdat, 'Time');
    ib = find(bp(1:end - 1));
    pr = tm(ib + 1) - tm(ib) <= sig.dropout_pair_dt & rg(ib + 1) - rb(ib + 1) > sig.merge_min_GL2BL2 & rg(ib + 1) > sig.split_min_GL2 & ~bp(ib + 1) & ~pdrop(ib + 1);
    ib = ib(pr);
    info.n_split_pairs = numel(ib);
    if numel(ib) >= sig.dropout_min_split && numel(ib) >= min_frac * sum(bp) && ...
            (isinf(max_gpp) || sum(green_part(fcsdat) & ~pdrop) <= max_gpp * numel(ib))
        gcol = startsWith(pn, 'GL');
        fcsdat(ib, gcol) = fcsdat(ib + 1, gcol);
        mergedg(ib + 1) = true;
        noblue = green_part(fcsdat) & ~mergedg & ~pdrop;  % green parts left unpaired
        nogreen = blue_part(fcsdat) & ~pdrop;    % blue parts left unpaired (merged rows now carry green PE)
    end
    % green-laser signal loss (step 27, Dec 2026): AR98A 7 Nov 2025 00:35-02:43 UTC
    % (6Nov2025_alt_Pro(13) Sample(77)-(114)): many Syn lost every green-laser signal (GL1-GL4)
    % but kept SSC, chl and PE under blue, unchanged from whole Syn. Up to 4,677 blue-only
    % events per file (~40 normally, Syn + blue-only near the usual ~18,000), yet only 22-26
    % pairs where any (not a delay split). Unhandled, most went to Euk (class 1, up to +93%),
    % some to Pro. A green-loss file has at least greenloss.min_n blue parts, they are
    % greenloss.min_frac to max_frac of blue parts + green-PE Syn, split pairs are fewer than
    % greenloss.max_pair_frac of the blue parts (EN661 split files: most blue parts paired)
    % and, below, the blue parts sit where the Syn do in SSC and chl. Nothing changes here:
    % the blue parts go through the fit and rules as before (leaving them out moved the
    % mixture in AR104 files with ~150 of them: Euk +1,000, Pro -2,300); at the end those
    % that are Syn on the blue-laser features become Syn (greenloss_syn), so no other event
    % changes class
    G = sig.greenloss;
    if G.on
        gs = rg > sig.split_min_GL2 & rg - rb > G.syn_min_GL2BL2 & ~pdrop;
        nb = sum(bp); nsyn = sum(gs);
        info.n_blue_only = nb;
        info.greenloss = nb >= G.min_n && nb >= G.min_frac * (nb + nsyn) && nb <= G.max_frac * (nb + nsyn) && ...
            info.n_split_pairs < G.max_pair_frac * nb;  % max_frac (AR98A up to 0.65): EN688 OTZ Euk(5), 9,474 blue-only Euks and 24 Syn
        % ... and the blue parts as a whole sit where the green-PE Syn do in SSC and chl
        % (median raw log10 within max_med_diff; AR98A SSC -0.02 to -0.07, chl +0.07 to +0.18;
        % EN661 bead-check runs, whose blue parts are not Syn, SSC +0.8: left alone)
        for ch = {'SSC-A' 'BL3-A'}
            if info.greenloss && ismember(ch{1}, pn) && nsyn > 0
                x = lc(fcsdat, ch{1}); info.greenloss = abs(median(x(bp)) - median(x(gs))) <= G.max_med_diff;
            end
        end
        if info.greenloss, gl_cand = blue_part(fcsdat) & ~pdrop; end  % after any merge: the blue parts left
    end
end
if ~isfield(info, 'greenloss'), info.greenloss = false; info.n_blue_only = NaN; end
if ~info.greenloss, gl_cand = false(n, 1); end
info.n_syn_greenloss = 0; info.greenloss_frac_syn = 0; greenloss_syn = false(n, 1);
info.n_merged = sum(mergedg); info.n_unpaired_blue = sum(nogreen);
[F, finfo] = attune_features(fcsdat, fcshdr, ref);
n = height(F);
class = zeros(n, 1);
% size: SSC, switching to scatter through the OD2 filter (GL1) for large particles.
% SSC-H does not clip; it rolls off gradually from ~10x the 1 um bead while GL1
% stays linear. As in batch_mergedSSC2volume, SSC and GL1 each relative to their
% own 1 um bead peak are taken as equivalent (no fitted offset): GL1 above
% cfg.gl1_merge_bead(2) x the 1 um bead, a continuous blend from SSC to GL1 between
% cfg.gl1_merge_bead(1) and (2) (merge_scatter_size; bead units, so the window does
% not move with the GL1 voltage; was raw GL1-H 500-1000 counts; linear mean of the
% two until Dec 2026, which left a gap in Euk sizes at 2x the bead)
% Only where GL1 is OD2 green scatter: cfg.gl1_is_od2_scatter (set per cruise from
% attune_config(cruise).OD2 == "GL1"), ref.OD2 when bead_reference knew the cruise,
% and GL1 actually measured (no green scatter channel before Aug 2019, when OD2 sat
% on SSC or nowhere: size is SSC alone)
F.size = F.SSC;
use_gl1 = cfg.gl1_is_od2_scatter && any(isfinite(F.GL1)) && (~isfield(ref, 'OD2') || strcmpi(ref.OD2, 'GL1'));
info.size_from_gl1 = use_gl1;
if use_gl1
    F.size = merge_scatter_size(F.SSC, F.GL1, cfg.gl1_merge_bead);
end
sig = cfg.sig;
% trigger edges in bead-relative units; events pile up just above them
edge = struct();
trigs = [finfo.trigger finfo.trigger2]; levels = [finfo.trigger_level finfo.trigger2_level];
for t = 1:2
    ch = char(regexp(trigs(t), '(?<=_)\w+$', 'match', 'once'));
    if ~isempty(ch) && isfield(finfo.floor, ch)
        edge.(ch) = finfo.floor.(ch) + log10(levels(t)) - log10(cfg.floor_raw);
    end
end
info.trigger_edges = edge;
info.floor = finfo.floor;

% pigment present: chlorophyll clear of its trigger edge, or PE clearly
% detected (OR_GL2 triggering picks up dim Syn by PE alone)
chl_min = sig.chl_min;
if isfield(edge, 'BL3'), chl_min = max(chl_min, edge.BL3 + sig.trigger_margin); end
% merged chl (sig.chl_fill, 18 Dec 2026; user call): where BL3-H saturates (Pro-setting runs:
% BL3 at 400 V on AR95, ceiling 2.27; AR104 regular runs at 410 V from ~6 um; 0.6-1.2% of the
% events), chl comes from GL4 (680/40 under the green laser), so every rule (PE:chl, chl:size,
% the mixture, the Euk lines and cuts, class 12, large_euk) sees one chl. BL3 on GL4 by a robust
% reduced-major-axis line through this file's no-PE events with neither channel saturated
% (gl4_chl; at least chl_fill.min_n, correlation at least chl_fill.min_r; AR95/AR104/AR92/EN727/
% HRS2303: BL3 = 0.4-0.6 + 0.91-0.97 GL4, r >= 0.94 in every file), never below the capped BL3.
% No-PE only: PE cells sit on their own branch, GL4 raised by PE passing green-laser energy to
% chl (~0.8 log below the no-PE line in BL3), so the fill would overstate their chl. Branch by
% GL2 - GL4: no-PE Euks -4 to -2, Syn, cryptos and clumps above -2 (chl_fill.max_GL2GL4), every
% cruise surveyed (bead-relative units); GL2-saturated events are left out (their GL2 - GL4
% slides down toward the Euks as GL4 brightens). Events with both BL3 and GL4 saturated, and
% saturated PE cells, keep the capped BL3. F.BL3_raw keeps the measured value.
% Soft clipping (chl_fill.soft_frac, 19 Dec 2026; user call): BL3-H compresses before it clips.
% AR95, 78 files, ~105,000 no-PE events: binned by GL4-predicted chl, measured BL3 leaves the
% GL4 line about 0.08 log below the BL3-H maximum; binned by measured BL3, events pile up from
% 0.89 of the maximum (900-1,000 per 0.01 log below it, 1,361 at 0.89-0.91 rising to 3,295 at
% 0.95-0.98), most of them unflagged by sat_frac (0.98), so the filled chl left a gap above the
% ceiling. Events at or above soft_frac of the maximum are left out of the fits and take the
% larger of measured and GL4 chl
F.BL3_raw = F.BL3;
info.chl_fill = struct('n', 0, 'n_sat', 0, 'fit', [NaN NaN NaN], 'ceil', NaN, 'line', 0);
chl_filled = false(n, 1);
if isfield(sig, 'chl_fill') && sig.chl_fill.on && isfield(finfo.col, 'GL4') && finfo.col.GL4 > 0 && finfo.col.BL3 > 0
    CF = sig.chl_fill;
    satB0 = sat_col(fcsdat, finfo.col.BL3, sig.sat_frac);
    softB = satB0; if isfield(CF, 'soft_frac'), softB = satB0 | sat_col(fcsdat, finfo.col.BL3, CF.soft_frac); end
    nopeb = F.GL2 - F.GL4 < CF.max_GL2GL4 & ~sat_col(fcsdat, finfo.col.GL2, sig.sat_frac) & ~pdrop;
    [F.BL3, info.chl_fill.fit, chl_filled, info.chl_fill.line] = gl4_chl(F, nopeb, softB, sat_col(fcsdat, finfo.col.GL4, sig.sat_frac), ...
        finfo.floor.GL4, chl_min, CF.min_n, CF.min_r, nopeb, satB0, CF);
    info.chl_fill.n = sum(chl_filled); info.chl_fill.n_sat = sum(satB0);
    if any(satB0), info.chl_fill.ceil = min(F.BL3_raw(satB0)); end
end
info.trace.chl_filled = chl_filled;
F.PEchl = F.GL2 - F.BL3;
F.GL2GL3 = F.GL2 - F.GL3;
F.chlSSC = F.BL3 - F.size;
% PE:chl cut per file from the Euk autofluorescence mode (euk_af_cut; live files,
% sig.euk_af_in_v2, Dec 2026; preserved runs set sig.pe_min_PEchl before calling v2)
info.euk_af = struct('mode', NaN, 'n', 0, 'size_restricted', false);
if isfield(sig, 'euk_af_in_v2') && sig.euk_af_in_v2
    rt_ = 'CHL'; if pro_measured, rt_ = 'pro'; end
    [sig.pe_min_PEchl, info.euk_af] = euk_af_cut(F(~pdrop, :), sig, rt_);
end
info.pe_min_PEchl = sig.pe_min_PEchl;
pe_min = sig.pe_min_GL2;
if isfield(edge, 'GL2'), pe_min = max(pe_min, edge.GL2 + sig.trigger_margin); end
has_pe = F.GL2 > pe_min & F.PEchl > sig.pe_min_PEchl & F.BL3 > sig.chl_min;
% split-Syn parts (merged green parts, unpaired parts) are left out of every rule
has_pe(noblue | nogreen | mergedg) = false;
has_chl = (F.BL3 > chl_min | has_pe) & F.SSC > finfo.floor.SSC + 0.1 & ~noblue & ~nogreen & ~mergedg;
% time burst (sig.time_burst, Dec 2026): a short stretch of the run with many times the
% usual event rate is junk passing through (AR92 14Aug2025(11) Sample(41): 1,555 events, 11%
% of the file, in 1.4% of the run time; a flat PE:chl -1.0 line of 'PE euks' and
% 'Syn' across all sizes, user call 12 Dec 2026). Its events are left out of every rule
% (unassigned). Bins: time_burst.n_bins over the run; a bin is a burst when its count
% is above ratio x the median bin and median + z x sqrt(median), with median >= min_median,
% and not among the first or last edge_bins; the removed share of run time comes out of the
% volume (frac_time). Bursts of one cell type count too: HRS2303 2May2023(3) Sample(9) Euk
% 7,798/mL with its burst, 1,720 without, neighbours 1,115-2,165 (10 held-out bursts, 13 Dec 2026)
info.time_burst = struct('n', 0, 'bins', [], 'median', NaN, 'frac_time', 0); %frac_time: share of the run time removed (equal-time bins); process_cruise keeps it as class_meta.time_burst_frac and the tables take it out of the volume
time_burst = false(n, 1);
if isfield(sig, 'time_burst') && any(strcmp(pn, 'Time'))
    TB = sig.time_burst; tt = fcsdat(:, find(strcmp(pn, 'Time'), 1));
    if isfield(TB, 'gate_frac') && TB.gate_frac < 1 % preserved: bins over the time gate only (last gate_frac of acquisition, as process_cruise time_gate)
        full = 1000 * etime(datevec([fcshdr.date ' ' fcshdr.stoptime]), datevec([fcshdr.date ' ' fcshdr.starttime]));
        be = linspace(full * (1 - TB.gate_frac), full, TB.n_bins + 1);
        info.time_burst.t0 = 0; %run start (acquisition start) for the review's timing panel; live runs: the first event
    else
        be = linspace(min(tt), max(tt), TB.n_bins + 1); info.time_burst.t0 = be(1);
    end
    [hc, ~, bi] = histcounts(tt, be);
    mh = median(hc); info.time_burst.median = mh;
    info.time_burst.edges = be; info.time_burst.counts = hc; %bin edges (Time-channel units) and counts, for the review's timing panel (review_frame)
    if mh >= TB.min_median
        bb = find(hc > TB.ratio * mh & hc > mh + TB.z * sqrt(mh));
        % junk bursts (time_burst.junk_ratio, 27 Dec 2026): a lower ratio when at least
        % junk_frac of the bin's excess over the median is junk-like: no chl, or chl within
        % junk_chl_above of the chl trigger (share of burst excess: AR70B 17Nov2022(29) S50 0.84,
        % AR43 11Mar2020a S112 0.96, EN608 S32 0.99; EN712 S20 Euk pulses 0.01, S22 0.26).
        % EN608 31Jan2018B Sample(32): a ~3x junk burst carried a GL2 trigger pile into Syn.
        % Pulses of ordinary Euks (EN712 09Feb2024(1) Sample(20)/(22): 4-6x Euk, Syn flat, same
        % chl/SSC/PE as the file's other Euks; likely colonies breaking up) keep the ratio test
        % (user call 27 Dec 2026)
        info.time_burst.junk_bins = []; bj = []; jd = false(size(hc));
        if isfield(TB, 'junk_ratio')
            hj = histcounts(tt(~(has_chl & F.BL3 > chl_min + TB.junk_chl_above)), be); mj = median(hj);
            jd = (hj - mj) >= TB.junk_frac * (hc - mh); %bins whose excess is mostly junk-like
            bj = find(hc > TB.junk_ratio * mh & hc > mh + TB.z * sqrt(mh) & jd);
        end
        eb_ = @(x) x(x > TB.edge_bins & x <= TB.n_bins - TB.edge_bins); %edge_bins 0: the run's start counts too (AR92 14Aug2025(9) Sample(41): 6,917 junk events in the first 4%)
        bb = eb_(bb); bj = eb_(bj);
        % washout (time_burst.ext_z): grow each burst into the neighbouring bins while their rate
        % stays above median + ext_z x sqrt(median) (AR92 14Aug2025(9) Sample(41): the start-of-run
        % burst fades over the next ~10% of the run, carrying 90% of the band left after it).
        % Junk bursts grow only into bins whose excess is also mostly junk (HRS2303 04May2023(7)
        % Sample(38): a Euk pulse next to a junk burst stays in)
        if isfield(TB, 'ext_z')
            hi = hc > mh + TB.ext_z * sqrt(mh);
            bb = tb_grow(bb, hi); bj = tb_grow(bj, hi & jd);
        end
        info.time_burst.junk_bins = setdiff(bj, bb); bb = union(bb, bj);
        time_burst = ismember(bi, bb); info.time_burst.n = sum(time_burst); info.time_burst.bins = bb; info.time_burst.frac_time = numel(bb) / TB.n_bins;
    end
    has_chl(time_burst) = false; has_pe(time_burst) = false;
end
% slow flow (sig.slow_flow, Dec 2026): stretches where every particle crosses the beams 10-20x
% slower than usual (AR29 23-29 Apr 2018: FSC A/H of fluorescent events 5-20 per bin against
% 1.1-1.3; ~294,000 of ~305,000 AR29 bins below 1.5, ~11,000 at 5-20, few between). Then the
% volume is not what the pump reports (fluorescent-event rate 0.27-1.93x the same file's
% normal bins), SSC reads +0.2-0.3 log, GL1:GL3 +0.15 and the Syn PE ratio shifts (same file,
% same water), and Syn split into blue and green events. Bins on the time-burst grid whose
% fluorescent events (chl or PE more than fl_above above its minimum) have median FSC A/H
% above max_AH are slow; bins with
% fewer than min_n of them take the state of the nearest bins with enough (slow when those on
% both sides are slow); guard bins on each side join. Slow events are handled as time-burst
% events (unassigned, left out of every rule, split pairing included (time_drop); their run
% time out of the volume through time_burst.frac_time); slow_flow.frac_time is their share of
% run time on its own (class_meta.slow_flow_frac; a file above exclude_file_above is excluded
% by default: review page, tables). Preserved runs (discrete_config): measured over the time
% gate and reported only (slow_flow.act false), not yet checked there
info.slow_flow = struct('bins', [], 'frac_time', 0, 'n', 0, 'AH', [], 'SSC_AH', [], 'bins_fl', [], 'bins_ssc', []);
if isfield(sig, 'slow_flow') && sig.slow_flow.on && isfield(info.time_burst, 'edges') && all(ismember({'FSC-A' 'FSC-H' 'Time'}, pn))
    SF = sig.slow_flow; be_ = info.time_burst.edges; nbn = numel(be_) - 1;
    [~, ~, bi_] = histcounts(fcsdat(:, find(strcmp(pn, 'Time'), 1)), be_);
    ah_ = fcsdat(:, find(strcmp(pn, 'FSC-A'), 1)) ./ max(fcsdat(:, find(strcmp(pn, 'FSC-H'), 1)), 1);
    fl_ = (F.BL3 > chl_min + SF.fl_above | F.GL2 > pe_min + SF.fl_above) & bi_ > 0; %clearly fluorescent, pre_drop events included; (the trigger-level pile, ~87% of AR29 events, has normal pulses throughout)
    mAH = nan(1, nbn);
    for i = 1:nbn, e_ = fl_ & bi_ == i; if sum(e_) >= SF.min_n, mAH(i) = median(ah_(e_)); end, end
    v_ = isfinite(mAH); s_ = v_ & mAH > SF.max_AH;
    for i = find(~v_)
        a_ = find(v_(1:i - 1), 1, 'last'); b_ = find(v_(i + 1:end), 1) + i; sl_ = [];
        if ~isempty(a_), sl_(end + 1) = s_(a_); end %#ok<AGROW>
        if ~isempty(b_), sl_(end + 1) = s_(b_); end %#ok<AGROW>
        s_(i) = ~isempty(sl_) && all(sl_);
    end
    % SSC pulse shape (slow_flow.ssc_*, Dec 2026): bins whose events with SSC-A and SSC-H above
    % ssc_min_raw (raw counts, as flow_qc) have median SSC A/H above ssc_max_AH in at least
    % ssc_min_run adjacent bins. Catches the SSC fault (SSC A/H ~2.4 through a stretch or a
    % whole run, SSC-H falling, fluorescent FSC A/H near normal: RB1904 16May2019a S18-S39 on
    % and off mid-run; EN655, EN657, EN685, EN687 whole runs; Syn -0.3 to -1.0 log, Syn size
    % +0.2-0.7 against neighbouring runs) and mild slow flow (SSC A/H 2-3). Normal bins: median
    % 1.01, 99th percentile 1.31 (TN368 1.47); runs of 3 drop TN368's scattered single bins
    % (every 5th underway file, 33,264 files; user call 24 Dec 2026)
    mSSC = nan(1, nbn); s2_ = false(1, nbn);
    if isfield(SF, 'ssc_max_AH') && all(ismember({'SSC-A' 'SSC-H'}, pn))
        sa_ = fcsdat(:, find(strcmp(pn, 'SSC-A'), 1)); sh_ = fcsdat(:, find(strcmp(pn, 'SSC-H'), 1));
        okS_ = sa_ > SF.ssc_min_raw & sh_ > SF.ssc_min_raw & bi_ > 0; rS_ = sa_ ./ max(sh_, 1);
        for i = 1:nbn, e_ = okS_ & bi_ == i; if sum(e_) >= SF.ssc_min_n, mSSC(i) = median(rS_(e_)); end, end
        v2_ = isfinite(mSSC); h_ = v2_ & mSSC > SF.ssc_max_AH;
        for i = find(~v2_) % sparse bins inside a stretch join it
            a_ = find(v2_(1:i - 1), 1, 'last'); b_ = find(v2_(i + 1:end), 1) + i;
            h_(i) = ~isempty(a_) && ~isempty(b_) && h_(a_) && h_(b_);
        end
        x_ = diff([0 h_ 0]); r0_ = find(x_ == 1); r1_ = find(x_ == -1) - 1;
        for r = find(r1_ - r0_ + 1 >= SF.ssc_min_run), s2_(r0_(r):r1_(r)) = true; end
    end
    fl1_ = s_; s_ = s_ | s2_;
    for g_ = 1:SF.guard, s_ = s_ | [s_(2:end) false] | [false s_(1:end - 1)]; end
    sb_ = find(s_); slow_ = ismember(bi_, sb_) & bi_ > 0;
    info.slow_flow = struct('bins', sb_, 'frac_time', numel(sb_) / nbn, 'n', sum(slow_), 'AH', mAH, 'exclude_above', SF.exclude_file_above, 'act', ~isfield(SF, 'act') || SF.act, ...
        'SSC_AH', mSSC, 'bins_fl', find(fl1_), 'bins_ssc', find(s2_)); %AH: fluorescent FSC A/H per bin; SSC_AH: SSC A/H per bin; bins_fl / bins_ssc: bins found by each test (before guard bins)
    if any(slow_) && (~isfield(SF, 'act') || SF.act) % act false (preserved runs): measured and reported only
        time_burst = time_burst | slow_;
        info.time_burst.bins = union(info.time_burst.bins(:)', sb_(:)');
        info.time_burst.n = sum(time_burst); info.time_burst.frac_time = numel(info.time_burst.bins) / nbn;
        has_chl(slow_) = false; has_pe(slow_) = false;
    end
end
% no-event gap (sig.time_gap, 27 Dec 2026): a stretch inside the run where events nearly stop
% and then resume, so no sample passed but the run time still counts (preserved TN368
% 17July2019 PE C128N08/N12/N16: 8-22% of the counted window empty, then a burst as events
% resume; EN668 C002N17 two_runs: two runs in one file, 37% between). On the time-burst grid,
% bins with fewer than max_frac x the median and median - z x sqrt(median) events, between
% the first and the last ordinary bin (empty bins at the start are late_start's, those after
% the last event at the end of a preserved counted window are not a stoppage), in runs of
% at least min_run, are gap bins: their events (few) are left out like burst events and
% their time out of the volume (time_burst.frac_time). Their share of run time also counts
% as flow fault (slow_flow.frac_time, bins_gap): above slow_flow.exclude_file_above a live
% file is excluded by default. Scan, 27 Dec 2026: 4 of 3,885 preserved CHL/PE/Pro runs, none
% of 16,221 underway files (every 10th) had such a stretch mid-run
info.time_gap = struct('bins', [], 'frac_time', 0);
if isfield(sig, 'time_gap') && sig.time_gap.on && isfield(info.time_burst, 'counts') && isfinite(info.time_burst.median) && info.time_burst.median >= sig.time_burst.min_median
    TG = sig.time_gap; hc_ = info.time_burst.counts; mh_ = info.time_burst.median; nb_ = numel(hc_);
    lo_ = hc_ < TG.max_frac * mh_ & hc_ < mh_ - TG.z * sqrt(mh_);
    ok_ = find(~lo_); in_ = false(size(lo_)); if numel(ok_) >= 2, in_(ok_(1):ok_(end)) = true; end
    lo_ = lo_ & in_; x_ = diff([0 lo_ 0]); r0_ = find(x_ == 1); r1_ = find(x_ == -1) - 1; g_ = false(size(lo_));
    for r = find(r1_ - r0_ + 1 >= TG.min_run), g_(r0_(r):r1_(r)) = true; end
    gb_ = find(g_);
    if ~isempty(gb_)
        [~, ~, bg_] = histcounts(fcsdat(:, find(strcmp(pn, 'Time'), 1)), info.time_burst.edges);
        tg_ = ismember(bg_, gb_) & bg_ > 0;
        time_burst = time_burst | tg_; has_chl(tg_) = false; has_pe(tg_) = false;
        info.time_burst.bins = union(info.time_burst.bins(:)', gb_(:)');
        info.time_burst.n = sum(time_burst); info.time_burst.frac_time = numel(info.time_burst.bins) / nb_;
        info.time_gap = struct('bins', gb_, 'frac_time', numel(gb_) / nb_);
        info.slow_flow.bins_gap = gb_; info.slow_flow.bins = union(info.slow_flow.bins(:)', gb_(:)');
        info.slow_flow.frac_time = numel(info.slow_flow.bins) / nb_;
    end
end
info.trace.time_burst = time_burst;
% bead events (sig.bead_ev, Dec 2026): calibration beads carried over into a sample sit at the
% bead runs' own positions in every channel, far tighter than any cell group (EN608 01Feb2018(1)
% C015N03 PE: 26 events of the 0.5 um bead, GL2 SD 0.035, made Syn by the catch-all; 38 in the
% paired CHL run). Events within bead_ev.tol of a bead population on every tested channel stay
% unassigned, whatever a later rule makes them
info.trace.bead_ev = bead_events(F, ref, sig);
info.n_bead_ev = sum(info.trace.bead_ev);
% late start (sig.late_start, Dec 2026): the run begins with particle-free fluid and the
% sample arrives later, mixing in (AR28B 03Apr2018A, all 200 runs: no cells for 36-56 s of
% 120, then a front reaching ~0.6 of full rate within seconds and a slow rise; 04Apr2018A
% runs are flat from the start). As for time bursts, events before the cut are left out of
% every rule (unassigned) and their share of the run time comes out of the volume
% (frac_time; process_cruise class_meta.late_start_frac, AttuneTable LateStart_frac).
% Bins: late_start.n_bins over the run, counts of chl-bearing events chl_above over the
% chl floor (trigger-level noise keeps its rate in the gap); plateau = median of
% the last plateau_bins. Late when the first start_bins hold at most start_ratio x plateau
% (plateau >= min_plateau). Cut: end of the last bin whose 3-bin mean is below reach x
% plateau. Gated only when the cut is within the first max_cut_bins; otherwise the rate
% never levels off (EN644 23Aug2019g, still rising at the end) and the run is only flagged
% (flag 2: not corrected, a review/exclude candidate). AR28B: 182 of 189 late runs gated,
% counts x1.54 (median); 0 of 3,628 other AR28B runs and 10 of 1,808 runs from other
% cruises late (4 gated).
info.late_start = struct('flag', 0, 'frac_time', 0, 'n', 0, 'cut', NaN, 'plateau', NaN); %flag 0 none, 1 gated, 2 late without a plateau (not gated)
late_start = false(n, 1);
if isfield(sig, 'late_start') && any(strcmp(pn, 'Time')) && ~(isfield(sig.time_burst, 'gate_frac') && sig.time_burst.gate_frac < 1)
    LS = sig.late_start; tt = fcsdat(:, find(strcmp(pn, 'Time'), 1));
    be = linspace(min(tt), max(tt), LS.n_bins + 1);
    hc = histcounts(tt(has_chl & F.BL3 > chl_min + LS.chl_above), be); %cells clear of the trigger-level noise, which runs on through the gap
    pl = median(hc(end - LS.plateau_bins + 1:end)); info.late_start.plateau = pl;
    if pl >= LS.min_plateau && mean(hc(1:LS.start_bins)) <= LS.start_ratio * pl
        s = movmean(hc, 3); c = find(s(1:LS.max_cut_bins) < LS.reach * pl, 1, 'last');
        if isempty(c) || c < LS.max_cut_bins
            if isempty(c), c = LS.start_bins; end
            late_start = tt < be(c + 1);
            info.late_start.flag = 1; info.late_start.cut = be(c + 1); info.late_start.n = sum(late_start);
            info.late_start.frac_time = c / LS.n_bins;
            % burst bins inside the cut: their time is already out of the volume
            if info.time_burst.frac_time > 0
                info.time_burst.frac_time = sum(info.time_burst.edges(info.time_burst.bins) >= be(c + 1)) / sig.time_burst.n_bins;
            end
            has_chl(late_start) = false; has_pe(late_start) = false;
        else
            info.late_start.flag = 2;
        end
    end
end
info.trace.late_start = late_start;
% start transient (sig.start_transient, 16 Dec 2026): junk that fills its own part of
% chl vs PE at the start of the run and fades (AR28B 06Apr2018A Sample(207), EN627 5Feb2019c
% Sample(185)). Cells of BL3 x GL2 (w log units, 3x3 smoothed) whose count in the first win of
% the run is >= min_n and > ratio x the rate over the second half are flagged; the cut is the
% first time bin from which the flagged cells stay within end_ratio x their plateau rate. As
% for late starts, every event before the cut is left out of every rule and that time comes
% out of the volume; no decay within max_end: no cut, flag 2 (review).
info.start_transient = struct('flag', 0, 'frac_time', 0, 'n', 0, 't_end', 0, 'ratio', NaN);
start_tr = false(n, 1);
if isfield(sig, 'start_transient') && any(strcmp(pn, 'Time')) && ~(isfield(sig.time_burst, 'gate_frac') && sig.time_burst.gate_frac < 1)
    tt = fcsdat(:, find(strcmp(pn, 'Time'), 1));
    % burst bins that run unbroken from the run start stay in view of st_detect: they are the
    % transient's own excess (at time_burst.ratio 2.5, EN712 09Feb2024(1) Sample(17) and
    % 10Feb2024(2) Sample(42) bins 1-4 became bursts and hid the transient, which then cut at
    % bin 4 instead of 12, Dec 2026)
    stv_ = ~time_burst;
    if isfield(info.time_burst, 'edges') && ~isempty(info.time_burst.bins)
        bb0_ = sort(info.time_burst.bins(:)'); k0_ = find(bb0_ ~= 1:numel(bb0_), 1) - 1; if isempty(k0_), k0_ = numel(bb0_); end
        if k0_ > 0, stv_ = stv_ | (tt < info.time_burst.edges(k0_ + 1)); end
    end
    [mst, sti] = st_detect(tt, [F.BL3 F.GL2], stv_, sig.start_transient);
    info.start_transient.ratio = sti.ratio;
    if sti.capped, info.start_transient.flag = 2; end
    if sti.n > 0 && isfield(info.time_burst, 'edges') && numel(info.time_burst.edges) > 1
        % handled as a time burst at the run's start: the time_burst bins up to the cut join the
        % burst bins (review pages, QC flag and TimeBurst_frac volume as for bursts); bins
        % inside a late start's cut are already out of the volume and are left out
        be_ = info.time_burst.edges; nb_ = numel(be_) - 1;
        tcut = be_(1) + sti.t_end * (be_(end) - be_(1));
        sb = find(be_(2:end) <= tcut + eps(tcut));
        if info.late_start.flag == 1, sb = sb(be_(sb) >= info.late_start.cut); end
        if ~isempty(sb)
            [~, ~, bi_] = histcounts(tt, be_);
            start_tr = ismember(bi_, sb) & ~time_burst;
            bb_ = union(info.time_burst.bins(:)', sb(:)');
            time_burst = time_burst | start_tr; info.time_burst.bins = bb_; info.time_burst.n = sum(time_burst);
            if info.late_start.flag == 1, info.time_burst.frac_time = sum(be_(bb_) >= info.late_start.cut) / nb_; else, info.time_burst.frac_time = numel(bb_) / nb_; end
            info.start_transient.flag = 1; info.start_transient.t_end = sti.t_end; info.start_transient.n = sum(start_tr);
            info.start_transient.frac_time = numel(sb) / nb_; %part of time_burst.frac_time
            has_chl(start_tr) = false; has_pe(start_tr) = false;
            info.trace.time_burst = time_burst;
        end
    end
end
info.trace.start_transient = start_tr;
% time tests first (time_drop.m, v2 2026-12-30b / discrete 2026-12-30g): the tests above use only
% features, trigger edges and the chl/PE floors. time_tests_only: return here (preserved wrapper: it then drops
% the events itself, with the time gate). time_drop (live): with any events left out, classify
% once more on the kept events only and merge; junk decides nothing (user calls 15 and 30 Dec 2026).
% Replaces burst_first (15 Dec), which re-ran with the junk left out of split pairing, green-loss
% tests and euk_af_cut only. Live hold-out (300 files): 13 change, 11 by < 20 events; HRS2303
% 2May2023(3) S9 Euk 635 -> 884 (no false Euk chl gap from the burst), 04May2023(7) S38 3,402 ->
% 3,234 (gap now found; the cut low-chl cloud is particles, user call 30 Dec 2026)
if isfield(sig, 'time_tests_only') && sig.time_tests_only
    class = zeros(n, 1); info.features = F; info.syn_type = zeros(n, 1, 'uint8'); info.flag = zeros(n, 1, 'uint8');
    return
end
drop_ = time_burst | late_start | start_tr;
if isfield(sig, 'time_drop') && sig.time_drop && ~(isfield(sig, 'time_drop_inner') && sig.time_drop_inner) && any(drop_)
    info.features = F; info.syn_type = zeros(n, 1, 'uint8'); info.flag = zeros(n, 1, 'uint8');
    if sum(~drop_) < 100 % almost nothing kept: all unassigned
        class = zeros(n, 1); return
    end
    [class2, info2] = assign_class_v2(fcsdat0(~drop_, :), fcshdr, ref, time_drop('off', cfg), pro_measured);
    info = time_drop('merge', info, info2, ~drop_);
    class = zeros(n, size(class2, 2), 'like', class2); class(~drop_, :) = class2;
    return
end
X = [F.size F.BL3 F.PEchl F.GL2GL3];
X = X(has_chl, :);
info.n_has_chl = sum(has_chl);
% chl pulse shape (Nov 2026): small single cells give short BL3 pulses, like Syn
% (log10 A/H about 0). In AR95 Pro runs a second group of faint, small, no-PE
% signals with wide pulses (log A/H about 0.3-0.4, 150-550 per file, also present
% under rich Pro clusters) sat among the Pro and was counted as Pro (24% of v2 Pro
% in 21Oct AltPro(24)). Pulse shape is judged against small PE-bearing events
% (mostly Syn; 99th percentile 0.06-0.15 above their median). Events more than
% pro_max_AH_above_ref above that are 'wide' (NaN reference or column: none)
info.pulse_ref_AH = NaN;
wide = false(n, 1);
if ismember('BL3_AH', F.Properties.VariableNames)
    rs = has_pe & F.BL3 > chl_min + 0.5 & F.size < sig.syn_size_default + sig.pulse_ref_size_above & isfinite(F.BL3_AH);
    if sum(rs) >= sig.min_ref_n, info.pulse_ref_AH = median(F.BL3_AH(rs)); end
    wide = F.BL3_AH > info.pulse_ref_AH + sig.pro_max_AH_above_ref; %false where the reference is NaN
end
info.trace.wide_pulse = wide;
% in Pro-setting files, small dim no-PE events with wide pulses are left out of the
% mixture fit (they are still assigned with it), so they neither pull Pro components
% into the smear nor stop a small compact Pro cluster from getting its own
% component (AR95 19Oct AltPro(30) Pro(10))
fitok = true(size(X, 1), 1);
if pro_measured
    wx = wide & ~has_pe & F.BL3 < sig.pro_max_BL3;
    fitok = ~wx(has_chl);
end
info.n_fit_wide_excluded = sum(~fitok);
if size(X, 1) < sig.min_ref_n
    info.ncomp = 0; info.comp = table;
    info.syn_type = zeros(n, 1, 'uint8'); info.flag = zeros(n, 1, 'uint8'); info.features = F; %nothing assigned
    info.euk_chl_gap = -Inf; info.n_euk_below_gap = 0; info.syn_rescued = 0; info.n_euk_synpe = 0; info.n_noblue = sum(noblue); info.n_syn_noblue = 0; info.n_syn_nogreen = sum(nogreen); info.dropout_frac_syn = NaN;
    return
end

% fit on a subsample, choose K by BIC
sd = cfg.seed;
rng(sd, 'twister') %same fit in serial runs and on parallel workers (whose default generator differs)
nfit = min(size(X, 1), cfg.gmm_max_fit);
% trigger-noise pile (Nov 2026): in files run without Pro settings, no-PE events
% just above the chl trigger edge can be most of the file (AR34B, RB1904, EN627:
% 60-98% of chl events; post-2019 non-Pro files < 25%). Fitted at full weight they
% take nearly every component, real Syn are absorbed and a few high-PE cryptos get
% named Syn. Where the pile is over edge_pile_max_frac of the events, it enters the
% fit sample with at most edge_pile_fit_ratio x the other events (all events are
% still assigned with the fitted model; the Pro-tail rule below handles the pile)
pile = false(size(X, 1), 1);
if ~pro_measured && isfield(edge, 'BL3')
    pile = ~has_pe(has_chl) & X(:, 2) < edge.BL3 + sig.edge_pro_band;
end
info.edge_pile_frac = mean(pile);
info.edge_pile_capped = info.edge_pile_frac > sig.edge_pile_max_frac;
if info.edge_pile_capped
    ip = find(pile); in = find(~pile);
    % ... but enough events in all to fit the largest mixture (20 per component)
    npf = max(round(sig.edge_pile_fit_ratio * numel(in)), 20 * max(cfg.gmm_K) - numel(in));
    ip = ip(randperm(numel(ip), min(numel(ip), npf)));
    pool = [in; ip];
    nfit = min(numel(pool), cfg.gmm_max_fit);
    Xfit = X(pool(randperm(numel(pool), nfit)), :);
elseif all(fitok)
    Xfit = X(randperm(size(X, 1), nfit), :);
else
    idx = find(fitok);
    nfit = min(numel(idx), cfg.gmm_max_fit);
    Xfit = X(idx(randperm(numel(idx), nfit)), :);
end
% split mode (sig.split.on, Dec 2026 prototype): the mixture is fitted to PE events only
% (Syn, crypto, PE euks and any Euks carrying PE); no-PE events go straight to the
% density-basin rules (no-PE block below). Too few PE events (fewer than 20 x the
% smallest K): the usual fit on all events
% The fit takes PE events with PE:chl above split.min_PEchl as well as the file's PE cut:
% that cut is set from the Euk autofluorescence mode and in Pro runs sits below preserved
% Pro's own PE:chl (TN368 C105N10 pro: cut -1.63, hand Pro median -1.53; 1,417 of 4,412
% hand Pro went to the PE fit and came out Euk or unassigned). Syn sit near 0
split_on = isfield(sig, 'split') && sig.split.on;
info.split = struct('on', false, 'n_pe_fit', 0, 'n_syn_claim', 0);
sp_pe = has_pe;
if split_on
    if isfield(sig.split, 'min_PEchl'), sp_pe = has_pe & F.PEchl > sig.split.min_PEchl; end
    % ... and GL2 above split.min_GL2 in runs where Pro is assigned: preserved Pro's PE signal
    % sits at the floor and their PE:chl rises as their chl dims, so dim Pro cross a PE:chl cut
    % (TN368 C38N24 pro_hi: hand Pro GL2 95th pct -1.70, PE:chl median -0.86, hand Syn GL2
    % 5th pct -0.97; C105N10 Pro GL2 95th -1.48, Syn 5th +0.38; AR39B C14N11 -1.61, +0.19)
    if isfield(sig.split, 'min_GL2') && ~(isfield(sig.nope, 'no_pro') && sig.nope.no_pro), sp_pe = sp_pe & F.GL2 > sig.split.min_GL2; end
    % optional chl:size floor on the fit set only (preserved refit, assign_class_discrete): every event is still labelled
    if isfield(sig.split, 'fit_min_chlSSC'), sp_fit = sp_pe & F.chlSSC > sig.split.fit_min_chlSSC; else, sp_fit = sp_pe; end
    ipe = find(sp_fit(has_chl));
    if numel(ipe) >= 20 * min(cfg.gmm_K)
        nfit = min(numel(ipe), cfg.gmm_max_fit);
        Xfit = X(ipe(randperm(numel(ipe), nfit)), :);
        info.split.on = true; info.split.n_pe_fit = nfit;
    end
end
split_on = info.split.on;
best = []; bestbic = Inf;
opts = statset('MaxIter', 500);
warning('off', 'stats:gmdistribution:FailedToConvergeReps')
warning('off', 'stats:gmdistribution:FailedToConverge')
% optional fit cache for development runs (Dec 2026): with cfg.gmm_cache_dir set, the
% selected mixture and the generator state after the fit are stored under a hash of
% the fit sample, the generator state before the fit and the fit settings, and
% reloaded on a match, so test runs skip the fit when only rules after it change.
% The state is restored because later steps draw from it (catch-all subsample).
% Empty (the default, and process_cruise): no cache
cache_file = '';
if isfield(cfg, 'gmm_cache_dir') && ~isempty(cfg.gmm_cache_dir)
    cache_file = fullfile(cfg.gmm_cache_dir, ['gmm_' gmm_cache_key(Xfit, rng, cfg.gmm_K, nfit) '.mat']);
end
% a cache file that cannot be read (another process replacing it, a part-written or
% damaged file) is a miss: the fit runs as without the cache
hit = false;
if ~isempty(cache_file) && exist(cache_file, 'file') == 2
    try
        cached = load(cache_file, 'best', 'rng_after');
        best = cached.best; rng_after = cached.rng_after; hit = true;
    catch
    end
end
if hit
    rng(rng_after)
else
    for K = cfg.gmm_K
        if nfit < 20 * K, break, end
        try
            g = fitgmdist(Xfit, K, 'RegularizationValue', 1e-3, 'Replicates', 2, 'Options', opts);
        catch
            continue
        end
        if g.BIC < bestbic, best = g; bestbic = g.BIC; end
    end
    if ~isempty(cache_file)
        rng_after = rng;
        if ~exist(cfg.gmm_cache_dir, 'dir'), mkdir(cfg.gmm_cache_dir); end
        tmp = [tempname(cfg.gmm_cache_dir) '.mat']; %write then rename: parallel workers never read a part-written file
        % a failed write is skipped, not an error: on Windows the rename fails while
        % another process (a parallel run with the same fit) has the cache file open
        % (Dec 2026: one file lost in each of two parallel hold-out runs)
        try
            save(tmp, 'best', 'rng_after');
            movefile(tmp, cache_file, 'f');
        catch
            if exist(tmp, 'file') == 2, delete(tmp); end
        end
    end
end
if isempty(best) %no mixture could be fitted (too few events): nothing assigned
    info.ncomp = 0; info.comp = table;
    info.syn_type = zeros(n, 1, 'uint8'); info.flag = zeros(n, 1, 'uint8'); info.features = F; %nothing assigned
    info.euk_chl_gap = -Inf; info.n_euk_below_gap = 0; info.syn_rescued = 0; info.n_euk_synpe = 0; info.n_noblue = sum(noblue); info.n_syn_noblue = 0; info.n_syn_nogreen = sum(nogreen); info.dropout_frac_syn = NaN;
    return
end
info.ncomp = best.NumComponents;
info.gmm = best;

% assign events to components (used for naming below and for assignment after it)
[comp, ~, ~, ~, d2] = cluster(best, X);
% chl spread of each component for the Pro compactness test (Nov 2026): robust SD of
% the narrow-pulse events assigned to it. The fitted Gaussian SD is inflated by a
% component's tail toward the chl trigger (AR95 19Oct AltPro(29): 0.43 with a compact
% core); components with fewer than 20 such events keep the fitted SD
sdB = squeeze(sqrt(best.Sigma(2, 2, :)));
sdS = squeeze(sqrt(best.Sigma(1, 1, :))); %size spread, the same way (Pro size-spread cap below)
wx = wide(has_chl);
for cc = 1:best.NumComponents
    in_c = comp == cc & ~wx;
    if sum(in_c) >= 20, sdB(cc) = 1.4826 * mad(X(in_c, 2), 1); sdS(cc) = 1.4826 * mad(X(in_c, 1), 1); end
end
% ... judged from the side away from the trigger where a component sits near it (Dec
% 2026, Pro scatter study): the trigger cuts the lower side, so the robust SD comes out
% too small and a broad group passes the compactness tests. Within pro_sd_trunc_win of
% the SSC or chl edge (lower limit), the spread is taken from the events above the
% component's mode (half-normal: 1.4826 x their median distance from it), and the larger
% of the two is used, so this only tightens the tests. Size only (pro_sd_one_sided_dims):
% false Pro removed in HRS2609 19Aug2(5) Pro(8) (579, old-class 0), preserved SG2105
% C02N14 and C13N22 and TN368 C16N14 (998, 165, 949; hand 0), no other run changes.
% One-sided chl also rejected a Pro cluster's trigger-cut bottom slice (AR82A 09Apr
% Pro(1): 436 Pro, its upper side being the cluster's tail) and renamed a broad
% rejected candidate Euk, which the preserved wrapper then took as Pro (EN649 C21N05)
info.sd_trunc = zeros(0, 3);
if sig.pro_sd_one_sided
    lo = [finfo.floor.SSC + 0.1, -Inf];
    if isfield(edge, 'SSC'), lo(1) = max(lo(1), edge.SSC); end
    if isfield(edge, 'BL3'), lo(2) = edge.BL3; end
    for cc = 1:best.NumComponents
        in_c = comp == cc & ~wx;
        if sum(in_c) < 20, continue, end
        for j = sig.pro_sd_one_sided_dims
            x = X(in_c, j);
            [f, g] = ksdensity(x, 'NumPoints', 200); [~, ip] = max(f); md = g(ip);
            if md - lo(j) >= sig.pro_sd_trunc_win, continue, end
            up = x(x >= md);
            if numel(up) < 10, continue, end
            su = 1.4826 * median(up - md);
            if j == 1
                info.sd_trunc(end + 1, :) = [cc j su - sdS(cc)]; sdS(cc) = max(sdS(cc), su);
            else
                info.sd_trunc(end + 1, :) = [cc j su - sdB(cc)]; sdB(cc) = max(sdB(cc), su);
            end
        end
    end
end
% name components from their means
bb_ = F.PEchl > 0 & F.chlSSC < 0 & isfinite(F.BL3); finfo.chl_band = NaN; if sum(bb_) >= 50, finfo.chl_band = median(F.BL3(bb_)); end; info.chl_band = finfo.chl_band; %no-chl band (syn_comp_rule)
mu = name_components(best, finfo, sig, pe_min, pro_measured, sdB);
mu.sd_BL3 = sdB(:);
mu.sd_size = sdS(:);
% Pro candidates (compact, dim, no PE) are judged against this file's Syn
% components (Nov 2026; survey of 108 Pro-setting files in 9 cruises,
% survey_pro / comp_detail in the README):
%  size: smaller than Syn by more than pro_min_size_below_syn. The fixed
%    pro_max_SSC (-1.44) named fall/spring Pro clusters only 0.15-0.5 smaller than
%    Syn (size about -1.40) as Euk (AR104 23Oct wPro(1), AR82A, AE2426, AR79),
%    leaving them to the catch-all; candidates that are not smaller go back to Euk.
%    And no more than pro_max_size_below_syn smaller: tiny high-chl artifacts
%    1.2-1.5 below Syn (AR104 23Oct wPro(9) Sample(1), AR79) are not Pro (real Pro
%    0.1-1.0 below)
%  chl per scatter: below Syn's (real Pro 0.1-1.0 below; the artifacts sit at or
%    above Syn), and within pro_max_chlSSC_below_syn of Syn; a compact group far
%    lower is faint detritus / small particles at the bottom of the background
%    smear (AR95 19Oct AltPro(30) Pro(10): 1.1-1.2 below), not Pro
% Files with no Syn component keep the fixed size window
info.pro_comp_rejected = zeros(0, 1);
if any(mu.label == 7)
    if any(mu.label == 2)
        ws = mu.weight(mu.label == 2);
        sync = sum(mu.chlSSC(mu.label == 2) .* ws) / sum(ws);
        syns = sum(mu.SSC(mu.label == 2) .* ws) / sum(ws);
        cand = mu.label == 7;
        % chl:scatter limit below Syn grows with the component's height above the chl
        % trigger edge (Nov 2026): near the edge (within pro_chlSSC_edge_start) it is
        % pro_max_chlSSC_below_syn, where faint detritus piles up (AR95 19Oct AltPro(30):
        % 1.13 below Syn, 0.20 above the edge; near-edge groups without old-class Pro in
        % AE2426, AR95, HRS2609, AR104: 1.03-1.16 below, 0.16-0.27 above). Compact clusters
        % well clear of the edge are real Pro at up to ~1.05 below (AR79 10Nov Pro(14):
        % 1.03 below, 0.55 above; AR79 09Nov Pro(2): ~1.0 below, ~0.35 above)
        chl_lim = repmat(sig.pro_max_chlSSC_below_syn, height(mu), 1);
        if isfield(edge, 'BL3')
            chl_lim = min(sig.pro_max_chlSSC_below_syn_far, sig.pro_max_chlSSC_below_syn + ...
                sig.pro_chlSSC_edge_slope * max(0, mu.BL3 - edge.BL3 - sig.pro_chlSSC_edge_start));
        end
        mu.pro_chl_lim = chl_lim;
        too_big = cand & mu.SSC >= syns - sig.pro_min_size_below_syn;
        % ... and no larger than any Pro cluster seen (bead-relative size, the same
        % scale in every cruise): where Syn are unusually large (AR104 24Oct shelf, Syn
        % at -0.41) a broad dim group at -0.88 was otherwise smaller enough than Syn
        bad = cand & ~too_big & (mu.SSC > sig.pro_max_size_abs | mu.SSC < syns - sig.pro_max_size_below_syn | ...
            mu.chlSSC > sync + sig.pro_max_chlSSC_above_syn | mu.chlSSC < sync - chl_lim);
        % ... and compact in size too (Nov 2026): real Pro components have a size spread
        % (robust SD) of 0.10-0.38; a broad column of faint small particles along the SSC
        % trigger was named Pro in preserved EN727 C19N13 (no real Pro; size SD ~0.5)
        broad = cand & ~too_big & mu.sd_size > sig.pro_max_sd_size;
        bad = bad | broad;
        % bottom slice of a Pro cluster (Nov 2026): where the chl trigger cuts a Pro
        % cluster, the mixture can give its lowest part a component of its own, at the
        % cluster's size but lower chl, so lower chl:scatter. A candidate that fails only
        % the chl:scatter limit (and is within pro_max_chlSSC_below_syn_far of Syn) is Pro
        % if an accepted Pro component lies directly above it: size within
        % pro_slice_size_tol, brighter in chl (HRS2609 18Aug(1) Pro(19): slice 1.04 below
        % Syn, 0.15 above the edge, 743 of its 842 events old-class Pro). The near-edge
        % false groups have no Pro cluster above them (AR95 19Oct AltPro(30), AE2426 09Nov(10))
        chl_only = bad & ~broad & mu.chlSSC < sync - chl_lim & mu.chlSSC >= sync - sig.pro_max_chlSSC_below_syn_far & ...
            ~(mu.SSC > sig.pro_max_size_abs | mu.SSC < syns - sig.pro_max_size_below_syn | mu.chlSSC > sync + sig.pro_max_chlSSC_above_syn);
        acc = find(cand & ~too_big & ~bad);
        info.pro_comp_slice = zeros(0, 1);
        for j = find(chl_only)'
            if any(abs(mu.SSC(acc) - mu.SSC(j)) <= sig.pro_slice_size_tol & mu.BL3(acc) > mu.BL3(j))
                bad(j) = false;
                info.pro_comp_slice(end + 1, 1) = j;
            end
        end
        % Syn-sized part of a Pro cluster (Nov 2026): the mixture can split a Pro cluster
        % so that one component sits within pro_min_size_below_syn of Syn's size; it was
        % named Euk, then unassigned as Pro-like (AR79 10Nov Pro(14): the cluster's centre,
        % 9,010 events, 0.09 smaller than Syn; the rest of the cluster accepted as Pro).
        % A too-large candidate is Pro if it is no larger than the Syn components, passes
        % the other Pro rules, and an accepted Pro component is within pro_slice_size_tol
        % in size. A lone Syn-sized group stays Euk
        adj = too_big & mu.SSC <= syns & mu.SSC <= sig.pro_max_size_abs & mu.sd_size <= sig.pro_max_sd_size & ...
            mu.chlSSC <= sync + sig.pro_max_chlSSC_above_syn & mu.chlSSC >= sync - chl_lim;
        info.pro_comp_adjoin = zeros(0, 1);
        for j = find(adj)'
            if any(abs(mu.SSC(acc) - mu.SSC(j)) <= sig.pro_slice_size_tol)
                too_big(j) = false;
                info.pro_comp_adjoin(end + 1, 1) = j;
            end
        end
        mu.label(too_big) = 1;
        mu.label(bad) = 0;
        info.pro_comp_rejected = find(bad);
    else
        too_big = mu.label == 7 & mu.SSC >= sig.pro_max_SSC;
        mu.label(too_big) = 1;
    end
end
% a component below the detritus cut kept only as a Pro candidate (Pro's own cut, in
% name_components) is not a Euk when the Pro tests send it back (classifier review step 3:
% EN727 C06N01 CHL, 525 Euk where hand gates have 11)
mu.label(mu.label == 1 & mu.chlSSC < sig.detritus_max_chlSSC) = 0;
info.comp = mu;

% assign events, leave outliers unassigned
d2own = d2(sub2ind(size(d2), (1:size(X, 1))', comp));
lab = mu.label(comp);
lab(d2own > chi2inv(cfg.outlier_p, size(X, 2))) = 0;
% split mode: events outside the fit are left to the density rules, except those inside a
% Syn component's spread (split.syn_claim_p): dim-PE Syn below the file's PE cut, which
% joined the Syn components when all events were fitted (EN687 C10N18 PE: 1,830 hand Syn,
% which the density rules made Pro; EN668 C002N17 PE: 954)
sp_keep = true(n, 1); sp_claim = false(n, 1);
if split_on
    k = sp_pe(has_chl);
    % PE:chl valley under the Syn (syn_claim_valley, preserved): where the events at the Syn's size
    % and chl have a second, lower PE:chl mode, neither Syn claim below takes events under the valley
    % between them: those are the top of that population (small Euks), not dim-PE Syn (EN617
    % preserved C12N20 CHL: valley -0.62, Euk mode -1.28; 213 near-cut and ~100 component claims)
    info.split.claim_valley = NaN;
    v_below = false(sum(has_chl), 1); %events under the valley not smaller or dimmer than the Syn: the population under it (small Euks) is larger and brighter
    if isfield(sig, 'syn_claim_valley') && isfinite(sig.syn_claim_valley)
        hcv = find(has_chl); s2v = k & mu.label(comp) == 2;
        if sum(s2v) >= sig.syn_ref_min_n
            sPv = median(F.PEchl(hcv(s2v))); sSv = median(F.size(hcv(s2v))); dSv = 1.4826 * mad(F.size(hcv(s2v)), 1);
            sBv = median(F.BL3(hcv(s2v))); dBv = 1.4826 * mad(F.BL3(hcv(s2v)), 1); kv = sig.split.syn_claim_cut_k;
            w_ = abs(F.size(hcv) - sSv) < kv * dSv & abs(F.BL3(hcv) - sBv) < kv * dBv;
            if sum(w_) >= sig.syn_ref_min_n
                [fv, gv] = ksdensity(F.PEchl(hcv(w_)), linspace(sPv - 1.8, sPv, 80), 'Bandwidth', 0.05);
                for jv = numel(gv) - 1:-1:2
                    if gv(jv) > sPv - 0.1, continue, end
                    if fv(jv) <= fv(jv - 1) && fv(jv) <= fv(jv + 1) && fv(jv) < sig.syn_claim_valley * max(fv(1:jv - 1)) && fv(jv) < sig.syn_claim_valley * max(fv(jv + 1:end))
                        info.split.claim_valley = gv(jv); v_below = F.size(hcv) > sSv - kv * dSv & F.BL3(hcv) > sBv - kv * dBv & F.PEchl(hcv) <= gv(jv); break
                    end
                end
            end
        end
    end
    if isfield(sig.split, 'syn_claim_p')
        cl = ~k & mu.label(comp) == 2 & d2own <= chi2inv(sig.split.syn_claim_p, size(X, 2));
        cl = cl & ~v_below; %(not events smaller or dimmer than the Syn: AR43 C04N22 CHL trigger-edge noise in a wide Syn component stays claimed)
        k = k | cl; info.split.n_syn_claim = sum(cl); sp_claim(has_chl) = cl;
    end
    % ... and, where the file's PE cut sits close below the Syn (split.syn_claim_cut_near; preserved),
    % events in a band just below the cut at the Syn's size and chl: the cut (Euk PE:chl mode
    % + euk_af_above_mode) slices the dim-PE bottom of the Syn cloud, and those Syn were left to
    % the no-PE pool and became Euk (AR92 (2) C21N19 / (1) C16N08 PE, cut 0.2-0.3 below the Syn
    % median: 40 / 32 hand Syn as Euk; EN687 (2) C10N18 PE: 189). Runs with the cut further below
    % the Syn (EN655, EN668: 0.8) are left: there the band is small Euks the hand gates leave out. Not in Pro runs
    info.split.n_syn_claim_cut = 0;
    % (split.syn_claim_cut_chl, preserved CHL runs, dev 30 Dec 2026: also in CHL runs that assign Pro. There
    % the trigger-cut bottom of a dim Syn cloud falls under the cut and became a Pro basin (HB1907 C04N06
    % CHL: 870 hand-Syn "Pro", PE:chl -0.9, Syn -0.46, cut -0.65); real Pro lies 1.5 log below the Syn PE line)
    cut_ok_ = ~pro_measured || (isfield(sig.split, 'syn_claim_cut_chl') && sig.split.syn_claim_cut_chl);
    if cut_ok_ && isfield(sig.split, 'syn_claim_cut_near') && isfinite(sig.split.syn_claim_cut_near)
        hc = find(has_chl); s2 = k & mu.label(comp) == 2;
        if sum(s2) >= sig.syn_ref_min_n
            sP = median(F.PEchl(hc(s2)));
            if sP - sig.pe_min_PEchl < sig.split.syn_claim_cut_near
                sS = median(F.size(hc(s2))); dS = 1.4826 * mad(F.size(hc(s2)), 1);
                sB = median(F.BL3(hc(s2))); dB = 1.4826 * mad(F.BL3(hc(s2)), 1);
                c2 = ~k & F.PEchl(hc) > sig.pe_min_PEchl - sig.split.syn_claim_cut_band & ...
                    abs(F.size(hc) - sS) < sig.split.syn_claim_cut_k * dS & abs(F.BL3(hc) - sB) < sig.split.syn_claim_cut_k * dB;
                % ... not at the PE trigger, where the Syn line meets the particle pile (EN668 dup C002N17 PE:
                % 841 hand-none events within 0.2 of the GL2 trigger)
                if isfield(edge, 'GL2'), c2 = c2 & F.GL2(hc) > edge.GL2 + sig.split.syn_claim_cut_gl2_above; end
                % ... not below the PE:chl valley under the Syn (syn_claim_valley, above)
                c2 = c2 & ~v_below;
                lab(c2) = 2; k = k | c2; info.split.n_syn_claim_cut = sum(c2); sp_claim(has_chl) = sp_claim(has_chl) | c2;
            end
        end
    end
    lab(~k) = 0; sp_keep(has_chl) = k;
end
class(has_chl) = lab;
comp_ev = zeros(n, 1); comp_ev(has_chl) = comp; %mixture component of each event (0 = none)
if split_on, comp_ev(~sp_keep) = 0; end; info.trace.comp_ev = comp_ev;
info.trace.comp_all = zeros(n, 1); info.trace.comp_all(has_chl) = comp; info.trace.sp_claim = sp_claim; info.trace.d2own = nan(n, 1); info.trace.d2own(has_chl) = d2own; %(trace only)
% with the pile under-weighted in the fit, its events can fall into Syn or PE-euk
% components; they have no PE, so they may only be Euks (cut later as the Pro tail
% where small) or unassigned, and stay out of the catch-all
pile_ev = false(n, 1);
if info.edge_pile_capped
    pile_ev(has_chl) = pile;
    class(pile_ev & class ~= 1) = 0;
end
% rare Syn (Nov 2026): where Syn are a tiny fraction of the file (~100-200 of 80-100k
% events in AR34B / RB1904 files) no component is named Syn and they end up as PE euks
% or unassigned. Without a Syn component, events with PE, a Syn-type PE spectrum, and
% PE:chl and size near the usual Syn (cfg defaults, Syn-check tolerances) start as Syn;
% the Syn checks below then work from them as usual
info.syn_rescued = 0;
if sig.syn_rescue && ~any(class == 2)
    gl3c = F.GL3 > finfo.floor.GL3 + sig.ratio_min_above_floor;
    rs = has_pe & ~pile_ev & (~gl3c | F.GL2GL3 > sig.syn_min_GL2GL3) & ...
        abs(F.PEchl - sig.syn_PEchl_default) < sig.syn_PEchl_tol & abs(F.size - sig.syn_size_default) < sig.syn_size_tol & ...
        F.chlSSC > sig.detritus_max_chlSSC;
    % ... and chl clearly above the chl trigger edge: in OR-trigger files faint events
    % that cleared only the PE trigger (chl below the edge) have Syn-like PE:chl and
    % spectrum, and seeding Syn from them (RB1904 12May Sample(1)) moved the file's Syn
    % reference onto that pile (Syn on particle, crypto PE scale and PE-euk test followed)
    if isfield(edge, 'BL3'), rs = rs & F.BL3 > edge.BL3 + sig.edge_pro_band; end
    % ... and PE clearly above the PE trigger edge when GL2 triggers (syn_rescue_pe_edge, Dec
    % 2026): EN608 01Feb2018(2) C030N09 / C030N05 PE, Syn scarce (72/71 hand Syn, GL2 1.3-2.2
    % above the edge): the rescue seeded Syn from the PE-trigger pile (662 / 1,031 events, GL2
    % median 0.11 above the edge, 95% within 0.4; hand none) and the catch-all grew it
    if isfield(edge, 'GL2') && isfield(sig, 'syn_rescue_pe_edge'), rs = rs & F.GL2 > edge.GL2 + sig.syn_rescue_pe_edge; end
    if sum(rs) >= sig.syn_rescue_min_n
        class(rs) = 2;
        info.syn_rescued = sum(rs);
    end
end
% no-PE phyto by density rules (Dec 2026 prototype, sig.nope.on; off by default): the
% mixture tiles the no-PE continuum with components that need not be clusters (EN644
% preserved C09N18 CHL: a narrow core component inside two broad ones with about the
% same mean, the core named Pro by the wrapper). With it on, in Pro-setting runs the
% no-PE events of components named Euk, Pro or unassigned are pooled, split into
% density basins in size vs chl (mode seeking on a smoothed 2D histogram, shallow
% valleys merged), and a basin is Pro by the Pro rules applied to its peak and its
% events, as a gater draws around the Pro cluster. Its events above nope.floor x its
% peak density become Pro; the rest of the pool keeps its component label, with Pro
% labels sent to Euk (the later Euk rules decide). The later event checks still apply
info.nope = struct('on', sig.nope.on, 'n_pro', 0, 'basins', table, 'pro_basins', zeros(0, 1));
nope_tail = false(n, 1); %a Pro basin's sparse edge: unassigned, and kept out of the catch-all
% runs without Pro settings (nope.pro_basin_only_chl_runs, live; user call 13 Dec 2026): Pro
% only where a density basin stands clearly apart (nope.pro_max_saddle_chl_runs); none of
% the rescues (sub-basins, claim, tail, below-pool, large tail, Pro in Euk runs) add to it.
% Pro near the chl trigger that is not countable apart from the noise is left out
% (AR104 21Oct2026(3) Sample(31): 328 Pro in a basin at the trigger, its neighbours none)
basin_only = ~pro_measured && isfield(sig.nope, 'pro_basin_only_chl_runs') && sig.nope.pro_basin_only_chl_runs;
if split_on || (sig.nope.on && (pro_measured || (isfield(sig.nope, 'all_runs') && sig.nope.all_runs && isfield(edge, 'BL3'))))
    glab = zeros(n, 1); glab(has_chl) = mu.label(comp);
    outl = false(n, 1); outl(has_chl) = d2own > chi2inv(cfg.outlier_p, size(X, 2));
    if split_on
        % split mode: every no-PE chl event; Euk unless below the detritus cut (the Euk
        % rules after this decide as before), Pro where a basin passes the Pro rules
        % (events outside the fit, not claimed by Syn)
        pool = has_chl & ~sp_keep & ~pile_ev & F.chlSSC > sig.detritus_max_chlSSC_pro & isfinite(F.size) & isfinite(F.BL3);
        class(pool & F.chlSSC > sig.detritus_max_chlSSC) = 1;
        glab(pool) = 1;
    else
        pool = has_chl & ~has_pe & ~pile_ev & ~outl & ismember(glab, [0 1 7]) & F.chlSSC > sig.detritus_max_chlSSC_pro & ...
            isfinite(F.size) & isfinite(F.BL3);
    end
    s2 = class == 2 & F.size <= sig.syn_ref_max_size;
    if sum(s2) >= sig.syn_ref_min_n
        syns = median(F.size(s2)); sync = median(F.chlSSC(s2));
        syn_ref_ok = true; syngl = median(F.GL2GL3(s2), 'omitnan'); %(Syn-relative large-Pro score, nope.lp_rel)
    else
        syns = sig.syn_size_default; sync = sig.syn_BL3_default - sig.syn_size_default;
        syn_ref_ok = false; syngl = NaN;
    end
    if split_on && isfield(sig.split, 'mid_pe_detritus_size_above_syn')
        % PE:chl above the Euk autofluorescence cut (GL2 may be under pe_min) but below the PE fit, at Syn size or smaller:
        % a mid PE:chl mode between Syn and the Euks is detritus (user call 12 Dec 2026, AR92
        % 14Aug2025(9) Sample(41): PE:chl -1.6, Syn size and chl; was Euk, then Pro)
        mid = pool & F.PEchl > sig.pe_min_PEchl & F.PEchl <= sig.split.min_PEchl & F.size < syns + sig.split.mid_pe_detritus_size_above_syn;
        class(mid) = 0; pool(mid) = false; info.trace.mid_pe_det = mid;
    end
    class(pool & glab == 7) = 1; %Pro labels from components no longer count
    info.trace.pool = pool; info.trace.pile_ev = pile_ev; info.trace.has_pe = has_pe; %(trace only)
    ip = find(pool);
    if numel(ip) >= sig.nope.pro_min_n
        [b, B, ball] = density_basins(F.size(ip), F.BL3(ip), sig.nope);
        info.trace.basin = zeros(n, 1); info.trace.basin(ip) = b; %(trace only)
        B.pro = false(height(B), 1); B.sd_chl = NaN(height(B), 1); B.sd_size = NaN(height(B), 1); B.pile = false(height(B), 1);
        B.f_edge = NaN(height(B), 1); B.pile_edge = false(height(B), 1); B.lp_score = NaN(height(B), 1); B.lp_rel = NaN(height(B), 1); B.e_dAH = NaN(height(B), 1); B.e_sd = NaN(height(B), 1); B.e_rho = NaN(height(B), 1); B.share = NaN(height(B), 1); B.c11 = NaN(height(B), 1); B.c12 = NaN(height(B), 1); B.c22 = NaN(height(B), 1); B.tband = false(height(B), 1);
        lo = finfo.floor.SSC + 0.1; if isfield(edge, 'SSC'), lo = max(lo, edge.SSC); end
        pk_min = sig.nope.pro_min_peak; if ~pro_measured && isfield(sig.nope, 'pro_min_peak_chl_runs'), pk_min = max(pk_min, sig.nope.pro_min_peak_chl_runs); end
        for k = 1:height(B)
            m = ip(b == k);
            if numel(m) < sig.nope.pro_min_n, continue, end
            px = B.x(k); py = B.y(k); pc = py - px;
            chl_lim = sig.pro_max_chlSSC_below_syn;
            if isfield(edge, 'BL3')
                chl_lim = min(sig.pro_max_chlSSC_below_syn_far, sig.pro_max_chlSSC_below_syn + ...
                    sig.pro_chlSSC_edge_slope * max(0, py - edge.BL3 - sig.pro_chlSSC_edge_start));
            end
            mn = m(~wide(m)); if numel(mn) < 20, mn = m; end
            sb = 1.4826 * mad(F.BL3(mn), 1); ss = 1.4826 * mad(F.size(mn), 1);
            if sig.pro_sd_one_sided && px - lo < sig.pro_sd_trunc_win
                up = F.size(mn); up = up(up >= px);
                if numel(up) >= 10, ss = max(ss, 1.4826 * median(up - px)); end
            end
            B.sd_chl(k) = sb; B.sd_size(k) = ss;
            % robust 2x2 covariance (nope.pro_mahal, dev Dec 2026): the distance rules measure from the
            % peak along the cloud's own axes; size and chl are correlated along the Pro diagonal, so
            % per-axis SDs give vertical ellipses too wide across it and too short along it. Near the chl
            % trigger the lower half is cut off: point-reflect the half above the peak through it
            if isfield(sig.nope, 'pro_mahal') && sig.nope.pro_mahal
                C_ = basin_cov(F.size(mn), F.BL3(mn), px, py, edge, sb, sig.nope);
                if ~isempty(C_), B.c11(k) = C_(1, 1); B.c12(k) = C_(1, 2); B.c22(k) = C_(2, 2); end
            end
            if isfield(edge, 'BL3')
                mm = false(n, 1); mm(m) = true;
                B.pile(k) = edge_pop_is_pile(F, mm, edge.BL3, info.pulse_ref_AH, sig);
                % ... and a basin with a large flat band on the chl trigger edge is the
                % trigger-noise pile even with a column of events above it, which keeps the
                % whole basin from looking like one (HRS2609 19Aug2026(2) Pro(8): band at
                % the edge, old-class 0): where over nope.pile_frac of its events lie within
                % nope.pile_band of the edge, those events are tested by chl pulse width alone
                % (median log A/H more than pile_AH_below_ref below the reference). The
                % chl-spread test cannot be used on a band that thin: the bottom of a
                % trigger-cut Pro cluster has the same spread (0.033) and no size-chl relation.
                % Band pulses: 19Aug Pro(8) -0.24, AR95 19Oct AltPro(30) -0.19; trigger-cut Pro
                % -0.05 to -0.08 (HRS2609 15Aug, TN368 pro)
                ne = mm & F.BL3 < edge.BL3 + sig.nope.pile_band;
                B.f_edge(k) = sum(ne) / numel(m);
                if sum(ne) >= 10
                    [~, st_] = edge_pop_is_pile(F, ne, edge.BL3, info.pulse_ref_AH, sig);
                    B.e_dAH(k) = st_.dAH; B.e_sd(k) = st_.sd_chl; B.e_rho(k) = st_.rho;
                    if B.f_edge(k) > sig.nope.pile_frac
                        B.pile_edge(k) = isfinite(st_.dAH) && st_.dAH < -sig.pile_AH_below_ref; B.pile(k) = B.pile(k) || B.pile_edge(k);
                    end
                end
            end
            % dominant basin (nope.pro_sd_dominant_frac, dev Dec 2026): a basin holding most of the
            % no-PE pool may be up to nope.pro_max_sd_size_dominant wide. Real Pro basins reach the
            % pro_max_sd_size limit (AR39B C14N07 higher_SSC_hv, 34,000 events, 0.284 and 0.290 with
            % weak-PE particles added by split.min_GL2), as does the small false band it was set for
            % (EN644 C01N07, 732 events, 0.293)
            B.share(k) = numel(m) / numel(ip);
            ss_lim = sig.nope.pro_max_sd_size;
            if isfield(sig.nope, 'pro_sd_dominant_frac') && B.share(k) >= sig.nope.pro_sd_dominant_frac && numel(m) >= sig.nope.pro_sd_dominant_min_n, ss_lim = sig.nope.pro_max_sd_size_dominant; end
            sc_lim = sig.nope.pro_max_sd_chl;
            % ... or, with nope.pro_trigger_band (preserved only, dev Dec 2026), a dominant basin's chl spread is
            % measured without the events within that band of the BL3 trigger, and if it then passes those
            % trigger-band events are left out of Pro below (EN688 (1) pro_hi C07N23/C05N23: the trigger strip of
            % dim Pro and particles, hand-unassigned, lifts the spread to 0.31-0.33)
            if isfield(sig.nope, 'pro_trigger_band') && sig.nope.pro_trigger_band > 0 && isfield(edge, 'BL3') && isfield(sig.nope, 'pro_sd_dominant_frac') && ...
                    B.share(k) >= sig.nope.pro_sd_dominant_frac && numel(m) >= sig.nope.pro_sd_dominant_min_n && sb > sc_lim
                mt_ = mn(F.BL3(mn) >= edge.BL3 + sig.nope.pro_trigger_band);
                if numel(mt_) >= 20
                    sbt = 1.4826 * mad(F.BL3(mt_), 1);
                    if sbt <= sc_lim, sb = sbt; B.sd_chl(k) = sbt; B.tband(k) = true; end
                end
            end
            compact = sb <= sc_lim && ss <= ss_lim && ~B.pile(k) && B.f(k) >= pk_min;
            if basin_only && isfield(sig.nope, 'pro_max_saddle_chl_runs') && B.sad(k) > sig.nope.pro_max_saddle_chl_runs * B.f(k), compact = false; end
            % pile cut (nope.pro_min_above_pile_cut, live, dev Jan 2027): where the trigger pile
            % (no-PE events within edge_pro_band of the chl trigger) is left out of the pool, the
            % pool's density is cut there and the noise tail just above the cut forms a basin with
            % its peak on the cut and a thin chl spread (EN617 23Jul2018B Sample(96): 224 'Pro' in a
            % strip at chl -0.75, cut -0.774, no dip in chl there; user: not Pro). In runs without
            % Pro settings a Pro basin must peak at least this far above the cut
            if basin_only && info.edge_pile_capped && isfield(sig.nope, 'pro_min_above_pile_cut') && isfield(edge, 'BL3') && py < edge.BL3 + sig.edge_pro_band + sig.nope.pro_min_above_pile_cut, compact = false; end
            % sparse large Pro (nope.lp_min_peak, Pro-setting runs, dev Dec 2026): the peak-density
            % minimum (pro_min_peak) rejects sparse patches on the chl trigger, but a sparse Pro
            % population well above the trigger falls under it too (TN368 (7) pro C108N14: 128
            % events at size -1.21, BL3 -0.07, 1 log above the trigger, chl:size 1.18, peak 0.22;
            % user: Pro, from the cast). For the large-Pro route below, such a basin may have a
            % peak down to lp_min_peak if it lies at least lp_min_above_edge above the BL3
            % trigger; the spectral test (lp_lda) still decides
            compact_lp = compact;
            if ~compact_lp && pro_measured && isfield(sig.nope, 'lp_min_peak') && isfinite(sig.nope.lp_min_peak) && isfield(edge, 'BL3') && ...
                    sb <= sc_lim && ss <= ss_lim && ~B.pile(k) && B.f(k) >= sig.nope.lp_min_peak && py >= edge.BL3 + sig.nope.lp_min_above_edge
                compact_lp = ~(basin_only && isfield(sig.nope, 'pro_max_saddle_chl_runs') && B.sad(k) > sig.nope.pro_max_saddle_chl_runs * B.f(k));
            end
            B.pro(k) = px < syns + sig.nope.pro_max_size_rel_syn && px <= sig.pro_max_size_abs && px >= syns - sig.pro_max_size_below_syn && ...
                py < sig.pro_max_BL3 && pc <= sync + sig.pro_max_chlSSC_above_syn && pc >= sync - chl_lim && compact;
            % large Pro (preserved deep samples, nope.lp_route): a compact basin too large
            % for the Pro size rules is Pro if its events are on the Pro side of the
            % Pro-vs-Euk spectral boundary (lp_lda on chl:size and GL2:GL3), as the wrapper's
            % Euk-component step judged component means (HB1907 C04N02 CHL, 60 m: Pro peak
            % at size -1.03; EN720 C07N02 CHL deep Pro -1.09)
            if ~B.pro(k) && sig.nope.lp_route && compact_lp && px < syns + sig.lp_size_above_syn && py < sig.lp_max_BL3
                sc = sig.lp_lda(1) * F.chlSSC(m) + sig.lp_lda(2) * F.GL2GL3(m) + sig.lp_lda(3);
                B.lp_score(k) = mean(sc, 'omitnan'); %(the score of the mean, as for component means)
                B.pro(k) = B.lp_score(k) >= sig.nope.lp_min_score && mean(F.chlSSC(m)) >= sig.lp_comp_min_chlSSC;
                % Syn-relative score (nope.lp_rel, dev Dec 2026): the absolute score swings across its
                % minimum on calibration-sized offsets between instrument settings (TN368 C59N12, same
                % cluster: CHL run BL3 and GL2 0.03 higher than the Pro run, score 0.07 vs 0.46; the Syn
                % do not shift). Where the run's Syn reference is trusted (measured, at least min_syn_n
                % Syn, Syn chl:size at least min_syn_chlSSC), the basin is judged by its chl:size and
                % GL2:GL3 relative to Syn (LDA fitted on hand-labelled candidate basins, leave-one-cruise-
                % out), and must be clearly dimmer per size than Syn (max_dchlSSC; EN608 2018 CHL runs:
                % chl:size as Syn's, low GL2:GL3). Preserved only, as the route itself (weights from
                % preserved cells; live Pro rules already judge Pro against Syn; user call 27 Dec 2026)
                % The basin peak may lie at most min_dsize below Syn size (TN368 C72N11 Pro run: a small
                % dim group 1.1 below Syn; every hand-Pro basin is within 0.83).
                if isfield(sig.nope, 'lp_rel') && isstruct(sig.nope.lp_rel) && syn_ref_ok && isfinite(syngl) && sum(s2) >= sig.nope.lp_rel.min_syn_n && sync >= sig.nope.lp_rel.min_syn_chlSSC
                    dl = [mean(F.chlSSC(m), 'omitnan') - sync, mean(F.GL2GL3(m), 'omitnan') - syngl];
                    B.lp_rel(k) = sig.nope.lp_rel.w(:)' * dl(:) + sig.nope.lp_rel.b;
                    B.pro(k) = B.lp_rel(k) >= 0 && dl(1) <= sig.nope.lp_rel.max_dchlSSC && mean(F.chlSSC(m)) >= sig.lp_comp_min_chlSSC && (~isfield(sig.nope.lp_rel, 'min_dsize') || B.x(k) - syns >= sig.nope.lp_rel.min_dsize);
                end
            end
        end
        % sub-basin search (nope.sub_min_above_edge, dev Dec 2026): a small Pro cluster just
        % above the chl trigger pile can fall in the pile's basin, whose peak is the pile, so
        % the whole basin is pile or noise and nothing in it is Pro (EN720 C06N18(1) pro: 457
        % hand Pro at size -1.75, chl -1.0, 0.45 above the pile at -1.47; one basin of 1,990
        % events). Inside each non-Pro basin that is a pile or peaks within
        % nope.noise_max_above_edge of the edge, the catchment events more than
        % sub_min_above_edge above the edge get their own density basins; a sub-peak that
        % passes the Pro rules becomes a new Pro basin, and the rest stays with the pile
        info.nope.n_sub_pro = 0; info.nope.sub_rows = [];
        if isfield(sig.nope, 'sub_min_above_edge') && isfield(edge, 'BL3') && ~basin_only
            nb0 = height(B);
            for k = 1:nb0
                if B.pro(k), continue, end
                near_ = isfield(sig.nope, 'noise_max_above_edge') && B.y(k) - edge.BL3 < sig.nope.noise_max_above_edge;
                if ~(B.pile(k) || near_), continue, end
                pos = find(ball == k & F.BL3(ip) > edge.BL3 + sig.nope.sub_min_above_edge);
                if numel(pos) < sig.nope.pro_min_n, continue, end
                [sb_, SB, sball] = density_basins(F.size(ip(pos)), F.BL3(ip(pos)), sig.nope);
                for j = 1:height(SB)
                    m = ip(pos(sb_ == j));
                    if numel(m) < sig.nope.pro_min_n, continue, end
                    % sub-basin share (nope.sub_min_share, preserved, dev Dec 2026): a sub-peak must hold at least this
                    % fraction of the no-PE pool; small local maxima on the flank of a huge noise cloud are not a
                    % population (AR29 preserved CHL runs: 99-619 "Pro" out of 167,000-183,000 pool events, 0.05-0.34%,
                    % on top of the noise; the EN720 C06N18 Pro sub-basin it was built for 23%, AR38 C03N10 16%)
                    if isfield(sig.nope, 'sub_min_share') && numel(m) < sig.nope.sub_min_share * numel(ip), continue, end
                    px = SB.x(j); py = SB.y(j); pc = py - px;
                    chl_lim = min(sig.pro_max_chlSSC_below_syn_far, sig.pro_max_chlSSC_below_syn + ...
                        sig.pro_chlSSC_edge_slope * max(0, py - edge.BL3 - sig.pro_chlSSC_edge_start));
                    mn = m(~wide(m)); if numel(mn) < 20, mn = m; end
                    sbj = 1.4826 * mad(F.BL3(mn), 1); ssj = 1.4826 * mad(F.size(mn), 1);
                    if sig.pro_sd_one_sided && px - lo < sig.pro_sd_trunc_win
                        up = F.size(mn); up = up(up >= px);
                        if numel(up) >= 10, ssj = max(ssj, 1.4826 * median(up - px)); end
                    end
                    ok_ = sbj <= sig.nope.pro_max_sd_chl && ssj <= sig.nope.pro_max_sd_size && SB.f(j) >= pk_min && ...
                        px < syns + sig.nope.pro_max_size_rel_syn && px <= sig.pro_max_size_abs && px >= syns - sig.pro_max_size_below_syn && ...
                        py < sig.pro_max_BL3 && pc <= sync + sig.pro_max_chlSSC_above_syn && pc >= sync - chl_lim;
                    if ~ok_, continue, end
                    r = B(k, :); r.x = px; r.y = py; r.f = SB.f(j); r.n = numel(m); r.pro = true; r.pile = false;
                    r.sd_chl = sbj; r.sd_size = ssj; r.f_edge = NaN; r.pile_edge = false; r.tband = false;
                    B = [B; r]; kn = height(B); info.nope.sub_rows(end + 1) = kn; %#ok<AGROW>
                    b(pos(sb_ == j)) = kn; ball(pos(sball == j)) = kn; b(pos(sball == j & sb_ ~= j)) = 0;
                    info.nope.n_sub_pro = info.nope.n_sub_pro + sum(sball == j);
                end
            end
        end
        % runs where Pro is never assigned (preserved PE runs, set by the discrete wrapper):
        % no basin is Pro. In split mode the basins are built there too (EN668 C002N17 PE: a
        % basin of dim-PE Syn and particles at size -1.47 passed the Pro rules, 2,635 Pro)
        if isfield(sig.nope, 'no_pro') && sig.nope.no_pro, B.pro(:) = false; end
        tp = ip(ismember(b, find(B.pro)));
        % split mode: a sizable non-Pro basin peaking below the detritus cut is the particle
        % cloud; its events above the cut stay unassigned, not default Euk
        % (split.detritus_basin_unas, dev Dec 2026: EN727 C06N01 CHL, 563 hand-none "Euk" on the
        % upper edge of a 2,230-event basin at chl:size 0.26)
        info.nope.n_detritus_basin_unas = 0;
        if split_on && isfield(sig.split, 'detritus_basin_unas') && sig.split.detritus_basin_unas
            db_ = find(~B.pro & B.y - B.x < sig.detritus_max_chlSSC & B.n >= 50);
            ud_ = ip(ismember(b, db_)); ud_ = ud_(class(ud_) == 1);
            class(ud_) = 0; info.nope.n_detritus_basin_unas = numel(ud_);
            info.trace.det_basin_ev = false(n, 1); info.trace.det_basin_ev(ip(ismember(b, db_))) = true; %kept out of the catch-all
        end
        class(tp) = 7;
        info.trace.pro_src = zeros(n, 1, 'uint8'); info.trace.pro_src(tp) = 1; info.trace.pro_src(ip(ismember(b, info.nope.sub_rows))) = 5; %(trace: 1 basin core, 2 tail, 3 below pool, 4 large tail, 5 sub-basin, 6 claim)
        % split mode: events the Syn claim took that lie within split.claim_excl_pro_sd of a
        % Pro basin's peak (in its own robust SDs, size and chl) are Pro, not Syn (dev Dec
        % 2026). The claim keeps dim-PE Syn out of the density rules, but a Syn component's
        % spread can reach into the Pro cluster (AR39B C14N11 pro: 3,734 hand Pro claimed,
        % then rejected by the Syn checks and left unassigned)
        info.split.n_claim_to_pro = 0;
        if isfield(sig, 'split') && isfield(sig.split, 'claim_excl_pro_sd') && any(sp_claim) && any(B.pro) && ~basin_only
            ic = find(sp_claim & class == 2); dmin = Inf(size(ic));
            for kk = find(B.pro)'
                dmin = min(dmin, basin_dist(F.size(ic), F.BL3(ic), B, kk, sig.nope));
            end
            near = dmin <= sig.split.claim_excl_pro_sd;
            % ... and only those spectrally nearer Pro (split.claim_pro_spec): the spectral feature
            % (default PEchl, i.e. GL2:BL3; BL3 is the more sensitive chl signal for Pro, GL3 is
            % near its floor) below the midpoint of the Pro basins' and the PE Syn's medians. The
            % ellipse reaches the lower edge of the Syn cloud (HB1907 C19N08 pro_hi: 321 claimed
            % hand-none events at 3.3 SD, PE:chl -0.48, Syn -0.21, Pro -0.97). PE:chl kept 3,426 of
            % AR39B C14N11's 3,427 claimed hand Pro and took 9 of HB1907's 321; GL2:GL3 kept 2,698
            % and took 0
            if isfield(sig.split, 'claim_pro_spec') && ~isempty(sig.split.claim_pro_spec)
                v = F.(char(sig.split.claim_pro_spec));
                gp = median(v(tp), 'omitnan'); gs = median(v(class == 2 & ~sp_claim), 'omitnan');
                if isfinite(gp) && isfinite(gs), near = near & v(ic) < (gp + gs) / 2; end
                info.split.claim_spec_mid = (gp + gs) / 2;
            end
            % ... and not below the Pro basins' own chl range (split.claim_pro_floor_p, percentile of
            % the basin Pro BL3): below it the claim reaches the trigger pile under the Pro cluster,
            % neither Syn nor Pro, so those events are unassigned (AR38 C18N03 pro: 421 of 751
            % claimed below the basin Pro 2nd percentile, 1 hand Pro; the rest 229 hand Pro)
            info.split.n_claim_below_pro = 0;
            if isfield(sig.split, 'claim_pro_floor_p') && ~isempty(sig.split.claim_pro_floor_p) && numel(tp) >= 20
                fl_ = prctile(F.BL3(tp), sig.split.claim_pro_floor_p);
                lo_ = near & F.BL3(ic) < fl_;
                class(ic(lo_)) = 0; near = near & ~lo_; info.split.n_claim_below_pro = sum(lo_); info.split.claim_pro_floor = fl_;
            end
            class(ic(near)) = 7; info.trace.pro_src(ic(near)) = 6; info.split.n_claim_to_pro = sum(near); info.split.claim_to_pro = ic(near);
        end
        % a Pro basin's sparse edge (below nope.floor x its peak) is not Euk: unassigned
        % (it was Pro in the Pro components; old classes leave it out)
        info.nope.ev_basin_tmp = zeros(n, 1); info.nope.ev_basin_tmp(ip) = ball;
        tl = ip(b == 0 & ismember(ball, find(B.pro)));
        % ... only near the Pro cluster (nope.tail_max_sd, dev Dec 2026): within that many of
        % the basin's own robust SDs of its peak (elliptical, size and chl). A basin's catchment
        % can reach far from its peak: in split mode without the Syn claim, HB1907 C19N08
        % pro_hi's Pro basin (peak -1.75, -1.39) took in 250 small hand Euks at size -0.77,
        % chl 0.43, which the tail rule then unassigned
        if isfield(sig.nope, 'tail_max_sd') && ~isempty(tl)
            kb = double(ball(b == 0 & ismember(ball, find(B.pro))));
            dz = basin_dist(F.size(tl), F.BL3(tl), B, kb, sig.nope);
            tl = tl(dz <= sig.nope.tail_max_sd);
        end
        info.nope.n_tail_pro = 0;
        if isfield(sig.nope, 'tail_pro_sd') && ~isempty(tl) && ~basin_only
            % ... and kept as Pro within nope.tail_pro_sd of the peak (dev Dec 2026): the sparse
            % edge next to the cluster is Pro in the old classes and in k's Pro components
            % (AR92 17Aug2025 ProAlt(7) Pro(24) live: 916 old Pro at size -1.33, chl -1.35,
            % about 1.8 SD from the peak, unassigned by the tail rule)
            kb = double(info.nope.ev_basin_tmp(tl));
            dz = basin_dist(F.size(tl), F.BL3(tl), B, kb, sig.nope);
            kp_ = tl(dz <= sig.nope.tail_pro_sd); class(kp_) = 7; info.trace.pro_src(kp_) = 2; tp = [tp(:); kp_(:)]; info.nope.n_tail_pro = numel(kp_); tl = tl(dz > sig.nope.tail_pro_sd);
        end
        class(tl) = 0; info.nope.n_pro_tail = numel(tl); nope_tail(tl) = true;
        % ... and events just below the pool's chl:size cut near a Pro basin (nope.below_pool_pro_sd,
        % dev Dec 2026): the cut is per event here but per component mean in the mixture, so the
        % dim, larger edge of a Pro cluster near the chl trigger never reaches the basins (live
        % AR92 17Aug2025 ProAlt(7) Pro(24): 916 old Pro at size -1.33, chl -1.35, chl:size
        % -0.02, 1.4-2.5 SD from the peak, unassigned; k's Pro components keep them)
        info.nope.n_below_pool_pro = 0;
        if isfield(sig.nope, 'below_pool_pro_sd') && any(B.pro) && ~basin_only
            cnd = has_chl & ~has_pe & ~pile_ev & class == 0 & ~nope_tail & F.chlSSC <= sig.detritus_max_chlSSC_pro & isfinite(F.size) & isfinite(F.BL3);
            % ... with chl:size at least nope.below_pool_min_chlSSC (preserved only, dev Dec 2026): EN688 pro_hi C01N24/C01N23,
            % a wedge at chl:size -0.15 next to a trigger-cut Pro cluster, 4,200-4,800 Pro, nearly none hand Pro
            if isfield(sig.nope, 'below_pool_min_chlSSC'), cnd = cnd & F.chlSSC >= sig.nope.below_pool_min_chlSSC; end
            if split_on, cnd = cnd & ~sp_keep; end
            cnd = find(cnd); dz = inf(size(cnd));
            for kb_ = find(B.pro)'
                dk = basin_dist(F.size(cnd), F.BL3(cnd), B, kb_, sig.nope);
                % a Pro sub-basin found above the trigger pile does not reach back into the pile
                if ismember(kb_, info.nope.sub_rows), dk(F.BL3(cnd) <= edge.BL3 + sig.nope.sub_min_above_edge) = Inf; end
                dz = min(dz, dk);
            end
            cnd = cnd(dz <= sig.nope.below_pool_pro_sd); class(cnd) = 7; info.trace.pro_src(cnd) = 3; tp = [tp(:); cnd(:)]; info.nope.n_below_pool_pro = numel(cnd);
        end
        % ... and Pro's large tail (nope.large_tail_max_dchlSSC, dev Dec 2026): no-PE events in a Pro
        % basin's catchment (or in no basin) that are larger than its peak, up to Syn size plus
        % nope.large_tail_max_above_syn, at the peak's chl:size (within the cut) are Pro, not the
        % catch-all's Euk. Fall Pro tail up the size-chl diagonal past the tail limit (live AR79
        % 08Nov2023(9) Sample(35): 394 old-none events at chl:size 1.18, Pro peak 1.10, old Euks
        % 1.77; size -1.05, Syn -1.27). HB1907 C19N08's small Euks in the Pro catchment sit at
        % chl:size 1.29 against that Pro peak's 0.36 and stay Euk
        info.nope.n_large_tail_pro = 0;
        if isfield(sig.nope, 'large_tail_max_dchlSSC') && any(B.pro) && ~basin_only
            [~, kb_] = max(B.n .* B.pro); pcs = B.y(kb_) - B.x(kb_);
            ebm = info.nope.ev_basin_tmp;
            cnd = class == 1 & has_chl & ~has_pe & ~pile_ev & (ismember(ebm, find(B.pro)) | ebm == 0) & F.size > B.x(kb_) & ...
                F.size <= syns + sig.nope.large_tail_max_above_syn & abs(F.chlSSC - pcs) <= sig.nope.large_tail_max_dchlSSC;
            if split_on, cnd = cnd & ~sp_keep; end
            class(cnd) = 7; info.trace.pro_src(cnd) = 4; tp = [tp(:); find(cnd)]; info.nope.n_large_tail_pro = sum(cnd);
        end
        % trigger-band events of a dominant basin accepted only without them (nope.pro_trigger_band) are not Pro
        info.nope.n_trigger_band_unas = 0;
        % ... and the same band where it is a pile on the trigger rather than the Pro tail (nope.pro_strip_ratio, preserved
        % only, dev Dec 2026): in the largest Pro basin's catchment, the band holds more than pro_strip_ratio x the events
        % in the band mirrored through the basin's BL3 peak (a symmetric cluster puts about as many in each). Only where
        % the peak is at least the band above the trigger; a peak inside the band is a trigger-cut cluster (EN688 pro_hi
        % C02N22: band 14,296, mirror 950, hand gates stop above it; C01N24: peak 0.11 above, not tested)
        strip_ = false; info.nope.pro_strip_ratio = NaN;
        if isfield(sig.nope, 'pro_strip_ratio') && sig.nope.pro_strip_ratio > 0 && isfield(sig.nope, 'pro_trigger_band') && sig.nope.pro_trigger_band > 0 && isfield(edge, 'BL3') && any(B.pro)
            [~, kk_] = max(B.n .* B.pro); bd_ = sig.nope.pro_trigger_band; y_ = B.y(kk_);
            if y_ - edge.BL3 >= bd_
                mem_ = info.nope.ev_basin_tmp == kk_;
                nb_ = sum(mem_ & F.BL3 >= edge.BL3 & F.BL3 < edge.BL3 + bd_); nm_ = sum(mem_ & F.BL3 > 2 * y_ - edge.BL3 - bd_ & F.BL3 <= 2 * y_ - edge.BL3);
                info.nope.pro_strip_ratio = nb_ / max(nm_, 1);
                % ... or (nope.pro_strip_sd) against a Gaussian Pro cluster of that chl SD: the band's mean count per
                % 0.05 bin over the peak's (3-bin mean), divided by what such a cluster puts in the band. Pro BL3
                % distributions are skewed low, so the mirror overstates a pile (EN720 pro C19N15: mirror 5.0, a
                % smooth hand-Pro tail; 0.85 against SD 0.3)
                if isfield(sig.nope, 'pro_strip_sd') && sig.nope.pro_strip_sd > 0
                    hc_ = histcounts(F.BL3(mem_), edge.BL3:0.05:(y_ + 0.6)); pk_ = max(movmean(hc_, 3)); nbin_ = round(bd_ / 0.05);
                    ex_ = mean(exp(-0.5 * ((y_ - edge.BL3 - (0.025:0.05:bd_ - 0.025)) / sig.nope.pro_strip_sd) .^ 2));
                    info.nope.pro_strip_ratio = mean(hc_(1:nbin_)) / max(pk_, 1) / ex_;
                end
                strip_ = nb_ >= 50 && info.nope.pro_strip_ratio > sig.nope.pro_strip_ratio;
            end
        end
        info.nope.pro_strip = strip_;
        if isfield(sig.nope, 'pro_trigger_band') && sig.nope.pro_trigger_band > 0 && (any(B.pro & B.tband) || strip_)
            tb_ = class == 7 & info.trace.pro_src >= 1 & info.trace.pro_src <= 3 & F.BL3 < edge.BL3 + sig.nope.pro_trigger_band;
            class(tb_) = 0; info.trace.pro_src(tb_) = 0; tp = setdiff(tp(:), find(tb_)); info.nope.n_trigger_band_unas = sum(tb_);
        end
        % noise basins (nope.noise_max_GL2GL3 / noise_max_above_edge, dev Dec 2026): a non-Pro
        % basin with a red spectrum (median GL2:GL3 below the cut) whose peak sits just above
        % the chl trigger edge is trigger noise or detritus, not Euk: unassigned and kept out of
        % the catch-all, so the later Euk and large-Pro steps cannot take it. Survey of 922
        % basins in 339 preserved runs (split mode): hand-Euk basins GL2:GL3 0.28-0.52 and
        % 1.2-3.2 above the edge (10th-90th pct); hand-none basins -0.66 to +0.07 and
        % 0.07-0.36. Basins with GL2:GL3 < 0.1 and < 0.4 above the edge held ~7,100 false Pro
        % (EN661 C01N07 CHL, EN668 C001N01 CHL, the hand-none bands of EN644 C01N07, EN617
        % C12N14, AR38 C18N05) and ~2,100 false Euk, against ~1,200 hand Pro and ~600 hand Euk
        B.noise = false(height(B), 1); info.nope.n_noise = 0;
        if (isfield(sig.nope, 'noise_max_GL2GL3') && isfield(edge, 'BL3'))
            for k = find(~B.pro)'
                m = ip(b == k); if isempty(m), continue, end
                gg = median(F.GL2GL3(m), 'omitnan');
                if isfield(sig.nope, 'noise_max_GL2GL3') && isfield(edge, 'BL3'), B.noise(k) = gg < sig.nope.noise_max_GL2GL3 && B.y(k) - edge.BL3 < sig.nope.noise_max_above_edge; end
            end
            nz = ip(ismember(ball, find(B.noise)));
            class(nz) = 0; nope_tail(nz) = true; info.nope.n_noise = numel(nz);
        end
        info.nope.n_pro = numel(tp); info.nope.basins = B; info.nope.pro_basins = find(B.pro);
        info.nope.ev_basin = zeros(n, 1, 'uint16'); info.nope.ev_basin(ip) = ball; info.nope.ev_core = false(n, 1); info.nope.ev_core(ip(b > 0)) = true;
        info.nope.syn = [syns sync];
    end
end
info.trace.gmm_label = mu.label(comp); info.trace.gmm_outlier = d2own > chi2inv(cfg.outlier_p, size(X, 2)); info.trace.has_chl = has_chl;
info.trace.after_gmm = class;

% event-level checks: broad components pick up stray events
% too little chlorophyll for the particle size: detritus / non-phytoplankton
det = F.chlSSC < sig.detritus_max_chlSSC;
% Pro sit at the chl trigger edge, so the largest ones fall below the fixed cut
% without being detritus; drop Pro only if also far below the Pro cluster's own
% chl:size (in the sparse tail, not through the cluster's edge)
pro = class == 7; pro_det_rel = Inf; syn_det_rel = Inf; %(kept for class_rules)
if any(pro)
    pro_det_rel = median(F.chlSSC(pro)) - sig.pro_chlSSC_sd * 1.4826 * mad(F.chlSSC(pro), 1);
    det(pro) = F.chlSSC(pro) < sig.detritus_max_chlSSC_pro & F.chlSSC(pro) < pro_det_rel; %Pro's own cut (preserved Pro sit below the other classes' cut)
end
% same for Syn: dim-chl Syn near the chl trigger edge (or detected by PE alone)
synd = class == 2;
if any(synd)
    syn_det_rel = median(F.chlSSC(synd)) - sig.pro_chlSSC_sd * 1.4826 * mad(F.chlSSC(synd), 1);
    det(synd) = det(synd) & F.chlSSC(synd) < syn_det_rel;
end
class(det) = 0;
info.trace.after_detritus = class;
% Syn must sit near this file's Syn cluster in PE:chl, PE spectrum and size
syn = class == 2;
% the reference (centre and spread) is taken from Syn-named events no larger than
% syn_ref_max_size (Nov 2026). A broad PE-bearing component of large particles can be
% named Syn (preserved winter CHL runs EN627 C45N05, AR99 C02N16; underway AR88
% 26Apr(3) Sample(30), EN627 1Feb2019a Sample(1)); its events then outnumbered the real
% Syn, the reference moved to size +0.2 to +0.5, and "no Euk much smaller than Syn"
% removed the small Euks. Real Syn peak at -1.5 to -0.75 (winter EN627 the largest)
synr = syn;
if sum(syn & F.size <= sig.syn_ref_max_size) >= sig.syn_ref_min_n
    synr = syn & F.size <= sig.syn_ref_max_size;
end
% ... and, in files triggered on PE as well as chl, from Syn-named events clearly above
% the chl trigger edge when there are syn_ref_min_n of them (Nov 2026). In winter EN661
% 05Feb(20) Sample(27) a tight cluster of tiny PE-triggered events below the chl edge
% (size -2.5, PE:chl +1.4) outnumbered the real Syn (size -1.1, PE:chl 0); the reference
% went to it and the real Syn became Euk with Syn (the Syn rescue already has this rule).
% Only where those events have Syn-like PE:chl: where the Syn-named events above the edge
% are a broad particle component (EN661 06Feb(5) Sample(5), PE:chl -1.3) the rule is skipped
if sig.syn_ref_above_edge && isfield(edge, 'BL3')
    sa = synr & F.BL3 > edge.BL3 + sig.edge_pro_band;
    if sum(sa) >= sig.syn_ref_min_n && abs(median(F.PEchl(sa)) - sig.syn_PEchl_default) < sig.syn_PEchl_tol
        synr = sa;
    end
end
% ... and never from a set whose median size is no Syn size: with fewer than
% syn_ref_min_n small Syn-named events the fallback to all of them took a broad large PE
% component as the reference (AR29 16Apr2018A Sample(9): 16 small Syn, 70 large PE
% particles, reference size +1.2, Euks 7,049 -> 195 as "smaller than Syn" (Dec 2026)).
% The small ones are then used when there are syn_ref_min_n_small, else the defaults
info.syn_ref_fallback = 0;
if isfield(sig, 'syn_ref_min_n_small') && any(synr) && median(F.size(synr)) > sig.syn_ref_max_size
    sm = syn & F.size <= sig.syn_ref_max_size;
    if sum(sm) >= sig.syn_ref_min_n_small, synr = sm; info.syn_ref_fallback = 1;
    else, synr = false(size(syn)); info.syn_ref_fallback = 2; end
end
% ... and with no small Syn-named events, the mixture may have named the real Syn
% something else (AR29 28Apr2018B Sample(38): 33 small PE events with the Syn spectrum
% in a crypto component, a large PE component named Syn). Small PE events with a
% Syn-type spectrum (GL3 clear of its floor, GL2:GL3 above syn_min_GL2GL3) and Syn-like
% PE:chl are then named Syn and set the reference when there are syn_ref_pe_min_n
% In PE+chl trigger files only events clearly above the chl trigger edge (edge_pro_band, as
% for the reference above) are named (sig.syn_ref_pe_above_edge, 28 Dec 2026): PE-only junk
% below and just above the chl edge passes the per-event test (AR29 transect 05 C56N6 CHL:
% 26,990 named, ~170 real Syn; 2,500 junk within 0.1 of the edge). Not in chl-trigger files
pe_ab_ = true(size(syn));
if isfield(sig, 'syn_ref_pe_above_edge') && sig.syn_ref_pe_above_edge && isfield(edge, 'BL3') && isfield(edge, 'GL2')
    pe_ab_ = F.BL3 > edge.BL3 + sig.edge_pro_band;
end
if info.syn_ref_fallback == 2 && isfield(sig, 'syn_ref_pe_min_n')
    sp = pe_ab_ & has_pe & F.size <= sig.syn_ref_max_size & F.GL3 > finfo.floor.GL3 + sig.ratio_min_above_floor & ...
        F.GL2GL3 > sig.syn_min_GL2GL3 & abs(F.PEchl - sig.syn_PEchl_default) < sig.syn_PEchl_tol;
    if sum(sp) >= sig.syn_ref_pe_min_n
        class(sp) = 2; syn = class == 2; synr = sp; info.syn_ref_fallback = 3;
    end
end
info.n_syn_ref_pe = sum(synr & info.syn_ref_fallback == 3);
info.syn_ref_n_above = sum(syn & ~synr);
syn_PEchl = median(F.PEchl(synr)); syn_size = median(F.size(synr));
syn_GL2GL3 = median(F.GL2GL3(synr)); syn_BL3 = median(F.BL3(synr));
% group spectrum guard (sig.syn_ref_group_spec, 27 Dec 2026): when the reference Syn as a
% group are off the Syn PE spectrum (median GL2:GL3 below syn_min_GL2GL3 over those with GL3
% at least 10x above its floor, too dim for the per-event test), a junk cloud was named Syn
% (AR28B 03Apr2018 PE C003N07: 2,218 junk at GL2:GL3 0.06, reference -0.08, 7 real Syn
% kept); the reference is then taken from the Syn-named events with a measured Syn-type
% spectrum (GL3 100x above floor, GL2:GL3 above syn_min_GL2GL3), when there are
% syn_ref_spec_min_n (fallback 4); with fewer (that run: 1 of 1,023), the real Syn were
% named something else, so small PE events with a Syn-type spectrum and Syn-like PE:chl are
% named Syn and set the reference, as fallback 3 (fallback 5); with none of those either,
% the defaults (fallback 6). The junk keeps its Syn label here; syn_junk_basins takes it out
info.syn_ref_hi = false; info.syn_ref_group_GL2GL3 = NaN; info.syn_ref_group_nspec = NaN; info.syn_ref_group_n = sum(synr);
if isfield(sig, 'syn_ref_group_spec') && sig.syn_ref_group_spec && any(synr)
    g10_ = synr & F.GL3 > finfo.floor.GL3 + sig.comp_ratio_min_above_floor;
    sp_ = synr & F.GL3 > finfo.floor.GL3 + sig.ratio_min_above_floor & F.GL2GL3 > sig.syn_min_GL2GL3;
    if sum(g10_) >= sig.syn_ref_spec_min_n, info.syn_ref_group_GL2GL3 = median(F.GL2GL3(g10_)); end
    info.syn_ref_group_nspec = sum(sp_);
    gmax_ = Inf; if isfield(sig, 'syn_ref_group_max_GL2GL3'), gmax_ = sig.syn_ref_group_max_GL2GL3; end
    if info.syn_ref_group_GL2GL3 < sig.syn_min_GL2GL3 || info.syn_ref_group_GL2GL3 > gmax_
        sp_ = sp_ & F.GL2GL3 < gmax_;
        hi_ = info.syn_ref_group_GL2GL3 > gmax_; info.syn_ref_hi = hi_; % junk above the Syn spectrum: its few clean events are no reference, go to the PE-event fallback (AR29 C56N6 CHL, Dec 2026)
        if ~hi_ && sum(sp_) >= sig.syn_ref_spec_min_n
            synr = sp_; info.syn_ref_fallback = 4;
        else
            sp3_ = pe_ab_ & has_pe & F.size <= sig.syn_ref_max_size & F.GL3 > finfo.floor.GL3 + sig.ratio_min_above_floor & ...
                F.GL2GL3 > sig.syn_min_GL2GL3 & F.GL2GL3 < gmax_ & abs(F.PEchl - sig.syn_PEchl_default) < sig.syn_PEchl_tol;
            if isfield(sig, 'syn_ref_pe_min_n') && sum(sp3_) >= sig.syn_ref_pe_min_n
                class(sp3_) = 2; syn = class == 2; synr = sp3_; info.syn_ref_fallback = 5;
            else
                synr = false(size(syn)); info.syn_ref_fallback = 6;
            end
        end
        syn_PEchl = median(F.PEchl(synr)); syn_size = median(F.size(synr));
        syn_GL2GL3 = median(F.GL2GL3(synr)); syn_BL3 = median(F.BL3(synr));
    end
end
if ~any(synr)
    % no Syn: every Syn reference from the defaults (syn_BL3 and syn_GL2GL3 stayed NaN before
    % classifier review step 3, which made the crypto PE scale NaN and every crypto bright)
    syn_PEchl = sig.syn_PEchl_default; syn_size = sig.syn_size_default;
    syn_BL3 = sig.syn_BL3_default; syn_GL2GL3 = sig.syn_GL2GL3_default;
end
% GL2:GL3 is only meaningful where GL3 is clear of its floor (dim summer Syn are not)
gl3ok = F.GL3 > finfo.floor.GL3 + sig.ratio_min_above_floor;
% ... and the reference PE:chl from those of them with a measured Syn-type spectrum
% (GL3 clear of its floor, GL2:GL3 above syn_min_GL2GL3) when there are at least
% syn_ref_spec_min_n (Nov 2026). In MVCO MV337N04 (preserved) a cloud of dim PE
% particles (PE:chl ~ -0.7, GL3 at its floor so no spectrum test) was named Syn and
% outnumbered the 42 real Syn (PE:chl +0.35) ten to one, so the Syn check kept the
% cloud. Where dim Syn have GL3 at the floor (summer) the brighter Syn set the value
info.syn_ref_n_spec = sum(synr & gl3ok & F.GL2GL3 > sig.syn_min_GL2GL3);
info.syn_ref_spec_valley = struct('tested', false, 'sep', NaN, 'pc', NaN, 'pa', NaN, 'low', NaN);
if info.syn_ref_n_spec >= sig.syn_ref_spec_min_n
    pc_ = median(F.PEchl(synr & gl3ok & F.GL2GL3 > sig.syn_min_GL2GL3));
    use_ = true;
    % only where the reference Syn hold a separate lower PE:chl cloud (a valley between it
    % and the spectrum-tested centre, MV337N04): in one continuous cloud the bright-GL3 Syn
    % are its high-PE part, and their centre cut the low-PE half (HB1907 C04N06 CHL:
    % centre +0.07 against the hand Syn median -0.59; 1,008 hand Syn unassigned, Dec 2026)
    if isfield(sig, 'syn_ref_spec_valley') && sig.syn_ref_spec_valley.on && sum(synr) >= sig.syn_ref_spec_min_n
        sv_ = sig.syn_ref_spec_valley; q_ = F.PEchl(synr); q_ = q_(isfinite(q_)); pa_ = median(q_);
        gk_ = (pc_ - sv_.span):0.01:pc_; fk_ = ksdensity(q_, gk_, 'Bandwidth', sv_.bw);
        sep_ = false; low_ = NaN;
        lm_ = find(fk_(2:end - 1) >= fk_(1:end - 2) & fk_(2:end - 1) >= fk_(3:end)) + 1;
        lm_ = lm_(gk_(lm_) <= pc_ - sv_.min_below);
        for k_ = lm_(:)'
            v_ = min(fk_(k_:end));
            if v_ <= sv_.max_valley * min(fk_(k_), fk_(end)), sep_ = true; low_ = gk_(k_); end
        end
        info.syn_ref_spec_valley = struct('tested', true, 'sep', sep_, 'pc', pc_, 'pa', pa_, 'low', low_);
        use_ = sep_;
    end
    if use_, syn_PEchl = pc_; end
end
% Syn pigment types differ in GL2:GL3 and a sample can hold a mixture (e.g. two
% types at ~0.26 and ~0.4 in AR92), so accept the range spanned by this file's Syn
% components (those with a Syn-type spectrum measured clear of the GL3 floor), not one centre
syn_range = syn_ratio_range(mu, syn_GL2GL3, sig);
if info.syn_ref_hi && isfinite(syn_GL2GL3), syn_range = [syn_GL2GL3 syn_GL2GL3]; end % the Syn components are the junk: window on the rebuilt reference
% PE:chl below Syn (PE euks) uses the fixed tolerance; size uses it widened to the
% file's Syn spread; more PE per chl than Syn is allowed further (dim-chl Syn near the
% chl trigger edge or detected by PE alone), up to syn_PEchl_sd robust SDs
if any(synr)
    syn_PEchl_sdv = 1.4826 * mad(F.PEchl(synr), 1);
    % size centre and spread from the peak of the distribution, which neither an upward
    % smear of large Syn nor tiny signals below shift or stretch
    [syn_size, syn_size_sdv] = peak_centre(F.size(synr));
else
    syn_PEchl_sdv = 0; syn_size_sdv = 0;
end
% Syn PE before the check, for the PE gap below; events too large for Syn are left
% out (a high-PE crypto component named Syn in AR34B files put the PE peak above the
% real Syn, and the gap below it removed every Syn). Only the upper size limit: the
% faint pile the gap is for is small
gs0 = F.GL2(syn & F.size <= syn_size + sig.syn_size_tol);
% one continuous Syn cloud (no separate low-PE:chl cloud, syn_ref_spec_valley): its low
% PE:chl side runs down to the chl trigger, PE falling faster than chl, and a fixed
% tolerance cuts across it (HB1907 C04N06 CHL: hand Syn to -1.29, bound -1.00; the cut
% tail formed its own pool basin and was called Pro). The bound is then the Syn-named
% events' median less low_sd of their low-side robust SDs, when that is lower
syn_PEchl_lo = syn_PEchl - sig.syn_PEchl_tol;
if isfield(info, 'syn_ref_spec_valley') && isfield(sig, 'syn_ref_spec_valley') && isfield(sig.syn_ref_spec_valley, 'low_sd') && sum(syn) >= sig.syn_ref_spec_min_n && ~isequal(info.syn_ref_spec_valley.sep, true)
    q_ = F.PEchl(syn); q_ = q_(isfinite(q_)); m_ = median(q_);
    syn_PEchl_lo = min(syn_PEchl_lo, m_ - sig.syn_ref_spec_valley.low_sd * (m_ - prctile(q_, 15.87)));
end
info.syn_PEchl_lo = syn_PEchl_lo;
% a separate low-PE:chl cloud among the Syn-named events whose spectrum is not Syn's: small
% Euks with more PE-channel signal per chl than NES-LTER Euks (EXPORTS SR1812, North Pacific,
% PE:chl -0.5 to -0.9 against Syn ~0 and GL2:GL3 ~0.6 against Syn 0.44) sat inside the fixed
% PE:chl tolerance and the spread-based bound. The bound moves up to the valley above the cloud
info.syn_lowcloud = struct('tested', false, 'applied', false, 'valley', NaN, 'low', NaN, 'GL2GL3', NaN, 'n', 0);
if isfield(sig, 'syn_lowcloud') && sig.syn_lowcloud.on && sum(syn) >= sig.syn_ref_spec_min_n && isfinite(syn_PEchl)
    lc_ = sig.syn_lowcloud; q_ = F.PEchl(syn); q_ = q_(isfinite(q_));
    gk_ = (syn_PEchl - lc_.span):0.01:(syn_PEchl + lc_.peak_win); fk_ = ksdensity(q_, gk_, 'Bandwidth', lc_.bw);
    w_ = gk_ >= syn_PEchl - lc_.peak_win; [pm_, ic_] = max(fk_ .* w_);
    lm_ = find(fk_(2:end - 1) >= fk_(1:end - 2) & fk_(2:end - 1) >= fk_(3:end)) + 1;
    lm_ = lm_(gk_(lm_) <= gk_(ic_) - lc_.min_below);
    vb_ = NaN; lb_ = NaN;
    for k_ = lm_(:)'
        [v_, j_] = min(fk_(k_:ic_)); j_ = k_ - 1 + j_;
        if v_ <= lc_.max_valley * min(fk_(k_), pm_) && ~(gk_(j_) <= vb_), vb_ = gk_(j_); lb_ = gk_(k_); end
    end
    info.syn_lowcloud.tested = true;
    if isfinite(vb_) && vb_ > syn_PEchl_lo
        lo_ = syn & F.PEchl < vb_ & F.PEchl >= syn_PEchl_lo; ls_ = lo_ & F.GL3 > finfo.floor.GL3 + sig.comp_ratio_min_above_floor; % a median, so GL3 10x above its floor is enough (as the group test above)
        info.syn_lowcloud.valley = vb_; info.syn_lowcloud.low = lb_; info.syn_lowcloud.n = sum(lo_);
        if sum(ls_) >= sig.syn_ref_spec_min_n
            info.syn_lowcloud.GL2GL3 = median(F.GL2GL3(ls_));
            if info.syn_lowcloud.GL2GL3 > lc_.max_GL2GL3
                syn_PEchl_lo = vb_; info.syn_lowcloud.applied = true; info.syn_PEchl_lo = syn_PEchl_lo;
            end
        end
    end
end
class(syn & (F.PEchl < syn_PEchl_lo | F.PEchl > syn_PEchl + max(sig.syn_PEchl_tol, sig.syn_PEchl_sd * syn_PEchl_sdv) | ...
    F.size > syn_size + sig.syn_size_tol | F.size < syn_size - min(sig.syn_size_max_below, max(sig.syn_size_tol_below, sig.syn_size_sd * syn_size_sdv)) | ...
    (gl3ok & (F.GL2GL3 < syn_range(1) - sig.syn_GL2GL3_tol | F.GL2GL3 > syn_range(2) + sig.syn_GL2GL3_tol)))) = 0;
% boundaries of the Syn check, kept for plotting (plot_v2_rules)
info.rules.syn_check = struct('PEchl', syn_PEchl, 'PEchl_lo', syn_PEchl_lo, ...
    'PEchl_hi', syn_PEchl + max(sig.syn_PEchl_tol, sig.syn_PEchl_sd * syn_PEchl_sdv), ...
    'size', syn_size, 'size_hi', syn_size + sig.syn_size_tol, ...
    'size_lo', syn_size - min(sig.syn_size_max_below, max(sig.syn_size_tol_below, sig.syn_size_sd * syn_size_sdv)), ...
    'GL2GL3_lo', syn_range(1) - sig.syn_GL2GL3_tol, 'GL2GL3_hi', syn_range(2) + sig.syn_GL2GL3_tol, ...
    'gl3ok_min', finfo.floor.GL3 + sig.ratio_min_above_floor);
% Syn must carry PE close to the Syn cluster's (dim-chl Syn keep normal PE; events
% low in both chl and PE are not Syn). Spreads are taken from the low side of the
% distribution, which an upward tail (winter smear) does not stretch
% Rare-Syn files: the mixture's Syn label can hold mostly low-chl particles (EN644 (1) C17N04 pro:
% 52 hand Syn, 276 GMM Syn), which drags the Syn-relative detritus cut above far below the real
% Syn (-3.36) and lets those particles stay Syn. Where enough Syn reference events remain, take
% that cut again from them (syn_rel_from_ref; EN644 C17N04: 90 -> 4 false Syn, no hand Syn lost;
% preserved holdout: 699 false Syn removed for 399 hand Syn; live holdout: 14 of 300 runs change
% by < 2%, Dec 2026). The PE floor below stays on all Syn: from the reference it lost dim Syn
% below the chl edge (EN668 (1) C001N15 CHL: 1139 hand Syn)
if isfield(sig, 'syn_rel_from_ref') && sig.syn_rel_from_ref && sum(synr & class == 2) >= sig.syn_ref_min_n
    rs = synr & class == 2;
    syn_det_rel = median(F.chlSSC(rs)) - sig.pro_chlSSC_sd * 1.4826 * mad(F.chlSSC(rs), 1);
    class(class == 2 & F.chlSSC < sig.detritus_max_chlSSC & F.chlSSC < syn_det_rel) = 0;
end
syn_PE_floor = -Inf;
if any(class == 2)
    gs = F.GL2(class == 2); gmed = median(gs);
    syn_PE_floor = gmed - max(sig.syn_PE_tol_below, sig.syn_PE_sd * (gmed - prctile(gs, 15.87)));
    % ... and above a PE gap. In OR-trigger files, faint events that cleared only the
    % GL2 trigger pile up at its edge, separated from the Syn cluster by a trough in
    % PE. The gap is found in the Syn PE distribution before the Syn check (which
    % removes most of the pile by size, leaving its Syn-sized part as a flat tail with
    % no visible trough): a local minimum below the Syn peak, under syn_PE_gap_frac of
    % the peak density, with density rising again below it by syn_PE_gap_rise into a
    % pile of at least syn_PE_gap_min_pile events. Syn whose PE runs smoothly down to
    % the trigger edge (summer) have no such gap and keep the statistical floor
    pe_gap = -Inf; info.syn_PE_gap_peak = NaN;
    if numel(gs0) >= sig.syn_PE_gap_min_n
        [fk, gk] = ksdensity(gs0, 'NumPoints', 400, 'Bandwidth', sig.syn_PE_gap_bw);
        [fm, ip] = max(fk); best = Inf;
        % the Syn peak is taken above the GL2 trigger band (syn_PE_gap_peak_above_edge, Dec
        % 2026): before the Syn check the trigger pile can outnumber the Syn, and the highest
        % density is then the pile itself, below which there is no gap (AR92 14Aug2025(3)
        % Sample(18): ~1,800 pile events at the GL2 edge, Syn peak 1.4 log above; ~130 pile
        % events, chl below the BL3 trigger and off the Syn BL2:GL2 line, stayed Syn). As in
        % the Euk chl gap, where the window's top density is only the pile's falling slope,
        % the highest local maximum above it is the peak
        if isfield(sig, 'syn_PE_gap_peak_above_edge') && isfinite(sig.syn_PE_gap_peak_above_edge) && isfield(edge, 'GL2')
            up = find(gk >= edge.GL2 + sig.syn_PE_gap_peak_above_edge);
            if ~isempty(up)
                [fm, ip] = max(fk(up)); ip = up(ip);
                if ip == up(1) && ip > 1 && fk(ip - 1) > fk(ip)
                    lm = up(2:end - 1); lm = lm(fk(lm) >= fk(lm - 1) & fk(lm) >= fk(lm + 1));
                    if ~isempty(lm), [fm, k] = max(fk(lm)); ip = lm(k); end
                end
            end
        end
        % ... and from the reference Syn's own PE peak where the density peak lies well below
        % it (sig.syn_PE_gap_peak_ref, 28 Dec 2026): a GL2 trigger pile reaching more than
        % syn_PE_gap_peak_above_edge above the edge stayed the peak, with no gap below the real
        % Syn (AR29 transect 05 C68N8 CHL: ~9,000 pile events at GL2 -1.75, reference Syn
        % +0.6). The highest local maximum within syn_PE_gap_peak_ref of the reference median
        if isfield(sig, 'syn_PE_gap_peak_ref') && isfinite(sig.syn_PE_gap_peak_ref) && any(synr)
            gr_ = median(F.GL2(synr));
            if gk(ip) < gr_ - sig.syn_PE_gap_peak_ref
                lm = 2:numel(gk) - 1; lm = lm(fk(lm) >= fk(lm - 1) & fk(lm) >= fk(lm + 1) & abs(gk(lm) - gr_) <= sig.syn_PE_gap_peak_ref);
                if ~isempty(lm), [fm, k] = max(fk(lm)); ip = lm(k); end
            end
        end
        info.syn_PE_gap_peak = gk(ip);
        for j = ip - 1:-1:2
            if fk(j) <= fk(j - 1) && fk(j) <= fk(j + 1) && fk(j) < sig.syn_PE_gap_frac * fm && ...
                    max(fk(1:j - 1)) > sig.syn_PE_gap_rise * fk(j) && sum(gs0 < gk(j)) >= sig.syn_PE_gap_min_pile && fk(j) < best
                best = fk(j); pe_gap = gk(j);
            end
        end
    end
    syn_PE_floor = max(syn_PE_floor, pe_gap);
    info.syn_PE_gap = pe_gap;
    class(class == 2 & F.GL2 < syn_PE_floor) = 0;
end
info.syn_PE_floor = syn_PE_floor;
% continuous Syn cloud: events the mixture left out of the Syn (pool or default Euk) that
% pass the same Syn check and PE floor join it (HB1907 C04N06 CHL: the low-PE tail
% of the Syn streak at the chl trigger, 389 hand Syn unassigned or called Pro, Dec 2026)
info.n_syn_streak = 0;
if isfield(sig, 'syn_ref_spec_valley') && isfield(sig.syn_ref_spec_valley, 'streak') && sig.syn_ref_spec_valley.streak && any(class == 2) && isfield(info, 'syn_ref_spec_valley') && isequal(info.syn_ref_spec_valley.sep, false)
    sl_ = syn_size - min(sig.syn_size_max_below, max(sig.syn_size_tol_below, sig.syn_size_sd * syn_size_sdv));
    st_ = ismember(class, [0 1]) & ~syn & isfinite(F.PEchl) & F.PEchl >= syn_PEchl_lo & F.PEchl <= syn_PEchl + max(sig.syn_PEchl_tol, sig.syn_PEchl_sd * syn_PEchl_sdv) & ...
        F.size <= syn_size + sig.syn_size_tol & F.size >= sl_ & F.GL2 >= syn_PE_floor & F.chlSSC > sig.detritus_max_chlSSC & ...
        ~(gl3ok & (F.GL2GL3 < syn_range(1) - sig.syn_GL2GL3_tol | F.GL2GL3 > syn_range(2) + sig.syn_GL2GL3_tol));
    if isfield(sig.syn_ref_spec_valley, 'streak_edge') && isfinite(sig.syn_ref_spec_valley.streak_edge) % only the tail at the chl trigger, chl-triggered runs (BL3 edge)
        if isfield(edge, 'BL3') && isfinite(edge.BL3), st_ = st_ & F.BL3 < edge.BL3 + sig.syn_ref_spec_valley.streak_edge; else, st_ = false(size(st_)); end
    end
    class(st_) = 2; info.n_syn_streak = sum(st_);
end
syn_rejected = syn & class == 0; %re-checked as Euks below
% split mode: claimed events the Syn check rejected, without PE, rejoin the default Euk
% (split.claim_fallback_euk, dev Dec 2026: EN706 C20N22 CHL, 278 hand Euk at PE:chl -1.55
% claimed by a wide Syn component, then left unassigned)
info.split.n_claim_fallback_euk = 0;
if split_on && isfield(sig.split, 'claim_fallback_euk') && sig.split.claim_fallback_euk && ~(isfield(sig, 'nope') && isfield(sig.nope, 'no_pro') && sig.nope.no_pro) %not PE runs (EN655 C07N13 PE: +137 hand-none Euk)
    fb_ = sp_claim & class == 0 & info.trace.after_detritus == 2 & ~has_pe & F.chlSSC > sig.detritus_max_chlSSC;
    class(fb_) = 1; info.split.n_claim_fallback_euk = sum(fb_);
end
info.trace.after_syncheck = class;
info.trace.syn_ref0 = struct('PEchl', syn_PEchl, 'GL2GL3', syn_GL2GL3, 'BL3', syn_BL3, 'size', syn_size, 'GL2GL3_range', syn_range);
% the tolerances above are broad, so take the file's Syn position from the checked events,
% with the same stable-set rule as above: those no larger than syn_ref_max_size, when there
% are syn_ref_min_n of them, else the reference above stays (classifier review step 4: in
% EN661 06Feb2021(5) Sample(5), 15-26 checked "Syn", 2-3 old-class Syn, the peak moved
% -1.09 -> -0.11 with the GL2:GL3 window and took the Euk minimum size with it)
[sref_ok, sref] = syn_ref_stable(F, class == 2, sig);
if sref_ok, syn_PEchl = sref.PEchl; syn_GL2GL3 = sref.GL2GL3; syn_BL3 = sref.BL3; syn_size = sref.size; end
% no known Euks are much smaller than Syn (Ostreococcus is only slightly smaller);
% smaller chlorophyll-bearing particles without PE are Pro only in Pro-setting files
class(class == 1 & F.size < syn_size - sig.euk_min_size_below_syn) = 0;
% ... and Euks smaller than the Syn peak must be brighter in chl than Pro can be:
% small no-PE events dimmer than pro_max_BL3 are Pro-like (bright Pro in files run
% without Pro settings, or Pro the mixture did not separate), not Euks (Nov 2026)
% Not in runs where Pro is never assigned (sig.no_pro_runtype, set by the discrete wrapper
% for preserved PE runs, Dec 2026): Pro carry no PE and are not recorded there, and the
% cut took the smallest Euks at the Syn peak size (EN668 C002N17 PE: 1,791 hand Euk)
euk_prolike = ~has_pe & F.size < syn_size & F.BL3 < sig.pro_max_BL3;
if isfield(sig, 'no_pro_runtype') && sig.no_pro_runtype, euk_prolike(:) = false; end
class(class == 1 & euk_prolike) = 0;
info.trace.euk_prolike = euk_prolike;
% Euks carry no PE: events named Euk that have PE with about the PE:chl of this file's
% Syn are not Euks (Nov 2026). In OR-trigger files faint Syn-like events detected by
% the PE trigger alone (chl below the chl edge) were put in Euk components (AR95,
% HRS2609, AR34B, RB1904: 40-90 per file); they are left for the Syn rules and the
% catch-all. (Replaces the Pro-tail cut, which removed no-PE events within 0.4 of
% the chl edge and no larger than Syn: in summer files that sliced the bottom off real
% small-Euk clusters, ~3,500 old-class Euks in 12 TN368 files; the Euk chl-gap rule
% handles the no-PE pile at the edge where there is one)
% Syn-like PE for Euks: within syn_PEchl_tol of Syn, or above the low-cloud valley where that
% bound applied (the cloud below it is a non-Syn group: SR1812 small Euks, Jan 2027)
synpe_lo = syn_PEchl - sig.syn_PEchl_tol; if info.syn_lowcloud.applied, synpe_lo = max(synpe_lo, info.syn_PEchl_lo); end
euk_synpe = class == 1 & has_pe & F.PEchl > synpe_lo;
class(euk_synpe) = 0;
info.n_euk_synpe = sum(euk_synpe);
% where the trigger-noise pile dominates (capped fit, pre-2019), no-PE events in the
% edge band are left out at any size, as the old per-cruise classifiers did (raw BL3
% < 200 with a trigger of 100); flag 3
pile_cut = class == 1 & pile_ev;
class(pile_cut) = 0;
% events in a component named PE euk (broad large-particle components can hold
% high-PE cryptos and large Euks together) but without PE of their own are Euks
class(class == 3 & ~has_pe) = 1;
% Euks must have clearly more chl per scatter than non-phytoplankton particles.
% Euks are variable, so the cut is the looser of (Euk median - euk_chlSSC_tol) and
% the midpoint between the Euk median and the median of this file's large
% non-phytoplankton particles (scatter without matching chl). Euk references (this median,
% the Euk chl-size line, Euk PE:chl and GL2) are taken from Euks without PE: PE euks are
% still in class 1 here and leave it only at the PE-euk step (classifier review step 4)
euk = class == 1;
if any(euk)
    euk_cut = euk_chlSSC_cut(F, euk_ref_set(class, has_pe), syn_size, sig, finfo);
    info.euk_chlSSC_cut = euk_cut;
    class(euk & F.chlSSC < euk_cut) = 0;
    % large Euks are sparse and can be absorbed by a broad detritus component (named
    % 0 from its mean); give back events in such components that individually sit
    % in this file's Euk chl:size band, have no PE, and are well larger than Syn
    in_det = false(n, 1); in_det(has_chl) = mu.label(comp) == 0 & d2own <= chi2inv(cfg.outlier_p, size(X, 2));
    euk_back = class == 0 & in_det & ~has_pe & F.chlSSC > euk_cut & F.size > syn_size + sig.euk_rescue_size_above_syn;
    class(euk_back) = 1;
    info.n_euk_rescued = sum(euk_back);
end
% events the mixture put with Syn but that failed the Syn check (too little PE
% for their chl, or too large) are re-checked as Euks: chl normal for a Euk of their
% size (within euksyn_max_chl_below_euk of the Euk chl-size line) and no smaller
% than Euks may be -> Euk with Syn (5) if they carry PE with a Syn-like spectrum,
% else Euk (1)
pe_syn_rej = false(n, 1); %Syn-reject route into class 5, for class_rules
% one Euk chl-size line for this test, the low-chl Euk-with-Syn test and class_rules (two
% lines from different Euk sets before classifier review step 4)
euk_line = [];
eref = euk_ref_set(class, has_pe); if sum(eref) >= sig.min_ref_n, euk_line = robustfit(F.size(eref), F.BL3(eref)); end
if any(syn_rejected) && ~isempty(euk_line)
    be = euk_line;
    ER_ = []; if isfield(sig, 'euk_local_ref') && sig.euk_local_ref.on, ER_ = euk_local(F.size, F.BL3, eref, sig); end %step 45 (1 Jan 2027): local Euk chl-size reference (sig.euk_local_ref)
    chlT_ = chl_for_tests(F, info, syn_rejected | class == 5, fcsdat, finfo, sig); %step 47 (1 Jan 2027): saturated chl filled ahead (euk_local_ref.fill_ahead)
    eukish = syn_rejected & ~euk_local_below(ER_, be, F.size, chlT_, sig) & ...
        F.size > syn_size - sig.euk_min_size_below_syn & F.chlSSC > sig.detritus_max_chlSSC;
    pe_syn = F.GL2 > pe_min & F.PEchl > median(F.PEchl(euk_ref_set(class, has_pe))) + sig.euksyn_min_PEchl_above_euk & ...
        (~gl3ok | (F.GL2GL3 > syn_range(1) - sig.syn_GL2GL3_tol & F.GL2GL3 < syn_range(2) + sig.syn_GL2GL3_tol));
    % events with Syn-level PE per chl (Euks have ~1000x less) that failed only the
    % spectrum test are not plain Euks: leave them for the catch-all
    synpe = has_pe & F.PEchl > synpe_lo;
    % Euk with Syn here must meet the same rules as from the PE-euk step: clearly
    % larger than Syn and clearly less PE per chl than Syn (else they stay unassigned)
    euksyn_ok = F.size > syn_size + sig.peeuk_size_above_syn & F.PEchl < syn_PEchl - sig.peeuk_PEchl_below_syn;
    class(eukish & pe_syn & euksyn_ok) = 5;
    pe_syn_rej = pe_syn & F.PEchl < syn_PEchl - sig.peeuk_PEchl_below_syn;
    class(eukish & ~pe_syn & ~synpe) = 1;
    info.n_syn_rejected_rechecked = [sum(eukish & pe_syn & euksyn_ok) sum(eukish & ~pe_syn & ~synpe) sum(eukish & ~pe_syn & synpe)];
    info.trace.synpe_held = eukish & ~pe_syn & synpe;
end
% chl gap at the bottom of the Euks (Nov 2026): faint events that just clear the
% chl trigger pile up at its edge. Where the chl distribution of small no-PE
% particles (Euks and unassigned, smaller than Syn + euk_gap_size_above) has a deep
% minimum between that pile and the Euk peak, small Euks below the minimum are left
% unassigned (and the catch-all may not re-add them). Files whose smallest Euks run
% smoothly down to the trigger have no such minimum and keep the rules above.
% The population below the minimum must peak within euk_gap_pile_max_above_edge of the
% chl edge (Nov 2026): a cluster well above the edge is not trigger noise. In MVCO
% MV337N04 (preserved) the window took in the large Euks as the "Euk peak", and the
% whole small-Euk cluster (peak ~1.0 above the edge) fell below the minimum between
% the two; underway trigger-noise piles peak 0.37-0.60 above the edge
euk_below_gap = false(n, 1);
info.euk_chl_gap = -Inf; info.euk_gap_peak = NaN;
if isfield(edge, 'BL3')
    cand = ismember(class, [0 1]) & ~has_pe & F.size < syn_size + sig.euk_gap_size_above & F.BL3 > edge.BL3 - 0.05 & ...
        F.SSC > finfo.floor.SSC + 0.1;
    x = F.BL3(cand);
    % mid-cluster test density: candidates plus Pro (leaving Pro out leaves a hole that reads as a bump)
    xa = F.BL3(cand | (class == 7 & ~has_pe & F.size < syn_size + sig.euk_gap_size_above & F.BL3 > edge.BL3 - 0.05 & F.SSC > finfo.floor.SSC + 0.1));
    if numel(x) >= sig.euk_gap_min_n
        [fk, gk] = ksdensity(x, 'NumPoints', 400, 'Bandwidth', sig.euk_gap_bw);
        % Euk peak: the highest density at least euk_gap_min_above_edge above the edge
        up = find(gk >= edge.BL3 + sig.euk_gap_min_above_edge);
        if ~isempty(up)
            [fm, ip] = max(fk(up)); ip = up(ip); best = Inf;
            % a large trigger pile can reach past euk_gap_min_above_edge: the window's
            % highest density is then the pile's falling slope at the window's lower
            % end, not a peak, and the gap above it is never searched (AR39B
            % 08Oct2019d Sample(113): pile 5x the Euk peak, gap at BL3 0-0.3 between
            % them, 670 pile events named Euk). Use the highest local maximum above it
            if sig.euk_gap_peak_local && ip == up(1) && ip > 1 && fk(ip - 1) > fk(ip)
                lm = up(2:end - 1); lm = lm(fk(lm) >= fk(lm - 1) & fk(lm) >= fk(lm + 1));
                if ~isempty(lm), [fm, k] = max(fk(lm)); ip = lm(k); end
            end
            % no gap below the chosen peak (e.g. the peak sits in the low-chl tail, EN608 05Feb2018A S108/S110):
            % try higher local maxima at least euk_gap_alt_peak_frac of its density, densest first (v2 2026-12-29a)
            pks = ip;
            if isfield(sig, 'euk_gap_alt_peak_frac') && isfinite(sig.euk_gap_alt_peak_frac)
                lm2 = find(gk(2:end - 1) > gk(ip)) + 1; lm2 = lm2(fk(lm2) >= fk(lm2 - 1) & fk(lm2) >= fk(lm2 + 1) & fk(lm2) >= sig.euk_gap_alt_peak_frac * fm);
                [~, o] = sort(fk(lm2), 'descend'); pks = [ip, reshape(lm2(o), 1, [])];
            end
            for ipk = pks
            if isfinite(info.euk_chl_gap), break, end
            ip = ipk; fm = fk(ip); best = Inf;
            info.euk_gap_peak = gk(ip);
            for j = ip - 1:-1:2
                if gk(j) <= edge.BL3, break, end
                if fk(j) <= fk(j - 1) && fk(j) <= fk(j + 1) && (fk(j) < sig.euk_gap_frac * fm || ...
                        (fk(j) < sig.euk_gap_frac_shallow * fm && gap_euks_smaller(F, class == 1 & cand, gk(j), sig))) && ...
                        max(fk(1:j - 1)) > sig.euk_gap_rise * fk(j) && sum(x < gk(j)) >= sig.euk_gap_min_pile && fk(j) < best && ...
                        pile_near_edge(fk(1:j - 1), gk(1:j - 1), edge.BL3, sig.euk_gap_pile_max_above_edge) && ...
                        ~(isfield(sig, 'euk_gap_mid_cluster') && sig.euk_gap_mid_cluster && ~pro_measured && ...
                        mid_cluster_sig(xa, gk(j), edge.BL3 + sig.euk_gap_pile_max_above_edge, edge.BL3, sig)) && ...
                        ~(isfield(sig, 'euk_gap_cell_max_fedge') && sig.euk_gap_cell_max_fedge > 0 && ...
                        gap_below_cells(gap_below_shape(F, cand, gk(j), edge.BL3), sig) && ~gap_below_small(F, cand, gk(j), syn_size, sig))
                    best = fk(j); info.euk_chl_gap = gk(j);
                end
            end
            end
        end
    end
    euk_below_gap = F.BL3 < info.euk_chl_gap & F.size < syn_size + sig.euk_gap_size_above & ~has_pe;
    if isfinite(info.euk_chl_gap), info.euk_gap_shape = gap_below_shape(F, cand, info.euk_chl_gap, edge.BL3); end
    class(class == 1 & euk_below_gap) = 0;
end
info.n_euk_below_gap = sum(euk_below_gap & info.trace.after_gmm == 1);
% Pro have no PE: GL2 must be at the noise level seen in this file's Euks
% (which also lack PE), else the file's GL2 floor plus a default
% (the ceiling is set in every file: class_rules applies it to Pro from later steps too)
pro = class == 7;
eref = euk_ref_set(class, has_pe); %(Euks without PE: classifier review step 4)
if sum(eref) >= 20
    pro_GL2_max = median(F.GL2(eref)) + sig.pro_GL2_above_euk;
else
    pro_GL2_max = finfo.floor.GL2 + sig.pro_GL2_default_above_floor;
end
if any(pro)
    % ... and well outside the Pro cluster's own GL2 spread, so the cut falls in the
    % sparse tail instead of slicing through the top of the cluster
    pro_GL2_max = max(pro_GL2_max, median(F.GL2(pro)) + sig.pro_GL2_sd * 1.4826 * mad(F.GL2(pro), 1));
    class(pro & F.GL2 > pro_GL2_max) = 0;
end
info.pro_GL2_max = pro_GL2_max;
% Pro are small single cells: chl pulse no wider than pro_max_AH_above_ref above the
% pulse reference (see 'wide' above), and no wider than the Pro's own pulse-shape
% spread allows: median + pro_AH_sd x the spread on the narrow side (which a
% wide-pulse group above cannot stretch). Summer Pro near the chl trigger have a
% broad, single-peaked A/H distribution whose tail the fixed cut sliced (AR92,
% HRS2609: 280-430 old-class Pro per file); tight fall Pro (AR95, spread ~0.05) keep
% a cut near the fixed one, below their separate wide group at +0.3 to +0.45 (Nov 2026)
pro = class == 7;
pro_AH_max = info.pulse_ref_AH + sig.pro_max_AH_above_ref;
if any(pro) && isfinite(pro_AH_max)
    a = F.BL3_AH(pro); a = a(isfinite(a)); valley = Inf;
    % a separate wide-pulse group above the fixed cut (log A/H ~+0.35, same heights as Pro) is
    % not Pro (user call 13 Dec 2026, AR104 21Oct2026(3) Sample(31): 360 of 691): when the Pro
    % A/H density has a clear valley above the fixed cut, the spread comes from the narrow
    % group alone and the cut stays below the valley (else the wide group pulls the median up)
    if isfield(sig, 'pro_AH_valley_depth') && numel(a) >= sig.min_ref_n
        g_ = linspace(min(a), max(a), 200); d_ = ksdensity(a, g_, 'Bandwidth', 0.03);
        pk_ = find(d_(2:end-1) > d_(1:end-2) & d_(2:end-1) >= d_(3:end)) + 1;
        if numel(pk_) >= 2
            [~, o_] = sort(d_(pk_), 'descend'); p2 = sort(pk_(o_(1:2)));
            [dv, iv] = min(d_(p2(1):p2(2))); iv = iv + p2(1) - 1;
            if g_(iv) > pro_AH_max - sig.pro_max_AH_above_ref / 2 && dv < sig.pro_AH_valley_depth * min(d_(p2)) && g_(p2(2)) > pro_AH_max
                valley = g_(iv); a = a(a < valley);
            end
        end
    end
    am = median(a);
    pro_AH_max = min(max(pro_AH_max, am + sig.pro_AH_sd * (am - prctile(a, 15.87))), valley);
    info.pro_AH_valley = valley;
end
info.pro_AH_max = pro_AH_max;
pro_wide_pulse = F.BL3_AH > pro_AH_max; %false where pro_AH_max is NaN
info.trace.pro_wide_pulse = pro_wide_pulse;
pro_wide = pro & pro_wide_pulse;
class(pro_wide) = 0;
info.n_pro_wide = sum(pro_wide);
info.trace.after_pro_pe = class;

% PE-containing euks are often too rare to get their own component; pick them
% out event by event: PE present, larger than this file's Syn, and either less
% PE per chlorophyll than Syn or a cryptophyte-type PE spectrum
% PE spectrum relative to this file's Syn from BL2:GL3 (blue- vs green-excited PE;
% both stay on scale where GL2 saturates, and cryptophyte PE sits well below Syn).
% High-PE cryptos near GL2 saturation can have Syn-like PE:chl and a GL2:GL3 that is
% compressed, so the BL2:GL3 test is needed to recognise them
% physical channel -> file column (attune_config map; the PE channel is GL1-H before Aug 2019)
satch = @(ch) sat_col(fcsdat, finfo.col.(ch), sig.sat_frac);
satG2 = satch('GL2');
% GL3 clipped (crypto_gl3_clip, classifier step 34, Dec 2026): with BL2 590/40 (EN608, AR28B, AR29)
% GL3's ceiling (~1.6 log) is far below GL2's (~2.2), so the brightest cryptos pin GL3 while GL2 is
% still on scale; BL2:GL3 and GL2:GL3 then read Syn/Euk-like (+0.2 to +0.3 instead of ~-0.25) and
% no spectral test took them (AR29 22Apr(B) Sample(91): 112 unassigned at PE ~2, the top of the
% high-PE crypto cluster). Like GL2-saturated events, GL3-clipped ones with far more PE than a Syn
% (> crypto_min_PE_above_syn) are crypto-type. Later cruises clip GL2 first (GL3 ceiling ~2.3-2.7)
satG3 = false(n, 1); if isfield(sig, 'crypto_gl3_clip') && sig.crypto_gl3_clip, satG3 = satch('GL3'); end
% SYBR carryover compensation (sybr_comp, classifier step 31, Dec 2026): preserved phyto runs
% after SYBR-stained hbac runs pick up stain in large cells during the run (BL1 +0.31 log
% median with a SYBR run in the last 3 runs; Syn flat); the SYBR emission reaches BL2 at
% 5.6x BL1-H (bacteria in 24 hbac runs, 6 cruises 2018-2025, 5.3-5.9; same voltages as the
% phyto runs). BL2c = BL2 - c*BL1-H in linear units (at least min_frac of BL2), used only in
% the crypto low/high split and the BL2-based PE estimates where GL2 saturates; Euk and Syn
% rules keep raw BL2 (large Euks' own BL1 x 5.6 is a large share of their BL2). 249
% preserved hold-out runs: +67 events agreeing with the hand LowP/HighP gates, 20 runs
% better, 2 worse (AT46 C17N02 -3, EN644 C01N02 -1); see README "Preserved runs: SYBR carryover"
F.BL2c = F.BL2; info.sybr_comp = false;
if isfield(sig, 'sybr_comp') && sig.sybr_comp.on && all(ismember({'BL1-H' 'BL2-H'}, pn))
    b1h = fcsdat(:, find(strcmp(pn, 'BL1-H'), 1)); b2h = fcsdat(:, find(strcmp(pn, 'BL2-H'), 1));
    fr = 1 - sig.sybr_comp.c * b1h ./ max(b2h, 1);
    F.BL2c = F.BL2 + log10(max(fr, sig.sybr_comp.min_frac)); info.sybr_comp = true;
end
okB = ~satch('BL2') & ~satch('GL3') & F.BL2 > finfo.floor.BL2 + 1 & F.GL3 > finfo.floor.GL3 + 1;
% corrected BL2 in the crypto-type spectrum tests (sybr_comp.crypto_type, classifier step 44, Jan 2027):
% in a run stained from its start (EN649 Feb2020(3) C02N03 CHL, SYBR run 15 min before) the raised BL2
% makes low-PE cryptos read Syn/Euk-like (BL2:GL3 +0.28 vs -0.39 in the cast's other runs) and all
% three crypto-type tests below failed them (hand LowP 0/122 class 3). Set only by the run-level gate
% at the end of this function (sybr_comp.crypto_gate). Events at the BL3 ceiling keep raw BL2: they
% are bright Euks whose own BL1 gives corrections up to the min_frac cap (TN368 C16N14: 20 of 61
% went Euk -> crypto/unassigned) and no crypto reached the ceiling in the gated runs
B2t = F.BL2; if info.sybr_comp && isfield(sig.sybr_comp, 'crypto_type') && sig.sybr_comp.crypto_type
    B2t = F.BL2c; sB3_ = satch('BL3'); B2t(sB3_) = F.BL2(sB3_);
end
syB = class == 2 & okB & ~satG2;
% crypto-type spectrum: BL2:GL3 below this file's Syn by more than the larger of
% peeuk4_dBL2GL3 and crypto_dB_sd robust SDs of the Syn spectrum. Syn spectra are
% tight in winter (SD ~0.08) but wide in summer/fall when pigment types mix
% (SD up to ~0.3), where a fixed 0.3 offset is ordinary Syn spread
dB_cut = sig.peeuk4_dBL2GL3;
if sum(syB) >= sig.min_ref_n
    dB = (B2t - F.GL3) - median(B2t(syB) - F.GL3(syB));
    dB_cut = min(dB_cut, -sig.crypto_dB_sd * 1.4826 * mad(dB(syB), 1));
    dB_cut = crypto_abs_spec(dB_cut, median(F.BL2(syB) - F.GL3(syB)), fcshdr, sig);
else
    dB = nan(n, 1);
end
% PE euks: larger than Syn with clearly less PE per chl than Syn, or with a
% crypto-type spectrum; the spectrum route also needs PE per chl below the Syn
% median (Syn-like PE:chl on a larger particle is Syn or Syn on a particle), except
% where GL2 saturates and PE:chl is compressed (high-PE cryptos)
spec = F.GL2GL3 < sig.peeuk_max_GL2GL3 | (okB & dB < dB_cut);
% ... or where PE is more than crypto_min_PE_above_syn (~10 Syn) above this file's Syn: one
% Syn on a particle carries ~1 Syn of PE (classifier review step 3: 761 such events in the
% held-out live runs, 659 old-class crypto, 18 Syn; AR95, AR82A high-PE cryptos)
if any(class == 2), syn_GL2 = median(F.GL2(class == 2)); else, syn_GL2 = syn_PEchl + syn_BL3; end
spec_ok = satG2 | F.PEchl < syn_PEchl - sig.peeuk_spec_PEchl_below_syn | F.GL2 - syn_GL2 > sig.crypto_min_PE_above_syn;
g3cr = satG3 & F.GL2 - syn_GL2 > sig.crypto_min_PE_above_syn; spec = spec | g3cr; info.n_gl3clip_cr = sum(g3cr); %GL3-clipped bright cryptos (step 34)
% PE present on a large particle: clearly above the PE-channel signal of this
% file's large Euks, which is chl spillover (no PE). Their PE:chl falls with chl,
% so the floor is the Euks' PE:chl-vs-chl trend plus peeuk_spill_sd robust SDs
% (fixed pe_min_PEchl / peeuk_min_GL2 cuts ran through a separate PE band in
% summer files). Fixed cuts are the fallback when there are too few large Euks
big = F.size > syn_size + sig.peeuk_size_above_syn;
eub = class == 1 & big & F.BL3 > chl_min;
% (split.peeuk_fit_max_above_floor, dev Dec 2026) in split mode large PE euks with low PE:chl
% (bright chl) fall below the PE cut, go to the no-PE side and default to Euk, so they join
% this set and lift the floor above themselves (live AR39B Sample(124): 239 old PE euks
% at GL2 ~0 beside 888 Euks at GL2 -2.2, spillover SD 0.15 -> 0.58, 227 PE euks lost).
% Spillover-only Euks sit near the GL2 floor; leave out events clearly above it
if split_on && isfield(sig.split, 'peeuk_fit_max_above_floor'), eub = eub & F.GL2 <= pe_min + sig.split.peeuk_fit_max_above_floor; end
pe_big = has_pe & F.GL2 > sig.peeuk_min_GL2;
info.peeuk_spill = []; info.trace.peeuk_fit = eub; info.trace.sp_pe = sp_pe; info.pe_min_GL2_used = pe_min;
if sum(eub) >= sig.peeuk_spill_min_n
    bs = robustfit(F.BL3(eub), F.PEchl(eub));
    rs = F.PEchl(eub) - (bs(1) + bs(2) * F.BL3(eub));
    spill_sd = 1.4826 * mad(rs, 1);
    % the large-Euk set can hold PE euks (and particles) beside the Euks (AT46 C17N02:
    % 290 hand PE euks and 434 particles beside 736 Euks, SD 0.47 vs 0.20 for the
    % Euks; floor above every crypto). Where the residuals show a separate upper mode
    % above the dominant (spillover) one, the floor goes no higher than the valley
    % between them ('valley'). Two Euk modes without PE (EN655, EN668 summer) are
    % closer (0.4-0.6) with a shallow valley and leave the floor as it is
    spill_cut = spill_valley(rs, sig);
    spill_off = min(sig.peeuk_spill_sd * spill_sd, spill_cut);
    % (GL2 above pe_min, not has_pe: the trend replaces the fixed pe_min_PEchl cut here; chl,
    % the trigger pile and split parts are tested on pe_euk below)
    pe_big = F.GL2 > pe_min & F.PEchl > bs(1) + bs(2) * F.BL3 + spill_off;
    info.peeuk_spill = [bs' spill_sd spill_cut];
    % peeuk_spill_local (step 43, live): the large Euks' spillover streak, chl bin by chl bin. Below
    % chl ~1.75 Euk GL2 sits at the noise floor and sets the linear trend; above it spillover
    % rises about 1:1 with chl and curves above that trend (AR92 14Aug2025(3) S17: 33 bright
    % Euks into class 5). Per bin: the streak's centre from its lower quartile (a class-5 band
    % in the same bin cannot lift it), floor = centre + sd * spill_sd. Bins whose lower quartile
    % sits more than max_above above the linear trend are not the streak and are skipped. Past
    % the last valid bin the floor rises 1:1 with chl. The floor only raises the linear one.
    info.peeuk_spill_local = [];
    if isfield(sig, 'peeuk_spill_local') && sig.peeuk_spill_local.on
        Q = sig.peeuk_spill_local; eb = class == 1 & big & F.BL3 > chl_min;
        tr = @(x) bs(1) + (1 + bs(2)) * x; %linear trend in GL2
        ed = floor(min(F.BL3(eb)) / Q.bin) * Q.bin : Q.bin : max(F.BL3(eb)) + Q.bin;
        xc = []; fc = [];
        for k = 1:numel(ed) - 1
            m = eb & F.BL3 >= ed(k) & F.BL3 < ed(k + 1);
            if sum(m) < Q.min_n, continue, end
            x0 = median(F.BL3(m)); lq = prctile(F.GL2(m), 25);
            if lq - tr(x0) > Q.max_above, continue, end
            xc(end + 1) = x0; fc(end + 1) = lq + (0.674 + Q.sd) * spill_sd; %#ok<AGROW>
        end
        if ~isempty(xc)
            fl = interp1([xc xc(end) + 10], [fc fc(end) + 10], F.BL3, 'linear');
            fl(F.BL3 < xc(1)) = -Inf;
            lin = bs(1) + bs(2) * F.BL3 + spill_off + F.BL3;
            raise = isfinite(fl) & fl > lin;
            pe_big = pe_big & ~(raise & F.GL2 <= fl);
            info.peeuk_spill_local = [xc' fc'];
        end
    end
end
% crypto spectrum as PE (crypto_spec_pe, classifier step 36, Dec 2026): a clear crypto-type spectrum
% (BL2:GL3 below dB_cut, BL2/GL3 on scale and well above their floors) is itself evidence of PE, which
% chl spillover (Syn/Euk spectrum) cannot give. Where a second large-cell group (class-6 Euks) widens
% the spillover SD the trend floor sat above the low-PE cryptos (EN608 01Feb2018(2) C030N05/N01 PE
% runs: 0 low-PE crypto, ~80 hand-gated cryptos as Euk; the CHL runs got them back only through the
% preserved crypto keep, which PE runs skip: no BL3 trigger edge). Guards: PE:chl at least
% crypto_spec_pe_dPEchl above the clear large Euks' median (their spillover can itself read
% crypto-like: EN720 C08N09, SG2105 C03N21, 1000+ Euks), and BL2:GL3 also below the Syn
% crypto_spec_pe_syn_prc percentile by dB_cut (two Syn types: events with the lower type's spectrum
% read crypto-like against the median; EN706, EN720, EN617). The same events count as PE detected
% (has_pe) in the class rules. Preserved hold-out (249 runs): hand LowP/HighP agreement 5377 -> 5428,
% 11 runs better, none worse; live hold-out (300 files): 34 events, 23 of 31 new cryptos old-class crypto
info.n_crypto_spec_pe = 0; csp_all = false(n, 1);
if isfield(sig, 'crypto_spec_pe') && sig.crypto_spec_pe
    gPE = -Inf; if sum(eub) >= sig.min_ref_n, gPE = median(F.PEchl(eub)) + sig.crypto_spec_pe_dPEchl; end
    dBlo = -Inf(n, 1); if sum(syB) >= sig.min_ref_n, dBlo = (B2t - F.GL3) - prctile(B2t(syB) - F.GL3(syB), sig.crypto_spec_pe_syn_prc); end
    csp_all = okB & dB < dB_cut & dBlo < dB_cut & F.GL2 > pe_min & F.PEchl > gPE;
    csp = csp_all & ~pe_big; info.crypto_spec_pe_PEchl = gPE; info.n_crypto_spec_pe = sum(csp); pe_big = pe_big | csp;
end
% (pigmented, not the trigger pile, and not Pro: the PE-euk call used to overwrite any class)
pe_euk = pe_big & has_chl & ~pile_ev & class ~= 7 & F.size > syn_size + sig.peeuk_size_above_syn & ...
    F.chlSSC > sig.detritus_max_chlSSC & ...
    (F.PEchl < syn_PEchl - sig.peeuk_PEchl_below_syn | (spec & spec_ok));
if sig.peeuk_sat_spectrum
    % chl saturated: chl is capped, so PE:chl is overstated, and the brightest Euks'
    % chl spillover alone saturates GL2 (EN627 C45N05: BL3 at its ceiling, BL2/GL3 on
    % scale with a spillover/Syn-like BL2:GL3). Spillover and Syn PE share that
    % spectrum, so only a crypto-type spectrum shows PE there
    pe_euk = pe_euk & ~(satch('BL3') & okB & ~(dB < dB_cut));
end
info.crypto_dB_cut = dB_cut;
class(pe_euk) = 3;
class(class == 3 & ~pe_euk) = 0; %component-level PE euk calls must pass the same test
info.trace.after_peeuk = class;

% split PE euks (Nov 2026) by PE spectrum and amount:
%  5 = Euk with Syn: Syn-like PE spectrum, Euk-level chl, PE ~ one Syn's worth
%      (grazers with ingested Syn or Syn attached; not chance coincidences);
%      those with much less chl than Euks of their size go to 8 (Syn on a particle)
%  3 = low-PE cryptophytes and 4 = high-PE cryptophytes: cryptophyte-type spectrum
%      (BL2:GL3 below Syn); in winter/fall these form two compact groups that differ
%      mainly in PE and spectrum (dim ones more red-shifted; also ~3x less scatter), split per file when the
%      two groups are clearly there; otherwise split by a PE floor (dimmer = 3)
% The spectrum is read from BL2:GL3 (blue- vs green-excited PE; both stay on scale
% where GL2 saturates) relative to this file's Syn; GL2:GL3 where BL2 or GL3 is
% unusable; events saturated in GL2 with no usable BL2/GL3 are crypto-type.
% PE amount: GL2, or BL2 scaled to GL2 (from this file's Syn) where GL2 saturates.
pe3 = class == 3;
crypto_spec = false(n, 1); %crypto-type spectrum by the main rule, for class_rules (no PE euks: none)
euk_line5 = []; %Euk chl-size line of the class-5 low-chl test
euk_ref5 = []; %step 45 (1 Jan 2027): local Euk chl-size reference (sig.euk_local_ref): local Euk chl-size reference of the same test
info.crypto_split = struct('n', 0, 'accepted', false);
if any(pe3)
    satcr = satG2 | g3cr; %GL2-saturated (and step 34 GL3-clipped) events taken as crypto-type (see peeuk_sat_spectrum below)
    nosynref = false; dB_rel = NaN; %for the step 34 PE requirement below
    % Syn spectrum references from the same Syn as dB_cut above (the Syn before the PE-euk
    % step; recomputed from the Syn after it until classifier review step 4, so an event
    % could enter pe_euk on one cut and fail 'loose' on the other)
    sy = syB;
    if sum(sy) >= sig.min_ref_n
        dB = (B2t - F.GL3) - median(B2t(sy) - F.GL3(sy));
        dG = F.GL2GL3 - median(F.GL2GL3(sy));
        % spectral cuts relative to this file's Syn spread (see dB_cut above)
        dB_cut = min(sig.peeuk4_dBL2GL3, -sig.crypto_dB_sd * 1.4826 * mad(dB(sy), 1));
        dB_rel = dB_cut; %the file-relative cut before the fixed (step 32) floor
        dB_cut = crypto_abs_spec(dB_cut, median(F.BL2(sy) - F.GL3(sy)), fcshdr, sig);
        dG_cut = min(sig.peeuk4_dGL2GL3, -sig.crypto_dB_sd * 1.4826 * mad(dG(sy), 1));
        info.crypto_dB_cut = dB_cut;
        % Syn can be a mixture of pigment types (e.g. a second type ~0.7 below the
        % main one in BL2:GL3 in HRS2609 17Aug(11)), so a spectrum below the Syn
        % median is not enough: crypto-type means below every Syn type in the file
        % (the low end of the Syn spectrum distribution, minus a margin); otherwise
        % the PE is Syn-type (Euk with Syn). GL2-saturated PE euks are bright
        % cryptos regardless of spectrum (set after the split below)
        info.syn_ref_BL2GL3 = median(F.BL2(sy) - F.GL3(sy));
        PE = F.GL2; k = satG2 & okB;
        PE(k) = F.BL2c(k) - median(F.BL2c(sy) - F.GL2(sy));
        PEs = PE - median(F.GL2(sy));          %log10 Syn equivalents
        dB_low = min(dB_cut, prctile(dB(sy), sig.crypto_syn_low_prc) - sig.crypto_syn_low_margin);
        dG_low = min(dG_cut, prctile(dG(sy), sig.crypto_syn_low_prc) - sig.crypto_syn_low_margin);
        info.crypto_dB_low = dB_low;
        % events with far more PE than a Syn (> crypto_min_PE_above_syn, i.e. >10 Syn;
        % Euk with Syn holds ~one Syn's worth) keep the median-relative spectrum cut:
        % unsaturated high-PE cryptos in summer files sit within the Syn spectral spread
        loose = (okB & dB < dB_cut) | (~okB & ~satG2 & gl3ok & dG < dG_cut);
        % GL2-saturated events are crypto-type unless (peeuk_sat_spectrum) BL2:GL3 is
        % usable and not crypto-type (bright Euks whose chl spillover saturates GL2)
        satcr = satG2; if sig.peeuk_sat_spectrum, satcr = satG2 & ~(okB & ~(dB < dB_cut)); end
        satcr = satcr | g3cr;
        % ... or both spectra crypto-type (crypto_both_spectra, Dec 2026): BL2:GL3 below the
        % median-relative cut and GL2:GL3 below every Syn type too. Where the Syn spectrum has
        % a long low tail dB_low falls below the file's own cryptos (AR92 preserved C25N02:
        % dB_low -0.46; 62 hand PE euks, 52 LowP and 10 HighP, at BL2:GL3 -0.41 with
        % GL2:GL3 -0.51, the low-PE cryptos' -0.55 and Syn's 1st percentile -0.14, went to Euk
        % with Syn). GL2:GL3 alone is not enough: chl spillover into GL3 lowers it in
        % bright Euks
        both = false(n, 1);
        if sig.crypto_both_spectra, both = okB & dB < dB_cut & gl3ok & dG < dG_low; end
        % the high-PE route also needs GL2:GL3 no more than crypto_loose_max_dG (0.1) above
        % the Syn median where GL3 is usable (Dec 2026): with two Syn pigment types the
        % median-relative dB_cut falls between them, and Euks holding many type-2 Syns' PE
        % passed it. AR92 preserved(2) C21N19: 32 events at BL2:GL3 -0.42 and GL2:GL3 +0.18
        % relative to Syn (the run's cryptos ~ -0.5 in GL2:GL3), hand Euk 17, none 13,
        % HighP 2 (29 removed at 0.1). A cut at 0 also took 113 live events, mostly real
        % cryptos just above the Syn median; at 0.1, 3
        hiPE = loose & PEs > sig.crypto_min_PE_above_syn;
        if isfinite(sig.crypto_loose_max_dG), hiPE = hiPE & ~(gl3ok & ~satG2 & dG >= sig.crypto_loose_max_dG); end
        crypto = (okB & dB < dB_low) | (~okB & ~satG2 & gl3ok & dG < dG_low) | satcr | hiPE | both;
        % events on the file's crypto spectrum join it (crypto_join_group, Nov 2026):
        % with a crypto group already there (crypto_min_group_n with a usable BL2:GL3),
        % a PE euk within crypto_join_sd robust SDs of its median BL2:GL3 (and below
        % dB_cut) is crypto-type whatever its PE. AR70B 17Nov2022(3) Sample(45): the
        % Syn spectrum has a long low tail (1st percentile -0.59), so dB_low fell to
        % -0.69; 13 events at ~8 Syn of PE (under the 10-Syn floor) sat on the bright
        % crypto spectrum (-0.39 to -0.51; group -0.47, robust SD 0.045) and became
        % Euk with Syn. Euk with Syn carry a Syn spectrum and about one Syn's PE; above
        % crypto_join_min_PE only (EN706 11Aug2023(8) Euk(3): the Euk-with-Syn cloud at
        % ~1 Syn runs down continuously into the crypto spectrum)
        info.crypto_join = struct('n', 0, 'median', NaN, 'sd', NaN);
        joined = false(n, 1);
        if sig.crypto_join_group
            grp = pe3 & crypto & okB & isfinite(dB) & dB >= dB_low; %the main crypto group (saturated or >10 Syn) in the Syn-tail zone, not the red group
            if sum(grp) >= sig.crypto_min_group_n
                mg = median(dB(grp)); sg = min(max(1.4826 * mad(dB(grp), 1), 0.02), sig.crypto_join_max_sd);
                jn = pe3 & ~crypto & okB & isfinite(dB) & dB < dB_cut & abs(dB - mg) <= sig.crypto_join_sd * sg & PEs > sig.crypto_join_min_PE;
                crypto = crypto | jn;
                joined = jn; %kept out of the low-PE/high-PE fit below (they decide crypto vs Euk with Syn only)
                info.crypto_join = struct('n', sum(jn), 'median', mg, 'sd', sg);
            end
        end
        % a crypto cluster straddling the cut (crypto_join_cut, Dec 2026): a tight high-PE
        % cluster in [BL2:GL3, GL2:GL3] whose BL2:GL3 lies within the window around dB_cut is
        % taken whole, whichever side of the cut each event falls on. Live EN608 04Feb2018G
        % Sample(29)-(34): one crypto cloud at -0.31/-0.31 against Syn (about 12 Syn of PE),
        % dB_cut -0.30; the half above the cut went to Euk with Syn (24-41 per file). Joined
        % events stay out of the low-PE/high-PE fit, as crypto_join_group's
        info.crypto_join_cut = struct('n', 0, 'seed', 0, 'centre', [NaN NaN], 'sd', [NaN NaN], 'accepted', false);
        if isfield(sig, 'crypto_join_cut') && sig.crypto_join_cut.on
            jc = sig.crypto_join_cut;
            usable = pe3 & okB & gl3ok & ~satG2 & isfinite(dB) & isfinite(dG) & PEs > jc.min_PE;
            sd0 = usable & dB >= dB_cut - jc.below & dB < dB_cut + jc.above;
            if sum(sd0) >= sig.crypto_min_group_n
                cB = median(dB(sd0)); sB = max(1.4826 * mad(dB(sd0), 1), 0.02);
                cG = median(dG(sd0)); sG = max(1.4826 * mad(dG(sd0), 1), 0.02);
                acc = sB <= jc.max_sd && sG <= jc.max_sd && cG < -jc.min_dG;
                jj = usable & ~crypto & abs(dB - cB) <= jc.sd * sB & abs(dG - cG) <= jc.sd * sG;
                if acc, crypto = crypto | jj; joined = joined | jj; end
                info.crypto_join_cut = struct('n', acc * sum(jj), 'seed', sum(sd0), 'centre', [cB cG], 'sd', [sB sG], 'accepted', acc);
            end
        end
        % crypto_join_pechl (step 41, preserved): PE euks just above dB_cut whose size and PE:chl sit in the file's crypto group join it
        info.n_crypto_join_pechl = 0; jpe = false(n, 1);
        if isfield(sig, 'crypto_join_pechl') && sig.crypto_join_pechl.on
            JP = sig.crypto_join_pechl; gq = pe3 & crypto & okB & ~satG2 & isfinite(F.size) & isfinite(F.PEchl);
            if sum(gq) >= JP.min_n
                ms = median(F.size(gq)); ss = max(1.4826 * mad(F.size(gq), 1), JP.min_sd); mp = median(F.PEchl(gq)); sp = max(1.4826 * mad(F.PEchl(gq), 1), JP.min_sd);
                jq = pe3 & ~crypto & okB & ~satG2 & isfinite(dB) & dB < dB_cut + JP.above & hypot((F.size - ms) / ss, (F.PEchl - mp) / sp) <= JP.k;
                crypto = crypto | jq; joined = joined | jq; jpe = jq; info.n_crypto_join_pechl = sum(jq); info.trace.crypto_join_pechl = jq;
            end
        end
        % crypto PE floor (crypto_min_PE_syn_prc, Dec 2026): a crypto has at least the PE
        % of the file's dimmest Syn (this percentile of Syn PE)
        info.crypto_PE_floor = NaN; info.n_crypto_below_floor = 0;
        if isfield(sig, 'crypto_min_PE_syn_prc') && sig.crypto_min_PE_syn_prc > 0
            info.crypto_PE_floor = prctile(PEs(sy), sig.crypto_min_PE_syn_prc);
            dimc = pe3 & crypto & ~satG2 & PEs < info.crypto_PE_floor;
            % ... only where the PE density dips between the below-floor events and the rest of
            % the unsaturated crypto group (crypto_floor_gap_max, Dec 2026): a continuous cloud
            % keeps its dim tail. Preserved EN627 C03N03 and AR99 C02N16 (Syn PE spread narrow,
            % floor inside the low-PE cloud) lost 26 hand LowP cryptos without this
            info.crypto_floor_gap = NaN;
            if isfield(sig, 'crypto_floor_gap_max') && isfinite(sig.crypto_floor_gap_max) && any(dimc)
                xc = PEs(pe3 & crypto & ~satG2); xc = xc(isfinite(xc)); bl = xc < info.crypto_PE_floor;
                info.crypto_floor_gap = 0;
                if any(~bl), info.crypto_floor_gap = pe_gap_ratio(xc, [median(xc(bl)) median(xc(~bl))], sig.crypto_pe_gap_bw); end
                if info.crypto_floor_gap > sig.crypto_floor_gap_max, dimc(:) = false; end
            end
            crypto(dimc) = false; joined(dimc) = false; info.n_crypto_below_floor = sum(dimc);
            info.trace.cr_floor = dimc;
        end
    else
        crypto = F.GL2GL3 < sig.peeuk_max_GL2GL3 | satG2 | g3cr;
        nosynref = true;
        dB = nan(n, 1); PEs = F.GL2 - syn_PEchl - syn_BL3;
        joined = false(n, 1);
    end
    % PE requirement for BL2 590/40 crypto-type events (crypto_min_PE_rel_syn, step 34, Dec 2026): the
    % fixed step 32 cut puts the crypto spectral cut only ~0.1-0.15 below Syn in these files, and
    % the no-Syn-reference branch takes GL2:GL3 alone; very-low-PE Euk-band and Euk PE-tail events
    % (PE 0.7-1.6 log below Syn, faint noisy BL2/GL3) crossed them (AR28B 10Apr(C) Sample(193): 204
    % low-PE 'cryptos', Sample(183): 8 high-PE). Cryptos on every later cruise carry at least ~Syn's
    % PE (30 test files: 5th percentile no lower than 0.1 below Syn). Events made crypto-type only by
    % the fixed cut (BL2:GL3 not below the file-relative cut) or by the no-Syn-reference test, with
    % PE more than crypto_min_PE_rel_syn below Syn, are unassigned (not Euk with Syn: far less PE
    % than one Syn); GL2-saturated and GL3-clipped events are exempt
    if isfield(sig, 'crypto_min_PE_rel_syn') && isfinite(sig.crypto_min_PE_rel_syn) && isfield(sig, 'crypto_abs') && crypto_bl2_590(fcshdr, sig.crypto_abs)
        if nosynref, wk = true(n, 1); else, wk = okB & isfinite(dB) & isfinite(dB_rel) & dB >= dB_rel; end
        pfl = pe3 & crypto & ~satG2 & ~g3cr & wk & F.GL2 - syn_GL2 < sig.crypto_min_PE_rel_syn;
        crypto(pfl) = false; pe3(pfl) = false; class(pfl) = 0; info.n_crypto_pe_rel_syn = sum(pfl); info.trace.crypto_pe_rel_syn = pfl;
    end
    % Crypto spectrum relative to the Euks (crypto_euk_dB, step 37, Dec 2026): the crypto spectral cut
    % is set from Syn, so events with an Euk-like spectrum can pass it when the Euks sit well below Syn.
    % EN644 C17N10 (preserved CHL): Syn BL2:GL3 0.99, Euks 0.57-0.68, the hand HighP cryptos -0.21, and
    % ~40 scattered large, low-chl-for-size events between Syn and the Euks at +0.27 called crypto
    % (not Pro coincidences: Euk-sized FSC, normal pulse shapes). Crypto-type events must also sit at least
    % crypto_euk_dB below the clear large Euks' median BL2:GL3; the rest are unassigned (Euk-like ones
    % rejoin the Euks through the catch-all). Events with a usable BL2:GL3 (not GL2-saturated, not GL3-
    % clipped) are tested; with BL2 clipped and GL3 usable the measured ratio is a lower bound, so those are
    % tested too (GL2 saturation allowed). Applied after the low/high split below, so the split sees the
    % same events (removing them first moved 94 high-PE cryptos to low-PE, EN720 C08N09 13 hand HighP).
    % Preserved only (0.3): live cryptos sit only ~0.65 (median) below the Euks, and 0.3-0.5 removed
    % 550-5,500 old-class live cryptos. Preserved held-out (207 runs with cryptos): 345 crypto events
    % removed, 12 in hand LowP/HighP gates; agreement 5,428 -> 5,420
    ef_euk = false(n, 1);
    if isfield(sig, 'crypto_euk_dB') && isfinite(sig.crypto_euk_dB)
        ek = class == 1 & big & okB & ~satG2 & F.BL3 > chl_min;
        if sum(ek) >= sig.min_ref_n
            info.crypto_euk_ref = median(F.BL2(ek) - F.GL3(ek)); dBe = (F.BL2 - F.GL3) - info.crypto_euk_ref;
            b2c = pe3 & crypto & satch('BL2') & ~satch('GL3') & F.GL3 > finfo.floor.GL3 + 1 & ~g3cr; %clipped BL2: lower bound
            k = (pe3 & crypto & okB & ~satG2 & ~g3cr) | b2c;
            ef_euk = k & dBe > -sig.crypto_euk_dB; info.n_crypto_euk_dB = sum(ef_euk); info.trace.crypto_euk_dB = ef_euk;
        end
    end
    % Small-size crypto outliers (crypto_size_outlier, step 39, Dec 2026): crypto-type events far below
    % the file's crypto size distribution are not cryptos (cryptophytes are nano-sized, well above Syn).
    % Live EN617 20Jul2018A Samples 97-140: 9-14 events per file at 0.6-0.95 above Syn (just above the
    % Syn + peeuk_size_above_syn floor), PE near Syn and chl 0.3-1.5 above Syn, against a crypto group at
    % 1.5-2.5 above Syn; they fed the per-file low/high 2D split, which came and went from file to file.
    % A fixed or absolute size cut does not work: crypto size differs between cruises (old-class median
    % +0.12 to +0.75 in bead units, Syn -1.1 to -1.4) and a file can hold smaller and larger cryptos. So
    % the test is per file and robust: only with at least min_n unsaturated crypto-type events (rare
    % cryptos keep the Syn floor alone); reference median and robust SD (at least min_sd) of the
    % unsaturated ones (GL2-saturated events can be a separate large group: EN644 21Aug2019c Sample(47)
    % at 3.2 above Syn); events more than k SDs below the median are unassigned (GL2-saturated exempt).
    % Live hold-out (300 files): 59 events in 23 files, 39 of them old-class cryptos; EN617 section 170
    % in 24 of 41 files. Off for preserved runs (discrete_config; not tested there)
    info.n_crypto_size_outlier = 0; info.crypto_size_med = NaN; info.crypto_size_rsd = NaN;
    if isfield(sig, 'crypto_size_outlier') && sig.crypto_size_outlier.on
        Q = sig.crypto_size_outlier; kc = pe3 & crypto & isfinite(F.size) & ~satG2;
        if sum(kc) >= Q.min_n
            ms = median(F.size(kc)); rs = max(1.4826 * mad(F.size(kc), 1), Q.min_sd); info.crypto_size_med = ms; info.crypto_size_rsd = rs;
            so = pe3 & crypto & F.size < ms - Q.k * rs & ~satG2;
            crypto(so) = false; pe3(so) = false; class(so) = 0; info.n_crypto_size_outlier = sum(so); info.trace.crypto_size_outlier = so;
        end
    end
    % crypto_min_chl_above_syn (step 41, preserved): a crypto carries far more chl than a Syn
    info.n_crypto_low_chl = 0;
    if isfield(sig, 'crypto_min_chl_above_syn') && isfinite(sig.crypto_min_chl_above_syn) && sum(syB) >= sig.min_ref_n
        lc = pe3 & crypto & F.BL3 < median(F.BL3(syB)) + sig.crypto_min_chl_above_syn;
        crypto(lc) = false; pe3(lc) = false; class(lc) = 0; info.n_crypto_low_chl = sum(lc); info.trace.crypto_low_chl = lc;
    end
    % crypto_syn_clump (step 41, preserved): unsaturated cryptos with Syn-level PE:chl and only a few Syns' chl are Syn clumps
    info.n_crypto_syn_clump = 0;
    if isfield(sig, 'crypto_syn_clump') && sig.crypto_syn_clump.on && sum(syB) >= sig.min_ref_n
        Q = sig.crypto_syn_clump;
        sc = pe3 & crypto & ~satG2 & F.PEchl > median(F.PEchl(syB)) - Q.PEchl_within & F.BL3 < median(F.BL3(syB)) + Q.max_chl_above;
        crypto(sc) = false; pe3(sc) = false; class(sc) = 11; info.n_crypto_syn_clump = sum(sc); info.trace.crypto_syn_clump = sc;
    end
    cr = pe3 & crypto;
    crypto_spec = crypto;
    class(pe3 & ~crypto) = 5;
    class(cr) = 4;
    if split_on && isfield(sig.split, 'mid_pe_detritus_size_above_syn')
        % the same mid PE:chl detritus band, where the Syn claim took it in and the Syn rules
        % passed it on as PE euk (AR92 14Aug2025(9) Sample(41): 361 at size -0.45, PE:chl -1.4)
        mc = class == 5 & sp_claim & F.PEchl > sig.pe_min_PEchl & F.PEchl <= sig.split.min_PEchl & F.size < syn_size + sig.split.mid_pe_detritus_size_above_syn;
        class(mc) = 0; info.trace.mid_pe_det(mc) = true;
    end
    % dim (3) / bright (4) by spectrum (Nov 2026): in
    % live files the stable distinction is spectral, not PE amount. Within files and
    % across EN727, AR77 and AR95 the crypto-type events form a red-shifted group
    % (BL2:GL3 0.85-1.0 below Syn) and a main group (0.55-0.67 below Syn), each
    % compact in spectrum (robust SD 0.04-0.08) and flat in spectrum across its PE
    % range. PE does not separate them: AR77's red group holds 2-6 Syn of PE and its
    % main group runs from 0.1 to 100 Syn without a gap; AR95 has a red group at ~6
    % Syn. Events with a usable BL2:GL3: red (below crypto_red_dB relative to Syn) =
    % 3, else 4. GL2-saturated = 4; without a usable spectrum, by the PE floor.
    % Preserved samples use the same split (27 Nov 2026). Without a Syn reference
    % (fewer than min_ref_n Syn) cryptos go by the PE floor alone (below)
    info.crypto_split.n = sum(cr);
    dB_raw = dB; if info.sybr_comp, dB = (F.BL2c - F.GL3) - median(F.BL2c(sy) - F.GL3(sy)); end
    if sum(sy) >= sig.min_ref_n
        % GL2-saturated cryptos are bright whatever their spectrum: their BL2:GL3 reads
        % low as they brighten (AR95: the saturated main-group events spilled below the
        % cut while the unsaturated main peak sat at -0.65, clear of it)
        us = cr & okB & isfinite(dB) & ~satG2;
        if exist('jpe', 'var'), us = us & ~jpe; end % A-joined events stay out of the spectral split
        rcut = sig.crypto_red_dB;
        % red/main split against one Syn type (crypto_syn_ref_window, Nov 2026): Syn in a
        % fixed BL2-GL2 window, not all Syn. The all-Syn median BL2:GL3 moves with the
        % file's Syn type mix (5-95% 0.09-0.75 over 598 live files in 20 cruises); the
        % window [-0.40 -0.10] Syn is in every file (>=100 in 99.3%) with a steadier
        % spectrum (robust SD 0.047 vs 0.119). Against it the per-file red crypto peaks
        % spread 0.022 (all-Syn 0.059) and the event valley is deeper (0.12 of the
        % smaller peak, all-Syn 0.31) at -0.70 (crypto_red_dB_ref). Fewer than
        % crypto_syn_ref_min_n such Syn: all-Syn reference and crypto_red_dB
        info.crypto_ref_offset = 0; info.crypto_ref_n = NaN;
        if ~isempty(sig.crypto_syn_ref_window)
            exS = F.BL2 - F.GL2; rw = sy & exS >= sig.crypto_syn_ref_window(1) & exS < sig.crypto_syn_ref_window(2);
            info.crypto_ref_n = sum(rw);
            if sum(rw) >= sig.crypto_syn_ref_min_n
                info.crypto_ref_offset = median(F.BL2(rw) - F.GL3(rw)) - median(F.BL2(sy) - F.GL3(sy));
                rcut = sig.crypto_red_dB_ref;
            end
        end
        dBr = dB - info.crypto_ref_offset;   %BL2:GL3 relative to the reference Syn
        % per-file red/main cut (crypto_red_valley, classifier step 26, Dec 2026): the fixed cut
        % can fall inside a group. EN617 preserved: red group at -0.71, not -0.88 (C05N06 pro: a
        % dip at -0.59 between it and the main group, the cut splitting the red group in half;
        % C02N01: one group, median -0.706). Where the unsaturated crypto spectrum has a dip,
        % the cut moves to it; where it has none and the group is compact and centred near
        % the cut, the group goes whole by its median (see crypto_red_split)
        [rcut, info.crypto_red_valley, info.crypto_red_valley_gap] = crypto_red_split(dBr(us), rcut, sig);
        % fixed low/high-PE cut in the BL2 590/40 period (crypto_abs, step 32, Dec 2026). EN608
        % (Jan-Feb 2018, BL2 590/40 before the 575/36 filter from EN617): the low-PE and high-PE
        % groups sit 0.2-0.3 higher in BL2:GL3 than later, so the Syn-relative cut (-0.70 + offset)
        % fell left of both and, with no dip in the window, low-PE dropped to 0 in ~220 of 645
        % files (late 1 Feb: the compact low-PE cluster at BL2:GL3 -0.52, PE 0.4 Syn, PE:chl -0.8
        % called high-PE, while the same cluster was low-PE in the files on either side). Here the
        % cut is fixed on the bead-calibrated scale (split_590; split elsewhere when
        % split_590_only is off), moved to a dip within valley_hw, and the PE-based steps
        % (crypto_2d, PE-follow, boundary pass) are skipped (skip_pe_steps). Live hold-out: 22 of
        % 300 files change, 13 closer to the old classes, none further; EN608 every 4th file:
        % low-PE 11,481 -> 15,630, Syn clump 12,486 -> 8,044, Syn -0.06%
        info.crypto_abs = false; info.crypto_abs_cut = NaN;
        use_abs = isfield(sig, 'crypto_abs') && sig.crypto_abs.on_split && (~isfield(sig.crypto_abs, 'split_590_only') || ~sig.crypto_abs.split_590_only || crypto_bl2_590(fcshdr, sig.crypto_abs));
        % spectral default after the 590/40 period (crypto_abs.post_default, step 40, Dec 2026): the fixed
        % split (crypto_abs.split, -0.60 absolute) is used on later cruises too, unless the cut falls in a
        % dense part of the crypto spectrum: the lowest kernel density within valley_hw of the cut, over the
        % spectrum's peak density, above post_dense_max means a group straddles the cut, and the PE steps
        % decide as before (AR82A 02Apr2024 Sample(34): one broad low-PE cloud -0.85 to -0.45, density 0.37;
        % AR82A 08Apr2024 Pro(24) at 0.25, ambiguous, keeps the PE steps). The PE-based 2D split came and went
        % from file to file where the crypto spectrum is one type (EN617 20Jul2018A Samples 101-140: low-PE
        % 2-45 per file, 2D gap 0.16-0.93 around its 0.5 limit; with the fixed cut 1-7). EN706 (every 6th
        % file): the PE steps called the low end of the single main group low-PE (low-PE 2,741 -> 1,685); the
        % small red group at -0.8 to -0.6 stays low-PE. Across the live hold-out low-PE sits at -0.69 to -0.79
        % (median) and high-PE at -0.32 to -0.44. Live hold-out (299 files): used in 198, 320 events change,
        % mostly low -> high (the main group's low-PE tail, high-PE by the user's call of 15 Dec 2026)
        info.crypto_abs_dens = NaN;
        if ~use_abs && isfield(sig, 'crypto_abs') && sig.crypto_abs.on_split && isfield(sig.crypto_abs, 'post_default') && sig.crypto_abs.post_default && sum(us) >= sig.crypto_abs.post_min_n
            A0 = sig.crypto_abs; xs = dBr(us) + median(F.BL2c(sy) - F.GL3(sy)) + info.crypto_ref_offset; xs = xs(isfinite(xs));
            gd = linspace(-1.6, 0.4, 801); fd0 = ksdensity(xs, gd, 'Bandwidth', sig.crypto_red_valley.bw);
            cw = abs(gd - A0.split) <= A0.valley_hw; info.crypto_abs_dens = min(fd0(cw)) / max(fd0);
            use_abs = info.crypto_abs_dens <= A0.post_dense_max;
        end
        if use_abs
            A = sig.crypto_abs; ca = A.split; if crypto_bl2_590(fcshdr, A), ca = A.split_590; end
            sh = median(F.BL2c(sy) - F.GL3(sy)) + info.crypto_ref_offset; %absolute = dBr + sh
            if A.valley_hw > 0  %valley search in a narrow window around the fixed cut, absolute scale
                V = sig; V.crypto_red_valley.window = ca + [-1 1] * A.valley_hw; V.crypto_red_valley.near = 0; %no one-group fallback
                [ca2, vv, vg] = crypto_red_split(dBr(us) + sh, ca, V);
                if isfinite(ca2), ca = ca2; end
                info.crypto_red_valley = vv; info.crypto_red_valley_gap = vg;
            else
                info.crypto_red_valley = NaN; info.crypto_red_valley_gap = NaN;
            end
            if isfield(A, 'self_ref') && A.self_ref && crypto_bl2_590(fcshdr, A), ca = crypto_self_cut(dBr(us) + sh, ca, A, PEs(us), sig.crypto_min_PE_above_syn); end %crypto-referenced cut (step 33)
            rcut = ca - sh; info.crypto_abs = true; info.crypto_abs_cut = ca;
        end
        info.crypto_red_cut = rcut;
        red = us & dBr < rcut;
        class(red) = 3;
        class(cr & ~us & ~satG2 & PEs < sig.crypto_min_PE_above_syn) = 3;
        class(pe3 & satcr & ~us) = 4;
        info.crypto_split = struct('n', sum(cr), 'accepted', false, 'method', "spectrum", 'n_red', sum(red), 'n_main', sum(us & ~red), 'n_nospec', sum(cr & ~us), 'red_cut', rcut);
        % a clear red/main valley decides low-PE vs high-PE (crypto_valley_keep, Dec 2026): where
        % the red cut sits in a BL2:GL3 dip no deeper than max_gap (crypto_red_split), PE-follow,
        % the 2D fallback split and (boundary) the 2D boundary pass are skipped. Live HRS2303
        % 03May2023(2) Sample(43): dip 0.004 at -0.665; the 2D split and PE-follow put the main
        % group's low-PE tail (PE 0.6-1.0 Syn, BL2:GL3 -0.6 to -0.45) in low-PE, and with
        % those off the boundary pass moved 13 of them. That tail is high-PE (user call 15 Dec
        % 2026; the old live classes call it low-PE, so live hold-out agreement with them
        % falls ~680 events). Preserved EN617 C05N06 (dip 0.41) and C01N01 (none) keep the 2D split
        vkeep = false; vkb = false;
        if isfield(sig, 'crypto_valley_keep') && sig.crypto_valley_keep.on
            vkeep = isfinite(info.crypto_red_valley) && isfinite(info.crypto_red_valley_gap) && info.crypto_red_valley_gap <= sig.crypto_valley_keep.max_gap;
            vkb = vkeep && sig.crypto_valley_keep.boundary;
        end
        if info.crypto_abs && sig.crypto_abs.skip_pe_steps, vkeep = true; vkb = true; end
        info.crypto_split.valley_keep = vkeep; info.crypto_split.valley_gap = info.crypto_red_valley_gap;
        % 'gmm2d' (Nov 2026): low-PE cryptos are either red-shifted (spectral rule above) or
        % the low-PE group of a main-spectrum population that splits in PE. Dim and
        % bright differ by spectrum in some files (AR77, AR95 live and AR77 preserved:
        % red group ~0.3 below the main one, no PE gap) and by PE alone in others
        % (preserved EN668 C001N01, AR92 C25N02, MVCO MV428N03: a low-PE group at ~1.5
        % Syn with a main-group spectrum, a gap at 4-6 Syn). A single two-group fit in
        % [PE, spectrum] picks one of the two and can miss the other (AR77 Sample(43):
        % it split off 15 faint events and called the red group bright), so: red group
        % first, then two groups in PE among the unsaturated main-spectrum events with a
        % usable spectrum, accepted when both are populated, compact (robust SD) and
        % well separated; the lower one is dim. Events without a usable spectrum go by
        % the nearer PE centre; GL2-saturated ones stay bright
        mainsp = us & ~red;
        info.crypto_split.pe_split = false;
        % fit including GL2-saturated main-spectrum cryptos at their BL2-estimated PE
        % (crypto_pe_fit_sat, Nov 2026): fitted on unsaturated events alone, the PE
        % distribution is cut off at GL2 saturation and the events just below it pile
        % up into a tight false upper group (AR61B preserved C18N05: centres 0.52 / 0.72
        % Syn, SD 0.06 / 0.02, sep 4.4; the cluster runs on unbroken to 1.4 Syn and the
        % hand gates call it all high-PE). Saturated events still stay bright
        fitset = mainsp & ~joined;
        if sig.crypto_pe_fit_sat
            fitset = (mainsp & ~joined) | (cr & satG2 & okB & isfinite(dB) & dBr >= rcut);
        end
        % (count of the events fitted, saturated ones included: AR99 preserved C03N01 had 35
        % unsaturated main-spectrum events, under crypto_split_min_n, and 26 hand low-PE
        % events at ~1 Syn just above the red cut went bright beside a bright group at ~10 Syn)
        if sum(fitset) >= sig.crypto_split_min_n
            x = PEs(fitset);
            try
                rng(sd + 7, 'twister')
                gc = fitgmdist(x, 2, 'Replicates', 3, 'RegularizationValue', 1e-3, 'Options', opts);
                [~, o] = sort(gc.mu); [~, hard] = max(posterior(gc, x), [], 2);
                cen = zeros(1, 2); sdc = zeros(1, 2); nm = zeros(1, 2);
                for j = 1:2
                    xj = x(hard == o(j)); nm(j) = numel(xj);
                    if nm(j) >= 5, cen(j) = median(xj); sdc(j) = max(1.4826 * mad(xj, 1), 0.01); else, cen(j) = gc.mu(o(j)); sdc(j) = Inf; end
                end
                sep = abs(cen(2) - cen(1)) / sqrt((sdc(1)^2 + sdc(2)^2) / 2);
                gapr = pe_gap_ratio(x, cen, sig.crypto_pe_gap_bw);
                % a smaller group passes when the split is clear (crypto_split_small, Dec 2026):
                % at least small.min_n events, separation >= small.min_sep, gap density <=
                % small.max_gap. AR77 13Oct2023(8) Sample(1) with the PE floor: 10 / 194,
                % sep 7.7, gap 0.06, rejected only for crypto_min_group_n 15
                nok = min(nm) >= sig.crypto_min_group_n;
                if ~nok && isfield(sig, 'crypto_split_small') && sig.crypto_split_small.on
                    q = sig.crypto_split_small;
                    nok = min(nm) >= q.min_n && sep >= q.min_sep && gapr <= q.max_gap;
                    info.crypto_split.small = nok;
                end
                ok2 = nok && all(sdc <= sig.crypto_max_sd_PE) && sep >= sig.crypto_min_sep;
                % ... and the PE density dips between the centres (crypto_pe_gap_max, Nov
                % 2026): lowest density between them over the lower of the two peak
                % densities. Two wide groups fitted to one unbroken line pass the
                % separation test without a gap (AR77 13Oct2023(4) Sample(2), saturated
                % events in the fit: sep 3.01, SDs 0.39 / 0.34)
                info.crypto_split.pe_gap = gapr;
                ok2 = ok2 && gapr <= sig.crypto_pe_gap_max;
                % ... and the lower group is not the pile-up under the GL2 ceiling
                % (crypto_split_sat_margin, Dec 2026): unsaturated events crowd just below
                % GL2 saturation while saturated ones take a BL2-based PE above it, so one
                % bright population near the ceiling fits as two groups. AR61B
                % 11Nov2021(7) Sample(39): main cryptos 8-9 Syn, low centre 0.90 with the
                % ceiling at 0.95, sep 3.3, gap 0.48; 178 went low-PE beside 8 red ones at 1.4 Syn
                info.crypto_split.sat_PE = NaN;
                if isfield(sig, 'crypto_split_sat_margin') && isfinite(sig.crypto_split_sat_margin) && any(fitset & satG2)
                    info.crypto_split.sat_PE = min(F.GL2(satG2)) - median(F.GL2(sy));
                    info.crypto_split.sat_reject = ok2 && cen(1) >= info.crypto_split.sat_PE - sig.crypto_split_sat_margin;
                    ok2 = ok2 && ~info.crypto_split.sat_reject;
                end
                info.crypto_split.method = "gmm2d"; info.crypto_split.pe_split = ok2; info.crypto_split.accepted = ok2;
                info.crypto_split.pe_sep = sep; info.crypto_split.pe_centres = cen; info.crypto_split.pe_sd = sdc; info.crypto_split.pe_n = nm;
                if ok2
                    info.crypto_pe_gmm = gc; info.crypto_pe_order = o;
                    post = posterior(gc, PEs(mainsp)); low = false(n, 1); low(mainsp) = post(:, o(1)) > 0.5;
                    class(low) = 3;
                    nos = cr & ~us & ~satG2;
                    class(nos & abs(PEs - cen(1)) < abs(PEs - cen(2))) = 3;
                    info.crypto_split.n_pe_dim = sum(low);
                end
            catch
            end
        end
        % main-spectrum events just above the red cut follow PE (crypto_pe_follow, Nov
        % 2026) when no PE split was accepted and the red group and the bright group
        % (main spectrum plus GL2-saturated, at BL2-estimated PE) are well apart in PE:
        % such an event goes dim when its PE is nearer the red group's (in robust SDs).
        % AR99 preserved C14N18: red group at ~1 Syn centred -0.79 (window Syn), its
        % spectral tail crosses -0.70; 8 hand low-PE events at 0.5-2 Syn with BL2:GL3
        % -0.57 to -0.70 went bright though the bright group sits at ~10 Syn. Where the
        % groups overlap in PE (AR77 live) the rule does not fire
        info.crypto_split.n_pe_follow = 0;
        if sig.crypto_pe_follow && ~info.crypto_split.pe_split && ~vkeep
            brt = (mainsp & ~joined) | (cr & satG2 & okB & isfinite(dB) & dBr >= rcut);
            if sum(red) >= sig.crypto_min_group_n && sum(brt) >= sig.crypto_min_group_n
                cR = median(PEs(red)); sR = max(1.4826 * mad(PEs(red), 1), 0.05);
                cB = median(PEs(brt)); sB = max(1.4826 * mad(PEs(brt), 1), 0.05);
                sepRB = (cB - cR) / sqrt((sR^2 + sB^2) / 2);
                info.crypto_split.follow_sep = sepRB; info.crypto_split.follow_centres = [cR cB]; info.crypto_split.follow_sd = [sR sB]; info.crypto_split.follow_on = sepRB >= sig.crypto_min_sep;
                if sepRB >= sig.crypto_min_sep
                    fl = mainsp & dBr < rcut + sig.crypto_pe_follow_dB & abs(PEs - cR) / sR < abs(PEs - cB) / sB;
                    class(fl) = 3; info.crypto_split.n_pe_follow = sum(fl);
                end
            end
        end
        % two-dimensional crypto split (crypto_2d, classifier step 30, Dec 2026). Low-PE and
        % high-PE cryptos often lie on a diagonal in [BL2:BL3, PE]: the high-PE group runs up and
        % to the right, so on PE alone its lower tail overlaps the low-PE group and the PE split
        % is rejected (EN617 preserved C05N06: separation 3.5 but gap 0.89; C01N01 gap 0.52), and
        % on BL2:GL3 the two lie side by side, so the red cut runs through the low-PE group.
        % (1) Fallback: where no PE split was accepted, two groups are fitted to all usable
        % cryptos in [BL2:BL3, PE] (crypto_split2d); if the density along the line joining
        % their medians dips to max_gap or less, a straight line at the dip splits them:
        % the lower-PE side is 3, the other 4 (guards below).
        % (2) Boundary: each crypto with a usable BL2 goes to the nearer of the class-3 and
        % class-4 medians in [BL2:BL3, PE] (each axis scaled by the pooled robust SD of the two
        % groups) when it is closer to the other class's median by the factor boundary_r.
        % BL2:BL3 (PE:chl under the blue laser) beat BL2:GL3 and PE:size in every test; a
        % general 2D fit replacing the split, or a heavier weight on the spectral axis, did worse.
        % 345 preserved hold-out runs: +263 events agreeing with the hand gates (32 runs better,
        % 5 worse, worst -3); EN617 C05N06 506 -> 749, C01N01 72 -> 141. 360 live hold-out files:
        % +535 against the old classes (94 better, 33 worse, worst -15)
        info.crypto_split.split2d = false; info.crypto_split.gap2d = NaN; info.crypto_split.n_boundary = 0;
        if isfield(sig, 'crypto_2d') && sig.crypto_2d.on
            V2 = sig.crypto_2d; bb2 = F.BL2c - F.BL3;
            % The split is a straight line across the line joining the two fitted groups'
            % medians, at the density minimum between them: assigning by mixture membership
            % let a tight group inside a wide one take a band in the middle (live AR61B
            % 11Nov2021(7) Sample(39): the unsaturated events piled under the GL2 ceiling
            % became "low-PE" between saturated events above and the real low-PE tail below).
            % Guards: each side at least crypto_min_group_n events (live EN661 06Feb2021(6)
            % Sample(10): a 3-event "low" group overrode the red cut); the low side's median
            % PE not within crypto_split_sat_margin of the GL2 ceiling (AR61B Sample(39), AR95
            % AltPro(26) Euk(21)); and not where the current classes already show a 2D gap
            % (the red cut worked: EN661 Sample(10), EN727 25Jan2025(9) Sample(28))
            % and the low side's median PE below crypto_min_PE_above_syn Syn equivalents (live AR95
            % 21Oct2025 AltPro(26) Euk(21): one high-PE cloud at ~16 Syn, a few scattered events
            % above it; the line put the whole cloud low-PE). current_guard is off: in EN617 the
            % current classes show a gap too, with the red cut running through the low-PE group
            info.crypto_split.reject2d = "";
            if ~info.crypto_split.pe_split && ~vkeep
                fs = cr & okB & isfinite(dB) & isfinite(PEs);
                if sum(fs) >= sig.crypto_split_min_n
                    X2 = [bb2(fs) PEs(fs)];
                    [lw, info.crypto_split.gap2d] = crypto_split2d(X2, sd + 11);
                    c3 = class(fs) == 3;
                    if info.crypto_split.gap2d > V2.max_gap
                        info.crypto_split.reject2d = "gap";
                    elseif min(sum(lw), sum(~lw)) < sig.crypto_min_group_n
                        info.crypto_split.reject2d = "size";
                    elseif median(X2(lw, 2)) >= sig.crypto_min_PE_above_syn
                        info.crypto_split.reject2d = "lowPE";
                    elseif any(fs & satG2) && median(X2(lw, 2)) >= min(F.GL2(satG2)) - median(F.GL2(sy)) - sig.crypto_split_sat_margin
                        info.crypto_split.reject2d = "ceiling";
                    elseif V2.current_guard && min(sum(c3), sum(~c3)) >= sig.crypto_min_group_n && ...
                            proj_gap(X2, median(X2(c3, :), 1), median(X2(~c3, :), 1)) <= V2.max_gap
                        info.crypto_split.reject2d = "current";
                    else
                        idx = find(fs); class(idx) = 4; class(idx(lw)) = 3; info.crypto_split.split2d = true;
                    end
                end
            end
            if V2.boundary_r > 0 && ~vkb
                okBL2 = ~satch('BL2') & F.BL2 > finfo.floor.BL2 + 1;
                pe2 = F.GL2; k = satG2 & okBL2; pe2(k) = F.BL2c(k) - median(F.BL2c(sy) - F.GL2(sy));
                u = cr & (class == 3 | class == 4) & okBL2 & isfinite(pe2) & isfinite(bb2);
                i3 = u & class == 3; i4 = u & class == 4;
                if sum(i3) >= 5 && sum(i4) >= 5
                    rs = @(x) max(1.4826 * mad(x, 1), 0.02);
                    ss = sqrt((rs(bb2(i3))^2 + rs(bb2(i4))^2) / 2); sp = sqrt((rs(pe2(i3))^2 + rs(pe2(i4))^2) / 2);
                    m3 = [median(bb2(i3)) median(pe2(i3))]; m4 = [median(bb2(i4)) median(pe2(i4))];
                    d3 = hypot((bb2 - m3(1)) / ss, (pe2 - m3(2)) / sp); d4 = hypot((bb2 - m4(1)) / ss, (pe2 - m4(2)) / sp);
                    % ... or Mahalanobis on the two groups' pooled robust covariance (crypto_2d.boundary_mahal,
                    % dev Dec 2026): scatter and PE are correlated within each group, so per-axis SDs give
                    % axis-aligned shapes that ignore the tilt
                    if isfield(V2, 'boundary_mahal') && V2.boundary_mahal
                        Cp = (group_cov([bb2(i3) pe2(i3)]) + group_cov([bb2(i4) pe2(i4)])) / 2 + 0.02^2 * eye(2);
                        z3 = [bb2 - m3(1), pe2 - m3(2)]; z4 = [bb2 - m4(1), pe2 - m4(2)];
                        d3 = sqrt(sum((z3 / Cp) .* z3, 2)); d4 = sqrt(sum((z4 / Cp) .* z4, 2));
                    end
                    to3 = i4 & d3 < V2.boundary_r * d4; to4 = i3 & d4 < V2.boundary_r * d3;
                    class(to3) = 3; class(to4) = 4; info.crypto_split.n_boundary = sum(to3 | to4);
                end
            end
        end
    else
        % no Syn reference: low-PE (3) below crypto_min_PE_above_syn Syn equivalents, else high-PE (4)
        class(cr & PEs < sig.crypto_min_PE_above_syn) = 3;
        % step 33 (Dec 2026): in the BL2 590/40 period step 32's fixed cut is on the absolute
        % bead-calibrated BL2:GL3 scale, so it needs no Syn reference. AR29 16 Apr A: about half the
        % files have no Syn reference and the PE floor above put most of the single high-PE group
        % (BL2:GL3 -0.34) into low-PE (low-PE share 0.64 -> 0.03 with this)
        if isfield(sig, 'crypto_abs') && isfield(sig.crypto_abs, 'nosyn') && sig.crypto_abs.nosyn && sig.crypto_abs.on_split && crypto_bl2_590(fcshdr, sig.crypto_abs)
            A = sig.crypto_abs; xa = F.BL2c - F.GL3; usa = cr & okB & isfinite(xa) & ~satG2; ca = A.split_590;
            V = sig; V.crypto_red_valley.window = ca + [-1 1] * A.valley_hw; V.crypto_red_valley.near = 0;
            [ca2, vv, vg] = crypto_red_split(xa(usa), ca, V); if isfinite(ca2), ca = ca2; end
            if isfield(A, 'self_ref') && A.self_ref, ca = crypto_self_cut(xa(usa), ca, A, PEs(usa), sig.crypto_min_PE_above_syn); end
            % step 33 guard (nosyn_spec): events without a crypto-type spectrum (BL2:GL3 above spec_590) keep the PE-floor call
            if isfield(A, 'nosyn_spec') && A.nosyn_spec, usa = usa & xa < A.spec_590; end
            class(usa & xa < ca) = 3; class(usa & xa >= ca) = 4;
            info.crypto_abs = true; info.crypto_abs_cut = ca; info.crypto_red_valley = vv; info.crypto_red_valley_gap = vg; info.crypto_abs_nosyn = true;
        end
        % PE euks at or near GL2 saturation are high-PE cryptos: no other class carries
        % that much PE (Syn on a particle and Euk with Syn hold ~one Syn's worth), and
        % saturation compresses their PE:chl and GL2:GL3 toward Syn-like values
        % (with peeuk_sat_spectrum, only those without a usable non-crypto spectrum;
        % the spectral split above sets them with class(pe3 & satcr & ~us) = 4)
        class(pe3 & satcr) = 4;
    end
    dB = dB_raw;
    class(ef_euk) = 0; crypto_spec(ef_euk) = false; %crypto_euk_dB (step 37): after the low/high split
end
% (the two checks below ran only in files with PE euks before classifier review step 3:
% class 5 from the Syn-reject route was never checked in files without them)
sy = class == 2 & okB & ~satG2;
% Euk-with-Syn events far below the Euks' chl-size line are not Euks carrying
% a Syn but aggregates / detritus with a Syn and a little chl (two groups in
% EN727 and AR92, ~1.2 and ~0.2 below the line): count them as Syn on a particle
% (the line is fitted to all Euks, PE euks included: with the Euks without PE only,
% classifier review step 4 found the line higher in AR39B and ~900 old-class crypto
% Euk-with-Syn events unassigned)
if any(class == 5) && sum(class == 1) >= sig.min_ref_n
    b = robustfit(F.size(class == 1), F.BL3(class == 1)); euk_line5 = b;
    if isfield(sig, 'euk_local_ref') && sig.euk_local_ref.on, euk_ref5 = euk_local(F.size, F.BL3, class == 1, sig); end %step 45 (1 Jan 2027): local Euk chl-size reference (sig.euk_local_ref)
    chlT_ = chl_for_tests(F, info, class == 5, fcsdat, finfo, sig); %step 47
    euksyn_lowchl = class == 5 & euk_local_below(euk_ref5, b, F.size, chlT_, sig);
    class(euksyn_lowchl) = sig.euksyn_low_chl_class; %8 = Syn on particle, or 0 = leave unassigned
    info.trace.euksyn_lowchl = euksyn_lowchl;
    info.trace.from_euksyn = class == 8; %Euk with Syn moved to Syn on particle (trace only)
end
% class 6, PE euk cluster (Nov 2026): Euk-with-Syn events that are one compact
% population with their own PE. AT46 C17N02: 270 class-5 events with a PE spectrum
% outside nearly all the file's Syn (GL2:GL3 0.62 vs Syn 0.29, 99th pct 0.59), PE
% rising with chl (slope 0.94, r 0.88) and PE:chl robust SD 0.13; ingested Syn
% (Poisson numbers of the file's Syn) would give PE:chl SD 0.23-0.41 and a Syn
% spectrum. The same spectrum (GL2:GL3 0.55-0.61, BL2-GL2 -0.34 to -0.42) recurs
% in EN727 C20N02, AR43 C02N24, MVCO MV417N04 and MV432N04 (preserved); class 5
% in live files is diffuse (PE:chl SD 0.4-1.6, PE unrelated to chl). Class-5
% events with usable spectra: if their PE:chl and GL2:GL3 are tight (robust SD),
% the events near the centre show PE proportional to chl, and their GL2:GL3 sits
% clearly above the file's Syn, those events take cl.class
% What they are (27 Nov 2026): Euks whose PE-channel fluorescence is raised by
% preservation, not a PE population. The live file nearest in time (AT46 C17N02,
% AR43 C02N24, EN727 C02N02 and C20N12, 1-75 min apart) has the same Euks (same
% size and chl) with GL2 1.5-2.3 log10 lower and GL2:GL3 -0.3 to -0.5, and no events
% where class 6 sits; all preserved Euks shift up (Syn ~0.3). Downstream: own table
% column (Euk_PE_shift, not in the Euk columns); scoring counts it as Euk
info.peeuk_cluster = struct('n', 0, 'accepted', false);
cl = sig.peeuk_cluster;
c5 = class == 5 & okB & ~satG2 & isfinite(dB);
if cl.on && sum(c5) >= cl.min_n && sum(sy) >= sig.min_ref_n
    cP = median(F.PEchl(c5)); sP = 1.4826 * mad(F.PEchl(c5), 1);
    cG = median(F.GL2GL3(c5)); sG = 1.4826 * mad(F.GL2GL3(c5), 1);
    mem = c5 & abs(F.PEchl - cP) < cl.win_sd * sP & abs(F.GL2GL3 - cG) < cl.win_sd * sG;
    pc = struct('n', sum(mem), 'accepted', false, 'sd_PEchl', sP, 'sd_GL2GL3', sG, 'PEchl', cP, 'GL2GL3', cG, ...
        'dGL2GL3_syn', cG - median(F.GL2GL3(sy)), 'slope', NaN, 'r', NaN);
    if sum(mem) >= cl.min_n
        bp = robustfit(F.BL3(mem), F.GL2(mem)); pc.slope = bp(2); pc.r = corr(F.BL3(mem), F.GL2(mem));
        sPa = sP; sGa = sG; if isfield(cl, 'accept_members') && cl.accept_members, sPa = 1.4826 * mad(F.PEchl(mem), 1); sGa = 1.4826 * mad(F.GL2GL3(mem), 1); end %step 49a (1 Jan 2027): compactness of the members (accept_members)
        pc.sd_PEchl_mem = sPa; pc.sd_GL2GL3_mem = sGa;
        pc.accepted = sPa <= cl.max_sd_PEchl && sGa <= cl.max_sd_GL2GL3 && pc.slope >= cl.slope(1) && pc.slope <= cl.slope(2) && ...
            pc.r >= cl.min_r && pc.dGL2GL3_syn >= cl.min_dGL2GL3_syn;
        if pc.accepted, class(mem) = cl.class; end
    end
    info.peeuk_cluster = pc;
end

% particle-associated Syn: Syn spectrum and about one Syn's pigment on a much
% larger particle (aggregate, detritus, or a grazer that has eaten Syn). These
% form a continuous tail in scatter rather than a cluster, so they are picked
% event by event; no upper size limit, and exempt from the chl:size detritus rule
if any(class == 2)
    % core Syn centre and spread from the peak of the size distribution
    [syn_core, syn_size_sd] = peak_centre(F.size(class == 2));
    synpart_cut = syn_core + max(sig.synpart_min_size_above, sig.synpart_size_sd * syn_size_sd);
    info.syn_core_size = [syn_core syn_size_sd];
    % Syn chl-size trend from the core cluster: large Syn follow it (chl rises with
    % scatter along the phyto diagonal); a Syn on a larger particle carries about one
    % Syn's chl on more scatter, so it falls clearly below the trend extended
    corez = class == 2 & abs(F.size - syn_core) < 2 * syn_size_sd;
    info.syn_chl_trend_fallback = sum(corez) < sig.min_ref_n; info.syn_core_n = sum(corez);
    if sum(corez) >= sig.min_ref_n
        bt = robustfit(F.size(corez), F.BL3(corez));
    elseif isfield(sig, 'syn_trend_fallback_slope')
        % too few core Syn for a fit (sig.syn_trend_fallback_slope, dev Dec 2026): the line through the
        % Syn centre (core size, Syn chl) at a typical within-cluster slope. The old fallback below has
        % the slope-1 intercept with slope 0, a flat line ~1.2 log above the Syn chl, so every event
        % was below the trend (EN688 (1) C03N01 CHL: [1.63 0], 536 class 8 with 22 Syn)
        bt = [syn_BL3 - sig.syn_trend_fallback_slope * syn_core; sig.syn_trend_fallback_slope];
    else
        bt = [syn_BL3 - syn_core; 0];
    end
    below_trend = F.BL3 < bt(1) + bt(2) * F.size - sig.synpart_below_trend;
    info.syn_chl_trend = bt';
    synpart_rule = has_pe & ...
        abs(F.PEchl - syn_PEchl) < sig.synpart_PEchl_tol & (~gl3ok | (F.GL2GL3 > syn_range(1) - sig.synpart_GL2GL3_tol & F.GL2GL3 < syn_range(2) + sig.synpart_GL2GL3_tol)) & ...
        F.BL3 > syn_BL3 - sig.synpart_BL3_below & F.BL3 < syn_BL3 + sig.synpart_BL3_above & ...
        F.size > synpart_cut & below_trend;
    % ... with chl above the chl trigger edge: about one Syn's chl must be measured, not
    % cut by the trigger. Where the chl trigger cuts through the Syn cluster, PE-triggered
    % large particles with faint PE at the trigger limits formed a band of false Syn on
    % particle (EN617 20Jul2018A Sample(1): 2,201 of 2,269 below the chl edge) (Nov 2026)
    % Runs with no chl trigger (preserved PE runs) give no such check: there every event
    % carries PE and the low-chl particle cloud has Syn-like PE:chl, so its upper corner
    % passed as Syn on particle (TN368 15N24(1) PE: 160, all hand none). No class 8 there
    % ... but only where faint PE-triggered particles crowd the PE trigger (synpart_lowpe, v2 2027-01-02b, live only):
    % large events with the Syn's PE:chl and PE within pe_win of the PE trigger, per 1000 Syn. Where fewer than
    % max_per_1000, the chl edge only cut real Syn on particles: in AR92/AR87A ProAlt groups the Euk-setting runs'
    % chl trigger sits at the Syn chl and their class 8 was 3.3 and 9.0 per 1000 Syn against 4.7 and 10.4 in the
    % Pro runs beside them (chl trigger well below the Syn); 4.3 and 10.3 without the test. EN617 runs 1-91
    % (median 6.2; Sample(1) 93), AR92/AR87A at most 2.3
    chl_guard = true; info.synpart_lowpe = struct('stat', NaN, 'guard', true);
    if isfield(sig, 'synpart_lowpe') && sig.synpart_lowpe.on && isfield(edge, 'GL2') && isfield(edge, 'BL3') && any(class == 2)
        lw_ = isfinite(F.GL2) & isfinite(F.BL3) & F.size > synpart_cut & abs(F.PEchl - syn_PEchl) < sig.synpart_PEchl_tol & ...
            F.GL2 >= edge.GL2 & F.GL2 < edge.GL2 + sig.synpart_lowpe.pe_win;
        st_ = 1000 * sum(lw_) / sum(class == 2); chl_guard = st_ >= sig.synpart_lowpe.max_per_1000;
        info.synpart_lowpe = struct('stat', st_, 'guard', chl_guard);
    end
    if ~isfield(edge, 'BL3'), synpart_rule(:) = false; elseif chl_guard, synpart_rule = synpart_rule & F.BL3 > edge.BL3; end
    synpart = ismember(class, [0 2]) & synpart_rule;
    % wider Syn on particle for events left unassigned at the end (synpart_wide, Dec 2026):
    % 1 to several Syns' pigment on a large detritus-like particle. AR77 12Oct2023(9)
    % Sample(24): 160 unassigned events with Syn's spectrum, ~2.2 log larger than Syn,
    % chl +0.5 and PE +0.3 above Syn (median), chl:SSC -0.16 (Syn 1.07, clumps 0.46)
    synpart_wide = false(n, 1);
    if isfield(sig, 'synpart_wide') && sig.synpart_wide.on && isfield(edge, 'BL3')
        w = sig.synpart_wide;
        synpart_wide = has_pe & abs(F.PEchl - syn_PEchl) < w.PEchl_tol & ...
            (~gl3ok | (F.GL2GL3 > syn_range(1) - sig.synpart_GL2GL3_tol & F.GL2GL3 < syn_range(2) + sig.synpart_GL2GL3_tol)) & ...
            F.BL3 > syn_BL3 - sig.synpart_BL3_below & F.BL3 < syn_BL3 + w.BL3_above & F.size > synpart_cut & ...
            F.BL3 < bt(1) + bt(2) * F.size - w.below_trend & (F.BL3 > edge.BL3 | ~chl_guard) & F.chlSSC < sig.detritus_max_chlSSC;
    end
    class(synpart) = 8;
    info.trace.synpart_main = synpart; %(trace only)
    % larger than the core Syn, below the Syn chl trend, but not a Syn on a particle
    % (e.g. too little chl even for one Syn): not Syn. Large Syn on the trend stay Syn
    class(class == 2 & F.size > synpart_cut & below_trend) = 0;
end
% references and event masks for class_rules (classifier review step 1, Nov 2026): every
% reference is settled here, so the catch-all and the final rule check below (and the
% preserved wrapper, from info.rule_ref) test each class against the same conditions
% final Syn reference (classifier review step 4): from the Syn left after the PE-euk,
% Syn-on-particle and large-Syn moves, by the same stable-set rule, so the catch-all and the
% final rule check test every class against the Syn that are there. (The Euk chl:size cut
% stays as set: taken again from the Euks that survived it, it would only rise)
[sref_ok, sref] = syn_ref_stable(F, class == 2, sig);
if sref_ok, syn_PEchl = sref.PEchl; syn_GL2GL3 = sref.GL2GL3; syn_BL3 = sref.BL3; syn_size = sref.size; end
G = struct();
G.valid = ~noblue & ~nogreen & ~mergedg;
G.has_chl = has_chl; G.has_pe = has_pe | csp_all; G.pe_min = pe_min; G.pile_ev = pile_ev; %(crypto spectrum = PE detected: crypto_spec_pe, step 36)
G.at_edge = false(n, 1); if isfield(edge, 'BL3'), G.at_edge = F.BL3 >= edge.BL3; end
G.syn_size = syn_size; G.syn_PEchl = syn_PEchl;
G.euk_synpe_lo = syn_PEchl - sig.syn_PEchl_tol; if info.syn_lowcloud.applied, G.euk_synpe_lo = max(G.euk_synpe_lo, info.syn_PEchl_lo); end %Syn-like PE limit for Euks (low-cloud valley where applied)
% PE per event for the Syn-clump test on Euk with Syn (after the catch-all): GL2, or BL2
% scaled to GL2 (from this file's Syn) where GL2 saturates and BL2 does not
G.pe_est = F.GL2;
if sum(syB) >= sig.min_ref_n
    k = satG2 & ~satch('BL2'); G.pe_est(k) = F.BL2c(k) - median(F.BL2c(syB) - F.GL2(syB));
end
G.satG2 = satG2; %GL2-saturated (the preserved wrapper's kept cryptos)
G.syn_GL2 = NaN; if sum(class == 2) >= sig.min_ref_n, G.syn_GL2 = median(F.GL2(class == 2)); end %Syn PE, for the Syn-clump PE cap
G.euksyn_need_pe = sig.euksyn_need_pe;
% Syn window: the Syn check's (centred on the Syn components) joined with the same window
% re-centred on the checked Syn (syn_size, syn_PEchl), as the catch-all tested its Syn
% before step 1. The check's window alone took 20k catch-all Syn below its size floor in
% the held-out live runs (AR92 15Aug2025(19) Euk(13): Syn peak -1.01 before the check,
% -1.35 after; 3,628 small Syn lost, old classes call them Syn)
sw = info.rules.syn_check;
sw.size_lo = min(sw.size_lo, syn_size - (sw.size - sw.size_lo)); sw.size_hi = max(sw.size_hi, syn_size + (sw.size_hi - sw.size));
sw.PEchl_lo = min(sw.PEchl_lo, syn_PEchl - (sw.PEchl - sw.PEchl_lo)); sw.PEchl_hi = max(sw.PEchl_hi, syn_PEchl + (sw.PEchl_hi - sw.PEchl));
G.syn_check = sw; G.syn_PE_floor = syn_PE_floor; G.syn_det_rel = syn_det_rel; G.gl3ok = gl3ok;
G.synpart_cut = Inf; G.below_trend = false(n, 1); G.synpart_ok = false(n, 1);
if exist('synpart_cut', 'var'), G.synpart_cut = synpart_cut; G.below_trend = below_trend; G.synpart_ok = synpart_rule; end
if exist('synpart_wide', 'var'), G.synpart_ok = G.synpart_ok | synpart_wide; end
if sig.euksyn_low_chl_class == 8 && isfield(info.trace, 'euksyn_lowchl'), G.synpart_ok = G.synpart_ok | info.trace.euksyn_lowchl; end
G.euk_prolike = euk_prolike; G.euk_below_gap = euk_below_gap;
if exist('euk_cut', 'var'), G.euk_cut = euk_cut; else, G.euk_cut = sig.detritus_max_chlSSC; end
G.pe_euk = pe_euk; G.crypto_spec = crypto_spec; G.pe_syn_rej = pe_syn_rej;
G.pe_big = pe_big; %PE above the large-Euk spillover trend (the PE-euk test's PE part; catch-all crypto margin)
G.euk_line = euk_line5; %the class-5 low-chl test's line, for class_rules
G.euk_ref = euk_ref5; %step 45 (1 Jan 2027): local Euk chl-size reference (sig.euk_local_ref)
G.chl_test = chl_for_tests(F, info, class == 5, fcsdat, finfo, sig); %step 47
if isempty(G.euk_line) && sum(class == 1) >= sig.min_ref_n, G.euk_line = robustfit(F.size(class == 1), F.BL3(class == 1)); end
G.okB = okB; G.crypto_dB_cut = info.crypto_dB_cut;
G.dBc = dB; %relative to the same Syn as crypto_dB_cut (classifier review step 4; NaN with fewer than min_ref_n such Syn)
G.pro_GL2_max = pro_GL2_max; G.pro_wide_pulse = pro_wide_pulse; G.pro_det_rel = pro_det_rel;
info.rule_ref = G;

% catch-all (Nov 2026): no event that looks like a cell is left unassigned. An
% event is cell-like if it carries PE like a cell or chl like a cell for its size
% (above the detritus cut and, for particles well larger than Syn, above this
% file's Euk chl:size cut). Unassigned cell-like events take the majority class of
% their nearest assigned neighbours in [size, chl, PE, BL2, GL3]; the catch-all only
% proposes the class: the event keeps it if it meets that class's rules (class_rules,
% the same check every route passes) and the few catch-all conditions below (never
% Pro; Euk chl floor; class 6 only inside the file's class-6 cluster); otherwise it
% stays unassigned. The Pro tail at the chl trigger in files run without Pro
% settings stays unassigned.
ccut = G.euk_cut;
cell_chl = has_chl & F.chlSSC > sig.detritus_max_chlSSC & (F.size <= syn_size + sig.euk_rescue_size_above_syn | F.chlSSC > ccut);
% PE like a cell: at least ~1/3 of a Syn's PE (detected-but-faint PE near the GL2
% trigger is common on non-phyto particles)
if any(class == 2)
    cell_pe = has_pe & F.GL2 > median(F.GL2(class == 2)) - sig.cell_PE_below_syn;
else
    cell_pe = has_pe & F.GL2 > pe_min + sig.cell_PE_below_syn;
end
if ~isfield(info.trace, 'euksyn_lowchl'), info.trace.euksyn_lowchl = false(n, 1); end
% (no-PE density rules: a Pro basin's sparse edge stays unassigned; with Euk neighbours the
% catch-all made it Euk, AR78 01Nov2023(13) Sample(14): 112 of 1,485, most of the Euk excess)
left = class == 0 & (cell_pe | cell_chl) & ~euk_below_gap & ~pile_ev & ~nope_tail & ~(info.trace.euksyn_lowchl & sig.euksyn_low_chl_class == 0);
if isfield(info.trace, 'det_basin_ev'), left = left & ~info.trace.det_basin_ev; end
if isfield(info.trace, 'mid_pe_det'), left = left & ~info.trace.mid_pe_det; end %split mid-PE detritus band stays unassigned (AR92 14Aug2025(9) Sample(41): 97 catch-all Euk)
left = left & ~info.trace.time_burst & ~info.trace.late_start & ~info.trace.start_transient & ~info.trace.bead_ev;
% events well inside a mixture component named detritus stay unassigned (catchall_skip_det_comp,
% dev Dec 2026): the catch-all gave them their Syn or Euk neighbours' class along the edge of a
% detritus streak (EN655 C10N13 CHL: component at chl:size 0.50, PE:chl -0.78, 610 of 746
% hand none; 37 catch-all Syn and 92 catch-all Euk from it)
if isfield(sig, 'catchall_skip_det_comp') && sig.catchall_skip_det_comp && isfield(info.trace, 'comp_ev') && isfield(info.trace, 'd2own') && height(mu) > 0
    ce_ = info.trace.comp_ev(:); dc_ = false(n, 1); k_ = ce_ > 0;
    dc_(k_) = mu.label(ce_(k_)) == 0 & info.trace.d2own(k_) <= chi2inv(cfg.outlier_p, size(X, 2));
    info.n_catchall_det_comp_skipped = sum(left & dc_); left = left & ~dc_;
end
refset = ismember(class, [1 2 3 4 5 6 7 8]);
info.n_catchall = 0; info.n_catchall_syn_clump = 0; info.n_catchall_crypto_margin = 0;
info.trace.catchall_syn_proposed = false(n, 1); %events the catch-all proposed as Syn, kept or not (pe_syn_trim)
if any(left) && sum(refset) >= sig.min_ref_n
    Z = [F.size F.BL3 F.GL2 F.BL2 F.GL3];
    zs = std(Z(refset, :)); zs(zs == 0) = 1;
    Z = (Z - mean(Z(refset, :))) ./ zs;
    ir = find(refset);
    if numel(ir) > sig.catchall_max_ref, ir = ir(randperm(numel(ir), sig.catchall_max_ref)); end
    nn = knnsearch(Z(ir, :), Z(left, :), 'K', min(sig.catchall_k, numel(ir)));
    nl = mode(reshape(class(ir(nn)), size(nn)), 2);
    fz = F(left, :);
    Mz = class_rules(fz, subset_ref(G, left), sig);
    % catch-all Euks and Euk with Syn: chl no lower than the Euks the main rules accepted,
    % at any size (catchall_euk_chl_prc percentile of the main-rule Euks' residuals about
    % their chl-size line)
    lowe = false(size(nl));
    if sum(class == 1) >= sig.min_ref_n
        e1 = class == 1;
        bl = robustfit(F.size(e1), F.BL3(e1));
        rlo = prctile(F.BL3(e1) - (bl(1) + bl(2) * F.size(e1)), sig.catchall_euk_chl_prc);
        % (catchall_euk_floor_sd, dev Dec 2026) no lower than the Euks' median residual minus this
        % many robust SDs: with few main-rule Euks the 1st percentile is a handful of events
        % (preserved EN608 C015N03 PE: 30 slab events among ~260 Euks put it at -1.13, and the
        % catch-all made 567 Euk of the PE-triggered background slab just above the 0.6 line)
        if isfield(sig, 'catchall_euk_floor_sd') && isfinite(sig.catchall_euk_floor_sd)
            re1 = F.BL3(e1) - (bl(1) + bl(2) * F.size(e1));
            rlo = max(rlo, median(re1) - sig.catchall_euk_floor_sd * 1.4826 * mad(re1, 1));
        end
        lowe = (nl == 1 | nl == 5) & (fz.BL3 < bl(1) + bl(2) * fz.size + rlo | fz.chlSSC < ccut);
        info.catchall_euk_floor = [bl' rlo];
        % (catchall_euk_pechl_sd, dev Dec 2026) catch-all Euks dimmer than the main-rule Euks'
        % median chl need PE:chl no higher than the main Euks' median plus this many robust
        % SDs. Preserved EN608 C015N03 PE: the PE-triggered background slab (BL3 below Syn,
        % narrow pulses, flat PE:chl -0.9 against the Euks' -2.0) took 131 catch-all Euk past
        % the floor. Bright groups with raised PE (class-6-type cluster, cryptos) are left
        if isfield(sig, 'catchall_euk_pechl_sd') && isfinite(sig.catchall_euk_pechl_sd)
            pe1 = F.PEchl(e1); pe1 = pe1(isfinite(pe1));
            if numel(pe1) >= sig.min_ref_n
                pmax = median(pe1) + sig.catchall_euk_pechl_sd * 1.4826 * mad(pe1, 1);
                hipe = nl == 1 & fz.PEchl > pmax & fz.BL3 < median(F.BL3(e1));
                lowe = lowe | hipe; info.n_catchall_euk_hipe = sum(hipe);
            end
        end
    end
    % Syn clumps: events with crypto neighbours but a Syn-type spectrum and Syn PE:chl (PE and
    % chl both ~4-5x a Syn, on the Syn line): catchall_syn_clump_class (11 = Syn clump; 0
    % leaves them unassigned). AR77 11Oct2023(12) Sample(43): 223 such events took crypto
    % neighbours by size and brightness (dB -0.13 vs the crypto cut -0.46)
    clumpz = false(size(nl));
    if sig.catchall_crypto_spectrum && any(nl == 3 | nl == 4)
        clumpz = (nl == 3 | nl == 4) & ~Mz(:, 4) & Mz(:, 12);
        % ... except just above the crypto cut (within catchall_crypto_margin in BL2:GL3, Dec
        % 2026): there the crypto cloud reaches over the cut, and events with crypto neighbours
        % that pass the PE-euk test with the margin standing in for the crypto spectrum are
        % cryptos (crypto_spec and pe_euk are set, so the final rule check and the preserved
        % wrapper agree). AR70B 17Nov2022(40) Sample(37): high-PE cryptos up to 0.03 below the
        % cut, 14 class 11 within 0.05 above it, same size, chl and PE; crypto PE:chl (-0.45)
        % near the Syn's (-0.08), so the clump rule took them
        if sig.catchall_crypto_margin > 0
            Gz = subset_ref(G, left); dzc = Gz.dBc - G.crypto_dB_cut;
            nearz = (nl == 3 | nl == 4) & ~Mz(:, 4) & Gz.okB & dzc >= 0 & dzc < sig.catchall_crypto_margin & ...
                Gz.pe_big & Gz.has_chl & ~Gz.pile_ev & fz.size > G.syn_size + sig.peeuk_size_above_syn & fz.chlSSC > sig.detritus_max_chlSSC;
            if any(nearz)
                Gz.crypto_spec(nearz) = true; Gz.pe_euk(nearz) = true; Mn = class_rules(fz, Gz, sig);
                nearz = nearz & Mn(:, 4);
                il = find(left(:)); k = il(nearz);
                G.crypto_spec(k) = true; G.pe_euk(k) = true; info.rule_ref.crypto_spec(k) = true; info.rule_ref.pe_euk(k) = true;
                Mz(nearz, 4:5) = true; clumpz(nearz) = false;
            end
            info.n_catchall_crypto_margin = sum(nearz);
        end
        % catch-all cryptos take low-PE/high-PE by the same rule as the main cryptos
        % (spectral split), not their neighbours' label: red-shifted
        % BL2:GL3 = 3, else 4; without a usable spectrum, GL2-saturated = 4, otherwise
        % by the PE floor (GL2 above the Syn median, log10 Syn equivalents)
        if sum(syB) >= sig.min_ref_n
            dz = G.dBc(left); okz = okB(left);
            usz = okz & isfinite(dz) & ~satG2(left);
            pez = fz.GL2 - median(F.GL2(syB));
            lab = 4 * ones(size(nl));
            if isfield(info, 'crypto_ref_offset'), dz = dz - info.crypto_ref_offset; end %relative to the reference Syn (crypto_syn_ref_window)
            rc = sig.crypto_red_dB; if isfield(info, 'crypto_red_cut') && isfinite(info.crypto_red_cut), rc = info.crypto_red_cut; end
            lab(usz & dz < rc) = 3;
            if isfield(info, 'crypto_pe_gmm') && isfield(info.crypto_split, 'pe_split') && info.crypto_split.pe_split
                % main-spectrum catch-all cryptos in the low-PE group are dim too
                pz = posterior(info.crypto_pe_gmm, pez); oz = info.crypto_pe_order;
                lab(usz & dz >= rc & pz(:, oz(1)) > 0.5) = 3;
            end
            lab(~usz & ~satG2(left) & pez < sig.crypto_min_PE_above_syn) = 3;
            % main-spectrum catch-all cryptos just above the cut follow PE as the main ones
            % (crypto_pe_follow): nearer the red group's PE, in robust SDs, than the bright group's
            if isfield(info.crypto_split, 'follow_on') && info.crypto_split.follow_on
                cF = info.crypto_split.follow_centres; sF = info.crypto_split.follow_sd;
                flz = usz & dz >= rc & dz < rc + sig.crypto_pe_follow_dB & abs(pez - cF(1)) / sF(1) < abs(pez - cF(2)) / sF(2);
                lab(flz) = 3; info.crypto_split.n_pe_follow_catchall = sum(flz & (nl == 3 | nl == 4) & Mz(:, 4));
            end
            relab = (nl == 3 | nl == 4) & Mz(:, 4);
            nl(relab) = lab(relab);
        end
    end
    nl(clumpz) = sig.catchall_syn_clump_class;
    % keep the proposed class only where the event meets that class's rules
    ok = Mz(sub2ind(size(Mz), (1:numel(nl))', nl + 1)) & nl > 0;
    ok(lowe) = false;
    % catch-all Syn no larger than the Syn-on-particle size cut (syn_size + syn_size_tol
    % without one), as before step 1: the Syn rule rejects larger events only below the Syn
    % chl trend, and the catch-all gave Syn neighbours to events ~0.5 log larger than Syn
    % (EN655 C07N13: 343, hand none 289; EN706 C20N22: 223, all hand none)
    if isfinite(G.synpart_cut), smax2 = G.synpart_cut; else, smax2 = syn_size + sig.syn_size_tol; end
    bigsyn = nl == 2 & fz.size >= smax2;
    ok(bigsyn) = false;
    % the catch-all adds no Pro (Nov 2026): Pro come only from components named Pro.
    % Catch-all Pro were mostly faint events just above the chl trigger, smaller than
    % the file's Pro (8,153 in 77 underway Pro-setting files, 4% of them old-class Pro,
    % against 91% for main-rule Pro), and most of v2's false Pro in preserved EN655
    % C15N09 (1,337 of 1,603, from the trigger-floor pile). Unassigned events whose
    % neighbours are Pro stay unassigned
    ok(nl == 7) = false;
    % class 6 is a population (the file's class-6 cluster): catch-all events join it only
    % inside the cluster's PE:chl and GL2:GL3 window and when they meet the Euk-with-Syn
    % rules, as the cluster's own members did
    c6 = nl == 6;
    if any(c6)
        pc = info.peeuk_cluster;
        if isfield(pc, 'accepted') && pc.accepted
            ok(c6) = ok(c6) & Mz(c6, 6) & abs(fz.PEchl(c6) - pc.PEchl) < sig.peeuk_cluster.win_sd * pc.sd_PEchl & ...
                abs(fz.GL2GL3(c6) - pc.GL2GL3) < sig.peeuk_cluster.win_sd * pc.sd_GL2GL3;
        else
            ok(c6) = false;
        end
    end
    info.trace.catchall_syn_proposed(left) = nl == 2 & ~bigsyn;
    % Syn clumps whatever the neighbours (syn_clump_any_neighbour_min_PE > 0): an event the
    % proposed class does not take that meets the class-11 rules, with PE more than this
    % above the file's Syn (log10; one Syn's PE on a large particle stays Syn on particle,
    % class 8). TN368 preserved(1) C02N12: 58 events on the Syn line between Syn and the
    % clumps, ~1-8 Syns' PE, with Syn-on-particle or Syn neighbours, left unassigned
    anyc = false(size(nl));
    if sig.syn_clump_any_neighbour_min_PE > 0 && isfinite(G.syn_GL2)
        Gz = subset_ref(G, left);
        anyc = ~ok & Mz(:, 12) & Gz.pe_est > G.syn_GL2 + sig.syn_clump_any_neighbour_min_PE;
        nl(anyc) = sig.catchall_syn_clump_class; ok(anyc) = sig.catchall_syn_clump_class > 0;
    end
    info.n_catchall_syn_clump_any = sum(anyc & ok);
    info.n_catchall_syn_clump = sum((clumpz | anyc) & ok);
    % catch-all Syn needs chl clear of the no-chl band (catchall_syn_min_above_band, dev Dec
    % 2026): dim PE particles at the band took Syn neighbours and passed the Syn rules
    % (EN668 C002N17 PE: 5,364 hand-none events at chl -1.33, band -1.41, chl:size 0.22;
    % TN368 15N24(1) PE: 739 at the band). The same test names Syn components (syn_comp_rule)
    if isfield(sig, 'catchall_syn_min_above_band') && isfinite(info.chl_band)
        ok(nl == 2 & fz.BL3 < info.chl_band + sig.catchall_syn_min_above_band) = false;
    end
    nl(~ok) = 0;
    class(left) = nl;
    left(left) = ok;
    info.n_catchall = sum(left);
    info.catchall_classes = arrayfun(@(x) sum(left & class == x), [1 2 3 4 5 7 8]);
end
info.trace.catchall = left;
% class-6 cluster seeded from catch-all Euks (peeuk_cluster.seed_catchall, preserved runs,
% dev Dec 2026): when no cluster formed from Euk with Syn, catch-all Euks with the class-6
% spectrum (GL2:GL3 at least min_dGL2GL3_syn above the file's Syn) get the same cluster
% test (tight PE:chl and GL2:GL3, PE rising with chl, spectrum above Syn). EN608
% 01Feb2018(2) C030N05 PE: 2 Euk-with-Syn events, so no cluster; 189 of the 209
% class-6-type events came through the catch-all as plain Euk (the CHL run of the same
% bottle and PE C030N01/N09 form the cluster from class 5; user call: class 6, 14 Dec 2026)
info.peeuk_cluster.seeded_catchall = false;
if isfield(sig.peeuk_cluster, 'seed_catchall') && sig.peeuk_cluster.seed_catchall && sig.peeuk_cluster.on && ~info.peeuk_cluster.accepted
    cl = sig.peeuk_cluster; sy6 = class == 2 & okB & ~satG2 & isfinite(F.GL2GL3);
    if sum(sy6) >= sig.min_ref_n
        gS = median(F.GL2GL3(sy6));
        c1 = class == 1 & left & okB & ~satG2 & isfinite(F.GL2GL3) & isfinite(F.PEchl) & F.GL2GL3 > gS + cl.min_dGL2GL3_syn;
        if sum(c1) >= cl.min_n
            cP = median(F.PEchl(c1)); sP = 1.4826 * mad(F.PEchl(c1), 1);
            cG = median(F.GL2GL3(c1)); sG = 1.4826 * mad(F.GL2GL3(c1), 1);
            mem = c1 & abs(F.PEchl - cP) < cl.win_sd * sP & abs(F.GL2GL3 - cG) < cl.win_sd * sG;
            pc = struct('n', sum(mem), 'accepted', false, 'sd_PEchl', sP, 'sd_GL2GL3', sG, 'PEchl', cP, 'GL2GL3', cG, ...
                'dGL2GL3_syn', cG - gS, 'slope', NaN, 'r', NaN, 'seeded_catchall', true);
            if sum(mem) >= cl.min_n
                bp = robustfit(F.BL3(mem), F.GL2(mem)); pc.slope = bp(2); pc.r = corr(F.BL3(mem), F.GL2(mem));
                sPa = sP; sGa = sG; if isfield(cl, 'accept_members') && cl.accept_members, sPa = 1.4826 * mad(F.PEchl(mem), 1); sGa = 1.4826 * mad(F.GL2GL3(mem), 1); end %step 49a (1 Jan 2027): compactness of the members (accept_members)
                pc.sd_PEchl_mem = sPa; pc.sd_GL2GL3_mem = sGa;
                pc.accepted = sPa <= cl.max_sd_PEchl && sGa <= cl.max_sd_GL2GL3 && pc.slope >= cl.slope(1) && pc.slope <= cl.slope(2) && ...
                    pc.r >= cl.min_r && pc.dGL2GL3_syn >= cl.min_dGL2GL3_syn;
                if pc.accepted, class(mem) = cl.class; end
            end
            info.peeuk_cluster = pc;
        end
    end
end
info.n_synpart_wide = 0;
if exist('synpart_wide', 'var') && any(synpart_wide)
    sw8 = class == 0 & synpart_wide & G.valid & ~G.pile_ev;
    class(sw8) = 8; info.n_synpart_wide = sum(sw8); info.trace.synpart_wide = sw8;
end
% Euk with Syn carries a whole Syn, so its PE (GL2) is at least one Syn's: below the
% euksyn_min_syn_PE_prc percentile of this file's Syn PE it is a Euk with faint PE,
% not Euk with Syn (Nov 2026: AR92, half the Euk with Syn sat below 99% of the file's
% Syn in PE). Applied after every route into class 5 (Syn-check rejects, PE euks,
% catch-all) and before the Euk chl:size cut, which then also checks these Euks
% The floor is also kept within euksyn_min_core_sd robust SDs of the main Syn cluster
% (Nov 2026): where a file's Syn include a dim group, the percentile falls in it (AR43
% 11Mar2020a Sample(112): 18% of Syn ~2 log dimmer in PE and chl, 1st percentile GL2
% -1.77 against a main mode of 0.39) and Euk with far less PE than a typical Syn pass.
% Main cluster: mode of Syn GL2 (kernel density, bandwidth 0.1), robust SD of the Syn
% within 0.5 of it. Held-out check at 3 SDs (euksyn_floor_test): preserved 445 of 8,476
% class 5 moved, hand Euk 54% / PE euk 2% (all class 5: 41% / 10%); live 112 of 36,674
info.euksyn_min_GL2 = NaN; info.n_euksyn_weak = 0; info.euksyn_syn_mode = NaN; info.euksyn_syn_sd = NaN;
if sig.euksyn_min_syn_PE_prc > 0 && sum(class == 2) >= sig.min_ref_n
    info.euksyn_min_GL2 = prctile(F.GL2(class == 2), sig.euksyn_min_syn_PE_prc);
    if sig.euksyn_min_core_sd > 0
        g = F.GL2(class == 2); g = g(isfinite(g));
        [dg, xg] = ksdensity(g, 'Bandwidth', 0.1);
        [~, ig] = max(dg); gm = xg(ig);
        gc = g(abs(g - gm) < 0.5);
        gs = 1.4826 * median(abs(gc - median(gc)));
        info.euksyn_syn_mode = gm; info.euksyn_syn_sd = gs;
        if isfinite(gs), info.euksyn_min_GL2 = max(info.euksyn_min_GL2, gm - sig.euksyn_min_core_sd * gs); end
    end
    weak = class == 5 & F.GL2 < info.euksyn_min_GL2;
    class(weak) = 1; info.n_euksyn_weak = sum(weak);
end
% ... and, in preserved runs (euksyn_need_pe), PE detected (has_pe: above the run's own
% Euk autofluorescence). Euk with Syn entered by the PE-euk spill floor, which does not
% test has_pe, can be bright Euks whose chl spillover is just above the floor (TN368
% 15N24(1) PE: 20 large Euks, PE:chl -0.85, below the run's PE-detected cut -0.45, all
% hand none, beside 125 hand Euks at -1.45): they are Euks (1). Not in live files, where
% has_pe is a fixed PE:chl cut (pe_min_PEchl -2.2): bright Euks carrying one Syn's PE
% fall below it for their high chl (EN668, EN706, EN644 summer: GL2 about one Syn's,
% PE:chl -2.6 against the Euks' -3.1; old classes PE euk)
info.n_euksyn_nope = 0;
if sig.euksyn_need_pe
    nope = class == 5 & ~has_pe;
    class(nope) = 1; info.n_euksyn_nope = sum(nope);
end
% Syn clumps among Euk with Syn: PE (BL2-estimated where GL2 saturates) more than
% euksyn_max_PE_above_syn above the main Syn cluster's GL2 mode (several Syns' worth),
% on the Syn line (PE:chl from that PE within euksyn_clump_PEchl_tol of the Syn's) and
% meeting the class-11 rules: Syn clump (catchall_syn_clump_class). MVCO MV418N01 CHL:
% 199 class 5 with GL2 saturated, PE ~12 Syn by BL2 (above every Syn), chl ~12 Syn,
% Syn-like BL2:GL3 and BL2:chl; 196 hand none. Others with that much PE stay Euk with
% Syn (live summer files: 5-8 Syns' PE, Euk-level PE:chl -1.0 to -1.4, old-class PE euk)
info.euksyn_max_GL2 = NaN; info.n_euksyn_clump = 0;
if isfinite(info.euksyn_syn_mode)
    info.euksyn_max_GL2 = info.euksyn_syn_mode + sig.euksyn_max_PE_above_syn;
    high = class == 5 & info.rule_ref.pe_est > info.euksyn_max_GL2 & ...
        abs(info.rule_ref.pe_est - F.BL3 - info.rule_ref.syn_PEchl) < sig.euksyn_clump_PEchl_tol;
    if any(high)
        Mh = class_rules(F(high, :), subset_ref(info.rule_ref, high), sig);
        clump = false(n, 1); clump(high) = Mh(:, 12);
        class(clump) = sig.catchall_syn_clump_class; info.n_euksyn_clump = sum(clump);
    end
end
% Euk with Syn whose PE spectrum lies above every Syn in the run (preserved runs only,
% euksyn_pe_shift): Euks whose PE channels preservation raised (class 6), event by event,
% where the class-6 cluster test (one compact population) did not take them. GL2:GL3
% above the run's Syn 99th percentile and at least euksyn_pe_shift_min_dG above the Syn
% median, GL2 unsaturated. Where GL3 is near its floor the ratio is taken with GL3 raised
% to the usable level (a lower bound: GL3 there reads at or above the true value; EN617
% preserved(2) C35N02, half of class 5). Dec 2026 survey: live class 5 sits inside the
% Syn 1-99% GL2:GL3 range (94%; 1% above the 99th percentile); preserved class 5 50%
% above, median +0.15 relative to Syn. AR38 cast 5: the class-5 group at 7 and 12 m
% (hand HighP) matched the 29 m run's class-6 cluster in spectrum, PE, chl and size; the
% cluster test failed at the surface because dimmer class-5 events, later moved to Euk,
% widened its spread. Nearest underway files (AR99 C02N16, EN617 C35N02) have Euks of
% that size and chl ~0.5-0.9 lower in GL2:GL3 and no events above the Syn spectrum
info.n_euksyn_pe_shift = 0;
if sig.euksyn_pe_shift
    sr = class == 2 & gl3ok & ~satG2 & isfinite(F.GL2GL3);
    if sum(sr) >= sig.min_ref_n
        g99 = max(prctile(F.GL2GL3(sr), 99), median(F.GL2GL3(sr)) + sig.euksyn_pe_shift_min_dG);
        gq = F.GL2 - max(F.GL3, finfo.floor.GL3 + sig.ratio_min_above_floor);
        sh = class == 5 & ~satG2 & gq > g99;
        if any(sh)
            Ms = class_rules(F(sh, :), subset_ref(info.rule_ref, sh), sig);
            mv = false(n, 1); mv(sh) = Ms(:, 7);
            class(mv) = sig.peeuk_cluster.class; info.n_euksyn_pe_shift = sum(mv);
        end
    end
end
% crypto_euk5_spec (step 42, preserved): Euk with Syn (class 5) whose PE spectrum
% is the cryptos', not Syn's: BL2:GL3 (SYBR-corrected BL2 where applied) below the run's
% crypto median + margin, GL3 usable. Without a crypto group (fewer than min_n unsaturated
% cryptos with usable GL3) the cut is the Syn median - fallback_below_syn, if fallback is on.
% Moved events: GL2-saturated -> high-PE crypto (4); else the nearer of the run's class-3 and
% class-4 medians in BL2:GL3, or, with neither, red (3) below Syn + crypto_red_dB.
info.n_crypto_euk5_spec = 0;
if isfield(sig, 'crypto_euk5_spec') && sig.crypto_euk5_spec.on && any(class == 5)
    Q = sig.crypto_euk5_spec; b2 = F.BL2; if isfield(F, 'BL2c'), b2 = F.BL2c; end
    xd = b2 - F.GL3; okd = gl3ok & isfinite(xd);
    c3 = class == 3 & okd & ~satG2; c4 = class == 4 & okd & ~satG2; sy5 = class == 2 & okd & ~satG2;
    cut = NaN;
    if sum(c3 | c4) >= Q.min_n
        cut = median(xd(c3 | c4)) + Q.margin;
    elseif Q.fallback && sum(sy5) >= sig.min_ref_n
        cut = median(xd(sy5)) - Q.fallback_below_syn;
    end
    info.crypto_euk5_cut = cut;
    if isfinite(cut)
        mv = class == 5 & okd & xd < cut;
        if any(mv)
            lab = 4 * ones(n, 1);
            if sum(c3) >= 3 && sum(c4) >= 3
                m3 = median(xd(c3)); m4 = median(xd(c4)); lab(abs(xd - m3) < abs(xd - m4)) = 3;
            elseif sum(c3) >= 3 && sum(c4) < 3
                lab(:) = 3;
            elseif sum(c3) < 3 && sum(c4) < 3 && sum(sy5) >= sig.min_ref_n
                lab(xd < median(xd(sy5)) + sig.crypto_red_dB) = 3;
            end
            lab(satG2) = 4;
            class(mv) = lab(mv); info.n_crypto_euk5_spec = sum(mv); info.trace.crypto_euk5_spec = mv; info.rule_ref.crypto_spec(mv) = true; %crypto-type spectrum for the final class_rules check
        end
    end
end
% Pro in runs without Pro settings (Nov 2026): their chl trigger cuts the Pro cluster,
% and the part above it was left unassigned, by the Euk chl gap (flag 2: AE2426
% 08Nov alternating Euk runs, ~30% of the neighbouring Pro runs' Pro lie above the Euk
% run's edge) or as Pro-like (flag 4). Candidates are those unassigned events (Euks
% are not taken: in summer files the small Euks are one cluster reaching Syn size,
% which fixed limits would only slice): no PE, at or above the chl edge, size from
% Syn - pro_eukrun_size_below to Syn + pro_eukrun_size_above, chl:size between the
% detritus cut and pro_eukrun_max_chlSSC, pulse no wider than the Pro limit, not
% the capped trigger pile. As a population they are either the trigger-noise pile
% (edge_pop_is_pile: short chl pulses, or chl collapsed on the edge; flag 3) or
% cells: class 7, with info.pro_lower_bound set since the trigger cuts the cluster.
% Single events with very short pulses (pile_AH_below_ref_event below the reference)
% stay unassigned (flag 3). AE2426 8-10 Nov, 460 Euk runs: Euk-run Pro / the
% neighbouring Pro runs' Pro above the Euk-run edge, median 0.99; Euk unchanged
info.pro_eukrun = struct('n_cand', 0, 'pile', false, 'n_pro', 0, 'n_from_euk', 0, 'broad', false, 'stats', {[]});
info.pro_lower_bound = false;
pro_eukrun_pile = false(n, 1); pro_comp_take = false;
if ~pro_measured && ~basin_only && sig.pro_in_euk_runs && isfield(edge, 'BL3') && any(class == 2) && ~info.edge_pile_capped
    pe_c = class == 0 & ~has_pe & F.BL3 >= edge.BL3 & F.size <= syn_size + sig.pro_eukrun_size_above & ...
        F.size >= syn_size - sig.pro_eukrun_size_below & F.chlSSC > sig.detritus_max_chlSSC & F.chlSSC < sig.pro_eukrun_max_chlSSC & ...
        ~info.trace.wide_pulse & ~pile_ev;
    if isfield(info.trace, 'euksyn_lowchl'), pe_c = pe_c & ~info.trace.euksyn_lowchl; end
    if isfield(info.trace, 'mid_pe_det'), pe_c = pe_c & ~info.trace.mid_pe_det; end %split mid-PE detritus stays
    pe_c = pe_c & ~info.trace.time_burst & ~info.trace.late_start & ~info.trace.start_transient; %time-burst and late-start events stay unassigned
    info.pro_eukrun.n_cand = sum(pe_c);
    if sum(pe_c) >= sig.pro_eukrun_min_n
        [isp, st] = edge_pop_is_pile(F, pe_c, edge.BL3, info.pulse_ref_AH, sig);
        info.pro_eukrun.pile = isp; info.pro_eukrun.stats = st;
        % ... and compact in chl (Dec 2026): Pro whose top the trigger cuts sit in a band
        % just above the edge (robust chl SD 0.03-0.14 in 43 live runs without Pro
        % settings); a broad chl spread is scattered background, no cluster (0.15-0.26:
        % AR79 12Nov2023(3) Sample(7), HRS2303 2May2023(3) Sample(9)). Left as they were.
        % Live held-out: 34 winter/spring runs lose 52-488 such "Pro", no trigger-cut
        % cluster is lost; AR95 Euk runs: 115 lose 20-49 per 1e5, their neighbouring Pro
        % runs have no Pro; paired Euk/Pro-run ratio unchanged (AE2426 0.92, AR95 0.95).
        % Left unassigned, they can open the Euk chl:size cut's pile gate (AR78
        % 25Oct2023(6) Sample(35): 183 low-chl Euks cut)
        info.pro_eukrun.broad = ~isp && st.sd_chl > sig.pro_eukrun_max_sd_chl;
        if isp
            pro_eukrun_pile = pe_c;
        elseif info.pro_eukrun.broad
            %not Pro: unchanged
        else
            narrow = pe_c & F.BL3_AH < info.pulse_ref_AH - sig.pile_AH_below_ref_event; %false where the reference is NaN
            class(pe_c & ~narrow) = 7; pro_eukrun_pile = narrow;
            info.pro_eukrun.n_pro = sum(pe_c & ~narrow);
            info.pro_lower_bound = true;
            pro_comp_take = true; %the rest of the Pro cluster, after the Euk chl:size cut (below)
        end
    end
end
% class 10, small Euk-like cells with low chl for their size (Nov 2026; identity
% uncertain). AR77 11-13 Oct: a compact no-PE branch 0.35-0.6 above Syn in size at
% chl:size ~0.6 (bright Euks ~1.4), narrow chl pulses like Syn, 40-80% of the Euk-like
% events while present, almost absent from the matching preserved sample. The Euk
% chl:size cut's pile gate called it Euk in one file and unassigned (flag 5) in the
% next. Fixed limits relative to Syn, so the count follows the cells, not what else
% is in the file: no PE, size Syn + dim_euk_size_above(1) to (2), chl:size between the
% detritus cut and dim_euk_max_chlSSC; at least dim_euk_min_n of them, and cells, not
% the trigger pile. (A limit of 1.0 also took 10-30% of the Euks in summer cruises,
% whose small Euks are one cluster peaking at chl:size 1.0-1.4; 0.8 takes 2-8%. A
% test for a separate low mode instead made the AR77 count flip with the branch's
% shape: 33 jumps over 3x in 65 files, against 6 counting the same events by box.)
info.dim_euk = struct('n', 0, 'pile', false, 'stats', {[]});
if sig.dim_euk_class && isfield(edge, 'BL3') && any(class == 2)
    dc = class == 1 & ~has_pe & F.size >= syn_size + sig.dim_euk_size_above(1) & F.size <= syn_size + sig.dim_euk_size_above(2) & ...
        F.chlSSC > sig.detritus_max_chlSSC & F.chlSSC < sig.dim_euk_max_chlSSC;
    % ... and, with dim_euk_from_unassigned (Dec 2026 test), the unassigned events in the
    % same window (not the trigger pile, not wide pulses): earlier steps split the AR77
    % branch between Euk and unassigned differently from file to file (11Oct2023(2)
    % Sample(28-31): 642-858 events in the window, 1-649 of them still Euk), so a count
    % of the Euks alone crossed dim_euk_min_n back and forth
    if sig.dim_euk_from_unassigned
        dc = dc | (class == 0 & ~has_pe & ~pile_ev & ~pro_eukrun_pile & ~info.trace.wide_pulse & ...
            F.size >= syn_size + sig.dim_euk_size_above(1) & F.size <= syn_size + sig.dim_euk_size_above(2) & ...
            F.chlSSC > sig.detritus_max_chlSSC & F.chlSSC < sig.dim_euk_max_chlSSC);
    end
    % ... and with the no-PE rules on (sig.nope.on, Dec 2026 prototype), the window and the
    % fixed chl:size limit only pick the basin: no-PE Euks and unassigned cells (not pile,
    % not wide pulses) above Syn size are split into density basins in size vs chl, and
    % class 10 is every such event in a basin whose peak lies in the window (size, chl:size
    % between the detritus cut and dim_euk_max_chlSSC). The boundary with the bright Euks is
    % then this file's own valley, not 0.8 (AR77 12Oct2023(4) Sample(31): the fixed limit
    % cut through the branch, which carries on as Euk above it at the same size and PE)
    if sig.nope.on
        pool10 = ~has_pe & ~pile_ev & ~pro_eukrun_pile & F.chlSSC > sig.detritus_max_chlSSC & F.size > syn_size & ...
            (class == 1 | (class == 0 & ~info.trace.wide_pulse)) & isfinite(F.BL3);
        dc = false(n, 1); info.dim_euk.basins = table;
        i10 = find(pool10);
        if numel(i10) >= sig.dim_euk_min_n
            [b10, B10] = density_basins(F.size(i10), F.BL3(i10), sig.nope);
            pc = B10.y - B10.x;
            B10.dim = B10.x >= syn_size + sig.dim_euk_size_above(1) & B10.x <= syn_size + sig.dim_euk_size_above(2) & ...
                pc > sig.detritus_max_chlSSC & pc < sig.dim_euk_max_chlSSC;
            dc(i10(ismember(b10, find(B10.dim)))) = true;
            info.dim_euk.basins = B10;
        end
    end
    info.dim_euk.n_cand = sum(dc); info.dim_euk.syn_size = syn_size;
    if sum(dc) >= sig.dim_euk_min_n
        [isp, st] = edge_pop_is_pile(F, dc, edge.BL3, info.pulse_ref_AH, sig);
        info.dim_euk.pile = isp; info.dim_euk.stats = st;
        if ~isp, class(dc) = 10; info.dim_euk.n = sum(dc); end
    end
end
% per-file Euk chl:size cut (euk_chl_cut; preserved runs get it in assign_class_discrete
% after their own Pro steps, so discrete_config turns this call off). Unassigned (flag 5).
% Applied after the catch-all, so no unassigned event is re-added as Euk.
euk_chl_low = false(n, 1); info.euk_chl_cut = NaN; info.euk_ridge = NaN(1, 3); info.euk_chl_ceiling = NaN; info.euk_chl_pile_peak = NaN; info.euk_chl_pile_ratio = NaN;
info.n_euk_lowchl = 0; info.n_euk_dim = 0; info.n_euk_highpe = 0;
if sig.euk_chl_in_v2 && isfield(edge, 'BL3')
    [euk_chl_low, ci] = euk_chl_cut(class, F, edge.BL3, sig, has_pe, finfo.floor.SSC);
    info.euk_chl_cut = ci.cut; info.euk_ridge = ci.ridge; info.euk_chl_ceiling = ci.ceiling;
    info.euk_chl_pile_peak = ci.pile_peak; info.euk_chl_pile_ratio = ci.pile_ratio;
    info.n_euk_lowchl = ci.n_lowchl; info.n_euk_dim = ci.n_dim; info.n_euk_highpe = ci.n_highpe;
    class(euk_chl_low) = 0;
end
% low-chl clouds among the Euks by density basins (euk_low_cloud; dev Dec 2026)
info.euk_low = struct('ref', NaN, 'n', 0, 'basins', table);
if isfield(sig, 'euk_low') && sig.euk_low.on && sig.euk_chl_in_v2 && isfield(edge, 'BL3')
    [lw, info.euk_low] = euk_low_cloud(class, F, sig, edge.BL3);
    class(lw) = 0; euk_chl_low = euk_chl_low | lw;
end
% faint particles named Syn as a separate group: a density basin below the main Syn,
% split from it by a valley and off the Syn PE spectrum (syn_junk_basins; Dec 2026).
% Live and preserved (the wrapper calls this classifier). Unassigned, no flag
info.syn_junk = struct('on', false, 'n', 0, 'main', NaN, 'basins', table);
if isfield(sig, 'syn_junk') && sig.syn_junk.on
    [sjm, info.syn_junk] = syn_junk_basins(class, F, sig.syn_junk, syn_BL3, syn_PEchl + syn_BL3, finfo.floor.GL3 + sig.comp_ratio_min_above_floor);
    class(sjm) = 0;
end
% the rest of the Pro cluster in files run without Pro settings (Nov 2026): the mixture
% can give a Pro cluster Euk components; only their small dim part was unassigned as
% Pro-like (euk_prolike: smaller than the Syn peak, BL3 below pro_max_BL3), so the cluster
% was cut at those lines (AR39B 08Oct2019c Sample(63): 12,334 Pro and 4,517 Euks of the
% same cluster at Syn size or BL3 above -0.3, same chl:size and pulses). Where a
% component's events are now mostly Pro, its Euks within the Pro step's limits are Pro
% too. Summer small Euks form components of their own that stay mostly Euk. After the Euk
% chl:size cut, so the Euks it cuts stay cut (taken before it, AR79 08Nov2023(9)
% Sample(35): 505 low-chl events near the edge became Pro and the cut's pile gate then
% kept 1,049 more as Euk, all old-class none)
if pro_comp_take
    box = ~has_pe & F.BL3 >= edge.BL3 & F.size <= syn_size + sig.pro_eukrun_size_above & ...
        F.size >= syn_size - sig.pro_eukrun_size_below & F.chlSSC > sig.detritus_max_chlSSC & ...
        F.chlSSC < sig.pro_eukrun_max_chlSSC & ~info.trace.wide_pulse & ~pile_ev;
    for k = unique(comp_ev(class == 7 & comp_ev > 0))'
        mk = comp_ev == k;
        if sum(class(mk) == 7) > sum(class(mk) == 1)
            tk = mk & class == 1 & box;
            class(tk) = 7; info.pro_eukrun.n_from_euk = info.pro_eukrun.n_from_euk + sum(tk);
        end
    end
end
% every class's rules, once more, for every event (classifier review step 1, Nov 2026):
% the steps after the main rules (Syn-check rejects, PE euks, the catch-all, the Euk-with-Syn
% PE floor, Pro in Euk runs, class 10) can give a class to events that skipped one of its
% checks. Events that do not meet their class's rules (class_rules) are unassigned;
% Euk with Syn below the Euk chl-size line count as the low-chl ones (flag 1)
[class, info] = apply_class_rules(class, info, F, sig);
% rule boundaries for plotting (plot_v2_rules); values as used in this file
R = struct();
R.detritus_chlSSC = sig.detritus_max_chlSSC;
R.chl_min = chl_min; R.pe_min = pe_min;
R.euk_min_size = syn_size - sig.euk_min_size_below_syn;
if exist('euk_cut', 'var'), R.euk_chlSSC_cut = euk_cut; end
if ~isempty(euk_line), R.euk_line = euk_line'; end
R.euksyn_max_chl_below_euk = sig.euksyn_max_chl_below_euk;
R.euk_synpe_PEchl = G.euk_synpe_lo; %Euks with PE above this PE:chl are not Euks
R.peeuk_min_size = syn_size + sig.peeuk_size_above_syn;
R.peeuk_PEchl_max = syn_PEchl - sig.peeuk_PEchl_below_syn;
R.peeuk_max_GL2GL3 = sig.peeuk_max_GL2GL3;
R.peeuk_min_GL2 = sig.peeuk_min_GL2;
R.crypto_dB = info.crypto_dB_cut; if isfield(info, 'crypto_dB_low'), R.crypto_dB_low = info.crypto_dB_low; end
R.crypto_min_PE_above_syn = sig.crypto_min_PE_above_syn;
if exist('sy', 'var') && sum(sy) >= sig.min_ref_n
    R.syn_BL2GL3 = median(F.BL2(sy) - F.GL3(sy));
    R.syn_BL2GL2 = median(F.BL2(sy) - F.GL2(sy));
    R.syn_GL2 = median(F.GL2(sy));
end
if exist('synpart_cut', 'var')
    R.synpart_cut = synpart_cut; R.syn_chl_trend = bt'; R.synpart_below_trend = sig.synpart_below_trend;
    R.synpart_PEchl = [syn_PEchl - sig.synpart_PEchl_tol, syn_PEchl + sig.synpart_PEchl_tol];
    R.synpart_BL3 = [syn_BL3 - sig.synpart_BL3_below, syn_BL3 + sig.synpart_BL3_above];
end
R.sat_frac = sig.sat_frac;
if isfield(info, 'rules'), R.syn_check = info.rules.syn_check; end
info.rules = R;
info.syn_ref = struct('PEchl', syn_PEchl, 'GL2GL3', syn_GL2GL3, 'BL3', syn_BL3, 'size', syn_size, 'GL2GL3_range', syn_range);
% Syn spectral subtype and flags of unassigned events (class_labels, classifier review
% step 2, Nov 2026): computed from the final classes, here and again in the preserved
% wrapper after it changes classes. label_ref holds what class_labels needs per event
% green-laser signal loss (step 27, see the top): blue parts that are Syn by the blue-laser
% features (size, chl and PE:chl under blue each within greenloss.syn_sd robust SDs of the
% file's other Syn) are Syn (class 2, Syn type 9: no green PE), whatever class they had;
% the rest keep theirs (flag 8 where the split-Syn merge left them unpaired)
% info.greenloss_frac_syn: their share of class 2 (Syn PE and type unknown for these)
if info.greenloss && sum(class == 2 & ~gl_cand) >= sig.min_ref_n
    G = sig.greenloss; s = class == 2 & ~gl_cand;
    Z = [F.size F.BL3 F.BL2 - F.BL3];
    zc = median(Z(s, :), 1); zs = max(1.4826 * mad(Z(s, :), 1, 1), G.min_sd);
    greenloss_syn = gl_cand & all(abs(Z - zc) <= G.syn_sd * zs, 2);
    class(greenloss_syn) = 2; nogreen(greenloss_syn) = false;
    info.n_syn_greenloss = sum(greenloss_syn); info.greenloss_frac_syn = sum(greenloss_syn) / sum(class == 2);
end
% PE in the no-PE pool (split.pe_pool_euk_unas, live; user call 13 Dec 2026): events with PE
% above the Euk AF line whose PE:chl fell below the split cut went to the density pool and
% stayed Euk by default; the PE euk rules (unchanged) did not take them. Not plain Euks:
% unassigned (AR104 21Oct2026(3) Sample(31): 121, half on the PE floor line; HRS2609 and
% AR92 dim PE particles too small for PE euk, 0.1-0.5% of Euk). This includes those the
% Euk-with-Syn PE floor returned to Euk (faint PE); held-out live 3,519 of 909,816 Euk, up to
% 13% in Syn-rich runs with few Euks (EN706 07Aug2023(9) Syn(3)); user call: keep unassigned
info.n_pe_pool_euk_unas = 0;
if split_on && isfield(sig.split, 'pe_pool_euk_unas') && sig.split.pe_pool_euk_unas && isfield(info.trace, 'pool')
    pq = class == 1 & has_pe & info.trace.pool(:);
    class(pq) = 0; info.n_pe_pool_euk_unas = sum(pq);
end
% high side-scatter nano-Euks, possible coccolithophores (class 12, sig.class12, live; user calls
% 17 Dec 2026): small no-PE cells with Euk FSC and chl (~4-6 um) but 10-30x their side
% scatter (HRS2303, AR77, AR66B, AR78, AR95, EN727 ...; IFCB nanoplankton_mix 5-8 um). Before
% large_euk, which would otherwise take them (SSC sizes 12-19 um) and use them as its
% reference. dS: each candidate's SSC/GL1 size above the class12.ref_prc percentile size of
% the file's no-PE Euks in its FSC x chl cell (cells class12.cell log10, coarse first). Gate
% (19 Dec 2026, user calls): 2-D group on chl vs size, where the blob separates (a dS histogram
% merged EN727 and AR77 blobs at dS ~0.8-1.0 into the Euk tail and missed ~40% of their files):
% blob peak of high-dS candidates, Euk mode, events in a strip along the axis between them must
% dip between the two; class 12 = the compact group beyond the dip (c12_group2d). Files without
% a group: sparse tier, at least sparse_min_n candidates with dS above sparse_dS and chl
% sparse_margin below the file's Euk chl-size curve (c12_sparse; info.class12.tier 2, own
% table columns Euk_high_SSC_sparse_*; floor ~0.2-0.5 /ml in winter/summer test segments).
% Classes 0 and 1, the part below the detritus cut
% included; FSC-saturated events are left out. Where BL3 saturates (Pro-setting runs, ceiling
% ~2.27 log on AR95, through the middle of the blob), chl is the merged chl from GL4
% (sig.chl_fill; user call 18 Dec 2026); saturated events without GL4 chl are left out.
% Their FSC x chl reference cell is looked up at chl no higher than the unsaturated Euks reach.
% Size: FSC-H culture calibration (volume_file), not SSC
info.class12 = struct('pass', false, 'n', 0, 'tier', 0, 'ratio', NaN, 'n_group', 0, 'n_peak', 0, 'median_dS', NaN, 'blob_size', NaN, 'blob_chl', NaN, 'euk_size', NaN, 'euk_chl', NaN, 'valley', NaN, 'n_sparse', 0, 'n_from_euk', 0, 'n_below_detritus', 0, 'n_cand', 0, 'n_gl4', 0, 'vol_ml', NaN, 'min_group', NaN);
if isfield(sig, 'class12') && sig.class12.on
    C12 = sig.class12; satB12 = satch('BL3'); satF12 = satch('FSC');
    chl12 = F.BL3; fill12 = chl_filled;
    ok12 = ~has_pe & (~satB12 | fill12) & ~info.trace.time_burst & ~info.trace.late_start & ~info.trace.start_transient & isfinite(F.FSC) & isfinite(F.size);
    ref12 = class == 1 & ok12 & ~satB12;
    if sum(ref12) >= C12.min_ref
        cand12 = ismember(class, [0 1]) & ok12 & ~satF12 & F.FSC > C12.fsc(1) & F.FSC < C12.fsc(2) & ...
            chl12 - F.size > C12.min_chlsize & chl12 > finfo.floor.BL3 + C12.chl_above_floor;
        key12 = chl12; key12(fill12) = min(chl12(fill12), max(F.BL3(ref12))); %reference cell at chl the unsaturated Euks reach
        dS12 = c12_excess(F.FSC, F.size, key12, ref12, cand12, C12);
        C12v = C12; vol12 = NaN; %group minimums scale with analysed volume (Pro runs 0.15 ml vs Euk runs 0.4 ml; same cells per ml), never above the vol_ref values (19 Dec 2026, user pick floor 6)
        if isfield(fcshdr, 'VOL') && isnumeric(fcshdr.VOL) && isscalar(fcshdr.VOL), vol12 = double(fcshdr.VOL) / 1e6; end
        if isfinite(vol12) && vol12 > 0
            f12 = min(1, vol12 / C12.vol_ref);
            C12v.min_group = max(C12.min_floor, round(C12.min_group * f12)); C12v.min_peak_n = max(C12.min_floor, round(C12.min_peak_n * f12));
        end
        [sel12, g12] = c12_group2d(F.size, chl12, dS12, cand12, class, ismember(class, [0 1]) & ok12 & isfinite(chl12) & F.size > 0.2, C12v);
        if ~g12.pass && C12.sparse_on
            [sel12, g12] = c12_sparse(F.size, chl12, dS12, cand12, class == 1 & ok12 & isfinite(chl12), C12, g12);
        end
        info.class12 = g12; info.class12.n_cand = sum(cand12); info.class12.n_gl4 = sum(sel12 & fill12);
        info.class12.n_from_euk = sum(sel12 & class == 1); info.class12.vol_ml = vol12; info.class12.min_group = C12v.min_group; info.class12.n_below_detritus = sum(sel12 & chl12 - F.size <= sig.detritus_max_chlSSC);
        class(sel12) = 12; info.trace.class12_dS = dS12;
        % step 45 (1 Jan 2027; user call: class 12 with a Syn-PE flag): class-12-type cells carrying Syn PE (class 5, or class 5 rejected by the
        % low-chl test) inside the selected group's region -> class 12, flagged (trace class12_synpe)
        info.class12.n_synpe = 0; info.trace.class12_synpe = false(n, 1);
        if g12.pass && isfield(C12, 'synpe') && C12.synpe
            lc_ = false(n, 1); if isfield(info.trace, 'euksyn_lowchl'), lc_ = info.trace.euksyn_lowchl(:) & class(:) == 0; end
            pc_ = (class(:) == 5 | lc_) & (~satB12 | fill12) & ~satF12 & isfinite(F.FSC) & isfinite(F.size) & F.FSC > C12.fsc(1) & F.FSC < C12.fsc(2) & ...
                ~info.trace.time_burst & ~info.trace.late_start & ~info.trace.start_transient;
            if isfield(C12, 'synpe_max_syn') && ~isempty(C12.synpe_max_syn) && isfinite(info.rule_ref.syn_GL2) %step 49c: Syn-spectrum PE of about 1-2 Syn, not crypto spectrum (Coccolithophore session)
                pc_ = pc_ & F.GL2 <= info.rule_ref.syn_GL2 + C12.synpe_max_syn & ~info.rule_ref.crypto_spec(:);
            end
            dSp_ = c12_excess(F.FSC, F.size, key12, ref12, pc_, C12);
            sp_ = false(n, 1);
            if g12.tier == 1 && isfield(g12, 'ax')
                u_ = g12.ax(3:4); a_ = (F.size - g12.ax(1)) * u_(1) + (chl12 - g12.ax(2)) * u_(2); p_ = -(F.size - g12.ax(1)) * u_(2) + (chl12 - g12.ax(2)) * u_(1);
                sp_ = pc_ & isfinite(dSp_) & chl12 < C12.ceil & a_ >= g12.valley & abs(p_) <= C12.strip_sel & dSp_ > C12.dS_sel;
            elseif g12.tier == 2
                sp_ = pc_ & isfinite(dSp_) & chl12 < C12.ceil & dSp_ > C12.sparse_dS; %sparse tier: its dS cut (chl margin not re-tested)
                if isfield(C12, 'synpe_sparse_curve') && C12.synpe_sparse_curve %step 49d: same Euk-curve margin as the sparse tier
                    Cs_ = C12; Cs_.sparse_min_n = 0; gs_ = struct('pass', false, 'tier', 0, 'n', 0, 'n_sparse', 0);
                    sp_ = c12_sparse(F.size, chl12, dSp_, sp_, class == 1 & ok12 & isfinite(chl12), Cs_, gs_);
                end
            end
            class(sp_) = 12; info.class12.n_synpe_gain = sum(sp_); info.trace.class12_dS(sp_) = dSp_(sp_);
            if isfield(C12, 'synpe_flag_min') && isfinite(info.rule_ref.syn_GL2), sp_ = sp_ & F.GL2 - info.rule_ref.syn_GL2 >= log10(C12.synpe_flag_min); end %flag from synpe_flag_min Syn equivalents of PE up (Coccolithophore session)
            info.trace.class12_synpe = sp_; info.class12.n_synpe = sum(sp_);
        end
    end
end
% large pigmented cells (sig.large_euk, live; user calls 16-17 Dec 2026): the Euk chl tests
% (Euk chl:size cut, Euk-with-Syn low-chl test against the straight Euk chl-size line, PE in the
% no-PE pool) are set by the many small Euks, but chl of large Euks levels off with size and
% BL3-H saturates (Pro-setting runs; AR104 regular runs at BL3 410 V from ~6 um), so cells
% above ~15 um were left unassigned (AR95: as many as were assigned; Pro runs and AR104 most
% of them). Unassigned events larger than the file's large Euks (size above the
% large_euk.ref_prc percentile of the Euks without PE, and above large_euk.min_size: ~10 um
% from Aug 2019, ~14 um before) are Euk-group cells when their chl is no more than
% large_euk.chl_below below those large Euks' median chl and their chl:size is above the
% detritus cut. Chl is the merged chl (GL4 where BL3 saturates, sig.chl_fill). Saturated events
% without GL4 chl (BL3 and GL4 both saturated, PE cells) pass (large_euk.sat_ok). Left out: time bursts, late starts, start transients, the
% trigger pile and Syn-like PE:chl (Syn, clumps, Syn on particles), except events far larger
% than any clump (synpe_size_above_syn above the Syn) with PE:chl at least
% synpe_PEchl_below_syn below the Syn's and no crypto spectrum: large cells carrying many Syn,
% class 5 (user call 17 Dec 2026). Class: crypto (4) where the PE-euk test found PE with a
% crypto spectrum; Euk with Syn (5) where it found PE without one and PE:chl is more than
% large_euk.pe_above above the large Euks'; else Euk (1). After the final rule check, as the
% green-loss Syn. Held-out live files (255): Euk group 15-20 um 0.42 -> ~0.88 x old classes
% (Euk runs), 0.18 -> ~0.76 (Pro runs); 97% of rescued old-class Euks kept at chl_below 0.4
info.large_euk = struct('n', 0, 'ref_size', NaN, 'ref_BL3', NaN, 'n_sat', 0, 'n_gl4', 0, 'n_bothsat', 0, 'n_synpe', 0);
if isfield(sig, 'large_euk') && sig.large_euk.on
    LE = sig.large_euk; er = class == 1 & ~has_pe;
    if sum(er) >= LE.min_n
        % chl: the merged chl (GL4 where BL3 saturates, sig.chl_fill). Saturated events without
        % GL4 chl (BL3 and GL4 both saturated, PE cells) keep the capped value, a lower bound
        satB = satch('BL3'); chl = F.BL3; bothsat = satB & ~chl_filled;
        s_ref = prctile(F.size(er), LE.ref_prc); top = er & F.size >= s_ref;
        b_ref = median(chl(top));
        if isfield(LE, 'min_size'), s_ref = max(s_ref, LE.min_size); end
        % Syn-like PE:chl: Syn, Syn clumps or Syn on particles, except far larger than any clump
        % (large_euk.synpe_size_above_syn) with more chl than their PE gives a Syn (PE:chl at least
        % large_euk.synpe_PEchl_below_syn below the Syn's) and no crypto spectrum: large cells
        % carrying many Syn, Euk with Syn (5) (AR95 19Oct2025 AltPro(22) Euk(9): 15-23 um, chl
        % 30-75 Syns, PE 11-17 Syns with GL2 saturated, Syn BL2:GL3; user call 17 Dec 2026)
        synpe = has_pe & F.PEchl > syn_PEchl - sig.syn_PEchl_tol;
        synpe_big = synpe & F.size > syn_size + LE.synpe_size_above_syn & F.PEchl < syn_PEchl - LE.synpe_PEchl_below_syn & ~(dB < dB_cut);
        cand = class == 0 & has_chl & ~pile_ev & ~info.trace.time_burst & ~info.trace.late_start & F.size > s_ref & ...
            (~synpe | synpe_big);
        okchl = chl >= b_ref - LE.chl_below & chl - F.size > sig.detritus_max_chlSSC;
        le = cand & (okchl | (bothsat & LE.sat_ok));
        p_ref = median(F.PEchl(top)); nc = ones(n, 1); nc(pe_euk & crypto_spec) = 4; pa = -Inf; if isfield(LE, 'pe_above'), pa = LE.pe_above; end; nc(pe_euk & ~crypto_spec & F.PEchl > p_ref + pa) = 5; nc(synpe_big) = 5;
        class(le) = nc(le);
        info.large_euk.n = sum(le); info.large_euk.ref_size = s_ref; info.large_euk.ref_BL3 = b_ref;
        info.large_euk.n_sat = sum(le & satB); info.large_euk.n_gl4 = sum(le & satB & ~bothsat); info.large_euk.n_bothsat = sum(le & bothsat); info.large_euk.n_synpe = sum(le & synpe_big);
        info.trace.large_euk = le; info.trace.large_euk_chl = chl; info.trace.large_euk_dref = chl - b_ref; info.trace.large_euk_bothsat = bothsat; %(trace: rescued, chl used, chl relative to the large Euks, both saturated)
    end
end
if isfield(info.trace, 'crypto_pe_rel_syn'), class(info.trace.crypto_pe_rel_syn & (class == 1 | class == 5)) = 0; end %step 34 PE-requirement events stay unassigned (no later Euk / Euk-with-Syn rescue; class 12 stands)
% very-low-PE Euks (class 13, step 35, live only; user call 26 Dec 2026): a compact cluster of
% Euk-sized cells with Euk-like chl:SSC (pigmented, not detritus), a Syn/Euk PE spectrum and
% PE about 1-1.5 log below Syn, separated in PE by a valley from the low-chl particles at the
% same size and chl (AR28B 10Apr2018C Sample(183): 184 events at size 0.2-0.6, chl 1.6-2.4,
% PE ~-1). Low chl for size (cz below the Euk chl:size line) seeds the cluster; its dense core
% sets an ellipse in size and chl (md SD, longest half-axis <= max_axis: junk streaks and
% broad bands are longer); events in the ellipse above the PE valley are class 13 (from the
% classes in 'from'; Syn, high-PE crypto, Pro and class 12 stay)
info.class13 = struct('fired', false, 'why', "off", 'n', 0);
if isfield(sig, 'class13') && sig.class13.on
    ok13 = ~info.trace.time_burst & ~info.trace.late_start & ~info.trace.start_transient;
    [lab13, D13] = vlpe_detect(F, class, info.rule_ref.pe_big, satG2, ok13, sig.class13);
    lab13 = lab13 & ismember(class, sig.class13.from);
    class(lab13) = 13; D13.n = sum(lab13); info.class13 = D13; info.trace.class13 = lab13;
end
class(info.trace.time_burst) = 0; %time-burst events: unassigned, whatever a later rule made them
class(info.trace.late_start | info.trace.start_transient) = 0; %late-start events (before the sample arrived): unassigned
% unassigned events with the class-6 spectrum join an accepted class-6 cluster
% (peeuk_cluster.claim_unassigned, preserved runs, Dec 2026): GL2:GL3 above the run's Syn
% 99th percentile, PE:chl within claim_dPEchl of the cluster, GL2 unsaturated, and size and
% chl no smaller than the cluster's 1st percentile less claim_dsize / claim_dchl. Exempt
% from the chl:size detritus cut: preserved Euks with raised PE trail below it. EN608
% 01Feb2018(2) C030N09 PE: 77 hand-crypto events with the cluster's spectrum (user call:
% class 6, 13 Dec 2026) were unassigned
info.n_class6_claim = 0;
if isfield(sig.peeuk_cluster, 'claim_unassigned') && sig.peeuk_cluster.claim_unassigned && isfield(info.peeuk_cluster, 'accepted') && info.peeuk_cluster.accepted
    cl = sig.peeuk_cluster; c6 = class == cl.class; sr = class == 2 & ~satG2 & isfinite(F.GL2GL3);
    if sum(c6) >= cl.min_n && sum(sr) >= sig.min_ref_n
        g99 = max(prctile(F.GL2GL3(sr), 99), median(F.GL2GL3(sr)) + sig.euksyn_pe_shift_min_dG);
        % ... or inside the accepted cluster's own GL2:GL3 window (claim_window, step 36, Dec 2026): the Syn
        % 99th percentile can sit above the cluster (EN608 01Feb2018(2) C030N05 PE: none claimed; 26 events
        % of the cluster's upper PE:chl edge reached class 6 only through catch-all Euk neighbours that
        % were misnamed cryptos, and were lost when those became crypto)
        gok = F.GL2GL3 > g99;
        if isfield(cl, 'claim_window') && cl.claim_window
            pc = info.peeuk_cluster;
            gok = gok | (abs(F.GL2GL3 - pc.GL2GL3) < cl.win_sd * pc.sd_GL2GL3 & F.GL2GL3 >= median(F.GL2GL3(sr)) + cl.min_dGL2GL3_syn);
        end
        pok = true(n, 1); if isfield(cl, 'claim_pe_sym') && cl.claim_pe_sym, pok = F.PEchl < info.peeuk_cluster.PEchl + cl.claim_dPEchl; end %step 46 (1 Jan 2027): claims within claim_dPEchl of the cluster on both sides (AT46 C17N02)
        cw = class == 0 & ~satG2 & gok & F.PEchl > info.peeuk_cluster.PEchl - cl.claim_dPEchl & pok & ...
            F.size >= prctile(F.size(c6), 1) - cl.claim_dsize & F.BL3 >= prctile(F.BL3(c6), 1) - cl.claim_dchl;
        class(cw) = cl.class; info.n_class6_claim = sum(cw);
    end
end
% step 50 (1 Jan 2027): crypto groups with a Euk spectrum (sig.crypto_euk_spec, preserved): a crypto
% group (class 3 or 4, at least min_n unsaturated events) whose median GL2:GL3 is at or above the
% run's Euk median (+ margin) and whose median PE:chl is less than max_dPEchl above the Euks is not
% crypto: it has the class-6 signature (Euk spectrum, PE raised less than cryptos). SR1812 C025N13 and
% C041N12 (user: "crypto should be euk"), EN617 cast 12 14-29 m class 6 (GL2:GL3 +0.05 to +0.15, cryptos
% -0.43 to -0.69). The PE:chl limit keeps Pro-setting runs' cryptos (Euk PE at noise, Euk GL2:GL3
% meaningless; those cryptos sit 2+ log above the Euks). A smaller sibling group (under min_n) goes with
% a rejected group. User picks 1 Jan 2027: margin 0, max_dPEchl 1.2, rejected groups to class 6.
info.crypto_euk_spec = struct('tested', false, 'n', 0);
if isfield(sig, 'crypto_euk_spec') && sig.crypto_euk_spec.on
    ce = sig.crypto_euk_spec; eu_ = class == 1 & ~satG2 & isfinite(F.GL2GL3) & isfinite(F.PEchl);
    if sum(eu_) >= sig.min_ref_n
        gE = median(F.GL2GL3(eu_)); pE = median(F.PEchl(eu_)); info.crypto_euk_spec.tested = true;
        grp = {class == 3 & ~satG2 & isfinite(F.GL2GL3), class == 4 & ~satG2 & isfinite(F.GL2GL3)}; rej = [false false]; big = [false false];
        for q_ = 1:2
            big(q_) = sum(grp{q_}) >= ce.min_n;
            if big(q_), rej(q_) = median(F.GL2GL3(grp{q_})) >= gE + ce.margin && median(F.PEchl(grp{q_})) - pE < ce.max_dPEchl; end
        end
        if ~any(big)
            g_ = grp{1} | grp{2};
            if sum(g_) >= ce.min_n && median(F.GL2GL3(g_)) >= gE + ce.margin && median(F.PEchl(g_)) - pE < ce.max_dPEchl, rej = [true true]; end
        elseif any(rej)
            rej(~big) = true;
        end
        mv_ = ((rej(1) & class == 3) | (rej(2) & class == 4)) & ~satG2; %GL2-saturated events keep their crypto class
        class(mv_) = ce.to_class; info.crypto_euk_spec.n = sum(mv_); info.crypto_euk_spec.rej = rej;
    end
end
L = struct();
L.noblue = noblue; L.nogreen = nogreen; L.mergedg = mergedg; L.greenloss_syn = greenloss_syn;
L.euk_below_gap = euk_below_gap; L.pile_cut = pile_cut; L.pro_eukrun_pile = pro_eukrun_pile; L.euk_chl_low = euk_chl_low;
L.prolike = false(n, 1);
if ~pro_measured
    if isfield(edge, 'BL3'), at_chl = F.BL3 >= edge.BL3; else, at_chl = F.BL3 > sig.chl_min; end
    L.prolike = ~has_pe & at_chl & F.size <= syn_size & F.SSC > finfo.floor.SSC + 0.1;
end
% the type uses BL2 and GL2 only, so only those must be on scale (GL3 near its floor,
% common for dim summer Syn, does not matter here)
L.usable = ~satch('BL2') & ~satch('GL2') & ...
    F.BL2 > finfo.floor.BL2 + sig.syn_type_min_above_floor & F.GL2 > finfo.floor.GL2 + sig.syn_type_min_above_floor;
L.usable(greenloss_syn) = false;  % no green PE: Syn type 9, left out of the type fit
L.ex = F.BL2 - F.GL2;
% type-A edge by brightness b (the dimmer of BL2 and GL2 above its floor)
L.shortfall = max(0, sig.syn_typeA_min_above_floor - min(F.BL2 - finfo.floor.BL2, F.GL2 - finfo.floor.GL2));
L.bmx = (F.BL2 - finfo.floor.BL2 + F.GL2 - finfo.floor.GL2) / 2;
L.GL2 = F.GL2; L.GL2GL3 = F.GL2GL3;
L.bl2_590 = isfield(sig, 'crypto_abs') && crypto_bl2_590(fcshdr, sig.crypto_abs); %BL2 590/40 period: typing settings in 590 units (class_labels, sig.syn_type_590)
% long-pulse Euks (flag 10, sig.long_pulse, live; user OK 19 Dec 2026): SSC log10(A/H) of events with
% unsaturated chl at the GL4 position above long_pulse.min_chl_H; class_labels compares them with the
% file's Euk median once the classes are final. Not in green-loss files (no green-laser chl)
L.lp_ssc_ah = []; L.lp_ok = [];
if isfield(sig, 'long_pulse') && sig.long_pulse.on && ~info.greenloss && isfield(finfo.col, 'GL4') && finfo.col.GL4 > 0 && all(ismember({'SSC-A' 'SSC-H'}, pn))
    sa = fcsdat(:, find(strcmp(pn, 'SSC-A'), 1)); sh = fcsdat(:, find(strcmp(pn, 'SSC-H'), 1));
    L.lp_ssc_ah = log10(max(sa, 1) ./ max(sh, 1));
    L.lp_ok = fcsdat(:, finfo.col.GL4) > sig.long_pulse.min_chl_H & ~sat_col(fcsdat, finfo.col.GL4, sig.sat_frac) & ~pdrop;
end
info.label_ref = L;
class(info.trace.bead_ev) = 0; %bead events: unassigned (sig.bead_ev)
[class, info] = class_labels(class, info, sig);
info.flag_names = {'Syn-pigment particle, low chl (degraded Syn/Euk, grazer, detritus)' 'below Euk chl gap' ...
    'trigger-noise pile at the chl edge (capped files)' 'Pro-like (no PE, no larger than Syn) in a file without Pro settings: Pro lower bound' ...
    'Euk chl:size cut (low chl for its size)' 'green part of a split Syn, merged into the preceding blue part: not counted' ...
    'unpaired green part of a split Syn (Syn-like PE under green, no SSC/chl pulse): separate Syn count' ...
    'unpaired blue part of a split Syn (no green-laser PE): not counted' 'unpaired green part, not Syn-like: not counted'};
[F, info] = chl_fill_pe(F, info, class, fcsdat, finfo, sig, satch);
info.features = F;
% run-level gate for step 44 (sybr_comp.crypto_gate, Jan 2027): rerun with crypto_type on where this
% run's cryptos (classes 3/4, at least crypto_gate_min_n) have a median SYBR correction of BL2 of at
% least crypto_gate log: stain present from the run's start, which the within-run drift flag misses
% (EN649 C02N03 CHL drift 0.14, crypto correction 0.33; hold-out median 0.03). 249 preserved hold-out
% runs: on everywhere, hand crypto agreement 5,478 -> 5,595 but other crypto calls 3,431 -> 3,898
% (intermediate-PE Euks with small BL2 over-corrected: EN655 C07N13, SG2105, EN617 C35N02); gated at
% 0.25, 2 runs (EN649 C02N03, AR43 C04N22): 5,585 and 3,442
info.sybr_crypto_gate = struct('value', NaN, 'n', 0, 'applied', false);
if info.sybr_comp && isfield(sig.sybr_comp, 'crypto_gate') && isfinite(sig.sybr_comp.crypto_gate) && ...
        ~(isfield(sig.sybr_comp, 'crypto_type') && sig.sybr_comp.crypto_type)
    k_ = class(:) == 3 | class(:) == 4; v_ = NaN;
    if sum(k_) >= sig.sybr_comp.crypto_gate_min_n, v_ = median(F.BL2(k_) - F.BL2c(k_)); end
    if v_ >= sig.sybr_comp.crypto_gate
        c_ = cfg; c_.sig.sybr_comp.crypto_type = true;
        [class, info] = assign_class_v2(fcsdat, fcshdr, ref, c_, pro_measured);
        info.sybr_crypto_gate.applied = true;
    end
    info.sybr_crypto_gate.value = v_; info.sybr_crypto_gate.n = sum(k_);
end
end

function chlT = chl_for_tests(F, info, cand, fcsdat, finfo, sig)
% step 47 (1 Jan 2027): chl for the class-5 chl tests. BL3-saturated candidates (cand) get the
% class-5 fill of chl_fill_pe ahead of the tests (offset from the candidates' own unsaturated
% events near the ceiling); where it cannot be fitted they are exempt (chl +Inf: capped chl is
% a lower bound). Off (euk_local_ref.fill_ahead false): F.BL3 unchanged
chlT = F.BL3;
if ~isfield(sig, 'euk_local_ref') || ~isfield(sig.euk_local_ref, 'fill_ahead') || ~sig.euk_local_ref.fill_ahead, return, end
if ~any(cand) || ~isfield(finfo.col, 'BL3') || finfo.col.BL3 == 0, return, end
sH = sat_col(fcsdat, finfo.col.BL3, sig.sat_frac); sB = sH;
if isfield(sig, 'chl_fill') && isfield(sig.chl_fill, 'soft_frac'), sB = sH | sat_col(fcsdat, finfo.col.BL3, sig.chl_fill.soft_frac); end
sc = cand(:) & sB(:); if ~any(sc), return, end
fl = false(size(sc));
if isfield(info, 'chl_fill') && isfield(info.chl_fill, 'fit')
    cls = zeros(numel(cand), 1); cls(cand) = 5;
    [Ft, I2] = chl_fill_pe(F, info, cls, fcsdat, finfo, sig, @(ch) sat_col(fcsdat, finfo.col.(ch), sig.sat_frac));
    fl = I2.trace.chl_filled_pe(:); chlT(fl) = Ft.BL3(fl);
end
chlT(sc & ~fl) = Inf;
end

function [F, info] = chl_fill_pe(F, info, class, fcsdat, finfo, sig, satch)
% chl for saturated BL3 in PE cells (sig.chl_fill.pe_on, 19 Dec 2026; user call), after the
% classes are final: it changes chl only, never a class. The early fill (sig.chl_fill) covers the
% no-PE branch only, because PE raises GL4 by energy transfer to chl (about 0.8 log). Here each
% class has its own fit, through its unsaturated events within pe_window of the BL3 ceiling
% (at least min_n):
%  crypto (class 4): BL3 on GL4 and BL2 (blue-excited PE, on scale where GL2 saturates; robust
%    multiple regression, fitted-measured correlation at least min_r); BL2-saturated cryptos
%    take the line below
%  Euk with Syn (class 5) and BL2-saturated cryptos: the file's no-PE line (sig.chl_fill fit)
%    shifted by the class's median offset from it
% Never below the capped BL3. AR95 test (78 files, ceiling lowered 0.5 / 1.0 log): crypto error
% median -0.015 / -0.022, 90% within 0.07 / 0.12 log; class 5 shifted line -0.04 / -0.05,
% 0.15 / 0.17 (the no-PE fill: +0.03, 0.13 / 0.14). One line for both classes put class 5 chl
% 0.24-0.42 log low; GL2 in place of BL2 is saturated in 95% of saturated cryptos
n = numel(class);
info.chl_fill.n_pe = 0; info.trace.chl_filled_pe = false(n, 1);
if ~isfield(sig, 'chl_fill') || ~sig.chl_fill.on || ~isfield(sig.chl_fill, 'pe_on') || ~sig.chl_fill.pe_on, return, end
if ~isfield(finfo.col, 'GL4') || finfo.col.GL4 == 0 || finfo.col.BL3 == 0, return, end
CF = sig.chl_fill;
sH = sat_col(fcsdat, finfo.col.BL3, sig.sat_frac);
sB = sH; if isfield(CF, 'soft_frac'), sB = sH | sat_col(fcsdat, finfo.col.BL3, CF.soft_frac); end %soft clipping, as the early fill
if ~any(sB(:) & (class(:) == 4 | class(:) == 5)), return, end
sG4 = sat_col(fcsdat, finfo.col.GL4, sig.sat_frac); sBL2 = satch('BL2');
c0 = min(F.BL3_raw(sB)); if any(sH), c0 = min(F.BL3_raw(sH)); end
base = ~sB & ~sG4 & isfinite(F.GL4) & F.GL4 > finfo.floor.GL4 + 1 & F.BL3_raw > c0 - CF.pe_window;
nf = info.chl_fill.fit; filled = false(n, 1);
ws = warning('off', 'stats:statrobustfit:IterationLimit');
for cl = [4 5]
    s = sB & ~sG4 & isfinite(F.GL4) & class(:) == cl;
    if ~any(s), continue, end
    ref = base & class(:) == cl; pred = nan(n, 1);
    if cl == 4
        r2 = ref & ~sBL2 & isfinite(F.BL2); s2 = s & ~sBL2 & isfinite(F.BL2);
        if sum(r2) >= CF.min_n && any(s2)
            b = robustfit(double([F.GL4(r2) F.BL2(r2)]), double(F.BL3_raw(r2)));
            if b(2) > 0 && corr(b(1) + b(2) * F.GL4(r2) + b(3) * F.BL2(r2), F.BL3_raw(r2)) >= CF.min_r
                pred(s2) = b(1) + b(2) * F.GL4(s2) + b(3) * F.BL2(s2);
            end
        end
    end
    s3 = s & isnan(pred);
    if any(s3) && all(isfinite(nf(1:2))) && sum(ref) >= CF.min_n && corr(F.GL4(ref), F.BL3_raw(ref)) >= CF.min_r
        rt = ref & F.BL3_raw > c0 - 1; if sum(rt) < CF.min_n, rt = ref; end %offset near the top, where the no-PE line is fitted (top_window)
        off = median(F.BL3_raw(rt) - (nf(1) + nf(2) * F.GL4(rt)));
        pred(s3) = nf(1) + nf(2) * F.GL4(s3) + off;
    end
    f = s & isfinite(pred);
    F.BL3(f) = max(F.BL3_raw(f), pred(f)); f = f & (sH | F.BL3 > F.BL3_raw); filled = filled | f;
end
warning(ws);
F.PEchl(filled) = F.GL2(filled) - F.BL3(filled);
F.chlSSC(filled) = F.BL3(filled) - F.size(filled);
info.chl_fill.n_pe = sum(filled); info.trace.chl_filled_pe = filled;
end

function key = gmm_cache_key(Xfit, st, K, nfit)
% SHA-256 of everything the main mixture fit depends on: the fit sample (its values
% and size), the generator state it starts from, the K range, the fit settings
% (regularization, replicates, iterations: keep in step with the fitgmdist call)
% and the MATLAB release. A new setting in that call must be added here
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(double(size(Xfit)), 'int8'));
md.update(typecast(double(Xfit(:)), 'int8'));
md.update(int8(st.Type));
md.update(typecast(double(st.Seed), 'int8'));
md.update(typecast(double(st.State(:)), 'int8'));
md.update(typecast(double([K(:); nfit; 1e-3; 2; 500]), 'int8'));
md.update(int8(version)); %ASCII
h = typecast(md.digest(), 'uint8');
key = lower(reshape(dec2hex(h, 2)', 1, []));
end

function G = subset_ref(G, m)
% class_rules references for the events in mask m (per-event fields subset; numbers kept)
f = {'valid' 'has_chl' 'has_pe' 'pile_ev' 'at_edge' 'gl3ok' 'below_trend' 'synpart_ok' 'euk_prolike' 'euk_below_gap' ...
    'pe_euk' 'crypto_spec' 'pe_syn_rej' 'okB' 'dBc' 'pro_wide_pulse' 'pe_est' 'satG2' 'pe_big'};
for k = 1:numel(f), G.(f{k}) = G.(f{k})(m); end
if isfield(G, 'chl_test'), G.chl_test = G.chl_test(m); end %step 47
end

function [sel, g] = c12_group2d(sz, chl, dS, cand, class, sok, C)
% class 12 2-D group rule (19 Dec 2026): blob peak = densest 0.1 x 0.1 (3x3 smoothed)
% spot of candidates with dS > C.dS_cand and size > C.min_size on chl vs size; Euk mode = densest
% spot of class-1 candidates with dS < C.euk_dS. Events (sok, chl below C.ceil) within C.strip of
% the Euk-mode -> blob axis are projected on it; the smoothed histogram must dip to at most
% C.max_ratio of the blob's peak. Class 12: candidates beyond the dip, within C.strip_sel of the
% axis, dS > C.dS_sel; at least C.min_group of them, C.min_peak_n within C.r_peak of the blob
% peak, median dS at least C.min_median_dS
sel = false(size(sz));
g = struct('pass', false, 'n', 0, 'tier', 0, 'ratio', NaN, 'n_group', 0, 'n_peak', 0, 'median_dS', NaN, ...
    'blob_size', NaN, 'blob_chl', NaN, 'euk_size', NaN, 'euk_chl', NaN, 'valley', NaN, 'n_sparse', 0);
pool = cand & isfinite(dS) & chl < C.ceil;
bc = pool & dS > C.dS_cand & sz > C.min_size;
if sum(bc) < C.min_cand, return, end
bw = 0.1; xe = 0:bw:2.6; ye = 0:bw:3.2; k = ones(3) / 9;
H = conv2(histcounts2(sz(bc), chl(bc), xe, ye), k, 'same'); [~, im] = max(H(:)); [ix, iy] = ind2sub(size(H), im);
bx = xe(ix) + bw / 2; by = ye(iy) + bw / 2;
m = bc & abs(sz - bx) < 0.2 & abs(chl - by) < 0.2; if sum(m) >= 3, bx = median(sz(m)); by = median(chl(m)); end
eu = pool & class == 1 & dS < C.euk_dS;
if isfield(C, 'mode_small_side') && C.mode_small_side, eu = eu & sz < bx - 0.2 & hypot(sz - bx, chl - by) >= C.min_axis; end %step 49b (Coccolithophore session pick; AR43 11Mar2020a S99): Euk mode on the small side of the blob
if sum(eu) < 20, return, end
G = conv2(histcounts2(sz(eu), chl(eu), xe, ye), k, 'same'); [~, im] = max(G(:)); [ix, iy] = ind2sub(size(G), im);
ex = xe(ix) + bw / 2; ey = ye(iy) + bw / 2;
g.blob_size = bx; g.blob_chl = by; g.euk_size = ex; g.euk_chl = ey;
d = [bx - ex, by - ey]; L = norm(d);
if L < C.min_axis, return, end
u = d / L; a = (sz - ex) * u(1) + (chl - ey) * u(2); p = -(sz - ex) * u(2) + (chl - ey) * u(1);
inS = sok & chl < C.ceil & abs(p) <= C.strip;
ae = -0.3:0.05:L + 0.6; h = histcounts(a(inS), ae); h = conv(h, [1 2 1] / 4, 'same'); ac = ae(1:end-1) + 0.025;
jb = find(abs(ac - L) <= 0.15); [hb, q] = max(h(jb)); jb = jb(q);
je = find(ac < L - 0.25); if isempty(je), return, end
[~, q] = max(h(je)); je = je(q);
if jb <= je + 1, return, end
[hv, q] = min(h(je:jb)); g.valley = ac(je + q - 1); g.ratio = hv / max(hb, eps);
s = pool & a >= g.valley & abs(p) <= C.strip_sel & dS > C.dS_sel;
g.n_group = sum(s); g.n_peak = sum(s & hypot(sz - bx, chl - by) <= C.r_peak);
if g.n_group > 0, g.median_dS = median(dS(s)); end
if g.ratio <= C.max_ratio && g.n_group >= C.min_group && g.n_peak >= C.min_peak_n && g.median_dS >= C.min_median_dS
    sel = s; g.pass = true; g.tier = 1; g.n = sum(sel); g.ax = [ex ey u]; %step 45: axis for the Syn-PE pass
end
end

function [sel, g] = c12_sparse(sz, chl, dS, cand, eref, C, g)
% class 12 sparse tier (19 Dec 2026; user idea and call): in a file without a 2-D
% group, candidates with dS > C.sparse_dS and chl at least C.sparse_margin below the file's Euk
% chl-size curve (median chl of eref in 0.1 size bins with at least C.sparse_min_ref, extended
% beyond them with the robust straight-line slope); at least C.sparse_min_n of them
sel = false(size(sz));
ed = -1:0.1:3; ce = ed(1:end-1) + 0.05; nbin = numel(ce);
b = discretize(sz(eref), ed); v = ~isnan(b); ch = chl(eref);
nb = accumarray(b(v), 1, [nbin 1]); md = accumarray(b(v), ch(v), [nbin 1], @median, NaN);
ok = nb >= C.sparse_min_ref & isfinite(md);
if sum(ok) < 2, return, end
x = ce(ok); x = x(:); y = md(ok);
b1 = 1; if sum(eref) >= 50, w = warning('off', 'all'); bb = robustfit(sz(eref), chl(eref)); warning(w); b1 = bb(2); end
c = cand & isfinite(dS) & dS > C.sparse_dS & chl < C.ceil; ci = find(c);
if isempty(ci), return, end
q = sz(ci); cv = interp1(x, y, min(max(q, x(1)), x(end))); lo = q < x(1); hi = q > x(end);
cv(lo) = y(1) + b1 * (q(lo) - x(1)); cv(hi) = y(end) + b1 * (q(hi) - x(end));
si = ci(chl(ci) - cv <= -C.sparse_margin); g.n_sparse = numel(si);
if numel(si) >= C.sparse_min_n, sel(si) = true; g.pass = true; g.tier = 2; g.n = numel(si); end
end

function dS = c12_excess(fsc, sz, chl, ref, cand, C)
% class 12: size above the C.ref_prc percentile size of the reference events in the same
% FSC x chl cell; coarse cells (C.cell(1)) first, then fine cells (C.cell(2)) where they hold at
% least C.cell_min_n reference events
dS = nan(size(sz));
for cs = C.cell
    key = floor(fsc / cs) * 1e4 + floor(chl / cs);
    [u, ~, j] = unique(key(ref)); nr = accumarray(j, 1); q = accumarray(j, sz(ref), [], @(v) prctile(v, C.ref_prc));
    [tf, loc] = ismember(key, u); ok = cand & tf; ok(ok) = nr(loc(ok)) >= C.cell_min_n;
    dS(ok) = sz(ok) - q(loc(ok));
end
end

function [chl, fit, filled, how] = gl4_chl(F, isref, satB, satG4, floorGL4, chl_min, min_n, min_r, fillok, hardB, CF)
% chl for saturated BL3 from GL4 (680/40 under the green laser; sig.chl_fill): BL3 on GL4 by a
% robust reduced-major-axis line through the reference events (isref) with neither saturated, if
% there are at least min_n and their correlation is at least min_r; never below the capped BL3.
% filled: the events given GL4 chl (BL3 saturated or soft-clipped, GL4 not, and fillok): every
% hard-saturated one (hardB), soft-clipped ones only where GL4 chl is above the measured BL3.
% Top window (CF.top_window, 19 Dec 2026; user call): BL3 on GL4 is not one straight line in every
% file (AR104: flatter over the top ~1 log, steeper below; some files mix groups with different
% ratios), and the whole-range line ran high at the ceiling. The line used is an OLS fit (BL3 on GL4)
% through the reference events whose whole-range prediction is top_window to top_gap log below
% the clipping level (chosen by GL4, so not selected on BL3), if there are at least top_min_n and
% its slope is top_slope(1)-top_slope(2) times the whole-range slope; else the whole-range slope
% through the window's median (at least min_n), else the whole-range line. Pseudo-ceiling test
% (AR95 72 files, AR104 40; ceiling lowered 0.5 log): median error -0.01 log on both cruises, no
% file beyond 0.1 (whole-range line +0.02 AR95, +0.13 AR104 with 32 of 40 files beyond 0.1);
% lowered 1.0 log: +0.01 / +0.06 (whole-range +0.02 / +0.06)
% how: 0 none, 1 whole-range line, 2 window slope through window median, 3 window OLS
chl = F.BL3; fit = [NaN NaN NaN]; filled = false(size(chl)); how = 0;
ef = isref & ~satB & ~satG4 & isfinite(F.GL4) & F.GL4 > floorGL4 + 1 & F.BL3 > chl_min + 0.5;
if sum(ef) < min_n, return, end
r_ = corr(F.GL4(ef), F.BL3(ef));
if r_ < min_r, return, end
sl = mad(F.BL3(ef), 1) / mad(F.GL4(ef), 1); ic = median(F.BL3(ef)) - sl * median(F.GL4(ef)); how = 1;
if nargin >= 11 && isfield(CF, 'top_window') && any(satB)
    cs = min(F.BL3(satB)); pa = ic + sl * F.GL4;
    w = ef & pa > cs - CF.top_window & pa < cs - CF.top_gap;
    if sum(w) >= CF.top_min_n
        q = polyfit(F.GL4(w), F.BL3(w), 1);
        if q(1) >= CF.top_slope(1) * sl && q(1) <= CF.top_slope(2) * sl, sl = q(1); ic = q(2); how = 3; end
    end
    if how == 1 && sum(w) >= min_n, ic = median(F.BL3(w) - sl * F.GL4(w)); how = 2; end
end
fit = [ic sl r_];
filled = satB & ~satG4 & isfinite(F.GL4) & fillok;
chl(filled) = max(F.BL3(filled), ic + sl * F.GL4(filled));
if nargin >= 10, filled = filled & (hardB | chl > F.BL3); end
end

function s = sat_col(fcsdat, j, frac)
% events at or near the file's maximum in column j (none when the channel is not in the file)
if j == 0, s = false(size(fcsdat, 1), 1); return, end
x = fcsdat(:, j);
s = x >= frac * max(x);
end

function r = syn_ratio_range(mu, syn_GL2GL3, sig)
% [low high] GL2:GL3 of this file's Syn components: means of components named Syn
% with a Syn-type spectrum, mean GL3 clear of its floor, and at least
% sig.syn_comp_min_weight of the fitted events; the Syn median when there are none
use = mu.label == 2 & mu.gl3ok & mu.GL2GL3 > sig.syn_min_GL2GL3 & mu.weight >= sig.syn_comp_min_weight;
if any(use)
    r = [min(mu.GL2GL3(use)) max(mu.GL2GL3(use))];
elseif ~isnan(syn_GL2GL3)
    r = [syn_GL2GL3 syn_GL2GL3];
else
    r = [sig.syn_min_GL2GL3 sig.syn_min_GL2GL3];
end
end

function mu = name_components(g, finfo, sig, pe_min, pro_measured, sdB)
% sdB - chl (BL3) spread of each component for the Pro compactness test
% name mixture components from their means using pigment signatures
mu = array2table(g.mu, 'VariableNames', {'SSC' 'BL3' 'PEchl' 'GL2GL3'});
mu.GL2 = mu.PEchl + mu.BL3;
mu.chlSSC = mu.BL3 - mu.SSC;
mu.label = zeros(height(mu), 1);
mu.gl3ok = false(height(mu), 1);
% reference Syn PE:chl for syn_comp_nonpe: weighted mean of Syn-spectrum components above the
% detritus cut (dev Dec 2026)
syn_ref = NaN;
if isfield(sig, 'syn_comp_nonpe') || isfield(sig, 'syn_comp_low')
    fl3 = finfo.floor.GL3 + sig.comp_ratio_min_above_floor;
    r_ = mu.PEchl > sig.pe_min_PEchl & mu.GL2 > pe_min & (mu.GL2GL3 > sig.syn_min_GL2GL3 | mu.GL2 - mu.GL2GL3 <= fl3) & mu.chlSSC >= sig.detritus_max_chlSSC;
    if any(r_), w_ = g.ComponentProportion(:); syn_ref = sum(w_(r_) .* mu.PEchl(r_)) / sum(w_(r_)); end
end
mu.syn_ref_PEchl = repmat(syn_ref, height(mu), 1);
for c = 1:height(mu)
    m = mu(c, :);
    comp_pe = m.PEchl > sig.pe_min_PEchl && m.GL2 > pe_min;
    % GL2:GL3 says nothing when GL3 is near its floor (dim Syn), so call those Syn;
    % PE euks among them are still picked out event by event below
    comp_gl3ok = m.GL2 - m.GL2GL3 > finfo.floor.GL3 + sig.ratio_min_above_floor;
    % component means average out GL3 noise, so a looser margin serves the Syn spectrum range
    mu.gl3ok(c) = m.GL2 - m.GL2GL3 > finfo.floor.GL3 + sig.comp_ratio_min_above_floor;
    % Pro candidates have their own detritus cut (detritus_max_chlSSC_pro: preserved Pro sit
    % at chl:size 0.27-1.32, below the preserved cut of 0.6; HB1907 C19N08 pro_hi lost every
    % Pro component when the 0.6 cut applied here, classifier review step 3)
    pro_cand = pro_measured && ~comp_pe && m.BL3 < sig.pro_max_BL3 && sdB(c) <= sig.pro_max_sd_BL3;
    % ... and Syn-spectrum components theirs (syn_comp_min_chlSSC, Dec 2026): hand Syn in
    % preserved PE runs reach chl:size 0.26, and a fit that slices the Syn cluster along
    % chl:size puts components at 0.43-0.55 (EN668 C002N17 PE: 8,850 hand Syn unassigned).
    % Low-chl particle components sit at chl:size -1.0 to +0.1
    syn_cand = comp_pe && (m.GL2GL3 > sig.syn_min_GL2GL3 || ~comp_gl3ok) && isfield(sig, 'syn_comp_min_chlSSC') && ...
        m.chlSSC >= min(sig.detritus_max_chlSSC, sig.syn_comp_min_chlSSC);
    % ... and (syn_comp_rule, dev Dec 2026, survey of 2,559 PE-side components in 339 preserved
    % runs): below the detritus cut only in runs where Pro is never assigned (PE runs: 10 of 25
    % such components mostly hand Syn, 60,728 events; CHL and Pro runs: 1 of 72), at Syn size
    % (hand-Syn components -1.5 to -1.3; hand-none ones -1.6 to +0.14, median -0.49), and with
    % chl clear of the run's no-chl band (median chl of events with PE:chl > 0 and chl:size < 0,
    % -1.44 to -1.13 in PE runs): hand-Syn components 0.36-0.56 above it, EN617 C21N20 PE's
    % particle component at it. Keeps 54,419 of 57,565 hand Syn events, 6,792 of 49,961 hand none
    if syn_cand && isfield(sig, 'syn_comp_rule') && sig.syn_comp_rule && m.chlSSC < sig.detritus_max_chlSSC
        pe_run_ = isfield(sig, 'nope') && isfield(sig.nope, 'no_pro') && sig.nope.no_pro;
        size_band_ok_ = m.SSC <= sig.syn_comp_max_size && (isnan(finfo.chl_band) || m.BL3 - finfo.chl_band >= sig.syn_comp_min_above_band);
        % Pro and CHL runs (syn_comp_nonpe, dev Dec 2026): a component that is Syn in PE as
        % well, with PE:chl near the run's Syn and GL2 clear of the PE floor (EN706 C10N07 pro:
        % the fit split the dim Syn into a component at chl:size 0.43, PE:chl -0.03, 361 of
        % its 377 PE events hand Syn)
        nonpe_ok_ = false;
        if ~pe_run_ && isfield(sig, 'syn_comp_nonpe') && isfinite(syn_ref)
            nonpe_ok_ = abs(m.PEchl - syn_ref) <= sig.syn_comp_nonpe.max_dPEchl && m.GL2 >= pe_min + sig.syn_comp_nonpe.min_GL2_above_floor;
        end
        syn_cand = size_band_ok_ && (pe_run_ || nonpe_ok_);
    end
    % ... and (syn_comp_low, dev Dec 2026, live): just below the detritus cut, a component that is
    % Syn in PE (Syn spectrum, PE:chl near the run's Syn, GL2 clear of the PE floor) at Syn size.
    % In split mode the fit slices the dim end of the Syn cloud near the chl trigger into its own
    % components (AR77 12Oct(4) Sample(21): chl:size 0.01-0.03, PE:chl 0.38-0.48, 3,350 of k's
    % Syn; Sample(45): -0.05 to 0.04, 2,360)
    syn_low_ = false;
    if ~syn_cand && isfield(sig, 'syn_comp_low') && comp_pe && (m.GL2GL3 > sig.syn_min_GL2GL3 || ~comp_gl3ok) && isfinite(syn_ref) && ...
            m.chlSSC < sig.detritus_max_chlSSC && m.chlSSC >= sig.syn_comp_low.min_chlSSC
        syn_low_ = m.SSC <= sig.syn_comp_low.max_size && abs(m.PEchl - syn_ref) <= sig.syn_comp_low.max_dPEchl && m.GL2 >= pe_min + sig.syn_comp_low.min_GL2_above_floor;
        syn_cand = syn_low_;
    end
    if (m.chlSSC < sig.detritus_max_chlSSC_pro && ~syn_low_) || (m.chlSSC < sig.detritus_max_chlSSC && ~pro_cand && ~syn_cand)
        mu.label(c) = 0;                      %scatter without matching chlorophyll
    elseif comp_pe && (m.GL2GL3 > sig.syn_min_GL2GL3 || ~comp_gl3ok) && isfield(sig, 'syn_comp_size_cap') && sig.syn_comp_size_cap && m.SSC > sig.syn_comp_cap_size
        % Syn spectrum but far larger than Syn (syn_comp_size_cap, Dec 2026): cryptophyte-type PE
        % (hand labels: crypto), above syn_comp_cap_size (0: EN617 preserved(2) C35N04 has real
    % Syn components at -0.88 and -0.43, 794 hand Syn). EN608 01Feb2018(2) C030N09 PE: Syn scarce (50 events, no component),
        % a large bright PE component (size +0.69) was named Syn, the Syn reference moved with
        % it and the real Euk cluster (1,035 events) was flagged Pro-like and unassigned
        mu.label(c) = 3;
    elseif comp_pe && (m.GL2GL3 > sig.syn_min_GL2GL3 || ~comp_gl3ok)
        mu.label(c) = 2;                      %Syn PE spectrum
    elseif comp_pe
        mu.label(c) = 3;                      %cryptophyte-type PE
    elseif pro_measured && m.BL3 < sig.pro_max_BL3 && sdB(c) <= sig.pro_max_sd_BL3
        % Pro candidate: dim, no PE, and a compact cluster in chl. Its size is
        % judged against this file's Syn after naming (assign_class_v2, Nov 2026);
        % candidates too large for Pro go back to Euk there
        mu.label(c) = 7;
    elseif pro_measured && m.SSC < sig.pro_max_SSC && m.BL3 < sig.pro_max_BL3
        % a diffuse component in the Pro size/chl window (small Euks and noise in
        % cold water) is left unassigned
        mu.label(c) = 0;
    else
        mu.label(c) = 1;
    end
end
mu.weight = g.ComponentProportion(:);
end

function [ok, r] = syn_ref_stable(F, syn, sig)
% Syn reference (medians; size from the peak) from Syn no larger than syn_ref_max_size;
% ok = false when fewer than syn_ref_min_n (caller keeps its earlier reference)
sr = syn & F.size <= sig.syn_ref_max_size;
ok = sum(sr) >= sig.syn_ref_min_n; r = struct();
if ok
    r.PEchl = median(F.PEchl(sr)); r.GL2GL3 = median(F.GL2GL3(sr)); r.BL3 = median(F.BL3(sr));
    r.size = peak_centre(F.size(sr));
end
end

function m = euk_ref_set(class, has_pe)
% Euks for the Euk references: those without PE (all Euks when fewer than 20 have none)
m = class == 1 & ~has_pe;
if sum(m) < 20, m = class == 1; end
end

function [cut, med] = euk_chlSSC_cut(F, euk, syn_size, sig, finfo)
% Euk chl:size cut: the looser of (Euk median - euk_chlSSC_tol) and the midpoint between the
% Euk median and the median of this file's large non-phytoplankton particles; never below
% the detritus cut. euk: the Euks it is taken from (no PE: PE euks not yet moved out)
med = median(F.chlSSC(euk));
cut = med - sig.euk_chlSSC_tol;
nonphyto = F.chlSSC < sig.detritus_max_chlSSC & F.size > syn_size + sig.euk_rescue_size_above_syn & F.SSC > finfo.floor.SSC + 0.1;
if sum(nonphyto) >= sig.nonphyto_min_n
    cut = min(cut, (med + median(F.chlSSC(nonphyto))) / 2);
end
cut = max(cut, sig.detritus_max_chlSSC);
end

function [c, sd] = peak_centre(x)
% centre = peak of a kernel density of x; sd = half width at half maximum of the
% narrower side / 1.1774 (Gaussian equivalent). Robust to tails on either side.
x = x(isfinite(x));
if numel(x) < 20, c = median(x); sd = max(1.4826 * mad(x, 1), 0.05); return, end
[f, g] = ksdensity(x, 'NumPoints', 400);
[fm, i] = max(f); c = g(i);
lo = find(f(1:i) < fm / 2, 1, 'last'); hi = i - 1 + find(f(i:end) < fm / 2, 1, 'first');
w = [];
if ~isempty(lo), w(end + 1) = c - g(lo); end
if ~isempty(hi), w(end + 1) = g(hi) - c; end
if isempty(w), sd = max(1.4826 * mad(x, 1), 0.05); else, sd = max(min(w) / 1.1774, 0.05); end
end

function cut = spill_valley(r, sig)
% residual (PE:chl above the large Euks' trend) at the valley between the dominant
% density mode (chl spillover) and a strong mode above it (peak at least
% peeuk_spill_peak_rel of the dominant one, at least peeuk_spill_min_sep above it,
% density at the valley at most peeuk_spill_max_valley of the lower of the two
% peaks); Inf where there is no such mode
cut = Inf;
[f, g] = ksdensity(r, 'NumPoints', 400);
[pk, loc] = findpeaks([0 f 0]); loc = loc - 1;
[~, i0] = max(f);
up = loc(g(loc) >= g(i0) + sig.peeuk_spill_min_sep & pk >= sig.peeuk_spill_peak_rel * f(i0));
for k = up(:)'
    [fv, iv] = min(f(i0:k));
    if fv <= sig.peeuk_spill_max_valley * min(f(i0), f(k))
        cut = g(i0 + iv - 1); return
    end
end
end

function ok = gap_euks_smaller(F, euk, g, sig)
% shallow chl gap: the Euks below it are the edge of the trigger-noise pile, smaller
% than the Euks just above it (EN727 25Jan2025(5) Sample(28): median SSC -1.5 below,
% -0.8 above), not a low-chl cluster of the same size (HRS2303 05May2023: -0.8 and
% -0.8, old-class Euks)
lo = euk & F.BL3 < g; hi = euk & F.BL3 >= g & F.BL3 < g + sig.euk_gap_shallow_window;
ok = sum(lo) >= sig.euk_gap_min_pile && sum(hi) >= sig.euk_gap_min_pile && ...
    median(F.size(hi)) - median(F.size(lo)) > sig.euk_gap_shallow_size_below;
end

function S = gap_below_shape(F, cand, g, e)
% shape of the population below a chl gap (v2 2026-12-29c, info.euk_gap_shape): trigger
% noise piles on the chl edge; a small-Euk cloud is lifted off it (EN617 preserved
% C09N11, C12N20, C13N18, C17N17: 5-9% of the events within 0.15 of the edge; every
% accepted gap in the preserved and live hold-out sets: 16% or more)
b = cand & F.BL3 < g; a = cand & F.BL3 >= g;
S = struct('n', sum(b), 'rho', NaN, 'med_above_edge', NaN, 'sd_size', NaN, 'dchlSSC', NaN, 'frac_edge', NaN);
if S.n < 10, return, end
S.rho = corr(F.size(b), F.BL3(b), 'Type', 'Spearman');
S.med_above_edge = median(F.BL3(b)) - e; S.sd_size = 1.4826 * mad(F.size(b), 1);
S.frac_edge = mean(F.BL3(b) - e < 0.15);
if sum(a) >= 10, S.dchlSSC = median(F.chlSSC(b)) - median(F.chlSSC(a)); end
end

function tf = gap_below_cells(S, sig)
% the population below the gap is a cell cloud lifted off the chl trigger, not the
% trigger-noise pile: few of its events lie within 0.15 of the chl edge
tf = S.n >= 10 && S.frac_edge < sig.euk_gap_cell_max_fedge;
end

function tf = gap_below_small(F, cand, g, syn_size, sig)
% the population below a chl gap is much smaller than Syn (euk_gap_cell_min_dsyn): trigger noise
% lifted off the chl edge, not a small-Euk cloud (EN608 preserved C019N09 CHL: 0.61-0.78 smaller;
% EN617 preserved small-Euk clouds 0.21-0.38 larger than Syn)
tf = isfield(sig, 'euk_gap_cell_min_dsyn') && isfinite(sig.euk_gap_cell_min_dsyn) && isfinite(syn_size) && ...
    median(F.size(cand & F.BL3 < g)) - syn_size < sig.euk_gap_cell_min_dsyn;
end

function ok = pile_near_edge(f, g, e, max_above)
% the density peak of the population below a chl gap (density f on grid g) lies
% within max_above of the chl trigger edge e
[~, i] = max(f);
ok = g(i) <= e + max_above;
end

function tf = mid_cluster_sig(xa, gj, lo, e, sig)
% a separate population between the trigger pile and a chl gap gj: event counts within
% +-euk_gap_mid_w of each chl level (xa: gap candidates plus Pro) have a local maximum above
% lo (pile region top) and below the gap that exceeds both the count at the gap and the
% lowest count between the pile's peak and it by the factor euk_gap_rise and by more than
% euk_gap_mid_z counting SDs. A cluster has a dip on both sides; a tail falling from the
% pile has none on its low side, and Poisson wiggles in a sparse tail fail the z test.
% The gap then lies above a small-Euk cluster, not the pile (live EN617 21Jul2018B
% Sample(45): small Euks at chl ~0 cut at 0.65). Counting from the events, not a KDE of
% candidates only, keeps EN608 noise-tail wiggles and the hole Pro leaves (EN617 22Jul)
% from vetoing the gap (Dec 2026)
w = sig.euk_gap_mid_w; tf = false;
g = e:0.01:gj; if numel(g) < 5, return, end
cnt = arrayfun(@(c) sum(abs(xa - c) <= w), g); nt = sum(abs(xa - gj) <= w);
[~, ip] = max(cnt .* (g <= lo));
k = find(cnt(2:end - 1) >= cnt(1:end - 2) & cnt(2:end - 1) >= cnt(3:end)) + 1;
k = k(g(k) > lo & g(k) <= gj - w);
for kk = reshape(k, 1, [])
    np = cnt(kk); ref = max(nt, min(cnt(ip:kk)));
    if np > sig.euk_gap_rise * ref && (np - ref) / sqrt(max(1, np + ref)) > sig.euk_gap_mid_z, tf = true; return, end
end
end

function [isp, st] = edge_pop_is_pile(F, m, e, ref, sig)
% is the population m (events near the chl trigger edge e) the trigger-noise pile?
% The pile (pre-2019 capped files: 90-95% within 0.1 of the edge) has chl pulses
% 0.24-0.33 (log10 A/H) shorter than the pulse reference, chl spread (robust SD)
% 0.02-0.03 and no size-chl relation; cell clusters near the edge (Syn, Pro, small
% Euks, the AR77 branch, flag 4/5 groups after 2019) have pulses like the reference,
% chl spread 0.07-0.4 and chl rising with size. Pile: median log A/H more than
% pile_AH_below_ref below the reference, or (with or without pulse width) chl SD below
% pile_max_sd_chl, more than pile_min_frac_edge within 0.1 of the edge,
% and |Spearman rho(size, chl)| below pile_max_rho
x = F.BL3(m); st = struct('n', sum(m), 'dAH', NaN, 'sd_chl', 1.4826 * mad(x, 1), 'f01', mean(x - e < 0.1), 'rho', NaN);
if isfinite(ref) && any(isfinite(F.BL3_AH(m))), st.dAH = median(F.BL3_AH(m), 'omitnan') - ref; end
if sum(m) >= 10, st.rho = corr(F.size(m), x, 'Type', 'Spearman'); end
% either test (Nov 2026): with pulse widths recorded only the pulse test ran, and a pile
% with normal pulses passed as cells (AR70B 17Nov2022(53) Sample(50): 614 "Pro", all within
% 0.07 of the edge, chl SD 0.028, rho 0.16, pulses 0.01 below the reference)
isp = (isfinite(st.dAH) && st.dAH < -sig.pile_AH_below_ref) || ...
    (st.sd_chl < sig.pile_max_sd_chl && st.f01 > sig.pile_min_frac_edge && abs(st.rho) < sig.pile_max_rho);
end

function r = pe_gap_ratio(x, cen, bw)
% lowest kernel density between two centres over the lower of the two peak densities
% (each peak: the highest density within bw of its centre); 1 = no dip
x = x(isfinite(x)); r = 1;
if numel(x) < 10 || ~all(isfinite(cen)) || cen(2) <= cen(1), return, end
g = linspace(cen(1) - bw, cen(2) + bw, 200);
fd = ksdensity(x, g, 'Bandwidth', bw);
p1 = max(fd(g <= cen(1) + bw)); p2 = max(fd(g >= cen(2) - bw));
v = min(fd(g >= cen(1) & g <= cen(2)));
r = v / min(p1, p2);
end

function [low, gap] = crypto_split2d(X, seed)
% Two-group fit for the 2D crypto split (classifier step 30). X: [BL2:BL3, PE] of the usable
% cryptos. Gaussian mixture on the standardised values (10 starts) gives two group medians
% (low = the group with the lower median PE); the split is a straight line across the line
% joining them, at the density minimum between them (proj_gap). gap: 1 = no dip; Inf = no
% fit or a group under 5 events. The random-number state is restored
low = false(size(X, 1), 1); gap = Inf; st = rng;
try
    Z = (X - mean(X)) ./ max(std(X), 1e-6); rng(seed, 'twister');
    g = fitgmdist(Z, 2, 'Replicates', 10, 'RegularizationValue', 1e-4, 'Options', statset('MaxIter', 500));
    k = cluster(g, Z);
    if min(sum(k == 1), sum(k == 2)) >= 5
        lo = 1 + (median(X(k == 2, 2)) < median(X(k == 1, 2))); hi = 3 - lo;
        [gap, cut, p] = proj_gap(X, median(X(k == lo, :), 1), median(X(k == hi, :), 1));
        if isfinite(gap), low = p < cut; end
    end
catch
end
rng(st);
end

function [gap, cut, p] = proj_gap(X, m1, m2)
% density dip between two group medians m1, m2 along the line joining them: events projected
% on that line, kernel density (bandwidth 0.1 log10); gap = lowest density between the
% projected medians over the lower of the two peaks, cut = its position (Inf / NaN if none)
gap = Inf; cut = NaN; w = (m2 - m1) / max(norm(m2 - m1), eps); p = X * w'; c1 = m1 * w'; c2 = m2 * w';
if c2 <= c1 || numel(p) < 10, return, end
gg = linspace(c1 - 0.1, c2 + 0.1, 200); fd = ksdensity(p, gg, 'Bandwidth', 0.1);
k = find(gg >= c1 & gg <= c2); [v, i] = min(fd(k)); cut = gg(k(i));
gap = v / min(max(fd(gg <= c1 + 0.1)), max(fd(gg >= c2 - 0.1)));
end

function [rcut, valley, gap] = crypto_red_split(x, rcut, sig)
% Per-file red/main crypto cut (classifier step 26). x: BL2:GL3 of the unsaturated crypto with
% a usable spectrum, relative to the reference Syn; rcut: the fixed cut. Kernel density
% (bandwidth V.bw) on a fixed grid; each local minimum inside V.window is scored by its
% density over the lower of the highest densities on its two sides. The deepest one is the
% dip (gap). With at least V.min_n events on each side and gap <= V.max_gap the cut moves
% to it. Otherwise, if the spectrum has no dip deeper than V.nodip, its robust SD is at most
% V.max_sd and its median is within V.near of the fixed cut, the group is one population
% straddling the cut: all red (rcut = Inf) if its median is below the cut, else all main
% (rcut = -Inf). valley: the cut used (NaN = fixed). 346 preserved hold-out runs: 20 changed,
% 289 events, +65 events agreeing with the hand PE-euk gates (dip cut +5, one group to red
% +47, one group to main +13); TN368 C02N12 (dip ratio 0.305, a small main group) keeps the
% fixed cut
valley = NaN; gap = NaN;
if ~isfield(sig, 'crypto_red_valley') || ~sig.crypto_red_valley.on, return, end
V = sig.crypto_red_valley; x = x(isfinite(x));
if numel(x) < 2 * V.min_n, return, end
g = linspace(-1.3, 0.1, 561); fd = ksdensity(x, g, 'Bandwidth', V.bw);
lm = find([false, fd(2:end-1) < fd(1:end-2) & fd(2:end-1) <= fd(3:end), false] & g >= V.window(1) & g <= V.window(2));
best = Inf; vcut = NaN; bestv = Inf;
for q = lm
    r = fd(q) / min(max(fd(1:q)), max(fd(q:end)));
    if r < best, best = r; vcut = g(q); end
    if sum(x < g(q)) >= V.min_n && sum(x >= g(q)) >= V.min_n, bestv = min(bestv, r); end % nodip_valid
end
if isfinite(vcut) && sum(x < vcut) >= V.min_n && sum(x >= vcut) >= V.min_n
    gap = best;
    if best <= V.max_gap, rcut = vcut; valley = vcut; return, end
end
% far-group guard (crypto_red_valley.far_guard, step 31): a separate group below the window,
% beyond a dip of at most max_gap with min_n events under it, keeps the fixed cut instead of
% the one-group call (EN720 C07N06 with sybr_comp: 11 low-PE at -0.95 went high-PE when the
% main group's median came within near of the cut). No effect on the hold-out set without sybr_comp
if isfield(V, 'far_guard') && V.far_guard
    lf = find([false, fd(2:end-1) < fd(1:end-2) & fd(2:end-1) <= fd(3:end), false] & g < V.window(1));
    for q = lf
        if fd(q) / min(max(fd(1:q)), max(fd(q:end))) <= V.max_gap && sum(x < g(q)) >= V.min_n, return, end
    end
end
bnd = best; if isfield(V, 'nodip_valid') && V.nodip_valid, bnd = bestv; end % nodip_valid: dips with < min_n events on a side are not group boundaries
if bnd > V.nodip && 1.4826 * mad(x, 1) <= V.max_sd && abs(median(x) - rcut) <= V.near
    if median(x) < rcut, rcut = Inf; else, rcut = -Inf; end
    valley = rcut;
end
end

function d = basin_dist(xs, ys, B, kb, nope)
% distance of events from Pro basin peaks in units of the basin's spread: Mahalanobis on the
% basin's robust covariance (nope.pro_mahal), else per-axis robust SDs (axis-aligned ellipse).
% kb: one basin row, or one row per event
kb = kb(:); xs = xs(:); ys = ys(:);
if isscalar(kb), kb = repmat(kb, size(xs)); end
dx = xs - B.x(kb); dy = ys - B.y(kb);
d = hypot(dx ./ B.sd_size(kb), dy ./ B.sd_chl(kb));
if isfield(nope, 'pro_mahal') && nope.pro_mahal && ismember('c11', B.Properties.VariableNames)
    a = B.c11(kb); c = B.c12(kb); e = B.c22(kb); dt = a .* e - c .^ 2;
    ok = isfinite(dt) & dt > 0;
    d(ok) = sqrt((e(ok) .* dx(ok) .^ 2 - 2 * c(ok) .* dx(ok) .* dy(ok) + a(ok) .* dy(ok) .^ 2) ./ dt(ok));
end
end


function C = basin_cov(x, y, px, py, edge, sb, nope)
% robust 2x2 covariance of a basin's events about its peak (fast MCD). If the chl trigger cuts
% the cloud within nope.mahal_trunc_sd x the chl SD below the peak, the half above the peak is
% point-reflected through it (keeps the size-chl correlation, drops the cut half)
C = [];
ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
trunc = isfield(edge, 'BL3') && py - edge.BL3 < nope.mahal_trunc_sd * sb;
if trunc
    u = y >= py; x = [x(u); 2 * px - x(u)]; y = [y(u); 2 * py - y(u)];
end
if numel(x) < 30, return, end
if numel(x) > 6000, r = RandStream('mt19937ar', 'Seed', 1); i = randperm(r, numel(x), 6000); x = x(i); y = y(i); end
try
    [C, ~] = robustcov([x y], 'Method', 'fmcd', 'OutlierFraction', 0.25);
catch
    C = [];
end
end


function C = group_cov(X)
% robust 2x2 covariance of one group (fast MCD from 30 events; sample covariance below that)
X = X(all(isfinite(X), 2), :);
C = cov(X);
if size(X, 1) >= 30
    try, C = robustcov(X, 'Method', 'fmcd', 'OutlierFraction', 0.25); catch, end
end
end

function c = crypto_abs_spec(c, synmed, hdr, sig)
% crypto-type spectral cut floor (crypto_abs.on_spec, step 32, Dec 2026): BL2:GL3 below a fixed
% bead-calibrated value is crypto-type whatever the file's Syn (spec, or spec_590 with BL2
% 590/40); the relative cut c (below the Syn median) is raised to it, never above -min_below_syn
if ~isfield(sig, 'crypto_abs') || ~sig.crypto_abs.on_spec, return, end
A = sig.crypto_abs; a = A.spec; if crypto_bl2_590(hdr, A), a = A.spec_590; end
c = min(max(c, a - synmed), -A.min_below_syn);
end

function tf = crypto_bl2_590(hdr, A)
% BL2 590/40 until mid 2018 (EN608, AR28B, AR29; 575/36 from EN617, filter_configuration_EN608/EN617):
% crypto BL2:GL3 sits higher. By the file's run date, so preserved samples run later in the lab
% take the later filter
tf = false;
try, tf = datenum(hdr.date) < A.bl2_590_until; catch, end
end

function ca = crypto_self_cut(x, ca, A, pe, pe_min)
% crypto-referenced cut (step 33, Dec 2026): step 32's fixed cut moves left when the file's main
% crypto peak sits close above it. x - absolute BL2:GL3 of unsaturated cryptos; peak = KDE mode on
% [-0.8 0.2] (bandwidth 0.03). If the peak is right of cut - self_reach, cut = min(cut, peak - self_gap).
% A file whose main peak is the low-PE group (further left) is untouched. AR29 28-29 Apr: Syn and
% high-PE cryptos both sit ~0.1 lower in BL2:GL3 (water mass, not instrument: bead PTs steady), so the
% -0.40 cut sliced the high-PE group (low-PE share 0.26 -> 0.05); EN608 unchanged.
if nargin < 4, pe = nan(size(x)); end
ok = isfinite(x); x = x(ok); pe = pe(ok); if numel(x) < 10 || ~isfinite(ca), return, end
g = -0.8:0.005:0.2; d = sum(exp(-0.5 * ((g - x(:)) / 0.03).^2), 1); [~, im] = max(d); pk = g(im);
if pk > ca - A.self_reach
    % step 33 guard (self_pe): move only when the peak is a high-PE group (median PE of its events >= pe_min above Syn, ~10 Syn)
    if isfield(A, 'self_pe') && A.self_pe && nargin >= 5
        nr = abs(x - pk) < 0.06; pp = pe(nr); pp = pp(isfinite(pp));
        if numel(pp) >= 3 && median(pp) < pe_min, return, end
    end
    ca = min(ca, pk - A.self_gap);
end
end

function [lab, D] = vlpe_detect(F, c, pe_big, satG2, ok, P)
% very-low-PE Euk cluster (class 13): see the step 35 block in the main function
lab = false(size(c)); D = struct('fired', false, 'why', "", 'n', 0, 'n_pe', 0, 'n_box', 0, 'valley', NaN, 'ratio', NaN, 'share', NaN, 'axes', [NaN NaN], 'mu', [NaN NaN], 'cs_mu', NaN);
sy = c == 2; if sum(sy) < 20, D.why = "no Syn"; return, end
x = F.BL2 - F.GL3; sx = median(x(sy)); sg = median(F.GL2(sy)); ss = median(F.size(sy));
e1 = c == 1 & F.BL3 > 0.5; if sum(e1) < 200, D.why = "few Euks"; return, end
bc = robustfit(F.size(e1), F.BL3(e1)); r = F.BL3 - (bc(1) + bc(2) * F.size); cz = r / (1.4826 * mad(r(e1), 1));
v = F.chlSSC(e1); v = v(isfinite(v)); D.cs_mu = median(v);
base = ok & ~sy & F.size > ss + P.size_above_syn & x > sx - P.dx & ~satG2 & F.GL2 < sg - P.below_syn & ...
    isfinite(F.GL2) & isfinite(F.BL3) & isfinite(F.size) & F.chlSSC > D.cs_mu - P.cs;
pe = base & cz < P.cz & pe_big; D.n_pe = sum(pe); if D.n_pe < 2 * P.min_n, D.why = "few PE"; return, end
s = F.size(pe); h = F.BL3(pe); dd = zeros(numel(s), 1);
for i = 1:numel(s), dd(i) = sum(exp(-0.5 * (((s - s(i)) / P.bw2).^2 + ((h - h(i)) / (2 * P.bw2)).^2))); end
core = dd >= P.dens_frac * max(dd);
mu = [mean(s(core)) mean(h(core))]; S = cov([s(core) h(core)]) + diag([0.05 0.1].^2); D.mu = mu;
dz = [F.size - mu(1), F.BL3 - mu(2)]; inb = base & sum((dz / S) .* dz, 2) <= P.md^2;
D.axes = P.md * sqrt(eig(S))'; if max(D.axes) > P.max_axis, D.why = "broad"; return, end
D.n_box = sum(inb); if D.n_box < P.min_n, D.why = "few in region"; return, end
p = F.GL2(inb); g = (min(p) - 0.2):0.02:(sg - P.below_syn); dn = sum(exp(-0.5 * ((g - p(:)) / P.bw).^2), 1);
[pk, ip] = findpeaks(dn); if numel(ip) < 2, D.why = "one mode"; return, end
[~, o] = sort(pk, 'descend'); top = sort(ip(o(1:2))); lo = top(1); hi = top(2);
if g(hi) - g(lo) < P.min_sep, D.why = "modes close"; return, end
[vm, iv] = min(dn(lo:hi)); iv = iv + lo - 1; D.valley = g(iv); D.ratio = vm / min(dn(lo), dn(hi));
D.share = min(sum(p <= g(iv)), sum(p > g(iv))) / numel(p);
if D.ratio > P.max_ratio, D.why = "shallow"; return, end
if D.share < P.min_share, D.why = "small mode"; return, end
if sum(p > g(iv)) < P.min_n, D.why = "few above"; return, end
lab = inb & F.GL2 > g(iv); D.fired = true; D.why = "fired";
end

function bb = tb_grow(bb, ok)
% grow time-burst bins bb into neighbouring bins while ok (time_burst washout)
kb = false(size(ok)); kb(bb) = true; grow = ~isempty(bb);
while grow, nb_ = kb | [kb(2:end) false] | [false kb(1:end-1)]; nb_ = nb_ & (kb | ok); grow = any(nb_ ~= kb); kb = nb_; end
bb = find(kb);
end


function b = bead_events(F, ref, sig)
% carried-over calibration beads: for each bead population in sig.bead_ev.pops (0.5, 1 and 6 um),
% events within sig.bead_ev.tol (log10) of its position (ref.bead_pos, from the bead runs) on
% every channel in sig.bead_ev.chans, when they form a spike: at least sig.bead_ev.min_n of
% them and at least sig.bead_ev.min_ratio times as many as in the shell around the box (out to
% sig.bead_ev.shell). Single cells of a smooth cloud that happen to fall in the box stay
% (all preserved runs and every 10th underway file: ~1,400 such Syn in underway files kept).
% Where the bead itself is at the channel's ceiling (the 6 um bead on BL3 and GL4, pinned there
% in the bead runs), the event must be saturated on that channel too (raw >= sig.sat_frac of
% the file's maximum), not just near the ceiling (user, Dec 2026)
n = height(F); b = false(n, 1);
if ~isfield(sig, 'bead_ev') || ~sig.bead_ev.on || ~isfield(ref, 'bead_pos'), return, end
ch = sig.bead_ev.chans; ch = ch(ismember(ch, F.Properties.VariableNames) & isfield(ref.bead_pos, ch));
if numel(ch) < sig.bead_ev.min_chans, return, end
for p = sig.bead_ev.pops
    D = zeros(n, 1); k = 0;
    for c = 1:numel(ch)
        pos = ref.bead_pos.(ch{c})(p);
        if ~isfinite(pos), continue, end
        x = F.(ch{c}); if ismember([ch{c} '_raw'], F.Properties.VariableNames), x = F.([ch{c} '_raw']); end %before the chl fill of saturated BL3
        d = abs(x - pos);
        top = max(x);
        if pos >= top - sig.bead_ev.ceiling_within
            sat = x >= top + log10(sig.sat_frac);
            d(sat) = 0; d(~sat) = max(d(~sat), sig.bead_ev.tol + eps);
        end
        D = max(D, d); k = k + 1;
    end
    if k < sig.bead_ev.min_chans, continue, end
    in = D <= sig.bead_ev.tol; sh = D > sig.bead_ev.tol & D <= sig.bead_ev.shell;
    if sum(in) >= sig.bead_ev.min_n && sum(in) >= sig.bead_ev.min_ratio * sum(sh), b = b | in; end
end
end
