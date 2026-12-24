function [tb, class, info] = time_break(mode, varargin)
% function tb = time_break('find', fcsdat, fcshdr, TB, gate_frac)
% function [tb, class, info] = time_break('pad', tb, class, info, n)
% Event records that go wrong partway through a run (sig.time_break, Dec 2026).
%
% From one event on, the file's value stream is offset by a fixed number of values, so every
% column holds the wrong parameter and the Time column steps backwards (EN685 15July2022(16)
% Sample(4): offset 11 of 28 values at event 4,765 of 9,991; the real times continue in the
% SSC-H column). The FCS files inside the ATX files are byte-for-byte the same and the data
% segment is exactly $TOT x $PAR values long, so this was written at acquisition. Re-aligning
% is not reliable (FSC-H reads a constant 1023 after it; many files shift again and again), so
% the run is cut before the first backwards step: the classifier runs on the events before
% the break (less TB.margin), the rest are unassigned, and the lost share of run time comes
% out of the volume through time_burst.frac_time. The full run time comes from the header
% start and stop times (within ~1% of the Time span in 109 normal neighbouring runs). A run
% that keeps less than 1 - TB.exclude_file_above of its time is excluded by default.
% 127 files (EN688 OTZ setting runs 118; EN644, AR39B, AR66B, EN685 one each; TN368
% preserved 5); kept share median 0.52 (user call 24 Dec 2026).
%
% 'find'  tb.found, tb.event (first event after which Time steps back), tb.keep_n,
%         tb.t0, tb.t_break, tb.full (run length, Time units = ms), tb.lost (share of the
%         run time, or of the time gate, after the cut), tb.exclude
% 'pad'   class, info for the kept events padded to n events (class 0, flags 0) and the
%         time fractions rescaled to the whole run
switch mode
    case 'find'
        [fcsdat, fcshdr, TB, gate_frac] = varargin{:};
        tb = struct('found', false, 'event', NaN, 'keep_n', size(fcsdat, 1), 't0', NaN, 't_break', NaN, ...
            'full', NaN, 'lost', 0, 'exclude', false, 'gate_frac', gate_frac);
        it = find(strcmp({fcshdr.par.name}, 'Time'), 1);
        if isempty(it) || size(fcsdat, 1) < 2, return, end
        t = fcsdat(:, it); q = find(diff(t) < 0, 1);
        if isempty(q), return, end
        tb.found = true; tb.event = q; tb.keep_n = max(q - TB.margin, 0);
        tb.t0 = t(1); if tb.keep_n > 0, tb.t_break = t(tb.keep_n); else, tb.t_break = t(1); end
        try
            tb.full = 1000 * etime(datevec([fcshdr.date ' ' fcshdr.stoptime]), datevec([fcshdr.date ' ' fcshdr.starttime]));
        catch
            tb.full = NaN;
        end
        if ~(tb.full > 0), tb.full = NaN; end
        if gate_frac < 1 % preserved: bins over the last gate_frac of acquisition time (Time from acquisition start)
            w0 = tb.full * (1 - gate_frac); w1 = tb.full;
            tb.lost = min(max((w1 - max(tb.t_break, w0)) / (w1 - w0), 0), 1);
        else
            tb.lost = min(max(1 - (tb.t_break - tb.t0) / tb.full, 0), 1);
        end
        if ~isfinite(tb.lost), tb.lost = 1; end % no run length: nothing usable
        tb.exclude = tb.lost > TB.exclude_file_above;
    case 'pad'
        [tb, class, info, n] = varargin{:};
        k = tb.keep_n;
        sz = size(class); sz(1) = n - k; class = [class; zeros(sz, 'like', class)]; % unassigned
        info = pad_struct(info, k, n);
        kf = 1 - tb.lost; % kept share of the run time (live) or of the gate (preserved)
        if isfield(info, 'time_burst') && isfield(info.time_burst, 'frac_time')
            if tb.gate_frac < 1 % preserved: burst bins already span the whole gate
                info.time_burst.frac_time = info.time_burst.frac_time + tb.lost;
            else % live: bins spanned the kept events only
                info.time_burst.frac_time = tb.lost + kf * info.time_burst.frac_time;
            end
        end
        if tb.gate_frac >= 1
            sc = {'late_start' 'slow_flow' 'start_transient'};
            for i = 1:numel(sc)
                if isfield(info, sc{i}) && isfield(info.(sc{i}), 'frac_time'), info.(sc{i}).frac_time = kf * info.(sc{i}).frac_time; end
            end
        end
        info.time_break = tb;
end
end

function x = pad_rows(x, k, n)
% rows 1:k of an n-event array: pad to n rows (false / 0; NaN for floating point)
if (isnumeric(x) || islogical(x)) && size(x, 1) == k && k ~= n && ~(k == 1 && isscalar(x))
    sz = size(x); sz(1) = n - k;
    if islogical(x), f = false(sz); elseif isfloat(x), f = nan(sz, 'like', x); else, f = zeros(sz, 'like', x); end
    x = [x; f];
end
end

function s = pad_struct(s, k, n)
% pad every per-event array or table (k rows) in a struct, recursively; class, syn_type and flag
% padding is 0 (unassigned)
if ~isstruct(s) || ~isscalar(s), return, end
f = fieldnames(s);
for i = 1:numel(f)
    v = s.(f{i});
    if isstruct(v) && isscalar(v)
        s.(f{i}) = pad_struct(v, k, n);
    elseif istable(v) && height(v) == k && k ~= n % per-event table (info.features): NaN / false rows
        vn = v.Properties.VariableNames; c = cell(1, numel(vn));
        for j = 1:numel(vn), c{j} = pad_rows(v.(vn{j}), k, n); end
        if all(cellfun(@(x) size(x, 1) == n, c)), s.(f{i}) = table(c{:}, 'VariableNames', vn); end
    elseif (isnumeric(v) || islogical(v)) && size(v, 1) == k
        if any(strcmp(f{i}, {'syn_type' 'flag' 'bact_type'}))
            sz = size(v); sz(1) = n - k; s.(f{i}) = [v; zeros(sz, 'like', v)];
        else
            s.(f{i}) = pad_rows(v, k, n);
        end
    end
end
end
