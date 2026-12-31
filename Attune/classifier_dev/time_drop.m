function out = time_drop(mode, varargin)
% function cfg = time_drop('off', cfg)
% function info = time_drop('merge', info_all, info_kept, keep)
% Classify only the events the time tests keep (time_drop, 30 Dec 2026). The time tests (junk
% bursts, slow flow, no-event gaps, late start, start transient; preserved runs also the time
% gate) need only the features and the trigger edges, so they run first, on the whole run; the
% classifier then runs once on the kept events, so junk and the settling start decide nothing
% (no fit, density split, pool or class decision sees them). Left-out events are unassigned.
% Live: assign_class_v2 (sig.time_drop). Preserved: assign_class_discrete (sig.gate_only), with
% the time gate as well. User calls 15 Dec 2026 (junk out before every class decision) and
% 30 Dec 2026 (the whole classifier uses only gated events).
%
% 'off'    the time tests switched off for the run on the kept events (they found nothing
%          there to remove; their bins and volume share come from the whole-run pass)
% 'merge'  info of the run on the kept events (k rows) merged into the whole-run info (n rows):
%          per-event arrays and tables take the kept run's rows at the kept events and the
%          whole-run values elsewhere (padded with NaN / 0 / false where the whole run has no
%          such field; syn_type and flag 0); other fields are the kept run's, except the time
%          tests' own fields and masks, which stay the whole run's
switch mode
    case 'off'
        cfg = varargin{1};
        if isfield(cfg.sig, 'time_burst'), cfg.sig.time_burst.min_median = Inf; end %bins and counts still made (review panel, pe_noise_basin gate); no bursts
        if isfield(cfg.sig, 'slow_flow'), cfg.sig.slow_flow.on = false; end
        if isfield(cfg.sig, 'time_gap'), cfg.sig.time_gap.on = false; end
        if isfield(cfg.sig, 'late_start'), cfg.sig = rmfield(cfg.sig, 'late_start'); end
        if isfield(cfg.sig, 'start_transient'), cfg.sig = rmfield(cfg.sig, 'start_transient'); end
        cfg.sig.time_break_inner = true; cfg.sig.time_drop_inner = true; cfg.sig.gate_only_inner = true;
        out = cfg;
    case 'merge'
        [a, b, keep] = varargin{:}; keep = logical(keep(:));
        out = merge_struct(a, b, keep);
        tq = {'time_burst' 'slow_flow' 'time_gap' 'late_start' 'start_transient' 'time_break' 'gate_only'};
        for q = 1:numel(tq), if isfield(a, tq{q}), out.(tq{q}) = a.(tq{q}); end, end
        tt = {'time_burst' 'late_start' 'start_transient'};
        for q = 1:numel(tt), if isfield(a, 'trace') && isfield(a.trace, tt{q}), out.trace.(tt{q}) = a.trace.(tt{q}); end, end
        n = numel(keep);
        for q = {'syn_type' 'flag' 'bact_type'}
            if isfield(out, q{1}) && size(out.(q{1}), 1) == n, v = out.(q{1}); v(~keep, :) = 0; out.(q{1}) = v; end
        end
end
end

function out = merge_struct(a, b, keep)
out = a; n = numel(keep); k = sum(keep);
if ~isstruct(out), out = struct(); end
if ~isstruct(b) || ~isscalar(b), out = b; return, end
f = fieldnames(b);
for i = 1:numel(f)
    v = b.(f{i}); av = []; if isfield(out, f{i}), av = out.(f{i}); end
    if isstruct(v) && isscalar(v)
        if ~(isstruct(av) && isscalar(av)), av = struct(); end
        out.(f{i}) = merge_struct(av, v, keep);
    elseif istable(v) && height(v) == k && k ~= n
        done = false;
        if istable(av) && height(av) == n && isequal(av.Properties.VariableNames, v.Properties.VariableNames)
            try, av(keep, :) = v; out.(f{i}) = av; done = true; catch, end
        end
        if ~done
            vn = v.Properties.VariableNames; c = cell(1, numel(vn));
            for j = 1:numel(vn), c{j} = pad_rows(v.(vn{j}), keep); end
            out.(f{i}) = table(c{:}, 'VariableNames', vn);
        end
    elseif (isnumeric(v) || islogical(v)) && size(v, 1) == k && k > 1 && k ~= n
        if (isnumeric(av) || islogical(av)) && size(av, 1) == n && size(av, 2) == size(v, 2) && strcmp(class(av), class(v))
            av(keep, :) = v; out.(f{i}) = av;
        else
            out.(f{i}) = pad_rows(v, keep);
        end
    else
        out.(f{i}) = v;
    end
end
end

function x = pad_rows(v, keep)
% k-row array to n rows at the kept events: NaN (floating point), 0 or false elsewhere
sz = size(v); sz(1) = numel(keep);
if islogical(v), x = false(sz); elseif isfloat(v), x = nan(sz, 'like', v); elseif isnumeric(v), x = zeros(sz, 'like', v); else, x = repmat(v(1, :), sz(1), 1); end
x(keep, :) = v(:, :);
end
