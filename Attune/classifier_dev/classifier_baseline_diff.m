function D = classifier_baseline_diff(fileA, fileB)
% function D = classifier_baseline_diff(fileA, fileB)
% Compare two baselines of the same runs (classifier_baseline), event by event.
% Prints the runs that changed, the class transitions (from -> to, counts) and flag
% and Syn-type changes. D.trans: table of class transitions; D.runs: per-run counts.
%
% Nov 2026, classifier review

A = load(fileA).B; B = load(fileB).B;
fa = [A.runs.file]; fb = [B.runs.file];
[~, ia, ib] = intersect(fa, fb, 'stable');
codes = 0:20;
M = zeros(numel(codes));
rows = {};
nf = 0; ns = 0; nerr = 0;
for k = 1:numel(ia)
    a = A.runs(ia(k)); b = B.runs(ib(k));
    if a.error ~= "" || b.error ~= "" || a.n ~= b.n
        nerr = nerr + 1;
        rows{end + 1} = struct('file', a.file, 'runtype', a.runtype, 'n', a.n, 'changed', NaN, 'flag_changed', NaN, 'type_changed', NaN, ...
            'note', "error or event count differs: " + a.error + " | " + b.error); %#ok<AGROW>
        continue
    end
    ca = double(a.class); cb = double(b.class);
    ch = ca ~= cb;
    M = M + accumarray([ca(ch) + 1, cb(ch) + 1], 1, [numel(codes) numel(codes)]);
    df = sum(a.flag ~= b.flag); dt = sum(a.syn_type ~= b.syn_type);
    nf = nf + df; ns = ns + dt;
    if any(ch) || df || dt
        rows{end + 1} = struct('file', a.file, 'runtype', a.runtype, 'n', a.n, 'changed', sum(ch), 'flag_changed', df, 'type_changed', dt, 'note', ""); %#ok<AGROW>
    end
end
[fr, to] = find(M);
D.trans = sortrows(table(codes(fr)', codes(to)', M(sub2ind(size(M), fr, to)), 'VariableNames', {'from' 'to' 'events'}), 'events', 'descend');
if isempty(rows), D.runs = table(); else, D.runs = struct2table([rows{:}]); end
fprintf('%s vs %s (%s): %d runs compared, %d changed, %d not comparable\n', A.tag, B.tag, A.what, numel(ia), height(D.runs) - nerr, nerr);
fprintf('class changes %d events; flag changes %d; Syn/bact type changes %d\n', sum(D.trans.events), nf, ns);
if height(D.trans), disp(D.trans(1:min(end, 20), :)), end
end
