function [ex, ndec] = review_exclude_column(filenames, decfile, qc_flag, slow_ex, tbreak_ex)
% function [ex, ndec] = review_exclude_column(filenames, decfile, qc_flag, slow_ex, tbreak_ex)
% Review_exclude for an Attune table: 1 for files excluded in the class review, 0
% otherwise. The final post-review flag: AttuneTable keeps every row, and the EDI
% tables leave out rows with Review_exclude = 1 (generate_attune_table_EDI_*).
% A file is excluded when
%   - it is marked "exclude" in the class review (review_decisions.csv, written by the
%     cruise review page), or
%   - it has more than the classifier's cutoff of its run time in flow-fault bins (slow_ex 1:
%     AttuneTable SlowFlow_exclude; slow particles or the SSC pulse fault) and has no review
%     status: exclude is the default for these, as on the review page. Any status the
%     reviewer chooses (OK, problem, needs another look) overrides the default.
%   - its event record breaks early, losing more than half the run (tbreak_ex 1: AttuneTable
%     TimeBreak_exclude), with no review status: also default exclude.
%   - for rows whose classifier has neither check (tbreak_ex NaN: SYBR runs, older class
%     files, or no tbreak_ex given), the old file-level flow QC (qc_flag 0: FCSfileinfo
%     QC_flag, SSC A/H median >= 1.5, std >= 2 or event times running backwards) with no
%     review status is the default exclude instead.
%   filenames  FCS file names (the table's Filename column)
%   decfile    path to review_decisions.csv (normally <cruise>\bead_calibrated\)
%   qc_flag    optional, the table's QC_flag column (1 good, 0 failed); without it
%              only explicit exclude decisions count
%   slow_ex    optional, the table's SlowFlow_exclude column (1: default exclude)
%   tbreak_ex  optional, the table's TimeBreak_exclude column (1: default exclude; NaN: no
%              check in that row's classifier, qc_flag applies)
% ex is a double column (0/1) the length of filenames; ndec counts the exclude
% decisions in the file (some may name files not in the table).
% See classifier_dev\review\CRUISE_REVIEW_GUIDE.md.
%
% Nov 2026; Dec 2026: flow-QC failures and mostly-slow-flow files excluded by default;
% 24 Dec 2026: per-bin flow faults and record breaks replace the old QC where checked

filenames = cellstr(filenames);
ex = zeros(numel(filenames), 1); ndec = 0;
st = repmat({''}, numel(filenames), 1); % each file's review status ('' = none)
if isfile(decfile)
    if ~exist('review_decisions', 'file')
        addpath(fullfile(fileparts(mfilename('fullpath')), 'classifier_dev', 'review'))
    end
    T = review_decisions(decfile);
    ndec = sum(strcmp(T.status, 'exclude'));
    [has, k] = ismember(filenames, T.file);
    st(has) = T.status(k(has));
end
ex(strcmp(st, 'exclude')) = 1;
old = true(numel(filenames), 1); % rows where the old file-level QC still applies
if nargin >= 5 && ~isempty(tbreak_ex)
    tbe = double(tbreak_ex(:)); old = isnan(tbe);
    ex(tbe == 1 & strcmp(st, '')) = 1; % record broken early, no review status: default exclude
end
if nargin >= 3 && ~isempty(qc_flag)
    qc = double(qc_flag(:));
    ex(old & qc == 0 & strcmp(st, '')) = 1; % old flow QC failed (unchecked rows), no review status: default exclude
end
if nargin >= 4 && ~isempty(slow_ex)
    ex(double(slow_ex(:)) == 1 & strcmp(st, '')) = 1; % mostly slow flow, no review status: default exclude
end
end
