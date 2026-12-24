function [ex, ndec] = review_exclude_column(filenames, decfile, qc_flag, slow_ex)
% function [ex, ndec] = review_exclude_column(filenames, decfile, qc_flag, slow_ex)
% Review_exclude for an Attune table: 1 for files excluded in the class review, 0
% otherwise. The final post-review flag: AttuneTable keeps every row, and the EDI
% tables leave out rows with Review_exclude = 1 (generate_attune_table_EDI_*).
% A file is excluded when
%   - it is marked "exclude" in the class review (review_decisions.csv, written by the
%     cruise review page), or
%   - it failed the flow QC (qc_flag 0: FCSfileinfo QC_flag, SSC A/H median >= 1.5,
%     std >= 2 or event times running backwards) and has no review status: exclude is
%     the default for these, as on the review page. Any status the reviewer chooses
%     (OK, problem, needs another look) overrides the default.
%   - it has more than the classifier's cutoff of its run time in slow-flow bins (slow_ex 1:
%     AttuneTable SlowFlow_exclude) and has no review status: also default exclude.
%   filenames  FCS file names (the table's Filename column)
%   decfile    path to review_decisions.csv (normally <cruise>\bead_calibrated\)
%   qc_flag    optional, the table's QC_flag column (1 good, 0 failed); without it
%              only explicit exclude decisions count
%   slow_ex    optional, the table's SlowFlow_exclude column (1: default exclude)
% ex is a double column (0/1) the length of filenames; ndec counts the exclude
% decisions in the file (some may name files not in the table).
% See classifier_dev\review\CRUISE_REVIEW_GUIDE.md.
%
% Nov 2026; Dec 2026: flow-QC failures and mostly-slow-flow files excluded by default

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
if nargin >= 3 && ~isempty(qc_flag)
    qc = double(qc_flag(:));
    ex(qc == 0 & strcmp(st, '')) = 1; % flow QC failed, no review status: default exclude
end
if nargin >= 4 && ~isempty(slow_ex)
    ex(double(slow_ex(:)) == 1 & strcmp(st, '')) = 1; % mostly slow flow, no review status: default exclude
end
end
