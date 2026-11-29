function [class, info] = apply_class_rules(class, info, F, sig, G, field)
% function [class, info] = apply_class_rules(class, info, F, sig, G, field)
% Unassign every event that does not meet its class's rules (class_rules), whichever
% route gave it the class. Run at the end of assign_class_v2 and again at the end of
% assign_class_discrete (classifier review step 1, Nov 2026).
%
% G     - class_rules references (default info.rule_ref; the preserved wrapper passes a
%         copy with its own routes marked)
% field - info field for the counts (default 'rule_fail'): events unassigned per class,
%         codes 0-11 (info.(field)(k + 1) for class k)
% info.trace.rule_fail marks every event unassigned here (by either call). Euk with Syn
% below the Euk chl-size line join info.trace.euksyn_lowchl (flag 1), as in the main rule.
%
% Nov 2026, classifier review

if nargin < 5 || isempty(G)
    if ~isfield(info, 'rule_ref'), return, end
    G = info.rule_ref;
end
if nargin < 6, field = 'rule_fail'; end
n = numel(class);
M = class_rules(F, G, sig);
c = double(class(:));
ok = M(sub2ind(size(M), (1:n)', c + 1));
fail = ~ok;
info.(field) = accumarray(c(fail) + 1, 1, [12 1])';
if ~isfield(info, 'trace') || ~isfield(info.trace, 'rule_fail'), info.trace.rule_fail = false(n, 1); end
info.trace.rule_fail = info.trace.rule_fail | fail;
if any(fail & c == 5) && ~isempty(G.euk_line)
    low = fail & c == 5 & F.BL3 - (G.euk_line(1) + G.euk_line(2) * F.size) < -sig.euksyn_max_chl_below_euk;
    if ~isfield(info.trace, 'euksyn_lowchl'), info.trace.euksyn_lowchl = false(n, 1); end
    info.trace.euksyn_lowchl = info.trace.euksyn_lowchl | low;
end
class(fail) = 0;
end
