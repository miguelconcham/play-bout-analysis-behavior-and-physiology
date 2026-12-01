function [adjusted, method] = adjust_comparison_p(raw_p, method)
%ADJUST_COMPARISON_P  Multiple-comparison adjustment for one family.
%
% Non-finite raw p-values stay out of the family. method is one of:
%   'holm'        Holm-Bonferroni. This is the default. It controls the
%                 family-wise error rate without assuming the tests are
%                 independent.
%   'holm-sidak'  Step-down Sidak. The family-wise error is exact when the
%                 tests are independent.
%   'bonferroni'  Single-step Bonferroni. It controls the family-wise
%                 error rate without assuming independence.
%   'bh'          Benjamini-Hochberg. It controls the false-discovery rate
%                 when the tests are independent or positively dependent.
% The adjusted values cannot decrease as the raw p increases, and they
% are capped at 1. One finite p is returned unchanged.

if nargin < 2 || isempty(method)
    method = 'holm';
end
method = canonical_comparison_method(method);
adjusted = nan(size(raw_p));
usable = isfinite(raw_p);
p = raw_p(usable);
p = p(:);
n_tests = numel(p);
if n_tests == 0
    return
end
p = min(max(p, 0), 1);
[sorted_p, order] = sort(p);
sorted_adjusted = zeros(n_tests, 1);
if strcmp(method, 'bh')
    for rank = n_tests:-1:1
        candidate = sorted_p(rank) * n_tests / rank;
        if rank < n_tests && sorted_adjusted(rank + 1) < candidate
            candidate = sorted_adjusted(rank + 1);
        end
        if candidate > 1
            candidate = 1;
        end
        sorted_adjusted(rank) = candidate;
    end
else
    running_max = 0;
    for rank = 1:n_tests
        remaining = n_tests - rank + 1;
        switch method
            case 'holm'
                this_adjusted = remaining * sorted_p(rank);
            case 'holm-sidak'
                this_adjusted = 1 - (1 - sorted_p(rank)) ^ remaining;
            otherwise
                this_adjusted = n_tests * sorted_p(rank);
        end
        if this_adjusted < running_max
            this_adjusted = running_max;
        end
        if this_adjusted > 1
            this_adjusted = 1;
        end
        running_max = this_adjusted;
        sorted_adjusted(rank) = this_adjusted;
    end
end
unsorted = nan(n_tests, 1);
unsorted(order) = sorted_adjusted;
adjusted(usable) = unsorted;
end


function method = canonical_comparison_method(method)
if ~ischar(method)
    method = char(method);
end
method = lower(strtrim(method));
switch method
    case {'holm', 'holm-bonferroni'}
        method = 'holm';
    case {'holm-sidak', 'sidak', 'holm_sidak'}
        method = 'holm-sidak';
    case 'bonferroni'
        method = 'bonferroni';
    case {'bh', 'fdr', 'benjamini-hochberg'}
        method = 'bh';
    otherwise
        error('adjust_comparison_p:method', ...
            ['Comparison correction must be ''holm'', ''holm-sidak'', ', ...
            '''bonferroni'', or ''bh''.']);
end
end
