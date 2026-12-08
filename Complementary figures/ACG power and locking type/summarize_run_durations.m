function [stats, lines] = summarize_run_durations(all_duration, shuffle_duration, areas, threshold_s)
%SUMMARIZE_RUN_DURATIONS  Report run-level duration statistics by area.
%
% all_duration and shuffle_duration are cell arrays with one duration
% vector per area. Only finite, positive durations are included. "Below"
% uses a strict threshold, so a run lasting exactly threshold_s is not
% counted below it.

if nargin < 4 || isempty(threshold_s)
    threshold_s = 0.5;
end
if ~iscell(all_duration) || ~iscell(shuffle_duration) || ~iscell(areas) ...
        || numel(all_duration) ~= numel(areas) ...
        || numel(shuffle_duration) ~= numel(areas)
    error('summarize_run_durations:groups', ...
        'Duration inputs and areas must be equally sized cell arrays.');
end
if ~isscalar(threshold_s) || ~isfinite(threshold_s) || threshold_s <= 0
    error('summarize_run_durations:threshold', ...
        'threshold_s must be one finite positive scalar.');
end

population = {'All firing runs', 'ACG shuffle runs'};
groups = {all_duration, shuffle_duration};
scope = cell(0, 1);
area = cell(0, 1);
n_runs = zeros(0, 1);
minimum_s = zeros(0, 1);
q1_s = zeros(0, 1);
median_s = zeros(0, 1);
q3_s = zeros(0, 1);
maximum_s = zeros(0, 1);
iqr_s = zeros(0, 1);
mean_s = zeros(0, 1);
sd_s = zeros(0, 1);
n_below = zeros(0, 1);
percent_below = zeros(0, 1);
lines = cell(0, 1);

for i_population = 1:numel(population)
    by_area = groups{i_population};
    pooled = pool_durations(by_area);
    [scope, area, n_runs, minimum_s, q1_s, median_s, q3_s, maximum_s, ...
        iqr_s, mean_s, sd_s, n_below, percent_below] = append_row( ...
        scope, area, n_runs, minimum_s, q1_s, median_s, q3_s, maximum_s, ...
        iqr_s, mean_s, sd_s, n_below, percent_below, population{i_population}, ...
        'All areas', pooled, threshold_s);
    lines{end + 1} = population{i_population}; %#ok<AGROW>
    lines{end + 1} = format_duration_line('All areas', pooled, threshold_s); %#ok<AGROW>
    for i_area = 1:numel(areas)
        values = clean_durations(by_area{i_area});
        [scope, area, n_runs, minimum_s, q1_s, median_s, q3_s, maximum_s, ...
            iqr_s, mean_s, sd_s, n_below, percent_below] = append_row( ...
            scope, area, n_runs, minimum_s, q1_s, median_s, q3_s, maximum_s, ...
            iqr_s, mean_s, sd_s, n_below, percent_below, population{i_population}, ...
            areas{i_area}, values, threshold_s);
        lines{end + 1} = format_duration_line(areas{i_area}, values, threshold_s); %#ok<AGROW>
    end
end

threshold_column = repmat(threshold_s, numel(n_runs), 1);
stats = table(scope, area, n_runs, minimum_s, q1_s, median_s, q3_s, ...
    maximum_s, iqr_s, mean_s, sd_s, n_below, percent_below, threshold_column, ...
    'VariableNames', {'population', 'area', 'n_runs', 'minimum_s', 'q1_s', ...
    'median_s', 'q3_s', 'maximum_s', 'iqr_s', 'mean_s', 'sd_s', ...
    'n_below_threshold', 'percent_below_threshold', 'threshold_s'});
end


function pooled = pool_durations(groups)
pooled = zeros(0, 1);
for i = 1:numel(groups)
    pooled = [pooled; clean_durations(groups{i})]; %#ok<AGROW>
end
end


function values = clean_durations(values)
values = double(values(:));
values = values(isfinite(values) & values > 0);
end


function [scope, area, n_runs, minimum_s, q1_s, median_s, q3_s, maximum_s, ...
    iqr_s, mean_s, sd_s, n_below, percent_below] = append_row( ...
    scope, area, n_runs, minimum_s, q1_s, median_s, q3_s, maximum_s, ...
    iqr_s, mean_s, sd_s, n_below, percent_below, this_scope, this_area, ...
    values, threshold_s)

summary = duration_summary(values, threshold_s);
scope{end + 1, 1} = this_scope;
area{end + 1, 1} = this_area;
n_runs(end + 1, 1) = summary.n;
minimum_s(end + 1, 1) = summary.minimum;
q1_s(end + 1, 1) = summary.q1;
median_s(end + 1, 1) = summary.median;
q3_s(end + 1, 1) = summary.q3;
maximum_s(end + 1, 1) = summary.maximum;
iqr_s(end + 1, 1) = summary.iqr;
mean_s(end + 1, 1) = summary.mean;
sd_s(end + 1, 1) = summary.sd;
n_below(end + 1, 1) = summary.n_below;
percent_below(end + 1, 1) = summary.percent_below;
end


function summary = duration_summary(values, threshold_s)
values = sort(clean_durations(values));
summary.n = numel(values);
summary.minimum = NaN;
summary.q1 = NaN;
summary.median = NaN;
summary.q3 = NaN;
summary.maximum = NaN;
summary.iqr = NaN;
summary.mean = NaN;
summary.sd = NaN;
summary.n_below = 0;
summary.percent_below = NaN;
if isempty(values)
    return
end
summary.minimum = values(1);
summary.q1 = linear_quantile(values, 0.25);
summary.median = linear_quantile(values, 0.50);
summary.q3 = linear_quantile(values, 0.75);
summary.maximum = values(end);
summary.iqr = summary.q3 - summary.q1;
summary.mean = mean(values);
summary.sd = std(values);
summary.n_below = sum(values < threshold_s);
summary.percent_below = 100 * summary.n_below / summary.n;
end


function value = linear_quantile(sorted_values, probability)
if numel(sorted_values) == 1
    value = sorted_values(1);
    return
end
position = 1 + (numel(sorted_values) - 1) * probability;
lower = floor(position);
upper = ceil(position);
weight = position - lower;
value = sorted_values(lower) + weight * ...
    (sorted_values(upper) - sorted_values(lower));
end


function line = format_duration_line(label, values, threshold_s)
summary = duration_summary(values, threshold_s);
line = sprintf(['%s: n = %d, minimum = %.6g s, Q1 = %.6g s, median = %.6g s, ' ...
    'Q3 = %.6g s, maximum = %.6g s, IQR = %.6g s, mean = %.6g s, ' ...
    'SD = %.6g s, below %.0f ms = %d (%.3g%%).'], ...
    label, summary.n, summary.minimum, summary.q1, summary.median, ...
    summary.q3, summary.maximum, summary.iqr, summary.mean, summary.sd, ...
    1000 * threshold_s, summary.n_below, summary.percent_below);
end
