function test_summarize_run_durations
%TEST_SUMMARIZE_RUN_DURATIONS  Checks pooled and area run-duration summaries.

this_dir = fileparts(mfilename('fullpath'));
addpath(this_dir)

all_duration = {[0.3; 0.5; 1.0; NaN; -1], [0.2; 2.0]};
shuffle_duration = {[0.3; 1.0], [2.0]};
[stats, lines] = summarize_run_durations( ...
    all_duration, shuffle_duration, {'DR', 'SC'}, 0.5);

assert(height(stats) == 6, 'The summary did not contain pooled and area rows.');
all_pooled = strcmp(stats.population, 'All firing runs') ...
    & strcmp(stats.area, 'All areas');
assert(nnz(all_pooled) == 1, 'The pooled all-run row is missing.');
row = stats(all_pooled, :);
assert(row.n_runs == 5, 'Invalid durations entered the run count.');
assert(abs(row.minimum_s - 0.2) < 1e-12, 'The shortest duration is wrong.');
assert(abs(row.q1_s - 0.3) < 1e-12, 'The first quartile is wrong.');
assert(abs(row.median_s - 0.5) < 1e-12, 'The median is wrong.');
assert(abs(row.q3_s - 1.0) < 1e-12, 'The third quartile is wrong.');
assert(abs(row.maximum_s - 2.0) < 1e-12, 'The longest duration is wrong.');
assert(row.n_below_threshold == 2, ...
    'A run equal to 500 ms was incorrectly counted below 500 ms.');
assert(abs(row.percent_below_threshold - 40) < 1e-12, ...
    'The percentage below threshold is wrong.');

shuffle_pooled = strcmp(stats.population, 'ACG shuffle runs') ...
    & strcmp(stats.area, 'All areas');
assert(stats.n_runs(shuffle_pooled) == 3, 'The shuffle run count is wrong.');
assert(numel(lines) == 8, 'The text report has the wrong number of lines.');

disp('test_summarize_run_durations passed')
end
