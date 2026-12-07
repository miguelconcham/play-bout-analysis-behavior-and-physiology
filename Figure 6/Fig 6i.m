
%% LOAD DATA
saving_folder = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology\Data\Analysis results\Theta psth'];

disp('loading')
load(fullfile(saving_folder, ...
    'mi_structure_20bins_delta_by_frequency_extended.mat'), 'mi_structure');

%% Session and frequency information
% The rows of mi_structure are recording sessions. Sessions 4/5 belong to
% one animal pair and sessions 6/7 belong to another animal pair.
% Change this vector if the order of mi_structure changes.
session_pair_id = [1 2 3 4 4 5 5]';

nSessions = numel(mi_structure);
assert(numel(session_pair_id) == nSessions, ...
    ['session_pair_id must contain one pair ID per mi_structure session ' ...
     '(%d IDs for the currently loaded file).'], nSessions);

freq_ranges = mi_structure(1).freq_pow_range;
freq_centers = mean(freq_ranges, 2);
freq_band_names = { ...
    'Delta (1-4 Hz)', ...
    '(4-6 Hz)', ...
    '(5-6 Hz)', ...
    '(6-12 Hz)', ...
    '(7-12 Hz)', ...
    '(12-20 Hz)', ...
    '(20-40 Hz)'};

nBands = size(freq_ranges, 1);
assert(numel(freq_band_names) == nBands, ...
    'freq_band_names must contain one label per frequency band.');

%% Build the session matrix, then merge repeated sessions of each pair
% MI_session: one row per session.
% MI_zscore: one row per independent animal pair (the statistical unit).
MI_session = nan(nSessions, nBands);
for session_n = 1:nSessions
    session_values = mi_structure(session_n).mi_global_per_freq(:, 2);
    assert(numel(session_values) == nBands, ...
        'Session %d has a different number of frequency bands.', session_n);
    MI_session(session_n, :) = session_values(:)';
end

% Frequency band 2 is intentionally excluded from Figure 6i and all of
% its statistics. Remove the corresponding column and metadata together.
excluded_band_n = 2;
MI_session(:, excluded_band_n) = [];
freq_ranges(excluded_band_n, :) = [];
freq_centers(excluded_band_n) = [];
freq_band_names(excluded_band_n) = [];
nBands = size(MI_session, 2);

pair_ids = unique(session_pair_id, 'stable');
nPairs = numel(pair_ids);
MI_zscore = nan(nPairs, nBands);

for pair_n = 1:nPairs
    is_this_pair = session_pair_id == pair_ids(pair_n);
    MI_zscore(pair_n, :) = mean(MI_session(is_this_pair, :), 1, 'omitnan');
end

%% Population summary across independent pairs
mean_mi = mean(MI_zscore, 1, 'omitnan');
n_per_band = sum(~isnan(MI_zscore), 1);
sem_mi = std(MI_zscore, 0, 1, 'omitnan') ./ sqrt(n_per_band);
ci95_mi = nan(1, nBands);
has_ci = n_per_band > 1;
ci95_mi(has_ci) = tinv(0.975, n_per_band(has_ci) - 1) .* sem_mi(has_ci);

%% Fig 6I
figure
hold on
[sorted_centers, sorted_order] = sort(freq_centers);

% Each gray line is now one animal pair, not one recording session.
for pair_n = 1:nPairs
    plot(sorted_centers, MI_zscore(pair_n, sorted_order), '-o', ...
        'Color', [.7 .7 .7], 'LineWidth', 1)
end

errorbar(sorted_centers, mean_mi(sorted_order), ci95_mi(sorted_order), ...
    '-ko', 'LineWidth', 3, 'MarkerFaceColor', 'k', 'MarkerSize', 8)

xlabel('Frequency (Hz)')
ylabel('MI z-score')
title('Population synchrony spectrum')
xlim([min(freq_centers)-1 max(freq_centers)+1])
xticks(sorted_centers)
xticklabels(freq_band_names(sorted_order))
box off
set(gca, 'FontSize', 14)

y_lim = ylim;
for sorted_n = 1:nBands
    band_n = sorted_order(sorted_n);
    values = MI_zscore(:, band_n);
    values = values(~isnan(values));
    if numel(values) > 1 && signrank(values) < 0.05
        text(sorted_centers(sorted_n), y_lim(2) + 1, '*')
    end
end
ylim([y_lim(1) y_lim(2) + 2])
plot(xlim, [0 0], ':k')
plot(xlim, [2 2], ':k')

%% Repeated-measures statistics across frequency bands
% Only complete pairs can enter MATLAB's repeated-measures ANOVA.
complete_pairs = all(~isnan(MI_zscore), 2);
MI_complete = MI_zscore(complete_pairs, :);
assert(size(MI_complete, 1) >= 2, ...
    'At least two animal pairs with all frequency bands are required.');

band_variable_names = compose('Band%d', 1:nBands);
rm_data = array2table(MI_complete, 'VariableNames', band_variable_names);
% Categorical makes this an omnibus band effect (nBands - 1 df), rather
% than a one-df linear trend across the arbitrary band numbers.
within_design = table(categorical((1:nBands)'), ...
    'VariableNames', {'FrequencyBand'});

rm_model = fitrm(rm_data, sprintf('Band1-Band%d ~ 1', nBands), ...
    'WithinDesign', within_design);
rm_anova = ranova(rm_model, 'WithinModel', 'FrequencyBand');

disp(' ')
disp('Repeated-measures ANOVA across frequency bands')
disp('------------------------------------------------')
disp(rm_anova)

%% Planned paired post-hoc comparisons against delta
% A two-level repeated-measures comparison is a paired t-test. Here it is
% applied to pair-level means and followed by Holm correction for testing
% the two planned contrasts: delta vs 5-6 Hz and delta vs 7-12 Hz theta.
reference_band_n = find(all(freq_ranges == [1 4], 2), 1);
low_theta_band_n = find(all(freq_ranges == [5 6], 2), 1);
theta_band_n = find(all(freq_ranges == [7 12], 2), 1);
assert(~isempty(reference_band_n) && ~isempty(low_theta_band_n) && ...
    ~isempty(theta_band_n), ...
    'Required 1-4, 5-6, or 7-12 Hz frequency band is missing.');

comparison_bands = [low_theta_band_n theta_band_n];
nComparisons = numel(comparison_bands);

p_raw = nan(nComparisons, 1);
t_stats = nan(nComparisons, 1);
degrees_freedom = nan(nComparisons, 1);
n_complete_pairs = zeros(nComparisons, 1);
comparison_names = strings(nComparisons, 1);

for comparison_n = 1:nComparisons
    band_n = comparison_bands(comparison_n);
    valid_pairs = ~isnan(MI_zscore(:, reference_band_n)) & ...
        ~isnan(MI_zscore(:, band_n));
    differences = MI_zscore(valid_pairs, band_n) - ...
        MI_zscore(valid_pairs, reference_band_n);

    n_complete_pairs(comparison_n) = numel(differences);
    comparison_names(comparison_n) = sprintf('%s vs %s', ...
        freq_band_names{band_n}, freq_band_names{reference_band_n});

    if numel(differences) >= 2
        [~, p_raw(comparison_n), ~, stats] = ttest(differences);
        t_stats(comparison_n) = stats.tstat;
        degrees_freedom(comparison_n) = stats.df;
    end
end

p_holm = local_holm_adjust(p_raw);
posthoc_results = table(comparison_names, n_complete_pairs, t_stats, ...
    degrees_freedom, p_raw, p_holm, ...
    'VariableNames', {'Comparison', 'NPairs', 'TStatistic', 'DF', ...
                      'PRaw', 'PHolm'});

disp(' ')
disp('Planned pair-level post-hoc comparisons against delta')
disp('------------------------------------------------------')
disp(posthoc_results)

function adjusted_p = local_holm_adjust(p_values)
%LOCAL_HOLM_ADJUST Holm step-down family-wise error correction.
adjusted_p = nan(size(p_values));
valid = ~isnan(p_values);
valid_p = p_values(valid);
if isempty(valid_p)
    return
end

[sorted_p, order] = sort(valid_p);
nTests = numel(sorted_p);
sorted_adjusted = (nTests - (1:nTests)' + 1) .* sorted_p;
sorted_adjusted = min(1, cummax(sorted_adjusted));

unsorted_adjusted = nan(nTests, 1);
unsorted_adjusted(order) = sorted_adjusted;
adjusted_p(valid) = unsorted_adjusted;
end
