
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
nSourceBands = size(freq_ranges, 1);

%% Build the session matrix, then merge repeated sessions of each pair
% MI_session: one row per session.
% MI_zscore: one row per independent animal pair (the statistical unit).
MI_session = nan(nSessions, nSourceBands);
for session_n = 1:nSessions
    session_values = mi_structure(session_n).mi_global_per_freq(:, 2);
    assert(numel(session_values) == nSourceBands, ...
        'Session %d has a different number of frequency bands.', session_n);
    MI_session(session_n, :) = session_values(:)';
end

% Keep only delta, 5-6 Hz, and 7-12 Hz. Some saved files call the delta
% range 1-4 Hz and others 1-5 Hz, so use whichever is present.
delta_band_n = find(freq_ranges(:, 1) == 1 & ...
    ismember(freq_ranges(:, 2), [4 5]), 1);
five_six_band_n = find(all(freq_ranges == [5 6], 2), 1);
theta_band_n = find(all(freq_ranges == [7 12], 2), 1);
assert(~isempty(delta_band_n) && ~isempty(five_six_band_n) && ...
    ~isempty(theta_band_n), ...
    'Required delta, 5-6 Hz, or 7-12 Hz frequency band is missing.');

selected_bands = [delta_band_n five_six_band_n theta_band_n];
MI_session = MI_session(:, selected_bands);
freq_ranges = freq_ranges(selected_bands, :);
freq_centers = mean(freq_ranges, 2);
% Use the requested display label for delta even when the saved source
% range is encoded as 1-4 Hz.
freq_band_names = {'Delta (1-5 Hz)', '5-6 Hz', 'Theta (7-12 Hz)'};
nBands = numel(selected_bands);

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
reference_band_n = 1;
comparison_bands = [2 3];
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

%% Complementary session-level linear mixed-effects analysis
% This analysis retains all sessions. Frequency band is a fixed effect;
% random intercepts account for sessions nested within animal pairs.
pair_long = repelem(session_pair_id, nBands);
session_long = repelem((1:nSessions)', nBands);
band_long = repmat((1:nBands)', nSessions, 1);
mi_long = reshape(MI_session', [], 1);

band_model_names = {'Delta', 'FiveSixHz', 'Theta'};
lme_data = table(mi_long, ...
    categorical(pair_long), ...
    categorical(session_long), ...
    categorical(band_long, 1:nBands, band_model_names), ...
    'VariableNames', {'MI', 'Pair', 'Session', 'FrequencyBand'});
lme_data = lme_data(~isnan(lme_data.MI), :);

session_lme = fitlme(lme_data, ...
    'MI ~ FrequencyBand + (1|Pair) + (1|Pair:Session)', ...
    'FitMethod', 'REML', 'DummyVarCoding', 'reference');
session_lme_anova = anova(session_lme, ...
    'DFMethod', 'satterthwaite');

disp(' ')
disp('Session-level mixed-effects model across frequency bands')
disp('---------------------------------------------------------')
disp(session_lme_anova)

% With Delta as the first categorical level, the two FrequencyBand
% coefficients are the planned 5-6 Hz-minus-delta and theta-minus-delta
% contrasts. Use Satterthwaite degrees of freedom and apply Holm
% correction across these two tests.
[lme_beta, ~, lme_beta_stats] = fixedEffects( ...
    session_lme, 'DFMethod', 'satterthwaite');
lme_beta_names = string(session_lme.Coefficients.Name);
is_band_contrast = startsWith(lme_beta_names, 'FrequencyBand_');
assert(sum(is_band_contrast) == 2, ...
    'Expected two mixed-model frequency-band contrasts against delta.');

lme_comparison_names = [ ...
    "5-6 Hz vs Delta (1-5 Hz)"; ...
    "Theta (7-12 Hz) vs Delta (1-5 Hz)"];
lme_p_raw = lme_beta_stats.pValue(is_band_contrast);
lme_p_holm = local_holm_adjust(lme_p_raw);
lme_posthoc_results = table(lme_comparison_names, ...
    lme_beta(is_band_contrast), ...
    lme_beta_stats.SE(is_band_contrast), ...
    lme_beta_stats.tStat(is_band_contrast), ...
    lme_beta_stats.DF(is_band_contrast), ...
    lme_p_raw, lme_p_holm, ...
    'VariableNames', {'Comparison', 'Estimate', 'SE', 'TStatistic', ...
                      'DF', 'PRaw', 'PHolm'});

disp(' ')
disp('Session-level mixed-model contrasts against delta')
disp('-------------------------------------------------')
disp(lme_posthoc_results)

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
