% Plot_acg_population_nonoscillatory_description
% All neurons together, on a logit scale, from a saved ACG shuffle.
% This script adds the non-oscillatory gamma and difference-of-exponentials
% features from acg_nonoscillatory_components, plus the positive-lag peak
% amplitude and area under the curve. PCA, t-SNE, and the two-group split
% use the oscillatory features only. The non-oscillatory features stay for
% the group comparisons, the counts, the ANOVAs, the classifier, and the
% power models. Saved files use different names from
% Plot_acg_population_logit and from Plot_acg_population_nonoscillatory, so
% those scripts' prep files, model caches, neuron tables, summaries, and
% figures are left in place.
%
% Overlap is the standard method. Section 1 loads a saved shuffle
% checkpoint and builds the matrices and feature_table. Set
% n_shuffles_choice in section 1 to 500 or 2000. When more than one copy
% of that count is saved, including a _v2 file from a locked checkpoint,
% the newest file is used and the command window names the others.
% Section 2 runs PCA, t-SNE, and the two-group split.
% Section 3 keeps cluster 1 of cluster_method, the higher-modulation group.
% cluster_method is 'ward' or 'kmeans'. Ward is the default.
% Section 4 only draws. After section 3 has run, edit section 4 and run
% that section alone. area_comparison_areas, at the start of that section,
% is the list of areas in the one-way and two-factor area ANOVAs. Those
% ANOVAs keep a feature when oscillatory and non-oscillatory neurons
% differ on the high-power value, or when high and low power differ
% in the neurons that entered the split.
% classify_on_observed_acg, at the start of section 1, chooses the
% features used to split oscillatory neurons and to train the lock-type
% classifiers. false uses the percentile logit. true uses the
% Gaussian-filtered observed autocorrelogram. compare_power_on_observed_acg,
% at the start of section 4, is independent. It chooses the high-versus-low
% mean autocorrelogram, the autocorrelogram spectra, and the paired feature
% differences. false draws the percentile-logit images. true draws the
% Gaussian-filtered observed curves.
% Section 7 counts runs per neuron and spikes per run in DR, SC, LPAG,
% VLPAG, and DLPAG. The lower row of each figure keeps only the runs that
% enter the ACG shuffle. It can run after section 1.
% Section 8 draws one example neuron. Set plot_one_neuron_only to true
% and detail_neuron_id to the id printed on an example figure, then run
% that section alone. The figure marks peaks and troughs. The text file
% named for that neuron holds every feature.
%
% Set output_folder in the workspace before running a section. That path is
% where each figure and analysis_summary_nonosc_description.txt are written. This script does
% not choose it. The neuron table, the population matrices, and the
% lock-type model cache are written to
% Data\Analysis results\acg population nonoscillatory description. The files are
% acg_population_nonosc_description_prep.mat, lock_type_model_cache_nonosc_description.mat,
% oscillatory_neuron_labels_nonosc_description.csv, and analysis_summary_nonosc_description.txt.
% Figure files are prefixed with nonosc_description_. Each saved figure is
% named Section XX Figure YYY, then its current name. XX is the script
% section. YYY counts every figure in the run, and does not restart in
% each section. Section 1 sets that count back to zero. This script does not read or
% write the files saved by Plot_acg_population_logit or
% Plot_acg_population_nonoscillatory.
% area_comparison_areas, n_example_neurons, n_neurons_per_figure,
% example_smooth_half_s, example_skip_abs_lag_s, and
% plot_example_neurons_only are set at the start of section 4.
% area_comparison_areas chooses which areas enter the area ANOVAs.
% n_example_neurons chooses how many of the strongest
% oscillatory neurons are drawn. The examples also keep the strongest
% oscillatory neuron from each analysed area except VLPAG, so that count
% can be larger than n_example_neurons. n_neurons_per_figure is how many
% neurons go on each figure. Each neuron is one column: both
% autocorrelograms on the top row, both shuffle percentiles on the bottom
% row. The example autocorrelogram uses the same Gaussian as the
% percentile estimate: example_smooth_half_s is 0.06 s and the standard
% deviation is one quarter of that, 15 ms. Lags within
% example_skip_abs_lag_s of zero, 20 ms, stay unsmoothed. The percentile
% row is the stored percentile and is not smoothed again.
% plot_example_neurons_only draws those neurons and leaves the other
% section 4 figures unrun.
% Section 4 also draws the all-runs autocorrelogram by lock type, once
% for oscillatory neurons and once for non-oscillatory neurons. Trough,
% peak, and unlocked neurons are one column each. The image of those
% neurons is above their mean, and the band is the 95% confidence
% interval of that mean.
% compare_power_on_observed_acg is also set at the start of section 4.
% false draws the percentile-logit high and low images, the lock-type
% figures, the autocorrelogram spectra, and the paired feature
% differences from the percentile features. true draws the
% Gaussian-filtered observed autocorrelogram for those same figures and
% the paired feature differences from those observed features. The
% lock-type figures then use the all-runs observed curve. It does not
% change classify_on_observed_acg.
% Section 4 also draws the power spectrum of that same autocorrelogram
% for oscillatory neurons. The spectrum uses lags after 100 ms. Each
% figure has two columns. The left column is that power.
% normalize_spectrum_like_score selects the scaling. 'none', the default,
% leaves the power unnormalized. 'mean' divides each spectrum by the mean
% power of its full transform, through the Nyquist frequency, the same
% mean OscillationScore uses. High power and low power each use their own
% mean. A bar inside the mean panel marks that range only for 'mean'.
% The right column subtracts a fixed aperiodic fit from the unnormalized
% power. The fit is an offset
% minus an exponent times log10(frequency), repeated on the frequencies
% that sit on that background, so an oscillatory peak stays. The plotted
% value is log10 power minus that fit. The first figure puts every
% neuron in an image above the mean, with the 95% confidence interval of
% that mean. The second figure stacks the high-power image, the
% low-power image, and the two means with their confidence intervals.
% Section 4 also draws one summary of the paired high-versus-low tests
% for the oscillatory neurons and one for the non-oscillatory neurons.
% Each summary keeps a feature when its adjusted p is below 0.05.
% Oscillatory features are the top subplot and non-oscillatory features
% are the bottom subplot. The bars are the high-power and low-power means
% after z-scoring that feature across the complete pairs. Stars use that
% adjusted p. comparison_correction chooses the adjustment for these
% high-versus-low tests and for the oscillatory versus non-oscillatory
% tests. 'holm' is the default: Holm-Bonferroni. The features come from
% the same neurons, so the tests are not independent, and Holm does not
% assume that they are. 'holm-sidak' is the step-down Sidak adjustment
% and assumes independence. 'bonferroni' is single-step Bonferroni.
% 'bh' is Benjamini-Hochberg.
% classifier_method is set just before the lock-type classifier.
% The default is naive Bayes, LDA, and a medium Gaussian SVM.
% 'all' adds the tree and multinomial logit. One name keeps that classifier.
% The features are those whose lock-type ANOVA has Holm-Sidak p below 0.05
% in all classified neurons or in the oscillatory neurons only.
% Oscillatory features and non-oscillatory features are separate comparisons.
% Each t-test, paired t-test, and ANOVA figure corrects only within its group.
% Each classifier is naive Bayes, LDA, or a medium Gaussian SVM. Each one is
% trained twice, with inverse-frequency weights and with equal weights, on
% every trough, peak, and unlocked neuron and again on the oscillatory
% neurons only. A joint model mixes the two class probabilities. The mix
% uses each model's training-fold accuracy and the ACG features only.
% n_accuracy_permutations label shuffles are drawn once per population and
% reused for all nine models. The default is 1000. The model accuracy is
% the mean of the three lock-type accuracies. A bar is filled when that
% permutation p is below 0.05. A finished fit is written to
% lock_type_model_cache_nonosc_description.mat under Analysis results\acg population nonoscillatory description. The same code version,
% features, neurons, and permutation count load that file instead of
% fitting again. lock_model_cache_version is 1 for this fit.
% A second prediction uses those same features. Its first model separates
% unlocked neurons from locked neurons, where locked means peak or trough.
% Its second model separates peak from trough and uses only those two
% types. Both models use naive Bayes, LDA, and a medium Gaussian SVM, with
% the same weighted, unweighted, and joint fits. Each model is run for all
% classified neurons in its stage, and again for the oscillatory neurons.
% That fit is written to
% lock_stage_model_cache_nonosc_description.mat. stage_model_cache_version
% is 1.
%
% Every matrix shares one row order. Row i of imagesc_logit.sum.all is
% the same neuron as row i of imagesc_logit.sum.power_high, power_low,
% and the rate-ratio matrices. neuron_type{i} is that neuron's lock group:
% 'trough', 'peak', 'nonentrained' (unlocked), or '' when it was not
% classified. sort_score.* is the mean percentile from 200 to 400 ms.
% Row 1 is the highest all-runs sum-to-1 score.
%
% Section 2 builds ACG features from the high-power sum-to-1 logit and
% splits the neurons with Ward and k-means. PCA, t-SNE, k-means, and
% Ward use only the oscillatory columns: the six original modulation
% features plus frequency, persistence, and the two peaks and two
% troughs. Non-oscillatory features do not enter that split or the
% oscillatory group. They remain in the group comparisons, the lock-type
% and area counts, the ANOVAs, and the models. cluster_method chooses
% which split is kept. Ward is the default. Cluster 1 of that split is
% the higher-modulation group.
% Section 2 also draws one summary of the unpaired t-tests between those
% two groups. The top subplot stacks the oscillatory features whose
% adjusted p is below 0.05. The bottom subplot does the same for the
% non-oscillatory features. Each feature is two bars side by side, the
% mean of each group, with that feature's neurons as dots and no violin.
% Each feature is z-scored across both groups so different units share
% the axis. The bar height is the group mean of that z-score. Stars use
% the adjusted p: one below 0.05, two below 0.01, three below 0.001.
% comparison_correction chooses that adjustment. 'holm' is the default.
% shown_logit is that group, strongest modulation first.
% imagesc_osc_sum_all is the same sum-to-1 image under a plain name.
% osc_neuron_type is its lock group. feature_table has one row per neuron.
% Section 5 stores the mean channel delta power of the runs that form
% each neuron's low-power autocorrelogram and each neuron's high-power
% autocorrelogram. For neurons with both tails, it regresses the
% high-minus-low power gap on the high-minus-low change in the six
% oscillatory features and on the high-minus-low change in firing rate.
% The intercept is the gap expected when those predictors do not change.
% The scale is the less skewed of the raw gap and the log gap. The same
% fit is repeated on the non-oscillatory neurons alone. Pearson
% correlations of the predictors are saved with each fit. Each predictor
% with p below 0.05 is drawn against the power gap with the other
% predictors fixed at their means. Each feature change is also compared
% with the firing-rate change, and each significant feature is scattered
% against that firing-rate change. Section 6 tests
% delta power across areas for the high-power tail, the low-power tail,
% and all runs. Neurons on one channel are averaged, then channels in one
% area and session are averaged. A session intercept is removed before
% area is tested, and the figure shows those session-adjusted values.
% When that area test is below 0.05, pairwise comparisons are Holm-Sidak
% adjusted and significant pairs are drawn with a line and stars.
% It also reads the saved
% power summary and compares, within each neuron, the firing rate of the
% low-power runs, the high-power runs, and the runs in the all-runs
% autocorrelogram. Each pair is tested with a paired t-test, a
% signed-rank test, a sign test, and a paired permutation
% Kolmogorov-Smirnov test.

%% 1. Load the checkpoint and build the imagesc matrices
% output_folder is an input. Set it in the workspace before running this
% section. Figures and analysis_summary_nonosc_description.txt are written there.
% figure_count is the running total used in saved figure names. It starts
% again here. Later sections keep the same count.
figure_section = 1;
figure_count = 0;
if ~exist('output_folder', 'var') || isempty(output_folder)
    error('Plot_acg_population_logit:outputFolder', ...
        ['Set output_folder to the folder where figures should be saved, ' ...
        'then run this section.']);
end
[output_folder, estimate_folder] = logit_folders(output_folder);
this_dir = fileparts(mfilename('fullpath'));
figures_dir = fileparts(this_dir);
repo_root = fileparts(figures_dir);
addpath(repo_root);
addpath(figures_dir);
addpath(this_dir);
if exist('align_population_percentiles', 'file') ~= 2
    run(fullfile(repo_root, 'add_repo_paths.m'));
end

acg_method = 'overlap';
acg_count = 'pairs';
% Switch between the saved shuffles. Change 500 to 2000 to use the other one.
n_shuffles_choice = 500;
% Classification features. false uses the percentile logit. true uses the
% Gaussian-filtered observed autocorrelogram. This does not choose the
% high-versus-low figures. That switch is compare_power_on_observed_acg
% at the start of section 4.
classify_on_observed_acg = false;
if ~ismember(n_shuffles_choice, [500 2000])
    error('Plot_acg_population_logit:checkpoint', ...
        'n_shuffles_choice must be 500 or 2000.');
end
% Mean percentile inside this lag window sets the stored row order.
% 0.2 s is 200 ms. Section 2 sorts the figure again.
sort_window_s = [0.200 0.400];

data_root = experiment_data_root();
parsing_folder = fullfile(data_root, 'Analysis results', 'spike train parsing');
[checkpoint, checkpoint_lines] = choose_saved_shuffle( ...
    parsing_folder, n_shuffles_choice, acg_method, acg_count);

stored = load(checkpoint, 'shuffle_records', 'parameters');
if ~isfield(stored, 'shuffle_records') || ~isfield(stored, 'parameters') ...
        || ~isfield(stored.parameters, 'n_shuffles')
    error('Plot_acg_population_logit:checkpoint', ...
        '%s has no shuffle records.', checkpoint);
end
records = stored.shuffle_records;
if ~iscell(records)
    records = num2cell(records(:));
end
records = records(:);
n_shuffles = stored.parameters.n_shuffles;
if n_shuffles ~= n_shuffles_choice
    error('Plot_acg_population_logit:checkpoint', ...
        '%s records %d permutations, and n_shuffles_choice is %d.', ...
        checkpoint, n_shuffles, n_shuffles_choice);
end

column_id = {'all', 'power_high', 'power_low'};
column_title = {'All neurons', 'All neurons, high 25% power', 'All neurons, low 25% power'};
scale_id = {'sum', 'ratio'};
scale_title = {'sum-to-1', 'rate ratio (Poisson = 1)'};

[lag, percentile, neuron_type, neuron_record_index] = align_population_percentiles(records);
if isempty(neuron_type)
    error('Plot_acg_population_logit:neurons', ...
        'No neuron had all-runs, high-power, and low-power curves on one lag axis.');
end
[percentile.sum.all, imagesc_sum_all, sort_score_all, row_order] = order_percentile_rows( ...
    percentile.sum.all, lag, sort_window_s, n_shuffles);
neuron_type = neuron_type(row_order);
neuron_record_index = neuron_record_index(row_order);
[neuron_session, neuron_area, neuron_cluster_id] = ...
    neuron_identity_from_records(records, neuron_record_index);
[high_power_delta, low_power_delta, all_power_delta] = ...
    stratum_mean_delta(records, neuron_record_index);

imagesc_logit = struct();
sort_score = struct();
imagesc_logit.sum.all = imagesc_sum_all;
sort_score.sum.all = sort_score_all;
in_sort_window = lag >= sort_window_s(1) & lag <= sort_window_s(2);
for s = 1:numel(scale_id)
    for c = 1:numel(column_id)
        if s == 1 && c == 1
            continue
        end
        percentile.(scale_id{s}).(column_id{c}) = ...
            percentile.(scale_id{s}).(column_id{c})(row_order, :);
        imagesc_logit.(scale_id{s}).(column_id{c}) = correct_percentile_logit( ...
            percentile.(scale_id{s}).(column_id{c}), n_shuffles);
        sort_score.(scale_id{s}).(column_id{c}) = mean( ...
            percentile.(scale_id{s}).(column_id{c})(:, in_sort_window), 2, 'omitnan');
    end
end

% Plain names for the sum-to-1 imagesc matrices. Row order matches neuron_type.
imagesc_sum_all = imagesc_logit.sum.all;
imagesc_sum_power_high = imagesc_logit.sum.power_high;
imagesc_sum_power_low = imagesc_logit.sum.power_low;

prep_file = fullfile(estimate_folder, 'acg_population_nonosc_description_prep.mat');
% acg2features scores the lags it is given. The checkpoint axis is
% two-sided, and the rhythmicity function uses the positive side.
positive_lag = lag > 0;
feature_table = acg2features(imagesc_sum_power_high(:, positive_lag), lag(positive_lag));
feature_table = append_nonosc_features(feature_table, imagesc_sum_power_high, lag);
feature_table_low = acg2features(imagesc_sum_power_low(:, positive_lag), lag(positive_lag));
feature_table_low = append_nonosc_features(feature_table_low, imagesc_sum_power_low, lag);
% Percentile features above are bounded by the shuffle count. The observed
% sum-to-1 curves are scored after the same Gaussian used on the example plots.
summary_path = stratum_summary_path(checkpoint, acg_method, acg_count);
[observed_feature_high, observed_feature_low, observed_feature_note] = ...
    observed_acg_feature_tables(summary_path, neuron_session, neuron_cluster_id);
percentile_feature_high = feature_table;
percentile_feature_low = feature_table_low;
[feature_table, feature_table_low, classify_feature_source] = ...
    select_classification_features(classify_on_observed_acg, ...
    percentile_feature_high, percentile_feature_low, ...
    observed_feature_high, observed_feature_low, numel(neuron_type));
fprintf('Classification features: %s\n', classify_feature_source)
write_population_feature_csv(estimate_folder, 'acg_features_percentile_high.csv', ...
    percentile_feature_high, neuron_session, neuron_cluster_id);
write_population_feature_csv(estimate_folder, 'acg_features_percentile_low.csv', ...
    percentile_feature_low, neuron_session, neuron_cluster_id);
write_population_feature_csv(estimate_folder, 'acg_features_observed_high.csv', ...
    observed_feature_high, neuron_session, neuron_cluster_id);
write_population_feature_csv(estimate_folder, 'acg_features_observed_low.csv', ...
    observed_feature_low, neuron_session, neuron_cluster_id);

save(prep_file, 'lag', 'imagesc_logit', 'percentile', 'sort_score', ...
    'imagesc_sum_all', 'imagesc_sum_power_high', 'imagesc_sum_power_low', ...
    'neuron_type', 'neuron_record_index', 'neuron_session', 'neuron_area', ...
    'neuron_cluster_id', 'feature_table', 'feature_table_low', ...
    'percentile_feature_high', 'percentile_feature_low', ...
    'observed_feature_high', 'observed_feature_low', 'observed_feature_note', ...
    'classify_on_observed_acg', 'classify_feature_source', ...
    'high_power_delta', 'low_power_delta', ...
    'all_power_delta', ...
    'column_id', 'column_title', 'scale_id', 'scale_title', ...
    'n_shuffles', 'n_shuffles_choice', 'sort_window_s', 'checkpoint', 'prep_file');
disp(['Section 1 saved the matrices to ', prep_file])
disp('imagesc_sum_all is neurons by lag. neuron_type is the lock group of each row.')
disp(['feature_table is the classification source: ', classify_feature_source, '.'])
disp('percentile_feature_high is the percentile logit. observed_feature_high is the smoothed observed ACG.')
if exist(output_folder, 'dir') ~= 7
    mkdir(output_folder);
end
write_summary_section(output_folder, '1. Checkpoint and population matrices', strjoin({ ...
    ['Output folder: ', output_folder], ...
    ['Checkpoint: ', checkpoint], ...
    sprintf('Shuffles: %d', n_shuffles), ...
    sprintf('Neurons with all, high-power, and low-power curves: %d', numel(neuron_type)), ...
    sprintf('Neurons with a finite high-power mean delta power: %d', sum(isfinite(high_power_delta))), ...
    sprintf('Neurons with a finite low-power mean delta power: %d', sum(isfinite(low_power_delta))), ...
    sprintf('Neurons with a finite all-runs mean delta power: %d', sum(isfinite(all_power_delta))), ...
    'high_power_delta is the mean, across that neuron''s high-power runs, of the squared median delta-band envelope on the neuron channel.', ...
    'low_power_delta is that mean for the runs at or below the neuron''s 25th percentile.', ...
    'all_power_delta is that mean over every run with a finite score. Older checkpoints leave it missing, and section 6 then reads score_all from the power summary.', ...
    sprintf('Lag axis: %.3f to %.3f s, %d bins', lag(1), lag(end), numel(lag)), ...
    sprintf('Sort window for the stored row order: %.3f to %.3f s', ...
        sort_window_s(1), sort_window_s(2)), ...
    ['Percentile-logit feature columns, high-power sum-to-1, positive lags: ', ...
        strjoin(feature_table.Properties.VariableNames, ', ')], ...
    'percentile_feature_high and percentile_feature_low are those percentile features after the logit. A percentile cannot pass the shuffle count, so high and low power can both sit on that ceiling.', ...
    ['Classification uses ', classify_feature_source, '. classify_on_observed_acg chooses this source.'], ...
    'feature_table and feature_table_low are the classification copies. The high-versus-low figures in section 4 choose their own source.', ...
    'observed_feature_high and observed_feature_low are the oscillatory features of the observed sum-to-1 autocorrelogram.', ...
    'Each observed curve averages the positive lag with its negative-lag partner, then uses the example-plot Gaussian: half-width 0.06 s, standard deviation one quarter of that width, lags within 0.02 s of zero left raw.', ...
    observed_feature_note, ...
    sprintf('Observed high-power rows with a finite Baseline: %d. Low-power rows: %d.', ...
        observed_feature_finite_count(observed_feature_high), ...
        observed_feature_finite_count(observed_feature_low)), ...
    ['Prep file: ', prep_file]}, newline))
script_parameter_lines = { ...
    'Script: Plot_acg_population_nonoscillatory_description.', ...
    sprintf('n_shuffles_choice: %d. The allowed values are 500 and 2000.', n_shuffles_choice), ...
    sprintf('acg_method: %s. acg_count: %s.', acg_method, acg_count), ...
    sprintf('Sort window for the stored row order: %.3f to %.3f s.', sort_window_s(1), sort_window_s(2)), ...
    'Observed autocorrelogram features use a Gaussian of half-width 0.06 s. The standard deviation is one quarter of that width. Lags within 0.02 s of zero stay raw.', ...
    ['Output folder: ', output_folder], ...
    ['Estimate folder: ', estimate_folder], ...
    'Section 2 sets cluster_method to ward unless that line is changed.', ...
    'PCA, t-SNE, k-means, and Ward use oscillatory features only. Non-oscillatory features stay in the later tests.', ...
    'Section 4 sets example_smooth_half_s to 0.06 s and example_skip_abs_lag_s to 0.02 s.', ...
    'The lock-type classifier uses naive Bayes, LDA, and a medium Gaussian SVM unless classifier_method is changed. n_accuracy_permutations is 1000.', ...
    sprintf('classify_on_observed_acg: %d. Classification source: %s.', ...
        classify_on_observed_acg, classify_feature_source)};
write_summary_opening(output_folder, '0. Shuffle file and analysis parameters', join_summary_lines( ...
    'This block is the start of the summary. Later sections are added after it.', ...
    checkpoint_lines, ...
    'Parameters stored in the shuffle checkpoint:', ...
    struct_parameter_lines(stored.parameters), ...
    'Parameters of this script:', ...
    script_parameter_lines))

%% 2. ACG features, PCA, t-SNE, and the two-group split
figure_section = 2;
% Re-run this section after changing the feature list or cluster_method.
% Section 1 does not need to run again while feature_table is still in
% the workspace. cluster_method is 'ward' by default. Set it to 'kmeans'
% to keep the k-means split instead. Cluster 1 of that split is the
% higher-modulation group, and section 3 uses it. Both
% splits are still drawn. The violins after the split also show
% frequency, amplitude, and the peak-to-peak drop. Those extra columns
% do not enter the split. One later figure keeps only the significant
% unpaired differences: oscillatory features on top, non-oscillatory
% features below, each as two mean bars with the neurons drawn as dots.
cluster_method = 'ward';
% Correction for oscillatory versus non-oscillatory, and for high versus
% low power. Set comparison_correction before this section to override it.
if ~exist('comparison_correction', 'var') || isempty(comparison_correction)
    comparison_correction = 'holm';
end
if ~exist('output_folder', 'var')
    output_folder = '';
end
[output_folder, estimate_folder] = logit_folders(output_folder);
this_dir = fileparts(mfilename('fullpath'));
addpath(fileparts(this_dir));
addpath(this_dir);
if ~exist('feature_table', 'var') || ~exist('neuron_type', 'var') ...
        || ~exist('imagesc_sum_power_high', 'var')
    prep_file = logit_prep_file(estimate_folder, output_folder);
    load(prep_file)
end
if ~exist('feature_table', 'var')
    positive_lag = lag > 0;
    feature_table = acg2features(imagesc_sum_power_high(:, positive_lag), lag(positive_lag));
end
if ~exist('classify_on_observed_acg', 'var') || isempty(classify_on_observed_acg)
    classify_on_observed_acg = false;
end
if exist('percentile_feature_high', 'var') && exist('observed_feature_high', 'var')
    [feature_table, feature_table_low, classify_feature_source] = ...
        select_classification_features(classify_on_observed_acg, ...
        percentile_feature_high, percentile_feature_low, ...
        observed_feature_high, observed_feature_low, numel(neuron_type));
    fprintf('Classification features: %s\n', classify_feature_source)
elseif classify_on_observed_acg
    error('Plot_acg_population_nonoscillatory_description:classifyFeatures', ...
        ['classify_on_observed_acg is true, but the observed feature tables are not in the workspace. ', ...
        'Run section 1 first.']);
end
if ~classify_on_observed_acg && exist('imagesc_sum_power_high', 'var') && exist('lag', 'var')
    feature_table = append_nonosc_features(feature_table, imagesc_sum_power_high, lag);
end
if ~exist('n_shuffles', 'var') || isempty(n_shuffles)
    n_shuffles = 500;
end
if exist('feature_table_low', 'var') && size(feature_table_low, 1) > 0
    [feature_table, feature_table_low, outlier_lines] = screen_extreme_features( ...
        feature_table, feature_table_low, n_shuffles);
else
    [feature_table, ~, outlier_lines] = screen_extreme_features( ...
        feature_table, table(), n_shuffles);
end
for i_outlier = 1:numel(outlier_lines)
    fprintf('%s\n', outlier_lines{i_outlier})
end

rng(42);

candidate_features = { ...
    'Modulation1', 'Modulation2', 'PeakInterval', 'TroughInterval', ...
    'OscillationScore', 'Baseline', ...
    'DominantFrequency', 'PeakFrequency', 'TroughFrequency', 'Persistence', ...
    'Peak1', 'Peak2', 'Trough1', 'Trough2', ...
    'GammaAmplitude', 'GammaShape', 'GammaScale', 'GammaBaseline', ...
    'GammaR2', 'GammaRMSE', ...
    'DiffExpAmplitude', 'DiffExpRise', 'DiffExpDecay', 'DiffExpBaseline', ...
    'DiffExpR2', 'DiffExpRMSE', 'PeakAmplitude', 'AUC'};
available_features = candidate_features( ...
    ismember(candidate_features, feature_table.Properties.VariableNames));
cluster_candidates = available_features( ...
    ~cellfun(@is_nonoscillatory_feature, available_features));
if numel(cluster_candidates) < 2
    error('Plot_acg_population_logit:features', ...
        'Fewer than two oscillatory features were found in feature_table.');
end
X_cluster_raw = feature_table{:, cluster_candidates};
if ~isnumeric(X_cluster_raw)
    error('Plot_acg_population_logit:features', 'Selected features must be numeric.');
end
fprintf('Oscillatory features available for the split:\n');
disp(cluster_candidates(:)')
fprintf(['Non-oscillatory features stay in the later tests. ', ...
    'They do not enter PCA, t-SNE, k-means, or Ward.\n'])

% K-means below numbers only these complete rows. A row is complete when
% every oscillatory feature is finite. Section 3 maps them back onto the
% image rows. A missing non-oscillatory value does not remove the neuron.
valid_rows = all(isfinite(X_cluster_raw), 2);
X = X_cluster_raw(valid_rows, :);
fprintf('Total neurons: %d\n', size(X_cluster_raw, 1));
fprintf('Neurons retained: %d\n', size(X, 1));
fprintf('Neurons excluded: %d\n', sum(~valid_rows));
if size(X, 1) < 10
    error('Plot_acg_population_logit:features', ...
        'Too few complete neurons for a meaningful PCA or t-SNE analysis.');
end

feature_sd = std(X, 0, 1);
keep_features = false(1, size(X, 2));
for j = 1:size(X, 2)
    column_scale = max(1, max(abs(X(:, j))));
    keep_features(j) = isfinite(feature_sd(j)) && feature_sd(j) > eps(column_scale);
end
if any(~keep_features)
    fprintf('Constant features left out of the split: %s\n', ...
        strjoin(cluster_candidates(~keep_features), ', '))
end
X = X(:, keep_features);
feature_names = cluster_candidates(keep_features);
fprintf('Split features: %d oscillatory.\n', numel(feature_names));
if numel(feature_names) < 2
    error('Plot_acg_population_logit:features', ...
        'Fewer than two variable oscillatory features remain.');
end
fprintf('Features retained for PCA, t-SNE, and the split:\n');
disp(feature_names(:)')

X_corr_raw = feature_table{valid_rows, available_features};
corr_keep = false(1, numel(available_features));
for j = 1:numel(available_features)
    column = X_corr_raw(:, j);
    column = column(isfinite(column));
    if numel(column) < 3
        continue
    end
    column_scale = max(1, max(abs(column)));
    corr_keep(j) = std(column, 0) > eps(column_scale);
end
correlation_names = available_features(corr_keep);
X_corr = X_corr_raw(:, corr_keep);
[feature_correlation, feature_correlation_p] = corr(X_corr, 'Rows', 'pairwise');
correlation_limit = correlation_color_limit(feature_correlation);
open_full_figure('ACG feature correlations')
imagesc(feature_correlation)
axis square
set(gca, 'XTick', 1:numel(correlation_names), 'XTickLabel', correlation_names, ...
    'YTick', 1:numel(correlation_names), 'YTickLabel', correlation_names, ...
    'TickLabelInterpreter', 'none', 'XTickLabelRotation', 90)
colormap(gca, correlation_colormap())
clim([-correlation_limit correlation_limit])
colorbar
title(sprintf(['Correlation of oscillatory and non-oscillatory features. Only the oscillatory features enter the split. Color limit %.3f is 80%% of the largest |r| off the diagonal.'], ...
    correlation_limit), 'Interpreter', 'none')
save_script_figure(output_folder)

feature_mean = mean(X, 1);
feature_sigma = std(X, 0, 1);
Xz = (X - feature_mean) ./ feature_sigma;

% This PCA and the t-SNE below use high-power neurons and oscillatory
% features only. Section 4 fits a separate PCA and t-SNE on those same
% features and also includes the oscillatory neurons at low power.
% The section 4 figures share that plane.
[pca_coeff, pca_score, pca_latent, ~, pca_explained, pca_mu] = pca(Xz);
open_full_figure('PCA variance explained')
subplot(1, 2, 1)
bar(pca_explained)
xlabel('Principal component')
ylabel('Variance explained (%)')
title('Variance explained')
subplot(1, 2, 2)
plot(cumsum(pca_explained), '-o', 'LineWidth', 1.5)
xlabel('Number of components')
ylabel('Cumulative variance explained (%)')
title('Cumulative variance')
ylim([0 100])
grid on
save_script_figure(output_folder)

open_full_figure('PCA population structure')
scatter(pca_score(:, 1), pca_score(:, 2), 35, 'filled', 'MarkerFaceAlpha', 0.7)
xlabel(sprintf('PC1 (%.1f%%)', pca_explained(1)))
ylabel(sprintf('PC2 (%.1f%%)', pca_explained(2)))
title('ACG features: PCA')
grid on
axis square
save_script_figure(output_folder)

open_full_figure('PCA feature loadings')
biplot(pca_coeff(:, 1:2), 'Scores', pca_score(:, 1:2), 'VarLabels', feature_names)
title('PCA loadings and neuron scores')
save_script_figure(output_folder)

n_complete = size(Xz, 1);
perplexity_values = [5 15 30 50];
perplexity_values = perplexity_values(perplexity_values < (n_complete - 1) / 3);
if isempty(perplexity_values)
    perplexity_values = max(2, floor((n_complete - 1) / 3));
end
Y_tsne = cell(numel(perplexity_values), 1);
for k = 1:numel(perplexity_values)
    rng(42);
    Y_tsne{k} = tsne(Xz, ...
        'NumDimensions', 2, ...
        'Perplexity', perplexity_values(k), ...
        'Standardize', false, ...
        'Distance', 'euclidean');
end

open_full_figure('ACG t-SNE')
for k = 1:numel(perplexity_values)
    subplot(1, numel(perplexity_values), k)
    scatter(Y_tsne{k}(:, 1), Y_tsne{k}(:, 2), 30, 'filled', 'MarkerFaceAlpha', 0.7)
    xlabel('t-SNE 1')
    ylabel('t-SNE 2')
    title(sprintf('Perplexity = %d', perplexity_values(k)))
    axis square
    grid on
end
save_script_figure(output_folder)

rng(42);
[idx_kmeans, kmeans_centers] = kmeans(Xz, 2, ...
    'Distance', 'sqeuclidean', ...
    'Replicates', 100, ...
    'MaxIter', 1000);
fprintf('\nK-means cluster sizes:\n');
disp(accumarray(idx_kmeans, 1))

ward_tree = linkage(Xz, 'ward');
idx_ward = cluster(ward_tree, 'maxclust', 2);
fprintf('\nWard cluster sizes:\n');
disp(accumarray(idx_ward, 1))
if numel(unique(idx_kmeans)) < 2 || numel(unique(idx_ward)) < 2
    error('Plot_acg_population_logit:cluster', ...
        'One of the two-group splits did not use both groups.');
end

open_full_figure('Comparison of exploratory partitions')
tiledlayout(2, 3, 'TileSpacing', 'compact')
nexttile
gscatter(pca_score(:, 1), pca_score(:, 2), idx_kmeans)
title('PCA: k-means')
xlabel('PC1')
ylabel('PC2')
grid on
nexttile
gscatter(pca_score(:, 1), pca_score(:, 2), idx_ward)
title('PCA: Ward')
xlabel('PC1')
ylabel('PC2')
grid on
nexttile
tsne_for_groups = Y_tsne{min(2, numel(Y_tsne))};
gscatter(tsne_for_groups(:, 1), tsne_for_groups(:, 2), idx_kmeans)
title('t-SNE: k-means assignments')
grid on
nexttile
gscatter(tsne_for_groups(:, 1), tsne_for_groups(:, 2), idx_ward)
title('t-SNE: Ward assignments')
grid on
nexttile
group_counts = crosstab(idx_kmeans, idx_ward);
imagesc(group_counts)
set(gca, 'XTick', 1:size(group_counts, 2), 'YTick', 1:size(group_counts, 1))
xlabel('Ward')
ylabel('K-means')
title('K-means vs Ward counts')
colorbar
disp(group_counts)
save_script_figure(output_folder)

open_full_figure('Silhouette comparison')
subplot(1, 2, 1)
sil_kmeans = silhouette(Xz, idx_kmeans, 'euclidean');
draw_silhouette(sil_kmeans, idx_kmeans)
title(sprintf('K-means, mean = %.3g', mean(sil_kmeans)))
subplot(1, 2, 2)
sil_ward = silhouette(Xz, idx_ward, 'euclidean');
draw_silhouette(sil_ward, idx_ward)
title(sprintf('Ward, mean = %.3g', mean(sil_ward)))
save_script_figure(output_folder)

modulation_names = {'Modulation1', 'Modulation2'};
modulation_column = find(ismember(feature_names, modulation_names));
if isempty(modulation_column)
    error('Plot_acg_population_logit:features', 'No modulation features remain.');
end
modulation_score = mean(Xz(:, modulation_column), 2, 'omitnan');
kmeans_modulation = [ ...
    mean(modulation_score(idx_kmeans == 1)); ...
    mean(modulation_score(idx_kmeans == 2))];
if kmeans_modulation(2) > kmeans_modulation(1)
    idx_kmeans = 3 - idx_kmeans;
end
ward_modulation = [ ...
    mean(modulation_score(idx_ward == 1)); ...
    mean(modulation_score(idx_ward == 2))];
if ward_modulation(2) > ward_modulation(1)
    idx_ward = 3 - idx_ward;
end
fprintf('\nAfter relabeling, cluster 1 is the higher-modulation group.\n')
if strcmpi(cluster_method, 'kmeans') || strcmpi(cluster_method, 'k-means')
    idx_cluster = idx_kmeans;
    cluster_method_label = 'k-means';
elseif strcmpi(cluster_method, 'ward')
    idx_cluster = idx_ward;
    cluster_method_label = 'Ward';
else
    error('Plot_acg_population_logit:cluster', ...
        'cluster_method must be ''kmeans'' or ''ward''.');
end
fprintf('The oscillatory group is %s cluster 1.\n', cluster_method_label)
counts_after = crosstab(idx_kmeans, idx_ward);
kmeans_sizes = accumarray(idx_kmeans, 1);
ward_sizes = accumarray(idx_ward, 1);
kmeans_modulation = [ ...
    mean(modulation_score(idx_kmeans == 1)); ...
    mean(modulation_score(idx_kmeans == 2))];
ward_modulation = [ ...
    mean(modulation_score(idx_ward == 1)); ...
    mean(modulation_score(idx_ward == 2))];
cluster_stats = empty_feature_stats();
cluster_stats(1) = [];

complete_rows = find(valid_rows);
% The violins include oscillatory and non-oscillatory features. Only the
% oscillatory names in feature_names entered the split. Peak1 - Peak2 is
% positive when the first peak is larger than the second.
descriptor_names = { ...
    'Modulation1', 'Modulation2', 'PeakInterval', 'TroughInterval', ...
    'OscillationScore', 'Baseline', ...
    'DominantFrequency', 'PeakFrequency', 'TroughFrequency', ...
    'Persistence', 'Peak1', 'Peak2', 'Trough1', 'Trough2', ...
    'GammaAmplitude', 'GammaShape', 'GammaScale', 'GammaBaseline', ...
    'GammaR2', 'GammaRMSE', ...
    'DiffExpAmplitude', 'DiffExpRise', 'DiffExpDecay', 'DiffExpBaseline', ...
    'DiffExpR2', 'DiffExpRMSE', 'PeakAmplitude', 'AUC'};
descriptor_titles = { ...
    'Modulation1', 'Modulation2', 'PeakInterval', 'TroughInterval', ...
    'OscillationScore', 'Baseline', ...
    'DominantFrequency', 'PeakFrequency', 'TroughFrequency', ...
    'Persistence (2nd / 1st modulation)', 'Peak1', 'Peak2', 'Trough1', 'Trough2', ...
    'Gamma amplitude', 'Gamma shape', 'Gamma scale', 'Gamma baseline', ...
    'Gamma R2', 'Gamma RMSE', ...
    'Diff-exp amplitude', 'Diff-exp rise', 'Diff-exp decay', 'Diff-exp baseline', ...
    'Diff-exp R2', 'Diff-exp RMSE', 'Peak amplitude', 'AUC'};
table_names = feature_table.Properties.VariableNames;
descriptor_values = zeros(numel(complete_rows), 0);
shown_titles = {};
shown_roles = {};
shown_group = {};
for j = 1:numel(descriptor_names)
    this_name = descriptor_names{j};
    if ~ismember(this_name, table_names)
        continue
    end
    this_column = feature_table{complete_rows, this_name};
    if ~isnumeric(this_column)
        continue
    end
    descriptor_values(:, end + 1) = this_column; %#ok<AGROW>
    shown_titles{end + 1} = descriptor_titles{j}; %#ok<AGROW>
    if ismember(this_name, feature_names)
        shown_roles{end + 1} = 'used in the split'; %#ok<AGROW>
    else
        shown_roles{end + 1} = 'not used in the split'; %#ok<AGROW>
    end
    shown_group{end + 1} = component_group_name(this_name); %#ok<AGROW>
end
if all(ismember({'Peak1', 'Peak2'}, table_names))
    descriptor_values(:, end + 1) = feature_table{complete_rows, 'Peak1'} ...
        - feature_table{complete_rows, 'Peak2'}; %#ok<AGROW>
    shown_titles{end + 1} = 'Peak1 - Peak2'; %#ok<AGROW>
    shown_roles{end + 1} = 'not used in the split'; %#ok<AGROW>
    shown_group{end + 1} = 'oscillatory'; %#ok<AGROW>
end
if ~isempty(shown_titles)
    n_shown = numel(shown_titles);
    cluster_stats = repmat(empty_feature_stats(), n_shown, 1);
    for j = 1:n_shown
        group_one = descriptor_values(idx_cluster == 1, j);
        group_two = descriptor_values(idx_cluster == 2, j);
        cluster_stats(j) = compare_two_samples(group_one, group_two, 'unpaired');
        cluster_stats(j).feature = shown_titles{j};
        cluster_stats(j).role = shown_roles{j};
    end
    cluster_stats = assign_holm_by_group(cluster_stats, shown_group);
    component_groups = {'oscillatory', 'non-oscillatory'};
    for g = 1:numel(component_groups)
        keep = find(strcmp(shown_group, component_groups{g}));
        if isempty(keep)
            continue
        end
        open_full_figure(['Feature distributions by ', cluster_method_label, ...
            ' group, ', component_groups{g}, ' features'])
        n_descriptor_cols = 5;
        tiledlayout(ceil(numel(keep) / n_descriptor_cols), n_descriptor_cols, ...
            'TileSpacing', 'compact')
        for ii = 1:numel(keep)
            j = keep(ii);
            nexttile
            hold on
            group_values = cell(1, 2);
            group_mean = nan(1, 2);
            for group = 1:2
                this_group = descriptor_values(idx_cluster == group, j);
                this_group = this_group(isfinite(this_group));
                group_values{group} = this_group;
                if ~isempty(this_group)
                    group_mean(group) = mean(this_group);
                end
                draw_one_violin(group, this_group, [0.75 0.75 0.75])
            end
            if all(isfinite(group_mean))
                plot([1 2], group_mean, '-', 'Color', [0.1 0.1 0.1], ...
                    'LineWidth', 2.4, 'HandleVisibility', 'off')
            end
            for group = 1:2
                draw_violin_mean_bar(group, group_values{group})
                if isempty(group_values{group})
                    continue
                end
                point_x = group + violin_point_offset(numel(group_values{group}));
                scatter(point_x, group_values{group}, 12, [0 0 0], 'filled', ...
                    'MarkerFaceAlpha', 0.55, 'MarkerEdgeColor', 'none')
            end
            set(gca, 'XTick', [1 2])
            xlim([0.4 2.6])
            p_text = comparison_p_title(cluster_stats(j).raw_p, cluster_stats(j).holm_p, ...
                two_group_correction_method());
            title({shown_titles{j}, shown_roles{j}, p_text}, 'Interpreter', 'none')
            xlabel([cluster_method_label, ' group'])
            grid on
            apply_comparison_ylim([group_values{1}; group_values{2}])
        end
        sgtitle({[cluster_method_label, ' cluster 1 is the higher modulation.'], ...
            [component_groups{g}, ' features only.'], ...
            'Black bars are means, joined to show the group difference.', ...
            two_group_correction_note(), ...
            comparison_axis_note()})
        save_script_figure(output_folder)
    end
    holm_p = nan(n_shown, 1);
    for j = 1:n_shown
        holm_p(j) = cluster_stats(j).holm_p;
    end
    group_panels = significant_group_bars(descriptor_values, idx_cluster, ...
        shown_titles, shown_group, holm_p);
    draw_significant_group_bars(group_panels, cluster_method_label, ...
        {'Oscillatory', 'Non-oscillatory'}, ...
        'Unpaired t summary oscillatory versus non-oscillatory', ...
        {['Unpaired t-test. Oscillatory neurons are ', cluster_method_label, ' cluster 1.'], ...
        two_group_correction_keep_line(), ...
        '* p < 0.05, ** p < 0.01, *** p < 0.001.'});
    save_script_figure(output_folder)
end

ACG_PCA = struct( ...
    'feature_names', {feature_names}, ...
    'complete_rows', complete_rows, ...
    'X', X, ...
    'Xz', Xz, ...
    'coeff', pca_coeff, ...
    'score', pca_score, ...
    'explained', pca_explained, ...
    'latent', pca_latent, ...
    'Y_tsne', {Y_tsne}, ...
    'perplexity', perplexity_values, ...
    'idx_kmeans', idx_kmeans, ...
    'idx_ward', idx_ward, ...
    'idx_cluster', idx_cluster, ...
    'cluster_method', cluster_method, ...
    'kmeans_centers', kmeans_centers, ...
    'modulation_score', modulation_score, ...
    'valid_rows', valid_rows);
write_section_2_summary(output_folder, correlation_names, feature_names, ...
    size(X_cluster_raw, 1), size(X, 1), ...
    sum(~valid_rows), feature_correlation, feature_correlation_p, pca_explained, perplexity_values, ...
    group_counts, counts_after, kmeans_sizes, ward_sizes, ...
    mean(sil_kmeans), mean(sil_ward), cluster_method_label, ...
    kmeans_modulation, ward_modulation, cluster_stats, shown_group)
write_summary_section(output_folder, '2. Extreme feature values', join_summary_lines( ...
    outlier_lines))
disp(['Run section 3 to keep ', cluster_method_label, ' cluster 1.'])

%% 3. Choose the oscillatory neurons
figure_section = 3;
% Cluster 1 is the higher-modulation group of cluster_method. Its rows are
% the complete feature rows, not yet the image rows. The strongest
% modulation is placed first. This section also writes
% oscillatory_neuron_labels_nonosc_description.csv, with the session and neuron id of every
% population neuron and whether that neuron was classified as oscillatory.
if ~exist('output_folder', 'var')
    output_folder = '';
end
[output_folder, estimate_folder] = logit_folders(output_folder);
this_dir = fileparts(mfilename('fullpath'));
addpath(fileparts(this_dir));
addpath(this_dir);
if ~exist('idx_cluster', 'var') || ~exist('complete_rows', 'var') ...
        || ~exist('modulation_score', 'var') || ~exist('neuron_type', 'var')
    error('Plot_acg_population_logit:cluster', ...
        'The chosen split is not in the workspace. Run section 2 first.');
end

osc_score = nan(numel(neuron_type), 1);
osc_score(complete_rows) = modulation_score;
osc_member = false(numel(neuron_type), 1);
osc_member(complete_rows(idx_cluster == 1)) = true;
osc_rows = oscillatory_member_rows(osc_member, osc_score);
osc_neuron_type = neuron_type(osc_rows);
if ~exist('neuron_session', 'var') || ~exist('neuron_cluster_id', 'var') ...
        || numel(neuron_session) ~= numel(neuron_type) ...
        || numel(neuron_cluster_id) ~= numel(neuron_type)
    if ~exist('records', 'var') || ~exist('neuron_record_index', 'var')
        error('Plot_acg_population_logit:cluster', ...
            'Session and neuron id are not in the workspace. Run section 1 first.');
    end
    [neuron_session, ~, neuron_cluster_id] = ...
        neuron_identity_from_records(records, neuron_record_index);
end
oscillatory_label_file = save_oscillatory_label_table(estimate_folder, ...
    neuron_session, neuron_cluster_id, osc_member, complete_rows);
[type_percent, type_observed, type_total, lock_type_label] = ...
    lock_type_osc_rate(neuron_type, osc_rows);
n_osc = numel(osc_rows);
n_before_osc = numel(neuron_type);

shown_logit = struct();
shown_percentile = struct();
for s = 1:numel(scale_id)
    for c = 1:numel(column_id)
        shown_logit.(scale_id{s}).(column_id{c}) = ...
            imagesc_logit.(scale_id{s}).(column_id{c})(osc_rows, :);
        shown_percentile.(scale_id{s}).(column_id{c}) = ...
            percentile.(scale_id{s}).(column_id{c})(osc_rows, :);
    end
end
high_minus_low = shown_logit.sum.power_high - shown_logit.sum.power_low;
% Plain names for the oscillatory sum-to-1 images. Row 1 is the strongest
% modulation. The same rows are neuron_type(osc_rows).
imagesc_osc_sum_all = shown_logit.sum.all;
imagesc_osc_sum_power_high = shown_logit.sum.power_high;
imagesc_osc_sum_power_low = shown_logit.sum.power_low;

disp(sprintf('Oscillatory neurons: %d of %d. shown_logit uses that row order.', ...
    n_osc, n_before_osc))
disp('Run section 4 to draw.')
type_lines = cell(1, numel(lock_type_label));
for k = 1:numel(lock_type_label)
    type_lines{k} = sprintf('%-16s %d/%d   %.1f%%', lock_type_label{k}, ...
        type_observed(k), type_total(k), type_percent(k));
end
write_summary_section(output_folder, '3. Oscillatory neurons kept for the figures', join_summary_lines( ...
    ['Output folder: ', output_folder], ...
    sprintf('Oscillatory neurons: %d of %d', n_osc, n_before_osc), ...
    'Cluster 1 of the chosen split, strongest modulation first.', ...
    ['Neuron table: ', oscillatory_label_file], ...
    'Each row is one population neuron. session and neuron_id match the original spike train.', ...
    'oscillatory is true only for cluster 1. classification is oscillatory, non-oscillatory, or not classified when the neuron did not enter the split.', ...
    'Share of each lock type that is in that group:', ...
    type_lines))

%% 4. Figures
figure_section = 4;
% Re-run this section after editing the figure. Section 3 does not need
% to run again while shown_logit is still in the workspace. The low-power
% PCA figure and the paired feature figure also need the section 2 PCA.
if ~exist('output_folder', 'var')
    output_folder = '';
end
[output_folder, estimate_folder] = logit_folders(output_folder);
n_example_neurons = 10;
n_neurons_per_figure = 3;
example_smooth_half_s = 0.06;
example_skip_abs_lag_s = 0.02;
if ~exist('comparison_correction', 'var') || isempty(comparison_correction)
    comparison_correction = 'holm';
end
plot_example_neurons_only = false;
% High versus low power figures. false draws the percentile-logit images
% and the feature differences from the percentile features. true draws the
% Gaussian-filtered observed autocorrelogram, image above the mean, and the
% feature differences from those observed features. Classification keeps
% the source chosen by classify_on_observed_acg.
compare_power_on_observed_acg = false;
% Areas in the one-way and two-factor area ANOVAs, in axis order.
% Delete a name to leave that area out. Neurons with any other label,
% including an unstored area, stay out. A feature still needs two finite
% values in an area before that area enters its test. A feature enters
% these ANOVAs when oscillatory and non-oscillatory neurons differ on
% the high-power value, or when high and low power differ in the neurons
% that entered the split. Each contrast uses the selected multiple-comparison
% p below 0.05 inside its feature family. comparison_correction chooses
% that adjustment. 'holm' is the default.
area_comparison_areas = {'SC', 'LPAG', 'VLPAG', 'DLPAG', 'DR'};
this_dir = fileparts(mfilename('fullpath'));
addpath(fileparts(this_dir));
addpath(this_dir);
if ~exist('shown_logit', 'var')
    error('Plot_acg_population_logit:shown', ...
        'shown_logit is not in the workspace. Run section 3 first.');
end
if ~plot_example_neurons_only
% Open intervals, in seconds, for the cycle scatter below.
trough_windows_s = [0.05 0.15; 0.35 0.45];
peak_windows_s = [0.25 0.35; 0.45 0.55];

% Symmetric color range for the logit image. 1 is about the 9th and 91st
% percentiles. 2 is about the 1st and 99th.
logit_color_limit = 2;
n_colors = 256;
half = n_colors / 2;
logit_map = [ ...
    linspace(0.15, 0.96, half)', linspace(0.28, 0.96, half)', linspace(0.70, 0.96, half)'; ...
    linspace(0.96, 0.70, half)', linspace(0.96, 0.18, half)', linspace(0.96, 0.18, half)'];
first_peak_lag = lag > peak_windows_s(1, 1) & lag < peak_windows_s(1, 2);
first_trough_lag = lag > trough_windows_s(1, 1) & lag < trough_windows_s(1, 2);
second_peak_lag = lag > peak_windows_s(2, 1) & lag < peak_windows_s(2, 2);
second_trough_lag = lag > trough_windows_s(2, 1) & lag < trough_windows_s(2, 2);
if ~any(first_peak_lag) || ~any(first_trough_lag) ...
        || ~any(second_peak_lag) || ~any(second_trough_lag)
    error('Plot_acg_population_logit:window', ...
        'A peak or trough window contains no lag bin.')
end
stratum_columns = {'power_high', 'power_low'};
stratum_titles = {'High 25% power', 'Low 25% power'};
if ~exist('osc_member', 'var') || numel(osc_member) ~= numel(neuron_type)
    osc_member = false(numel(neuron_type), 1);
    osc_member(osc_rows) = true;
end
if ~exist('osc_score', 'var') || numel(osc_score) ~= numel(neuron_type)
    osc_score = nan(numel(neuron_type), 1);
end
if ~exist('imagesc_logit', 'var')
    error('Plot_acg_population_logit:shown', ...
        'imagesc_logit is not in the workspace. Run section 1 first.');
end
non_osc_rows = oscillatory_member_rows(~osc_member, osc_score);
classified_nonosc = false(numel(neuron_type), 1);
classified_nonosc(complete_rows) = true;
classified_nonosc(osc_rows) = false;
classified_nonosc_rows = oscillatory_member_rows(classified_nonosc, osc_score);
osc_mask = false(numel(neuron_type), 1);
osc_mask(osc_rows) = true;
if ~compare_power_on_observed_acg
    lock_style = lock_acg_style( ...
        'All-runs sum-to-1 percentile logit', 'Mean logit', ...
        [-logit_color_limit, logit_color_limit], logit_map, true, ...
        'percentile logit');
    draw_lock_type_acg(imagesc_logit.sum.all, lag, neuron_type, osc_mask, ...
        'oscillatory', output_folder, lock_style)
    draw_lock_type_acg(imagesc_logit.sum.all, lag, neuron_type, ~osc_mask, ...
        'non-oscillatory', output_folder, lock_style)
else
    lock_checkpoint = '';
    lock_method = 'overlap';
    lock_count = 'pairs';
    session_ready = exist('neuron_session', 'var') && exist('neuron_cluster_id', 'var') ...
        && numel(neuron_session) == numel(neuron_type) ...
        && numel(neuron_cluster_id) == numel(neuron_type);
    if exist('checkpoint', 'var') && ~isempty(checkpoint)
        lock_checkpoint = checkpoint;
    end
    if exist('acg_method', 'var') && ~isempty(acg_method)
        lock_method = acg_method;
    end
    if exist('acg_count', 'var') && ~isempty(acg_count)
        lock_count = acg_count;
    end
    if ~session_ready
        observed_all = zeros(0, 0);
        observed_all_lag = zeros(1, 0);
        observed_all_note = ['Session and neuron id are not in the workspace, ', ...
            'so the observed lock-type autocorrelograms were not drawn.'];
    else
        [observed_all, observed_all_lag, observed_all_note] = ...
            lock_type_observed_acg(lock_checkpoint, lock_method, lock_count, ...
            neuron_session, neuron_cluster_id, example_smooth_half_s, ...
            example_skip_abs_lag_s);
    end
    observed_lock_ready = ~isempty(observed_all_lag) ...
        && size(observed_all, 1) == numel(neuron_type);
    if ~observed_lock_ready
        write_summary_section(output_folder, ...
            '4. Mean autocorrelogram by lock type, oscillatory', ...
            join_summary_lines(observed_all_note))
        write_summary_section(output_folder, ...
            '4. Mean autocorrelogram by lock type, non-oscillatory', ...
            join_summary_lines(observed_all_note))
        fprintf('Lock-type observed autocorrelograms were not drawn. %s\n', ...
            observed_all_note)
    else
        lock_style = lock_acg_style( ...
            'All-runs Gaussian-filtered observed autocorrelogram', ...
            'Mean sum-to-1', ...
            observed_image_limit(observed_all_lag, observed_all), ...
            observed_sequential_map(), false, 'observed ACG');
        draw_lock_type_acg(observed_all, observed_all_lag, neuron_type, osc_mask, ...
            'oscillatory', output_folder, lock_style)
        draw_lock_type_acg(observed_all, observed_all_lag, neuron_type, ~osc_mask, ...
            'non-oscillatory', output_folder, lock_style)
    end
end
if ~compare_power_on_observed_acg
    spectrum_curves.all = imagesc_logit.sum.all;
    spectrum_curves.high = imagesc_logit.sum.power_high;
    spectrum_curves.low = imagesc_logit.sum.power_low;
    spectrum_curves.lag = lag;
    spectrum_note = ['The spectra use the sum-to-1 percentile logit, ', ...
        'the same curves drawn in the other section 4 figures.'];
    spectrum_source = 'All-runs sum-to-1 percentile logit, oscillatory neurons.';
    spectrum_line = 'The spectrum is the folded sum-to-1 percentile logit after 100 ms.';
    spectrum_pair = ['Oscillatory neurons, high and low percentile-logit spectra. ', ...
        'The left column is the power spectrum. The right column removes the aperiodic fit.'];
else
    spectrum_checkpoint = '';
    spectrum_method = 'overlap';
    spectrum_count = 'pairs';
    spectrum_session = {};
    spectrum_cluster = [];
    if exist('checkpoint', 'var') && ~isempty(checkpoint)
        spectrum_checkpoint = checkpoint;
    end
    if exist('acg_method', 'var') && ~isempty(acg_method)
        spectrum_method = acg_method;
    end
    if exist('acg_count', 'var') && ~isempty(acg_count)
        spectrum_count = acg_count;
    end
    if exist('neuron_session', 'var') && exist('neuron_cluster_id', 'var') ...
            && numel(neuron_session) == numel(neuron_type) ...
            && numel(neuron_cluster_id) == numel(neuron_type)
        spectrum_session = neuron_session;
        spectrum_cluster = neuron_cluster_id;
    end
    [spectrum_curves, spectrum_note] = observed_display_spectra( ...
        spectrum_checkpoint, spectrum_method, spectrum_count, ...
        spectrum_session, spectrum_cluster, numel(neuron_type), ...
        example_smooth_half_s, example_skip_abs_lag_s);
    spectrum_source = ['All-runs Gaussian-filtered observed autocorrelogram, ', ...
        'oscillatory neurons.'];
    spectrum_line = ['The spectrum is the Gaussian-filtered observed autocorrelogram ', ...
        'after 100 ms, the same curve drawn in the other section 4 figures.'];
    spectrum_pair = ['Oscillatory neurons, high and low observed autocorrelogram spectra. ', ...
        'The left column is the power spectrum. The right column removes the aperiodic fit.'];
end
if isempty(spectrum_curves.lag)
    write_spectrum_skip(output_folder, spectrum_note)
    fprintf('%s\n', spectrum_note)
else
    draw_oscillatory_acg_spectra(osc_rows, spectrum_curves, output_folder, ...
        spectrum_note, spectrum_source, spectrum_line, spectrum_pair)
end
cycle_n = nan(1, numel(stratum_titles));
cycle_r = cycle_n;
cycle_p = cycle_n;
high_vs_low_h = false(1, numel(lag));
high_vs_low_p = nan(1, numel(lag));
if ~compare_power_on_observed_acg
[cycle_n, cycle_r, cycle_p] = draw_power_logit_pair( ...
    imagesc_logit, osc_rows, stratum_columns, stratum_titles, ...
    'oscillatory', n_osc, n_before_osc, lag, logit_color_limit, logit_map, ...
    first_peak_lag, first_trough_lag, second_peak_lag, second_trough_lag, ...
    scale_title{1}, ...
    [cluster_method_label, ' group with the higher modulation, strongest first.'], ...
    output_folder);
[non_cycle_n, non_cycle_r, non_cycle_p] = draw_power_logit_pair( ...
    imagesc_logit, non_osc_rows, stratum_columns, stratum_titles, ...
    'non-oscillatory', numel(non_osc_rows), n_before_osc, lag, ...
    logit_color_limit, logit_map, ...
    first_peak_lag, first_trough_lag, second_peak_lag, second_trough_lag, ...
    scale_title{1}, ...
    'Neurons outside that group, strongest remaining modulation first.', ...
    output_folder);
non_cycle_lines = cycle_summary_lines(stratum_titles, non_cycle_n, non_cycle_r, non_cycle_p);
write_summary_section(output_folder, '4. Non-oscillatory logit figure', join_summary_lines( ...
    ['Output folder: ', output_folder], ...
    sprintf('Non-oscillatory neurons: %d of %d.', numel(non_osc_rows), n_before_osc), ...
    'Same two-by-two layout as the oscillatory logit figure: high power and low power, image above mean logit.', ...
    'Rows are ordered by the remaining modulation score, strongest first.', ...
    'Pearson correlation of the first cycle with the second cycle is reported here and is not drawn.', ...
    non_cycle_lines))

open_full_figure('ACG population logit, high minus low power')
subplot(2, 1, 1)
if n_osc < 1
    title('No oscillatory neurons')
    axis off
else
    if n_osc == 1
        imagesc(lag, [0.5 1.5], high_minus_low)
        ylim([0.5 1.5])
    else
        imagesc(lag, 1:n_osc, high_minus_low)
        set(gca, 'YTick', [1 n_osc])
    end
    axis tight
    clim([-logit_color_limit logit_color_limit])
    colormap(gca, logit_map)
    ylabel('Neuron')
    title('High 25% power minus low 25% power')
    colorbar
    box off
end

subplot(2, 1, 2)
hold on
plot(lag([1 end]), [0 0], ':', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off')
if n_osc >= 2
    [high_vs_low_h, high_vs_low_p] = ttest(shown_logit.sum.power_high, shown_logit.sum.power_low);
    mean_difference = mean(high_minus_low, 1, 'omitnan');
    plot(lag, mean_difference, 'k', 'LineWidth', 1.8)
    significant = high_vs_low_h == 1 & isfinite(mean_difference);
    plot(lag(significant), mean_difference(significant), '.', ...
        'Color', [0.7 0.25 0.25], 'MarkerSize', 14)
else
    high_vs_low_h = false(1, numel(lag));
    high_vs_low_p = nan(1, numel(lag));
    if n_osc == 1
        plot(lag, high_minus_low, 'k', 'LineWidth', 1.8)
    end
end
xlabel('Lag (s)')
ylabel('Mean logit difference')
title('Red marks a paired difference at p < 0.05')
box off
save_script_figure(output_folder)
non_n = numel(classified_nonosc_rows);
non_high = imagesc_logit.sum.power_high(classified_nonosc_rows, :);
non_low = imagesc_logit.sum.power_low(classified_nonosc_rows, :);
non_difference = non_high - non_low;
open_full_figure('ACG population logit, non-oscillatory, high minus low power')
subplot(2, 1, 1)
if non_n < 1
    title('No non-oscillatory neurons')
    axis off
else
    if non_n == 1
        imagesc(lag, [0.5 1.5], non_difference)
        ylim([0.5 1.5])
    else
        imagesc(lag, 1:non_n, non_difference)
        set(gca, 'YTick', [1 non_n])
    end
    axis tight
    clim([-logit_color_limit logit_color_limit])
    colormap(gca, logit_map)
    ylabel('Neuron')
    title('High 25% power minus low 25% power')
    colorbar
    box off
end
subplot(2, 1, 2)
hold on
plot(lag([1 end]), [0 0], ':', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off')
if non_n >= 2
    [non_high_vs_low_h, non_high_vs_low_p] = ttest(non_high, non_low);
    non_mean_difference = mean(non_difference, 1, 'omitnan');
    plot(lag, non_mean_difference, 'k', 'LineWidth', 1.8)
    non_significant = non_high_vs_low_h == 1 & isfinite(non_mean_difference);
    plot(lag(non_significant), non_mean_difference(non_significant), '.', ...
        'Color', [0.7 0.25 0.25], 'MarkerSize', 14)
else
    non_high_vs_low_h = false(1, numel(lag));
    non_high_vs_low_p = nan(1, numel(lag));
    if non_n == 1
        plot(lag, non_difference, 'k', 'LineWidth', 1.8)
    end
end
xlabel('Lag (s)')
ylabel('Mean logit difference')
title('Red marks a paired difference at p < 0.05')
box off
save_script_figure(output_folder)
n_non_sig = sum(non_high_vs_low_h(:) == 1);
finite_non_p = isfinite(non_high_vs_low_p);
if any(finite_non_p)
    [min_non_p, local_non] = min(non_high_vs_low_p(finite_non_p));
    finite_non_index = find(finite_non_p);
    min_non_lag = lag(finite_non_index(local_non));
    non_lag_line = sprintf(['Paired t-tests across %d lag bins. %d bins have uncorrected p < 0.05. ', ...
        'Smallest uncorrected p = %.4g at lag %.3f s.'], numel(lag), n_non_sig, min_non_p, min_non_lag);
else
    non_lag_line = sprintf('No paired lag test was run. Non-oscillatory neurons: %d.', non_n);
end
write_summary_section(output_folder, '4. Non-oscillatory high minus low power', join_summary_lines( ...
    sprintf('Non-oscillatory neurons: %d. They entered the split and are not cluster 1.', non_n), ...
    'The image is the high-power sum-to-1 logit minus the low-power sum-to-1 logit.', ...
    'Rows are ordered by the remaining modulation score, strongest first.', ...
    'Each lag is a paired t-test of the same non-oscillatory neurons, high power minus low power.', ...
    'These lag tests are not part of the feature-family correction.', ...
    non_lag_line))
else
% Observed sum-to-1 autocorrelograms, Gaussian-filtered like the examples.
% The image of each neuron is above that tail's mean. The paired
% difference is a separate figure for each group.
if ~exist('acg_method', 'var') || isempty(acg_method)
    acg_method = 'overlap';
end
if ~exist('acg_count', 'var') || isempty(acg_count)
    acg_count = 'pairs';
end
if ~exist('checkpoint', 'var') || isempty(checkpoint)
    checkpoint = '';
end
if ~exist('neuron_session', 'var') || ~exist('neuron_cluster_id', 'var') ...
        || numel(neuron_session) ~= numel(neuron_type) ...
        || numel(neuron_cluster_id) ~= numel(neuron_type)
    observed_high = [];
    observed_low = [];
    observed_lag = [];
    observed_note = ['Session and neuron id are not in the workspace, ', ...
        'so the observed autocorrelograms were not drawn.'];
else
    observed_summary_path = stratum_summary_path(checkpoint, acg_method, acg_count);
    [observed_high, observed_low, observed_lag, observed_note] = ...
        smoothed_observed_population(observed_summary_path, neuron_session, ...
        neuron_cluster_id, example_smooth_half_s, example_skip_abs_lag_s);
end
observed_ready = ~isempty(observed_lag) && size(observed_high, 1) == numel(neuron_type) ...
    && size(observed_low, 1) == numel(neuron_type);
if ~observed_ready
    write_summary_section(output_folder, ...
        '4. Observed autocorrelogram, high and low power', ...
        join_summary_lines(observed_note))
    fprintf('Observed autocorrelogram figures were not drawn. %s\n', observed_note)
else
    observed_groups = {'oscillatory', 'non-oscillatory'};
    observed_row_sets = {osc_rows, classified_nonosc_rows};
    observed_order_notes = { ...
        'Cluster 1, strongest modulation first.', ...
        'Entered the split and not cluster 1, strongest remaining modulation first.'};
    observed_mean_lines = cell(1, 2);
    observed_diff_lines = cell(1, 2);
    for g = 1:2
        these_rows = observed_row_sets{g};
        matched = draw_observed_power_pair(observed_high, observed_low, observed_lag, ...
            these_rows, observed_groups{g}, numel(neuron_type), output_folder);
        [obs_h, obs_p] = draw_observed_power_difference(observed_high, observed_low, ...
            observed_lag, these_rows, observed_groups{g}, numel(neuron_type), output_folder);
        observed_mean_lines{g} = sprintf('%s: %d neurons, %d with a curve. %s', ...
            observed_groups{g}, numel(these_rows), matched, observed_order_notes{g});
        observed_diff_lines{g} = observed_difference_line(observed_lag, obs_h, obs_p, ...
            observed_groups{g}, numel(these_rows));
        if g == 1
            high_vs_low_h = obs_h;
            high_vs_low_p = obs_p;
        end
    end
    write_summary_section(output_folder, ...
        '4. Observed autocorrelogram, high and low power', join_summary_lines( ...
        observed_note, ...
        'Each group has one figure. The top row is the image of every neuron. The bottom row is the mean.', ...
        'High power and low power share the color range and the mean y-axis.', ...
        'The color range uses lags at and after 0.05 s, so the unsmoothed center does not set it.', ...
        observed_mean_lines))
    write_summary_section(output_folder, ...
        '4. Observed autocorrelogram, high minus low power', join_summary_lines( ...
        'Each group has its own difference figure. The image is high power minus low power.', ...
        'The lower panel is the mean of that paired difference.', ...
        'Red points mark a paired t-test at uncorrected p < 0.05. These lag tests are not in the feature-family correction.', ...
        'The color range uses lags at and after 0.05 s.', ...
        observed_diff_lines))
end
end
if ~compare_power_on_observed_acg
    write_summary_section(output_folder, ...
        '4. Observed autocorrelogram, high and low power', join_summary_lines( ...
        'compare_power_on_observed_acg is false, so the Gaussian-filtered observed figures were not drawn.', ...
        'The high-versus-low images in this run are the percentile logit.'))
    write_summary_section(output_folder, ...
        '4. Observed autocorrelogram, high minus low power', join_summary_lines( ...
        'compare_power_on_observed_acg is false, so this observed difference was not drawn.'))
else
    write_summary_section(output_folder, '4. Non-oscillatory logit figure', join_summary_lines( ...
        'compare_power_on_observed_acg is true, so the percentile-logit images were not drawn.', ...
        'The mean autocorrelogram in this run is the Gaussian-filtered observed curve.'))
    write_summary_section(output_folder, '4. Non-oscillatory high minus low power', join_summary_lines( ...
        'compare_power_on_observed_acg is true, so the percentile-logit difference was not drawn.', ...
        'The paired difference in this run is the Gaussian-filtered observed autocorrelogram.'))
end

% One PCA and one t-SNE include the high-power neurons and the oscillatory
% neurons at low power. Both use the oscillatory features from the split.
% Non-oscillatory features are not in this plane. Every embedding figure
% below uses that plane. Figures that omit the low-power points keep the
% same coordinates.
if ~exist('feature_mean', 'var') || ~exist('feature_sigma', 'var') ...
        || ~exist('feature_names', 'var') || ~exist('complete_rows', 'var') ...
        || ~exist('feature_table', 'var') || ~exist('imagesc_sum_power_low', 'var') ...
        || ~exist('osc_rows', 'var') || ~exist('Xz', 'var')
    error('Plot_acg_population_logit:pca', ...
        'The high-power features are not in the workspace. Run sections 2 and 3 first.');
end
if ~exist('classify_on_observed_acg', 'var') || isempty(classify_on_observed_acg)
    classify_on_observed_acg = false;
end
if ~exist('n_shuffles', 'var') || isempty(n_shuffles)
    n_shuffles = 500;
end
if ~classify_on_observed_acg
    positive_lag = lag > 0;
    feature_table_low = acg2features( ...
        imagesc_sum_power_low(:, positive_lag), lag(positive_lag));
    feature_table_low = append_nonosc_features(feature_table_low, imagesc_sum_power_low, lag);
    [feature_table, feature_table_low, outlier_lines] = screen_extreme_features( ...
        feature_table, feature_table_low, n_shuffles);
else
    outlier_lines = {['Classification features are the Gaussian-filtered observed autocorrelogram. ', ...
        'Section 2 applied the extreme-value screen. They were not replaced by the percentile logit.']};
end
for i_outlier = 1:numel(outlier_lines)
    fprintf('%s\n', outlier_lines{i_outlier})
end
write_summary_section(output_folder, '4. Extreme feature values', join_summary_lines( ...
    outlier_lines))
X_low = feature_table_low{complete_rows, feature_names};
Xz_low = (X_low - feature_mean) ./ feature_sigma;
osc_in_complete = ismember(complete_rows(:), osc_rows(:));
low_member = osc_in_complete & all(isfinite(Xz_low), 2);
X_embed = [Xz; Xz_low(low_member, :)];
group_id = ones(size(Xz, 1), 1);
group_id(~osc_in_complete) = 2;
group_id = [group_id; 3 * ones(sum(low_member), 1)];
[~, power_score, ~, ~, power_explained] = pca(X_embed);
n_embed = size(X_embed, 1);
candidate_perplexity = [5 15 30 50];
candidate_perplexity = candidate_perplexity( ...
    candidate_perplexity < (n_embed - 1) / 3);
if isempty(candidate_perplexity)
    candidate_perplexity = max(2, floor((n_embed - 1) / 3));
end
if numel(candidate_perplexity) >= 2
    embed_perplexity = candidate_perplexity(2);
else
    embed_perplexity = candidate_perplexity(1);
end
rng(42);
Y_power = tsne(X_embed, ...
    'NumDimensions', 2, ...
    'Perplexity', embed_perplexity, ...
    'Standardize', false, ...
    'Distance', 'euclidean');
fprintf(['Shared embedding. Low-power oscillatory neurons: %d. ', ...
    'Omitted for missing low-power features: %d.\n'], ...
    sum(low_member), sum(osc_in_complete) - sum(low_member))
power_color = [0.84 0.37 0.00; 0.45 0.28 0.62; 0.00 0.45 0.70];
power_label = { ...
    'Oscillatory, high power', ...
    'Non-oscillatory, high power', ...
    'Oscillatory, low power'};
power_caption = { ...
    'Orange circles are oscillatory neurons at high power. Purple circles are the other high-power neurons.', ...
    'The plane uses the oscillatory features only. Non-oscillatory features are not in this PCA or t-SNE.', ...
    'Bands use the same colors. Axis limits come from the shared plane, including the low-power points.'};
draw_power_embedding(power_score(:, 1:2), group_id, [1 2], power_color, power_label, ...
    output_folder, 'PCA oscillatory and non-oscillatory', ...
    sprintf('PC1 (%.1f%%)', power_explained(1)), ...
    sprintf('PC2 (%.1f%%)', power_explained(2)), ...
    [power_caption, {'Low-power oscillatory neurons are in this PCA and are not drawn.'}])
draw_power_embedding(power_score(:, 1:2), group_id, [1 2 3], power_color, power_label, ...
    output_folder, 'PCA oscillatory and non-oscillatory with low power', ...
    sprintf('PC1 (%.1f%%)', power_explained(1)), ...
    sprintf('PC2 (%.1f%%)', power_explained(2)), ...
    [power_caption, {'Blue triangles are the same oscillatory neurons at low power.'}])
draw_power_embedding(Y_power, group_id, [1 2], power_color, power_label, ...
    output_folder, 't-SNE oscillatory and non-oscillatory', ...
    't-SNE 1', 't-SNE 2', ...
    [power_caption, {sprintf('Perplexity = %g. Low-power oscillatory neurons are in this t-SNE and are not drawn.', ...
        embed_perplexity)}])
draw_power_embedding(Y_power, group_id, [1 2 3], power_color, power_label, ...
    output_folder, 't-SNE oscillatory and non-oscillatory with low power', ...
    't-SNE 1', 't-SNE 2', ...
    [power_caption, {sprintf('Perplexity = %g. Blue triangles are the same oscillatory neurons at low power.', ...
        embed_perplexity)}])

n_high = size(Xz, 1);
lock_embedding_labels = lock_labels_for_rows(neuron_type, complete_rows);
lock_embedding_keep = { ...
    true(n_high, 1), ...
    ismember(complete_rows(:), osc_rows(:))};
lock_embedding_names = {'all neurons', 'oscillatory neurons'};
lock_xy = {power_score(1:n_high, 1:2), Y_power(1:n_high, :)};
lock_x_label = { ...
    sprintf('PC1 (%.1f%%)', power_explained(1)), ...
    't-SNE 1'};
lock_y_label = { ...
    sprintf('PC2 (%.1f%%)', power_explained(2)), ...
    't-SNE 2'};
lock_plane = {'PCA', 't-SNE'};
for plane = 1:2
    for set_n = 1:2
        if ~any(lock_embedding_keep{set_n})
            fprintf('No %s were available for the lock-type %s.\n', ...
                lock_embedding_names{set_n}, lock_plane{plane})
            continue
        end
        draw_lock_type_embedding( ...
            lock_xy{plane}(lock_embedding_keep{set_n}, :), ...
            lock_embedding_labels(lock_embedding_keep{set_n}), output_folder, ...
            ['Lock type in the shared ', lock_plane{plane}, ', ', lock_embedding_names{set_n}], ...
            lock_x_label{plane}, lock_y_label{plane}, ...
            {['Black points are the ', lock_embedding_names{set_n}, ...
                ' in the shared ', lock_plane{plane}, '.'], ...
            'That plane uses the oscillatory features only. It also contains the oscillatory neurons at low power. Those points are not drawn here.', ...
            'Blue is trough, red is peak, and green is unlocked.'})
    end
end

% Same columns as the cluster violins. High values come from the
% high-power feature table. Low values are the same neurons at low power.
comparison_names = { ...
    'Modulation1', 'Modulation2', 'PeakInterval', 'TroughInterval', ...
    'OscillationScore', 'Baseline', ...
    'DominantFrequency', 'PeakFrequency', 'TroughFrequency', ...
    'Persistence', 'Peak1', 'Peak2', 'Trough1', 'Trough2', ...
    'GammaAmplitude', 'GammaShape', 'GammaScale', 'GammaBaseline', ...
    'GammaR2', 'GammaRMSE', ...
    'DiffExpAmplitude', 'DiffExpRise', 'DiffExpDecay', 'DiffExpBaseline', ...
    'DiffExpR2', 'DiffExpRMSE', 'PeakAmplitude', 'AUC'};
comparison_titles = { ...
    'Modulation1', 'Modulation2', 'PeakInterval', 'TroughInterval', ...
    'OscillationScore', 'Baseline', ...
    'DominantFrequency', 'PeakFrequency', 'TroughFrequency', ...
    'Persistence (2nd / 1st modulation)', 'Peak1', 'Peak2', 'Trough1', 'Trough2', ...
    'Gamma amplitude', 'Gamma shape', 'Gamma scale', 'Gamma baseline', ...
    'Gamma R2', 'Gamma RMSE', ...
    'Diff-exp amplitude', 'Diff-exp rise', 'Diff-exp decay', 'Diff-exp baseline', ...
    'Diff-exp R2', 'Diff-exp RMSE', 'Peak amplitude', 'AUC'};
if ~exist('percentile_feature_high', 'var') || ~exist('percentile_feature_low', 'var')
    percentile_feature_high = table();
    percentile_feature_low = table();
end
if ~exist('observed_feature_high', 'var') || ~exist('observed_feature_low', 'var')
    observed_feature_high = table();
    observed_feature_low = table();
end
[compare_high, compare_low, compare_source] = power_comparison_features( ...
    compare_power_on_observed_acg, feature_table, feature_table_low, ...
    percentile_feature_high, percentile_feature_low, ...
    observed_feature_high, observed_feature_low, n_shuffles);
fprintf('High versus low power features: %s\n', compare_source)
low_names = compare_low.Properties.VariableNames;
high_names = compare_high.Properties.VariableNames;
high_compare = zeros(numel(osc_rows), 0);
low_compare = zeros(numel(osc_rows), 0);
compare_titles = {};
compare_group = {};
for j = 1:numel(comparison_names)
    this_name = comparison_names{j};
    if ~ismember(this_name, high_names) || ~ismember(this_name, low_names)
        continue
    end
    high_column = compare_high{osc_rows, this_name};
    low_column = compare_low{osc_rows, this_name};
    if ~isnumeric(high_column) || ~isnumeric(low_column)
        continue
    end
    high_compare(:, end + 1) = high_column; %#ok<AGROW>
    low_compare(:, end + 1) = low_column; %#ok<AGROW>
    compare_titles{end + 1} = comparison_titles{j}; %#ok<AGROW>
    compare_group{end + 1} = component_group_name(this_name); %#ok<AGROW>
end
if all(ismember({'Peak1', 'Peak2'}, high_names)) ...
        && all(ismember({'Peak1', 'Peak2'}, low_names))
    high_compare(:, end + 1) = compare_high{osc_rows, 'Peak1'} ...
        - compare_high{osc_rows, 'Peak2'}; %#ok<AGROW>
    low_compare(:, end + 1) = compare_low{osc_rows, 'Peak1'} ...
        - compare_low{osc_rows, 'Peak2'}; %#ok<AGROW>
    compare_titles{end + 1} = 'Peak1 - Peak2'; %#ok<AGROW>
    compare_group{end + 1} = 'oscillatory'; %#ok<AGROW>
end
if ~isempty(compare_titles)
    n_compare = numel(compare_titles);
    paired_stats = repmat(empty_feature_stats(), n_compare, 1);
    for j = 1:n_compare
        pair = isfinite(high_compare(:, j)) & isfinite(low_compare(:, j));
        paired_stats(j) = compare_two_samples( ...
            high_compare(pair, j), low_compare(pair, j), 'paired');
        paired_stats(j).feature = compare_titles{j};
        paired_stats(j).role = '';
    end
    paired_stats = assign_holm_by_group(paired_stats, compare_group);
    component_groups = {'oscillatory', 'non-oscillatory'};
    for g = 1:numel(component_groups)
        keep = find(strcmp(compare_group, component_groups{g}));
        if isempty(keep)
            continue
        end
        open_full_figure(['High versus low power, ', component_groups{g}, ' features'])
        n_compare_cols = 5;
        tiledlayout(ceil(numel(keep) / n_compare_cols), n_compare_cols, ...
            'TileSpacing', 'compact')
        for ii = 1:numel(keep)
            j = keep(ii);
            nexttile
            high_vals = high_compare(:, j);
            low_vals = low_compare(:, j);
            pair = isfinite(high_vals) & isfinite(low_vals);
            hold on
            if any(pair)
                y_high = high_vals(pair);
                y_low = low_vals(pair);
                point_offset = violin_point_offset(numel(y_high));
                draw_one_violin(1, y_high, [0.84 0.37 0.00])
                draw_one_violin(2, y_low, [0.00 0.45 0.70])
                plot([1 + point_offset.'; 2 + point_offset.'], ...
                    [y_high.'; y_low.'], '-', 'Color', [0.62 0.62 0.62], ...
                    'LineWidth', 0.3)
                plot([1 2], [mean(y_high), mean(y_low)], '-', ...
                    'Color', [0.1 0.1 0.1], 'LineWidth', 2.4, 'HandleVisibility', 'off')
                draw_violin_mean_bar(1, y_high)
                draw_violin_mean_bar(2, y_low)
                scatter(1 + point_offset, y_high, 12, [0 0 0], 'filled', ...
                    'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none')
                scatter(2 + point_offset, y_low, 12, [0 0 0], 'filled', ...
                    'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none')
            end
            title({compare_titles{j}, comparison_p_title( ...
                paired_stats(j).raw_p, paired_stats(j).holm_p, ...
                two_group_correction_method())}, 'Interpreter', 'none')
            xlim([0.4 2.6])
            set(gca, 'XTick', [1 2], 'XTickLabel', {'High power', 'Low power'})
            grid on
            if any(pair)
                apply_comparison_ylim([y_high; y_low])
            end
        end
        sgtitle({'Same oscillatory neurons at high and low power.', ...
            compare_source, ...
            [component_groups{g}, ' features only.'], ...
            'Thin lines join one neuron. Thick bars are means and the line between them.', ...
            two_group_correction_note(), ...
            comparison_axis_note()})
        save_script_figure(output_folder)
    end
    draw_power_pair_summary(high_compare, low_compare, compare_titles, ...
        compare_group, paired_stats, output_folder, 'oscillatory neurons', ...
        ['Same oscillatory neurons at high and low power. ', compare_source, '.'])
else
    paired_stats = empty_feature_stats();
    paired_stats(1) = [];
end
draw_paired_power_features(compare_high, compare_low, classified_nonosc_rows, ...
    comparison_names, comparison_titles, output_folder, ...
    'non-oscillatory neurons', ...
    ['Same non-oscillatory neurons at high and low power. ', compare_source, '.'], ...
    '4. Feature comparison, high versus low power, non-oscillatory neurons')

type_test = area_enrichment(lock_type_label, type_observed, type_total);
draw_membership_bars(type_percent, type_observed, type_total, lock_type_label, type_test, ...
    output_folder, 'Oscillatory cells within each lock type', ...
    'Oscillatory within type (%)', ...
    {sprintf('Trough %d/%d, peak %d/%d, unlocked %d/%d, non-classified %d/%d', ...
        type_observed(1), type_total(1), type_observed(2), type_total(2), ...
        type_observed(3), type_total(3), type_observed(4), type_total(4)), ...
    'Holm-Sidak p: more oscillatory than the other lock types'}, true)
write_enrichment_summary(output_folder, '4. Oscillatory share by lock type', ...
    lock_type_label, type_observed, type_total, type_test, ...
    'The denominator is every neuron of that lock type. The numerator is how many of them are in the oscillatory group.', ...
    'a higher oscillatory count than expected from the other lock types', ...
    'Area unknown is not a lock type, so every lock type with neurons is tested.', ...
    'Every lock type has at least one oscillatory neuron.', ...
    'Lock types with no oscillatory neuron: ')
if ~exist('neuron_area', 'var') || numel(neuron_area) ~= numel(neuron_type)
    if exist('records', 'var') && exist('neuron_record_index', 'var')
        [neuron_session, neuron_area, neuron_cluster_id] = ...
            neuron_identity_from_records(records, neuron_record_index);
    elseif exist('checkpoint', 'var') && exist('neuron_record_index', 'var')
        stored_id = load(checkpoint, 'shuffle_records');
        id_records = stored_id.shuffle_records;
        if ~iscell(id_records)
            id_records = num2cell(id_records(:));
        end
        [neuron_session, neuron_area, neuron_cluster_id] = ...
            neuron_identity_from_records(id_records(:), neuron_record_index);
    else
        neuron_session = repmat({''}, numel(neuron_type), 1);
        neuron_area = repmat({''}, numel(neuron_type), 1);
        neuron_cluster_id = nan(numel(neuron_type), 1);
    end
end
[area_percent, area_observed, area_total, area_label] = ...
    area_osc_rate(neuron_area, osc_rows);
area_test = area_enrichment(area_label, area_observed, area_total);
open_full_figure('Oscillatory cells within each brain area')
shown_area = area_percent;
shown_area(~isfinite(shown_area)) = 0;
hold on
for k = 1:numel(area_label)
    bar(k, shown_area(k), 'FaceColor', [0.20 0.45 0.80], 'BarWidth', 0.8)
    if area_test.tested(k) && isfinite(area_test.holm_p(k))
        bar_text = sprintf('%d/%d\nHolm-Sidak p = %.3g', ...
            area_observed(k), area_total(k), area_test.holm_p(k));
    else
        bar_text = sprintf('%d/%d', area_observed(k), area_total(k));
    end
    text(k, min(shown_area(k) + 4, 100), bar_text, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'Interpreter', 'none')
end
set(gca, 'XTick', 1:numel(area_label), 'XTickLabel', area_label)
try
    set(gca, 'TickLabelInterpreter', 'none')
catch
end
ylabel('Oscillatory within area (%)')
ylim([0 130])
title({'Share of analysed neurons in each area that are oscillatory', ...
    'Holm-Sidak p: more oscillatory than the other analysed areas'})
box off
save_script_figure(output_folder)
area_lines = cell(1, numel(area_label));
for k = 1:numel(area_label)
    if area_test.tested(k)
        area_lines{k} = sprintf('%-16s %4d/%-4d  expected %7.2f  raw p %8.3g  Holm-Sidak p %8.3g', ...
            area_label{k}, area_observed(k), area_total(k), area_test.expected(k), ...
            area_test.raw_p(k), area_test.holm_p(k));
    else
        area_lines{k} = sprintf('%-16s %4d/%-4d  not tested', ...
            area_label{k}, area_observed(k), area_total(k));
    end
end
missing_area = area_label(area_observed == 0);
if isempty(missing_area)
    missing_line = 'Every analysed area has at least one oscillatory neuron.';
else
    missing_line = ['Areas with no oscillatory neuron: ', strjoin(missing_area, ', '), '.'];
end
if all(strcmp(area_label, 'area unknown'))
    area_note = 'No brain area was stored on these neurons. Re-run section 1, or run section 4 while the shuffle checkpoint is available.';
else
    area_note = 'The denominator is every analysed neuron in that area. The numerator is how many of them are in the oscillatory group.';
end
if isfinite(area_test.chi2_p)
    chi_line = sprintf('Pearson chi-square across tested areas: chi2 = %.4g, df = %.0f, p = %.4g. Smallest expected cell = %.2f.', ...
        area_test.chi2, area_test.df, area_test.chi2_p, area_test.min_expected);
else
    chi_line = 'The chi-square test was not run. Fewer than two named areas had analysed neurons.';
end
if isfinite(area_test.min_expected) && area_test.min_expected < 5
    chi_caution = 'An expected cell is below 5, so the chi-square p is a rough check. Use the Fisher p-values for each area.';
else
    chi_caution = 'The chi-square p asks whether the areas share one oscillatory rate.';
end
write_summary_section(output_folder, '4. Oscillatory share by brain area', join_summary_lines( ...
    area_note, ...
    'Each tested area is compared with the other analysed neurons by a one-sided Fisher exact test.', ...
    'The alternative is a higher oscillatory count than expected from those other neurons.', ...
    'The expected count is the area size times the oscillatory rate of all tested neurons.', ...
    'Holm-Sidak adjusts the Fisher p-values across the tested areas. Area unknown is not tested.', ...
    chi_line, ...
    chi_caution, ...
    area_lines, ...
    missing_line))
[non_type_percent, non_type_observed, non_type_total, non_type_label] = ...
    lock_type_osc_rate(neuron_type, classified_nonosc_rows);
non_type_test = area_enrichment(non_type_label, non_type_observed, non_type_total);
draw_membership_bars(non_type_percent, non_type_observed, non_type_total, non_type_label, ...
    non_type_test, output_folder, 'Non-oscillatory cells within each lock type', ...
    'Non-oscillatory within type (%)', ...
    {'Share of each lock type that is non-oscillatory.', ...
    'Holm-Sidak p: more non-oscillatory than the other lock types'}, true)
write_enrichment_summary(output_folder, '4. Non-oscillatory share by lock type', ...
    non_type_label, non_type_observed, non_type_total, non_type_test, ...
    'The denominator is every neuron of that lock type. The numerator is how many entered the split and are not cluster 1.', ...
    'a higher non-oscillatory count than expected from the other lock types', ...
    'Neurons that did not enter the split are in the denominator and not in the numerator.', ...
    'Every lock type has at least one non-oscillatory neuron.', ...
    'Lock types with no non-oscillatory neuron: ')
[non_area_percent, non_area_observed, non_area_total, non_area_label] = ...
    area_osc_rate(neuron_area, classified_nonosc_rows);
non_area_test = area_enrichment(non_area_label, non_area_observed, non_area_total);
draw_membership_bars(non_area_percent, non_area_observed, non_area_total, non_area_label, ...
    non_area_test, output_folder, 'Non-oscillatory cells within each brain area', ...
    'Non-oscillatory within area (%)', ...
    {'Share of analysed neurons in each area that are non-oscillatory.', ...
    'Holm-Sidak p: more non-oscillatory than the other analysed areas'}, false)
write_enrichment_summary(output_folder, '4. Non-oscillatory share by brain area', ...
    non_area_label, non_area_observed, non_area_total, non_area_test, ...
    'The denominator is every analysed neuron in that area. The numerator is how many entered the split and are not cluster 1.', ...
    'a higher non-oscillatory count than expected from those other neurons', ...
    'Holm-Sidak adjusts the Fisher p-values across the tested areas. Area unknown is not tested.', ...
    'Every analysed area has at least one non-oscillatory neuron.', ...
    'Areas with no non-oscillatory neuron: ')
area_feature_names = [comparison_names, {'Peak1 - Peak2'}];
area_feature_titles = [comparison_titles, {'Peak1 - Peak2'}];
[osc_feature_names, osc_feature_titles, nonosc_names, nonosc_titles] = ...
    split_component_features(area_feature_names, area_feature_titles);
component_feature_names = {osc_feature_names, nonosc_names};
component_feature_titles = {osc_feature_titles, nonosc_titles};
component_labels = {'oscillatory', 'non-oscillatory'};
if ~exist('feature_table_low', 'var')
    feature_table_low = table();
end
[screened_names, screened_titles, screen_lines] = features_for_area_anova( ...
    feature_table, feature_table_low, osc_rows, classified_nonosc_rows, ...
    complete_rows, area_feature_names, area_feature_titles);
[area_osc_names, area_osc_titles, area_non_names, area_non_titles] = ...
    split_component_features(screened_names, screened_titles);
area_component_names = {area_osc_names, area_non_names};
area_component_titles = {area_osc_titles, area_non_titles};
if isempty(screened_titles)
    fprintf(['No feature differed between oscillatory and non-oscillatory ', ...
        'neurons or between high and low power, so the area ANOVAs were not drawn.\n'])
else
    fprintf(['Area ANOVA features that differ by oscillatory group or by ', ...
        'high versus low power: %s\n'], strjoin(screened_titles, ', '))
end
write_summary_section(output_folder, '4. Features kept for the area ANOVAs', ...
    join_summary_lines(screen_lines))
n_descriptor_cols = 5;
area_scope = ['Areas: ', strjoin(area_comparison_areas, ', '), '.'];
area_feature_rule = ['A feature is included when oscillatory and non-oscillatory neurons ', ...
    'differ on the high-power value, or when high and low power differ in the neurons that entered the split. ', ...
    'Each contrast uses ', correction_display_name(two_group_correction_method()), ...
    ' p below 0.05 within its feature family.'];
for g = 1:2
    area_anova = area_feature_anova(feature_table, neuron_area, ...
        area_component_names{g}, area_component_titles{g}, area_comparison_areas);
    draw_area_feature_figure(area_anova, output_folder, n_descriptor_cols, ...
        [component_labels{g}, ' features by brain area'], ...
        {['High-power ', component_labels{g}, ' features by brain area.'], ...
        area_scope, ...
        area_feature_rule, ...
        'Holm-Sidak is computed only across the features in this figure.', ...
        'Points are neurons. Bars are means. Stars mark pairwise differences after a significant ANOVA.'})
    write_summary_section(output_folder, ...
        ['4. ', component_labels{g}, ' features by brain area'], ...
        area_feature_report(area_anova, { ...
        ['One-way ANOVA of each high-power ', component_labels{g}, ' feature, with brain area as the factor.'], ...
        area_feature_rule, ...
        'The areas are area_comparison_areas, in that order.', ...
        area_scope, ...
        'Neurons in any other area, including an unstored area, are excluded.', ...
        'An area is included in a feature only when it has at least two finite values.', ...
        'Holm-Sidak adjusts the ANOVA p-values only across the features in this figure.', ...
        'Pairwise equal-variance t-tests are run only when that ANOVA Holm-Sidak p is below 0.05.', ...
        'Those pairs are then Holm-Sidak adjusted within the feature. Stars use that adjusted p.'}))
end
lock_anova = repmat(empty_area_anova(), 0, 1);
osc_lock_anova = lock_anova;
classifier_feature_names = {};
classifier_feature_titles = {};
for g = 1:2
    this_lock = lock_type_feature_anova(feature_table, neuron_type, ...
        component_feature_names{g}, component_feature_titles{g});
    draw_lock_feature_figure(this_lock, output_folder, n_descriptor_cols, ...
        [component_labels{g}, ' features by lock type'], ...
        {['High-power ', component_labels{g}, ' features by lock type, all classified neurons.'], ...
        'Holm-Sidak is computed only across the features in this figure.', ...
        'Non-classified cells are left out.', ...
        'Points are neurons. Bars are means. Stars mark pairwise differences after a significant ANOVA.'})
    write_summary_section(output_folder, ...
        ['4. ', component_labels{g}, ' features by lock type'], ...
        area_feature_report(this_lock, { ...
        ['One-way ANOVA of each high-power ', component_labels{g}, ' feature, with lock type as the factor.'], ...
        'Every classified high-power neuron is included.', ...
        'The groups are trough, peak, and unlocked. Non-classified cells are excluded.', ...
        'A lock type is included in a feature only when it has at least two finite values.', ...
        'Holm-Sidak adjusts the ANOVA p-values only across the features in this figure.', ...
        'Pairwise equal-variance t-tests are run only when that ANOVA Holm-Sidak p is below 0.05.', ...
        'Those pairs are then Holm-Sidak adjusted within the feature. Stars use that adjusted p.'}))
    this_osc_lock = lock_type_feature_anova(feature_table, neuron_type, ...
        component_feature_names{g}, component_feature_titles{g}, osc_rows);
    draw_lock_feature_figure(this_osc_lock, output_folder, n_descriptor_cols, ...
        [component_labels{g}, ' features by lock type, oscillatory neurons'], ...
        {['High-power ', component_labels{g}, ' features by lock type, oscillatory neurons only.'], ...
        'Holm-Sidak is computed only across the features in this figure.', ...
        'Oscillatory neurons are cluster 1 from section 3. Non-classified cells are left out.', ...
        'Points are neurons. Bars are means. Stars mark pairwise differences after a significant ANOVA.'})
    write_summary_section(output_folder, ...
        ['4. ', component_labels{g}, ' features by lock type, oscillatory neurons'], ...
        area_feature_report(this_osc_lock, { ...
        ['One-way ANOVA of each high-power ', component_labels{g}, ' feature, with lock type as the factor.'], ...
        'Only oscillatory neurons are included. They are cluster 1 from section 3.', ...
        'The groups are trough, peak, and unlocked. Non-classified cells are excluded.', ...
        'A lock type is included in a feature only when it has at least two finite values.', ...
        'Holm-Sidak adjusts the ANOVA p-values only across the features in this figure.', ...
        'Pairwise equal-variance t-tests are run only when that ANOVA Holm-Sidak p is below 0.05.', ...
        'Those pairs are then Holm-Sidak adjusted within the feature. Stars use that adjusted p.'}))
    lock_anova = [lock_anova; this_lock(:)]; %#ok<AGROW>
    osc_lock_anova = [osc_lock_anova; this_osc_lock(:)]; %#ok<AGROW>
    classifier_feature_names = [classifier_feature_names, component_feature_names{g}]; %#ok<AGROW>
    classifier_feature_titles = [classifier_feature_titles, component_feature_titles{g}]; %#ok<AGROW>
end
osc_two_way_names = {'Modulation1', 'Modulation2', 'Baseline', 'Peak2', 'Trough1', 'Peak1 - Peak2'};
two_way_name_sets = {osc_two_way_names, nonoscillatory_feature_names()};
for g = 1:2
    [two_way_samples, two_way_with, two_way_without] = two_way_component_models( ...
        feature_table, neuron_area, neuron_type, ...
        screened_names, screened_titles, two_way_name_sets{g}, area_comparison_areas);
    two_way_panel_names = cell(1, numel(two_way_samples));
    for j = 1:numel(two_way_samples)
        two_way_panel_names{j} = two_way_samples{j}.feature;
    end
    if isempty(two_way_panel_names)
        two_way_panel_line = 'No feature in this group was drawn.';
    else
        two_way_panel_line = ['Panels: ', strjoin(two_way_panel_names, ', '), '.'];
    end
    draw_two_way_panels(two_way_samples, two_way_with, output_folder, ...
        ['Two-factor ANOVA with interaction, ', component_labels{g}, ' features'], ...
        {'Area and cell type, with an interaction.', ...
        [component_labels{g}, ' features only.'], ...
        area_feature_rule, ...
        area_scope, ...
        'Neurons outside that list and non-classified cells are left out.', ...
        'Blue is trough, red is peak, green is unlocked.', ...
        'Holm-Sidak is computed only across the terms in this figure.'})
    draw_two_way_panels(two_way_samples, two_way_without, output_folder, ...
        ['Two-factor ANOVA without interaction, ', component_labels{g}, ' features'], ...
        {'Area and cell type, without an interaction.', ...
        [component_labels{g}, ' features only.'], ...
        area_feature_rule, ...
        area_scope, ...
        'Neurons outside that list and non-classified cells are left out.', ...
        'Blue is trough, red is peak, green is unlocked.', ...
        'Holm-Sidak is computed only across the terms in this figure.'})
    write_summary_section(output_folder, ...
        ['4. Two-factor ANOVA with interaction, ', component_labels{g}, ' features'], ...
        two_way_report(two_way_samples, two_way_with, { ...
        two_way_panel_line, ...
        'The model is area + cell type + area x cell type.', ...
        'Each term is tested after the other terms, with effect coding.', ...
        area_feature_rule, ...
        'The areas are area_comparison_areas, in that order.', ...
        area_scope, ...
        'Neurons in any other area, including an unstored area, and non-classified cells are excluded.', ...
        'Holm-Sidak adjusts every term in this figure together. The other component group is a separate comparison.', ...
        'A term is listed with its statistic only when that adjusted p is below 0.05.'}))
    write_summary_section(output_folder, ...
        ['4. Two-factor ANOVA without interaction, ', component_labels{g}, ' features'], ...
        two_way_report(two_way_samples, two_way_without, { ...
        two_way_panel_line, ...
        'The model is area + cell type, with no interaction.', ...
        'Each main effect is tested after the other main effect.', ...
        area_feature_rule, ...
        'The areas are area_comparison_areas, in that order.', ...
        area_scope, ...
        'Neurons in any other area, including an unstored area, and non-classified cells are excluded.', ...
        'Holm-Sidak adjusts every term in this figure together. The other component group is a separate comparison.', ...
        'A term is listed with its statistic only when that adjusted p is below 0.05.'}))
end
classifier_method = {'svm', 'naivebayes', 'lda'};
classifier_method_name = classifier_method_text(classifier_method);
n_accuracy_permutations = 1000;
[classifier_names, classifier_titles, classifier_sources] = significant_lock_features( ...
    lock_anova, osc_lock_anova, classifier_feature_names, classifier_feature_titles);
lock_class_names = {'Trough', 'Peak', 'Unlocked'};
classifier_methods = {'svm', 'naivebayes', 'lda'};
fprintf('Classifier features (%d): %s\n', numel(classifier_titles), ...
    strjoin(classifier_titles, ', '))
if isempty(classifier_names)
    fprintf(['No lock-type feature had Holm-Sidak p below 0.05, ', ...
        'so the classifiers were not run.\n'])
    write_summary_section(output_folder, '4. Lock-type classifier', join_summary_lines( ...
        'No classifier was run.', ...
        'A feature is used when its lock-type ANOVA Holm-Sidak p is below 0.05 for all classified neurons or for oscillatory neurons only.', ...
        'Oscillatory features and non-oscillatory features are corrected separately.', ...
        'Neither comparison marked a feature.'))
else
% Bump this when the fit itself changes. A file from another version is not loaded.
lock_model_cache_version = 1;
lock_model_cache_file = lock_cache_file(estimate_folder, output_folder);
classifier_populations = { ...
    struct('name', 'All classified neurons', 'rows', (1:size(feature_table, 1)).'), ...
    struct('name', 'Oscillatory neurons', 'rows', osc_rows(:))};
[classifier_populations, cache_loaded] = try_load_lock_model_cache( ...
    lock_model_cache_file, lock_model_cache_version, 42, n_accuracy_permutations, ...
    classifier_methods, lock_class_names, classifier_names, ...
    feature_table, neuron_type, classifier_populations);
if ~cache_loaded
    rng(42);
    fprintf(['Lock-type models: %d shuffles, shared by the weighted, unweighted, ', ...
        'and joint fits of each classifier.\n'], n_accuracy_permutations)
    for p = 1:numel(classifier_populations)
        [classifier_X, classifier_y] = lock_classifier_data(feature_table, neuron_type, ...
            classifier_names, classifier_populations{p}.rows);
        classifier_populations{p}.X = classifier_X;
        classifier_populations{p}.y = classifier_y;
        fprintf('%s: %d neurons, %d features.\n', ...
            classifier_populations{p}.name, numel(classifier_y), size(classifier_X, 2))
        shuffled_labels = shared_label_shuffles(classifier_y, n_accuracy_permutations);
        model_grid = cell(3, numel(classifier_methods));
        for m = 1:numel(classifier_methods)
            method_label = classifier_method_label(classifier_methods{m});
            fprintf('%s, %s: real labels.\n', classifier_populations{p}.name, method_label)
            observed = classifier_weight_trio(classifier_X, classifier_y, ...
                lock_class_names, classifier_methods{m});
            null_accuracy = nan(n_accuracy_permutations, 3);
            null_recall = nan(n_accuracy_permutations, 3, numel(lock_class_names));
            if observed{1}.ok || observed{2}.ok
                shuffle_clock = tic;
                for shuffle = 1:n_accuracy_permutations
                    shuffled = classifier_weight_trio(classifier_X, ...
                        shuffled_labels(shuffle, :).', lock_class_names, classifier_methods{m});
                    for row = 1:3
                        if shuffled{row}.ok
                            null_accuracy(shuffle, row) = shuffled{row}.accuracy;
                            null_recall(shuffle, row, :) = shuffled{row}.recall;
                        end
                    end
                    if shuffle == 1 || mod(shuffle, 25) == 0 || shuffle == n_accuracy_permutations
                        fprintf('%s, %s: shuffle %d of %d (%.0f s).\n', ...
                            classifier_populations{p}.name, method_label, shuffle, ...
                            n_accuracy_permutations, toc(shuffle_clock))
                    end
                end
            else
                fprintf('%s, %s: %s\n', classifier_populations{p}.name, ...
                    method_label, observed{1}.note)
            end
            for row = 1:3
                recall_null = reshape(null_recall(:, row, :), n_accuracy_permutations, []);
                model_grid{row, m} = apply_shared_null(observed{row}, ...
                    null_accuracy(:, row), recall_null);
            end
        end
        classifier_populations{p}.grid = model_grid;
        classifier_populations{p}.results = model_grid(:);
    end
    write_lock_model_cache(lock_model_cache_file, lock_model_cache_version, 42, ...
        n_accuracy_permutations, classifier_methods, lock_class_names, ...
        classifier_names, classifier_populations)
end
for p = 1:numel(classifier_populations)
    report_lock_model_population(classifier_populations{p}, lock_class_names)
    draw_lock_classifier(classifier_populations{p}.grid, output_folder, classifier_method_name, ...
        ['Lock type classifier, ', classifier_populations{p}.name], ...
        classifier_populations{p}.name)
    draw_lock_classifier_percent(classifier_populations{p}.grid, output_folder, classifier_method_name, ...
        ['Lock type classifier percent, ', classifier_populations{p}.name], ...
        classifier_populations{p}.name)
end
draw_accuracy_null(classifier_populations, output_folder, classifier_method_name)
draw_class_accuracy_bars(classifier_populations, output_folder)
write_summary_section(output_folder, '4. Lock-type classifier', ...
    lock_classifier_report(classifier_titles, classifier_sources, classifier_method_name, ...
    n_accuracy_permutations, classifier_populations))
stage_model_cache_version = 1;
stage_model_cache_file = stage_cache_file(estimate_folder, output_folder);
stage_base = { ...
    struct('name', 'All classified neurons', 'rows', (1:size(feature_table, 1)).'), ...
    struct('name', 'Oscillatory neurons', 'rows', osc_rows(:))};
stage_tasks = { ...
    struct('label', 'locked versus unlocked', 'class_names', {{'Unlocked', 'Locked'}}), ...
    struct('label', 'peak versus trough', 'class_names', {{'Trough', 'Peak'}})};
stage_populations = cell(1, numel(stage_tasks) * numel(stage_base));
stage_slot = 0;
for task = 1:numel(stage_tasks)
    for p = 1:numel(stage_base)
        [stage_X, stage_y] = staged_lock_data(feature_table, neuron_type, ...
            classifier_names, stage_base{p}.rows, stage_tasks{task}.class_names);
        stage_slot = stage_slot + 1;
        stage_populations{stage_slot} = struct( ...
            'name', [stage_base{p}.name, ', ', stage_tasks{task}.label], ...
            'rows', stage_base{p}.rows, ...
            'class_names', {stage_tasks{task}.class_names}, ...
            'X', stage_X, ...
            'y', stage_y);
    end
end
[stage_populations, stage_cache_loaded] = try_load_stage_model_cache( ...
    stage_model_cache_file, stage_model_cache_version, 42, n_accuracy_permutations, ...
    classifier_methods, classifier_names, stage_populations);
if ~stage_cache_loaded
    rng(42);
    fprintf(['Two-stage lock models: unlocked versus locked, then peak versus trough. ', ...
        '%d shuffles, shared by the weighted, unweighted, and joint fits of each classifier.\n'], ...
        n_accuracy_permutations)
    stage_populations = fit_classifier_populations( ...
        stage_populations, classifier_methods, n_accuracy_permutations);
    write_stage_model_cache(stage_model_cache_file, stage_model_cache_version, 42, ...
        n_accuracy_permutations, classifier_methods, classifier_names, stage_populations)
end
for p = 1:numel(stage_populations)
    report_lock_model_population(stage_populations{p}, stage_populations{p}.class_names)
    draw_lock_classifier(stage_populations{p}.grid, output_folder, classifier_method_name, ...
        ['Two-stage lock classifier, ', stage_populations{p}.name], ...
        stage_populations{p}.name)
    draw_lock_classifier_percent(stage_populations{p}.grid, output_folder, classifier_method_name, ...
        ['Two-stage lock classifier percent, ', stage_populations{p}.name], ...
        stage_populations{p}.name)
end
draw_accuracy_null(stage_populations, output_folder, classifier_method_name)
draw_class_accuracy_bars(stage_populations, output_folder)
write_summary_section(output_folder, '4. Two-stage lock classifier', ...
    stage_classifier_report(classifier_titles, classifier_sources, classifier_method_name, ...
    n_accuracy_permutations, stage_populations))
end
end

if ~exist('feature_table_low', 'var') || size(feature_table_low, 1) ~= numel(neuron_type)
    if exist('imagesc_sum_power_low', 'var') && exist('lag', 'var')
        positive_lag = lag > 0;
        feature_table_low = acg2features( ...
            imagesc_sum_power_low(:, positive_lag), lag(positive_lag));
        feature_table_low = append_nonosc_features( ...
            feature_table_low, imagesc_sum_power_low, lag);
    end
end
if ~exist('acg_method', 'var') || isempty(acg_method)
    acg_method = 'overlap';
end
if ~exist('acg_count', 'var') || isempty(acg_count)
    acg_count = 'pairs';
end
if exist('checkpoint', 'var')
    example_summary_path = fullfile(fileparts(checkpoint), ...
        locking_summary_filename(false, acg_method, acg_count));
else
    example_summary_path = '';
end
example_bank = load_example_acg_bank(example_summary_path);
example_pos = example_positions(osc_rows, neuron_area, n_example_neurons, 'VLPAG');
n_example = numel(example_pos);
example_names = { ...
    'Modulation1', 'Modulation2', 'PeakInterval', 'TroughInterval', ...
    'OscillationScore', 'Baseline', ...
    'DominantFrequency', 'PeakFrequency', 'TroughFrequency', ...
    'Persistence', 'Peak1', 'Peak2', 'Trough1', 'Trough2', 'Peak1 - Peak2'};
n_example_rows = 2;
neurons_per_figure = max(1, round(n_neurons_per_figure));
n_example_cols = neurons_per_figure;
high_color = [0.75 0.22 0.18];
low_color = [0.15 0.35 0.70];
if n_example > 0
    example_lines = cell(n_example, 1);
    lag_limits = example_lag_limits(lag);
    n_example_figures = ceil(n_example / neurons_per_figure);
    for page = 1:n_example_figures
        i0 = (page - 1) * neurons_per_figure + 1;
        i1 = min(page * neurons_per_figure, n_example);
        open_full_figure(sprintf('Example oscillatory neurons %d', page))
        for k = 1:(i1 - i0 + 1)
            i = i0 + k - 1;
            rank = example_pos(i);
            pop_row = osc_rows(rank);
            this_area = area_display_name(neuron_area{pop_row});
            lock_label = display_lock_label(neuron_type{pop_row});
            [acg_lag, acg_high, acg_low, found_high, found_low] = example_stratum_curves( ...
                example_bank, neuron_session{pop_row}, neuron_cluster_id(pop_row));
            acg_high = smooth_example_acg(acg_lag, acg_high, ...
                example_smooth_half_s, example_skip_abs_lag_s);
            acg_low = smooth_example_acg(acg_lag, acg_low, ...
                example_smooth_half_s, example_skip_abs_lag_s);
            pct_high = shown_percentile.sum.power_high(rank, :);
            pct_low = shown_percentile.sum.power_low(rank, :);
            shared_ylim = example_acg_ylim(acg_lag, [acg_high(:), acg_low(:)], lag_limits);
            subplot(n_example_rows, n_example_cols, k)
            hold on
            if found_high
                plot(acg_lag, acg_high, 'Color', high_color, 'LineWidth', 1.4)
            end
            if found_low
                plot(acg_lag, acg_low, 'Color', low_color, 'LineWidth', 1.4)
            end
            if found_high || found_low
                xlim(lag_limits)
                ylim(shared_ylim)
                if k == 1
                    legend_names = {};
                    if found_high
                        legend_names{end + 1} = 'High 25% power'; %#ok<AGROW>
                    end
                    if found_low
                        legend_names{end + 1} = 'Low 25% power'; %#ok<AGROW>
                    end
                    legend(legend_names, 'Location', 'northeast', 'Box', 'off')
                end
            else
                text(0.5, 0.5, 'ACG not in summary', 'HorizontalAlignment', 'center')
                axis([0 1 0 1])
            end
            ylabel('Sum-to-1')
            title({sprintf('%s, %s', this_area, lock_label), ...
                sprintf('%s id %g', neuron_session{pop_row}, neuron_cluster_id(pop_row))}, ...
                'Interpreter', 'none')
            box off
            subplot(n_example_rows, n_example_cols, n_example_cols + k)
            hold on
            plot(lag, pct_high, 'Color', high_color, 'LineWidth', 1.4)
            plot(lag, pct_low, 'Color', low_color, 'LineWidth', 1.4)
            xlim(lag_limits)
            ylim([0 100])
            xlabel('Lag (s)')
            ylabel('Percentile')
            box off
            example_lines{i} = example_neuron_summary(i, neuron_session{pop_row}, ...
                neuron_cluster_id(pop_row), this_area, lock_label, osc_score(pop_row), ...
                found_high, found_low, feature_table, feature_table_low, pop_row, example_names);
        end
        sgtitle({sprintf('Neurons %d-%d of %d. VLPAG is left out.', i0, i1, n_example), ...
            'Each column is one neuron. Top: high-power and low-power autocorrelograms.', ...
            'Bottom: high-power and low-power shuffle percentiles.', ...
            sprintf('Autocorrelogram Gaussian sigma = %g ms. Lags within %g ms of zero stay raw', 1000 * example_smooth_half_s / 4, 1000 * example_skip_abs_lag_s)}, ...
            'Interpreter', 'none')
        save_script_figure(output_folder)
    end
    write_summary_section(output_folder, '4. Example oscillatory neurons', join_summary_lines( ...
        sprintf('n_example_neurons = %d. Drawn: %d. Neurons per figure: %d.', ...
            n_example_neurons, n_example, neurons_per_figure), ...
        sprintf('Figures: %d. Each neuron is one column with two rows.', n_example_figures), ...
        'Top row: high-power and low-power autocorrelograms on one axes.', ...
        'Bottom row: high-power and low-power sum-to-1 shuffle percentiles on one axes.', ...
        sprintf('Example autocorrelograms use the percentile Gaussian, smooth_half = %g s, sigma = %g ms. Lags within %g s of zero stay raw', example_smooth_half_s, 1000 * example_smooth_half_s / 4, example_skip_abs_lag_s), ...
        'The percentile row is the stored shuffle percentile.', ...
        'VLPAG is left out. Each other area that has an oscillatory neuron contributes its strongest one.', ...
        'Further neurons are the next highest modulation scores outside VLPAG, until n_example_neurons is reached.', ...
        'If those areas already exceed n_example_neurons, every area representative is still drawn.', ...
        'The drawn order is strongest modulation first.', ...
        example_bank.note, ...
        'The autocorrelogram y-axis is taken from that neuron, using lags at and after 0.05 s, so the bin beside zero does not flatten the trace.', ...
        'Features are the high-power and low-power values for that neuron.', ...
        example_lines))
else
    write_summary_section(output_folder, '4. Example oscillatory neurons', join_summary_lines( ...
        sprintf('n_example_neurons = %d. Drawn: 0.', n_example_neurons), ...
        'No oscillatory neuron outside VLPAG was available.'))
end
if ~exist('classified_nonosc_rows', 'var')
    classified_nonosc = false(numel(neuron_type), 1);
    if exist('complete_rows', 'var')
        classified_nonosc(complete_rows) = true;
    end
    classified_nonosc(osc_rows) = false;
    if ~exist('osc_score', 'var') || numel(osc_score) ~= numel(neuron_type)
        osc_score = nan(numel(neuron_type), 1);
    end
    classified_nonosc_rows = oscillatory_member_rows(classified_nonosc, osc_score);
end
if ~exist('percentile', 'var')
    error('Plot_acg_population_nonoscillatory_description:examples', ...
        'The shuffle percentiles are not in the workspace. Run section 1 first.');
end
non_example_names = [example_names, nonoscillatory_feature_names()];
non_example_pos = example_positions(classified_nonosc_rows, neuron_area, n_example_neurons, 'VLPAG');
draw_example_neuron_pages(classified_nonosc_rows(non_example_pos), ...
    percentile.sum.power_high, percentile.sum.power_low, ...
    lag, example_bank, neuron_session, neuron_cluster_id, neuron_area, neuron_type, ...
    osc_score, feature_table, feature_table_low, non_example_names, ...
    output_folder, n_example_neurons, neurons_per_figure, ...
    example_smooth_half_s, example_skip_abs_lag_s, example_bank.note, ...
    'Example non-oscillatory neurons', '4. Example non-oscillatory neurons', ...
    {'VLPAG is left out. Each other area that has a non-oscillatory neuron contributes its strongest one.', ...
    'Further neurons are the next highest modulation scores outside VLPAG, until n_example_neurons is reached.', ...
    'Non-oscillatory neurons entered the split and are not cluster 1.', ...
    'The drawn order is strongest remaining modulation first.'})
if ~plot_example_neurons_only
write_section_4_summary(output_folder, stratum_titles, cycle_n, cycle_r, cycle_p, ...
    lag, high_vs_low_h, high_vs_low_p, n_osc, ...
    sum(osc_in_complete), sum(~osc_in_complete), sum(low_member), ...
    sum(low_member), sum(osc_in_complete) - sum(low_member), embed_perplexity, ...
    paired_stats, compare_group, lock_type_label, type_observed, type_total, type_percent, ...
    compare_power_on_observed_acg)
end

%% 5. Within-neuron delta-power gap and the feature changes
figure_section = 5;
% Re-run this section after section 3. One row per neuron that has both
% tails and a positive firing rate in each tail. The outcome is the
% high-power mean minus the low-power mean. Each predictor is that same
% high-minus-low change in an autocorrelogram feature, or in firing rate.
% The intercept is the gap expected when those predictors do not change.
% The same equation is fit again on the non-oscillatory neurons.
% A separate equation replaces the six oscillatory predictors with the
% non-oscillatory feature changes. Their changes are also correlated
% with the firing-rate change.
% The six oscillatory predictors are then taken from the observed
% sum-to-1 autocorrelogram after the example-plot Gaussian, for every
% neuron in the split and again for DR neurons only. The percentile
% models above stay in place.
if ~exist('output_folder', 'var')
    output_folder = '';
end
[output_folder, estimate_folder] = logit_folders(output_folder);
this_dir = fileparts(mfilename('fullpath'));
addpath(fileparts(this_dir));
addpath(this_dir);
if ~exist('feature_table', 'var') || ~exist('neuron_type', 'var') ...
        || ~exist('complete_rows', 'var') || ~exist('osc_rows', 'var')
    error('Plot_acg_population_logit:powerModel', ...
        'The oscillatory split is not in the workspace. Run sections 2 and 3 first.');
end
if ~exist('high_power_delta', 'var') || ~exist('low_power_delta', 'var') ...
        || numel(high_power_delta) ~= numel(neuron_type) ...
        || numel(low_power_delta) ~= numel(neuron_type)
    if ~exist('records', 'var') || ~exist('neuron_record_index', 'var')
        error('Plot_acg_population_logit:powerModel', ...
            'The low-power and high-power means are not in the workspace. Run section 1 first.');
    end
    [high_power_delta, low_power_delta, all_power_delta] = ...
        stratum_mean_delta(records, neuron_record_index);
end
if ~exist('feature_table_low', 'var') || size(feature_table_low, 1) ~= numel(neuron_type)
    if ~exist('imagesc_sum_power_low', 'var') || ~exist('lag', 'var')
        error('Plot_acg_population_logit:powerModel', ...
            'The low-power autocorrelogram is not in the workspace. Run section 1 first.');
    end
    if exist('acg2features', 'file') ~= 2
        run(fullfile(fileparts(fileparts(this_dir)), 'add_repo_paths.m'));
    end
    positive_lag = lag > 0;
    feature_table_low = acg2features( ...
        imagesc_sum_power_low(:, positive_lag), lag(positive_lag));
    feature_table_low = append_nonosc_features( ...
        feature_table_low, imagesc_sum_power_low, lag);
end
if ~exist('n_shuffles', 'var') || isempty(n_shuffles)
    n_shuffles = 500;
end
[feature_table, feature_table_low, outlier_lines] = screen_extreme_features( ...
    feature_table, feature_table_low, n_shuffles);
for i_outlier = 1:numel(outlier_lines)
    fprintf('%s\n', outlier_lines{i_outlier})
end
write_summary_section(output_folder, '5. Extreme feature values', join_summary_lines( ...
    outlier_lines))
power_feature_names = { ...
    'Modulation1', 'Modulation2', 'PeakInterval', 'TroughInterval', ...
    'OscillationScore', 'Baseline'};
power_feature_names = power_feature_names( ...
    ismember(power_feature_names, feature_table.Properties.VariableNames) ...
    & ismember(power_feature_names, feature_table_low.Properties.VariableNames));
if isempty(power_feature_names)
    error('Plot_acg_population_logit:powerModel', ...
        'None of the oscillatory features are in both feature tables.');
end
power_rows = complete_rows(:);
power_rows = power_rows(power_rows >= 1 & power_rows <= numel(neuron_type));
x_high = feature_table{power_rows, power_feature_names};
x_low = feature_table_low{power_rows, power_feature_names};
y_high = high_power_delta(power_rows);
y_low = low_power_delta(power_rows);
osc = double(ismember(power_rows, osc_rows(:)));
high_ok = all(isfinite(x_high), 2) & isfinite(y_high) & y_high > 0;
low_ok = all(isfinite(x_low), 2) & isfinite(y_low) & y_low > 0;
if ~exist('acg_method', 'var') || isempty(acg_method)
    acg_method = 'overlap';
end
if ~exist('acg_count', 'var') || isempty(acg_count)
    acg_count = 'pairs';
end
if ~exist('checkpoint', 'var')
    checkpoint = '';
end
if ~exist('neuron_session', 'var') || ~exist('neuron_cluster_id', 'var') ...
        || numel(neuron_session) ~= numel(neuron_type) ...
        || numel(neuron_cluster_id) ~= numel(neuron_type)
    error('Plot_acg_population_logit:powerModel', ...
        'Session and cluster id are not in the workspace. Run section 1 first.');
end
rate_summary_path = stratum_summary_path(checkpoint, acg_method, acg_count);
[rate_low_pop, rate_high_pop] = population_stratum_rates( ...
    rate_summary_path, neuron_session, neuron_cluster_id);
rate_low_rows = rate_low_pop(power_rows);
rate_high_rows = rate_high_pop(power_rows);
rate_ok = isfinite(rate_low_rows) & isfinite(rate_high_rows);
both = high_ok & low_ok & rate_ok;
if sum(both) < 3
    error('Plot_acg_population_logit:powerModel', ...
        'Too few neurons with both power tails and a positive firing rate in each tail.');
end
gap_x = [x_high(both, :) - x_low(both, :), rate_high_rows(both) - rate_low_rows(both)];
gap_names = [power_feature_names, {'FiringRate'}];
gap_raw = y_high(both) - y_low(both);
gap_log = log(y_high(both)) - log(y_low(both));
gap_osc = osc(both);
n_rate_missing = sum(high_ok & low_ok & ~rate_ok);
power_gap = fit_within_neuron_gap(gap_raw, gap_log, gap_x, gap_names, ...
    'All neurons with both tails');
n_power_osc = sum(gap_osc == 1);
fprintf('Neurons with only a high-power tail: %d. Only a low-power tail: %d.\n', ...
    sum(high_ok & ~low_ok), sum(low_ok & ~high_ok))
fprintf('Both power tails but no positive firing rate in both tails: %d.\n', n_rate_missing)
fprintf('Oscillatory neurons: %d. Non-oscillatory neurons: %d.\n', ...
    n_power_osc, power_gap.n - n_power_osc)
print_gap_model(power_gap)
draw_power_gap_scale(gap_raw, gap_log, power_gap.scale, output_folder, ...
    'Delta power gap scale')
draw_power_model_coefficients(power_gap.fit, power_gap.outcome_label, output_folder, ...
    'Within-neuron delta power gap')
power_gap_partial = draw_ceteris_paribus(power_gap, output_folder, ...
    'Ceteris paribus, delta power gap')
draw_regressor_correlation(power_gap.correlation, power_gap.names, output_folder, ...
    'Delta power gap predictor correlations')
write_summary_section(output_folder, '5. Within-neuron delta-power gap', join_summary_lines( ...
    ['Output folder: ', output_folder], ...
    'One row per neuron that has both power tails and a positive firing rate in each tail.', ...
    'A run is high power when its delta power is at or above the neuron''s own 75th percentile.', ...
    'A run is low power when its delta power is at or below the neuron''s own 25th percentile.', ...
    'Delta power of a run is the square of the median delta-band envelope on the neuron channel.', ...
    'The outcome is the high-power mean minus the low-power mean.', ...
    'On the log scale that outcome is log(high) minus log(low).', ...
    'Each autocorrelogram predictor is the high-power value minus the low-power value of that feature.', ...
    'Features are Modulation1, Modulation2, PeakInterval, TroughInterval, OscillationScore, and Baseline.', ...
    'FiringRate is the high-power firing rate minus the low-power firing rate, in spikes per second.', ...
    'Each tail rate is the spike count in that tail divided by the summed duration of its runs.', ...
    'The intercept is the power gap expected when every predictor change, including the firing-rate change, is zero.', ...
    'A slope is the change in the power gap associated with a one-unit within-neuron change in that predictor.', ...
    'A predictor with p below 0.05 is plotted against the power gap while every other predictor is fixed at its mean.', ...
    power_gap_partial, ...
    'Each neuron has one row, so the standard errors are ordinary least squares.', ...
    'The model F tests the slopes together. The intercept is the reference gap and is left out of that test.', ...
    'The correlation table is the Pearson correlation of the predictors in this fit. The intercept is not included.', ...
    sprintf('Neurons in the model: %d. Oscillatory: %d. Non-oscillatory: %d.', ...
        power_gap.n, n_power_osc, power_gap.n - n_power_osc), ...
    sprintf('Neurons with only a high-power tail: %d. Only a low-power tail: %d.', ...
        sum(high_ok & ~low_ok), sum(low_ok & ~high_ok)), ...
    sprintf('Both power tails but no positive firing rate in both tails: %d.', n_rate_missing), ...
    sprintf('Mean raw gap, oscillatory: %.4g. Non-oscillatory: %.4g.', ...
        finite_mean(gap_raw(gap_osc == 1)), finite_mean(gap_raw(gap_osc == 0))), ...
    sprintf('Mean log gap, oscillatory: %.4g. Non-oscillatory: %.4g.', ...
        finite_mean(gap_log(gap_osc == 1)), finite_mean(gap_log(gap_osc == 0))), ...
    gap_fit_lines(power_gap)))
non_osc = gap_osc == 0;
non_gap = fit_within_neuron_gap(gap_raw(non_osc), gap_log(non_osc), ...
    gap_x(non_osc, :), gap_names, 'Non-oscillatory neurons with both tails');
fprintf('Non-oscillatory gap model. Oscillatory neurons left out: %d.\n', n_power_osc)
print_gap_model(non_gap)
draw_power_gap_scale(gap_raw(non_osc), gap_log(non_osc), non_gap.scale, output_folder, ...
    'Delta power gap scale, non-oscillatory')
draw_power_model_coefficients(non_gap.fit, non_gap.outcome_label, output_folder, ...
    'Within-neuron delta power gap, non-oscillatory')
non_gap_partial = draw_ceteris_paribus(non_gap, output_folder, ...
    'Ceteris paribus, delta power gap, non-oscillatory')
draw_regressor_correlation(non_gap.correlation, non_gap.names, output_folder, ...
    'Delta power gap predictor correlations, non-oscillatory')
write_summary_section(output_folder, ...
    '5c. Within-neuron delta-power gap, non-oscillatory neurons', join_summary_lines( ...
    ['Output folder: ', output_folder], ...
    'This is the same within-neuron equation as section 5, fit only on neurons outside the oscillatory group.', ...
    'The oscillatory group is cluster 1 from section 3.', ...
    'One row per non-oscillatory neuron that has both power tails and a positive firing rate in each tail.', ...
    'The outcome, the six feature changes, and FiringRate are defined as in section 5.', ...
    'The scale is chosen again from the skewness of this subset.', ...
    'A predictor with p below 0.05 is plotted against the power gap while every other predictor is fixed at its mean.', ...
    non_gap_partial, ...
    'The correlation table is the Pearson correlation of the predictors in this subset.', ...
    sprintf('Non-oscillatory neurons in this fit: %d. Oscillatory neurons left out: %d.', ...
        non_gap.n, n_power_osc), ...
    gap_fit_lines(non_gap)))

% Does the within-neuron firing-rate change track the feature changes?
rate_link = feature_change_vs_rate(gap_x, gap_names);
fprintf('Feature change versus firing-rate change, n = %d neurons.\n', rate_link.n)
for i = 1:numel(rate_link.lines)
    fprintf('%s\n', rate_link.lines{i})
end
draw_feature_rate_link(rate_link, output_folder)
rate_scatter_note = draw_feature_rate_scatter(rate_link, output_folder)
write_summary_section(output_folder, '5d. Feature changes and the firing-rate change', ...
    join_summary_lines( ...
    ['Output folder: ', output_folder], ...
    'Each row is one neuron with both power tails and a positive firing rate in each tail.', ...
    'A feature change is the high-power autocorrelogram value minus the low-power value.', ...
    'The firing-rate change is the high-power rate minus the low-power rate, in spikes per second.', ...
    'Pearson and Spearman correlations test whether those two changes move together.', ...
    'The slope is from the within-neuron regression of the feature change on the firing-rate change, with an intercept.', ...
    'Holm-Sidak adjusted p-values are for the Pearson tests across the features in this table.', ...
    'A feature whose Pearson p is below 0.05 is scattered against the firing-rate change.', ...
    rate_scatter_note, ...
    sprintf('Neurons: %d.', rate_link.n), ...
    rate_link.lines))

nonosc_gap_names = nonoscillatory_feature_names();
nonosc_gap_names = nonosc_gap_names( ...
    ismember(nonosc_gap_names, feature_table.Properties.VariableNames) ...
    & ismember(nonosc_gap_names, feature_table_low.Properties.VariableNames));
if isempty(nonosc_gap_names)
    write_summary_section(output_folder, ...
        '5e. Delta-power gap from non-oscillatory features', join_summary_lines( ...
        'The non-oscillatory features are not in both power tables, so this model was not fit.'))
else
    x_high_non = feature_table{power_rows, nonosc_gap_names};
    x_low_non = feature_table_low{power_rows, nonosc_gap_names};
    high_ok_non = all(isfinite(x_high_non), 2) & isfinite(y_high) & y_high > 0;
    low_ok_non = all(isfinite(x_low_non), 2) & isfinite(y_low) & y_low > 0;
    both_non = high_ok_non & low_ok_non & rate_ok;
    gap_x_non = [x_high_non(both_non, :) - x_low_non(both_non, :), ...
        rate_high_rows(both_non) - rate_low_rows(both_non)];
    gap_names_non = [nonosc_gap_names, {'FiringRate'}];
    gap_raw_non = y_high(both_non) - y_low(both_non);
    gap_log_non = log(y_high(both_non)) - log(y_low(both_non));
    gap_osc_non = osc(both_non);
    min_gap_n = numel(gap_names_non) + 2;
    if sum(both_non) < min_gap_n
        write_summary_section(output_folder, ...
            '5e. Delta-power gap from non-oscillatory features', join_summary_lines( ...
            sprintf('Too few neurons (%d) for %d non-oscillatory predictors plus firing rate.', ...
                sum(both_non), numel(nonosc_gap_names)), ...
            'The model was not fit.'))
    else
        nonosc_change = columns_with_tail_change(gap_x_non);
        if ~any(nonosc_change) || size(gap_x_non, 1) < nnz(nonosc_change) + 2
            constant_names = 'none';
            if any(~nonosc_change)
                constant_names = strjoin(gap_names_non(~nonosc_change), ', ');
            end
            write_summary_section(output_folder, ...
                '5e. Delta-power gap from non-oscillatory features', join_summary_lines( ...
                'No predictor has a high-minus-low change that can enter the model, so it was not fit.', ...
                'A constant gap is judged within that predictor. A huge constant column does not hide a smaller change in another predictor.', ...
                ['Unchanged predictors: ', constant_names, '.'], ...
                sprintf('Neurons with both tails: %d. Predictors with a change: %d.', ...
                    size(gap_x_non, 1), nnz(nonosc_change))))
            write_summary_section(output_folder, ...
                '5f. Delta-power gap from non-oscillatory features, non-oscillatory neurons', ...
                join_summary_lines( ...
                'The all-neuron model was not fit, so this subset was not fit either.'))
        else
        nonosc_gap = fit_within_neuron_gap(gap_raw_non, gap_log_non, gap_x_non, ...
            gap_names_non, 'All neurons, non-oscillatory feature changes');
        fprintf('Non-oscillatory-feature gap model. n = %d.\n', nonosc_gap.n)
        print_gap_model(nonosc_gap)
        draw_power_gap_scale(gap_raw_non, gap_log_non, nonosc_gap.scale, output_folder, ...
            'Delta power gap scale, non-oscillatory features')
        draw_power_model_coefficients(nonosc_gap.fit, nonosc_gap.outcome_label, output_folder, ...
            'Within-neuron delta power gap, non-oscillatory features')
        nonosc_gap_partial = draw_ceteris_paribus(nonosc_gap, output_folder, ...
            'Ceteris paribus, delta power gap, non-oscillatory features')
        draw_regressor_correlation(nonosc_gap.correlation, nonosc_gap.names, output_folder, ...
            'Delta power gap predictor correlations, non-oscillatory features')
        write_summary_section(output_folder, ...
            '5e. Delta-power gap from non-oscillatory features', join_summary_lines( ...
            ['Output folder: ', output_folder], ...
            'One row per neuron that has both power tails, a positive firing rate in each tail, and finite non-oscillatory features.', ...
            'The outcome is the same high-minus-low delta-power gap as section 5.', ...
            'Each autocorrelogram predictor is the high-power value minus the low-power value of a non-oscillatory feature.', ...
            ['Features: ', strjoin(nonosc_gap_names, ', '), '.'], ...
            'FiringRate is included, defined as in section 5.', ...
            'A predictor with p below 0.05 is plotted against the power gap while every other predictor is fixed at its mean.', ...
            nonosc_gap_partial, ...
            nonosc_gap.dropped_line, ...
            sprintf('Neurons in the model: %d. Oscillatory: %d. Non-oscillatory: %d.', ...
                nonosc_gap.n, sum(gap_osc_non == 1), sum(gap_osc_non == 0)), ...
            gap_fit_lines(nonosc_gap)))
        nonosc_only = gap_osc_non == 0;
        nonosc_only_change = columns_with_tail_change(gap_x_non(nonosc_only, :));
        if sum(nonosc_only) < min_gap_n
            write_summary_section(output_folder, ...
                '5f. Delta-power gap from non-oscillatory features, non-oscillatory neurons', ...
                join_summary_lines( ...
                sprintf('Too few non-oscillatory neurons (%d) for this model. It was not fit.', ...
                    sum(nonosc_only))))
        elseif ~any(nonosc_only_change) || sum(nonosc_only) < nnz(nonosc_only_change) + 2
            write_summary_section(output_folder, ...
                '5f. Delta-power gap from non-oscillatory features, non-oscillatory neurons', ...
                join_summary_lines( ...
                'No predictor changes between the tails in the non-oscillatory neurons, so this model was not fit.', ...
                sprintf('Non-oscillatory neurons: %d. Predictors with a change: %d.', ...
                    sum(nonosc_only), nnz(nonosc_only_change))))
        else
            nonosc_only_gap = fit_within_neuron_gap(gap_raw_non(nonosc_only), ...
                gap_log_non(nonosc_only), gap_x_non(nonosc_only, :), gap_names_non, ...
                'Non-oscillatory neurons, non-oscillatory feature changes');
            print_gap_model(nonosc_only_gap)
            draw_power_model_coefficients(nonosc_only_gap.fit, nonosc_only_gap.outcome_label, ...
                output_folder, 'Within-neuron delta power gap, non-oscillatory neurons and features')
            nonosc_only_partial = draw_ceteris_paribus(nonosc_only_gap, output_folder, ...
                'Ceteris paribus, non-oscillatory neurons and features')
            write_summary_section(output_folder, ...
                '5f. Delta-power gap from non-oscillatory features, non-oscillatory neurons', ...
                join_summary_lines( ...
                'Same equation as section 5e, fit only on neurons outside the oscillatory group.', ...
                'The predictors are the non-oscillatory feature changes and FiringRate.', ...
                nonosc_only_partial, ...
                sprintf('Non-oscillatory neurons in this fit: %d.', nonosc_only_gap.n), ...
                gap_fit_lines(nonosc_only_gap)))
        end
        end
        rate_link_non = feature_change_vs_rate(gap_x_non, gap_names_non);
        fprintf('Non-oscillatory feature change versus firing-rate change, n = %d neurons.\n', ...
            rate_link_non.n)
        draw_feature_rate_link(rate_link_non, output_folder, ...
            'Non-oscillatory feature change versus firing-rate change')
        rate_scatter_non = draw_feature_rate_scatter(rate_link_non, output_folder, ...
            'Significant non-oscillatory feature changes versus firing-rate change')
        write_summary_section(output_folder, ...
            '5g. Non-oscillatory feature changes and the firing-rate change', join_summary_lines( ...
            ['Output folder: ', output_folder], ...
            'Each row is one neuron with both power tails, a positive firing rate in each tail, and finite non-oscillatory features.', ...
            'A feature change is the high-power non-oscillatory value minus the low-power value.', ...
            'The firing-rate change is the high-power rate minus the low-power rate, in spikes per second.', ...
            'Holm-Sidak adjusted p-values are for the Pearson tests across these non-oscillatory features only.', ...
            'A feature whose Pearson p is below 0.05 is scattered against the firing-rate change.', ...
            rate_scatter_non, ...
            sprintf('Neurons: %d.', rate_link_non.n), ...
            rate_link_non.lines))
    end
end

% Percentile features cannot exceed the shuffle count. The same gap
% equation is fit on the observed sum-to-1 curves after the plot Gaussian.
if ~exist('observed_feature_high', 'var') || ~exist('observed_feature_low', 'var') ...
        || size(observed_feature_high, 1) ~= numel(neuron_type) ...
        || size(observed_feature_low, 1) ~= numel(neuron_type)
    observed_summary_path = stratum_summary_path(checkpoint, acg_method, acg_count);
    [observed_feature_high, observed_feature_low, observed_feature_note] = ...
        observed_acg_feature_tables(observed_summary_path, neuron_session, neuron_cluster_id);
end
if ~exist('observed_feature_note', 'var') || isempty(observed_feature_note)
    observed_feature_note = ['Observed features use the example-plot Gaussian: ', ...
        'half-width 0.06 s, standard deviation one quarter of that width, ', ...
        'lags within 0.02 s of zero left raw.'];
end
observed_names = power_feature_names;
if ~isempty(observed_feature_high) && ~isempty(observed_feature_low) ...
        && size(observed_feature_high, 1) == numel(neuron_type)
    observed_names = power_feature_names( ...
        ismember(power_feature_names, observed_feature_high.Properties.VariableNames) ...
        & ismember(power_feature_names, observed_feature_low.Properties.VariableNames));
else
    observed_names = {};
end
raw_intro = { ...
    ['Output folder: ', output_folder], ...
    'This repeats the section 5 equation on the observed autocorrelogram instead of the percentile logit.', ...
    'A percentile cannot pass the shuffle count, so high and low power can both sit on that ceiling and their difference shrinks.', ...
    observed_feature_note, ...
    'Each autocorrelogram predictor is the high-power value minus the low-power value of that feature on the smoothed observed curve.', ...
    'Features are Modulation1, Modulation2, PeakInterval, TroughInterval, OscillationScore, and Baseline.', ...
    'FiringRate is the high-power firing rate minus the low-power firing rate, in spikes per second, as in section 5.', ...
    'The outcome is the high-minus-low delta-power gap. The log or raw scale is chosen from the skewness of this sample.', ...
    'One row per neuron that entered the split, has both power tails, a positive firing rate in each tail, and finite observed features.'};
if isempty(observed_names)
    report_raw_osc_gap([], [], zeros(0, 0), observed_names, ...
        'Observed autocorrelogram', output_folder, ...
        '5h. Delta-power gap from raw smoothed oscillatory features', ...
        [raw_intro, {'The observed feature tables are missing, so this model was not fit.'}], ...
        'raw ACG')
    report_raw_osc_gap([], [], zeros(0, 0), observed_names, ...
        'DR, observed autocorrelogram', output_folder, ...
        '5i. Delta-power gap from raw smoothed oscillatory features, DR neurons', ...
        [raw_intro, {'The observed feature tables are missing, so the DR model was not fit.'}], ...
        'raw ACG, DR')
else
    x_high_raw = observed_feature_high{power_rows, observed_names};
    x_low_raw = observed_feature_low{power_rows, observed_names};
    raw_both = all(isfinite(x_high_raw), 2) & all(isfinite(x_low_raw), 2) ...
        & isfinite(y_high) & isfinite(y_low) & y_high > 0 & y_low > 0 & rate_ok;
    gap_x_raw = [x_high_raw(raw_both, :) - x_low_raw(raw_both, :), ...
        rate_high_rows(raw_both) - rate_low_rows(raw_both)];
    gap_names_raw = [observed_names, {'FiringRate'}];
    gap_raw_obs = y_high(raw_both) - y_low(raw_both);
    gap_log_obs = log(y_high(raw_both)) - log(y_low(raw_both));
    report_raw_osc_gap(gap_raw_obs, gap_log_obs, gap_x_raw, gap_names_raw, ...
        'All neurons, raw smoothed oscillatory features', output_folder, ...
        '5h. Delta-power gap from raw smoothed oscillatory features', raw_intro, ...
        'raw ACG')
    dr_mask = false(numel(power_rows), 1);
    dr_area_line = 'neuron_area is not in the workspace, so the DR model was not fit.';
    if exist('neuron_area', 'var') && numel(neuron_area) == numel(neuron_type)
        for i_dr = 1:numel(power_rows)
            dr_mask(i_dr) = strcmp(area_display_name(neuron_area{power_rows(i_dr)}), 'DR');
        end
        dr_area_line = sprintf( ...
            'DR neurons that entered the split: %d. DR neurons in this fit: %d.', ...
            sum(dr_mask), sum(raw_both & dr_mask));
    end
    dr_both = raw_both & dr_mask;
    report_raw_osc_gap(y_high(dr_both) - y_low(dr_both), ...
        log(y_high(dr_both)) - log(y_low(dr_both)), ...
        [x_high_raw(dr_both, :) - x_low_raw(dr_both, :), ...
            rate_high_rows(dr_both) - rate_low_rows(dr_both)], ...
        gap_names_raw, 'DR neurons, raw smoothed oscillatory features', output_folder, ...
        '5i. Delta-power gap from raw smoothed oscillatory features, DR neurons', ...
        [raw_intro, { ...
            'The sample is restricted to neurons whose area label is DR.', ...
            dr_area_line}], ...
        'raw ACG, DR')
end

% Firing rates are already stored on the power-split summary. This block
% only reads them. It does not rebuild the autocorrelograms.
if ~exist('acg_method', 'var') || isempty(acg_method)
    acg_method = 'overlap';
end
if ~exist('acg_count', 'var') || isempty(acg_count)
    acg_count = 'pairs';
end
if ~exist('checkpoint', 'var')
    checkpoint = '';
end
if ~exist('rate_summary_path', 'var') || isempty(rate_summary_path)
    rate_summary_path = stratum_summary_path(checkpoint, acg_method, acg_count);
end
if ~exist('neuron_session', 'var') || ~exist('neuron_cluster_id', 'var') ...
        || numel(neuron_session) ~= numel(neuron_cluster_id)
    rate_session = {};
    rate_cluster_id = [];
else
    rate_session = neuron_session;
    rate_cluster_id = neuron_cluster_id;
end
rate_report = load_stratum_firing_rates(rate_summary_path, rate_session, rate_cluster_id);
for i = 1:numel(rate_report.lines)
    fprintf('%s\n', rate_report.lines{i})
end
if numel(rate_report.low) >= 2
    draw_stratum_rate_figure(rate_report.low, rate_report.high, output_folder)
end
write_summary_section(output_folder, '5b. Firing rates of the power strata', ...
    join_summary_lines(rate_report.lines))


%% 6. Nested comparison of delta power across areas
figure_section = 6;
% Re-run this section after section 1. area_power_conditions chooses the
% set of runs. 'high' is the high-power mean, 'low' is the low-power mean,
% and 'all' is the mean over every run with a finite score.
area_power_conditions = {'high', 'low', 'all'};
if ~exist('output_folder', 'var')
    output_folder = '';
end
[output_folder, estimate_folder] = logit_folders(output_folder);
if ~exist('neuron_area', 'var') || ~exist('neuron_session', 'var') ...
        || ~exist('neuron_cluster_id', 'var') || ~exist('high_power_delta', 'var') ...
        || ~exist('low_power_delta', 'var')
    error('Plot_acg_population_logit:areaNest', ...
        'The population and its delta power are not in the workspace. Run section 1 first.');
end
if ~exist('parsing_folder', 'var') || isempty(parsing_folder)
    parsing_folder = default_parsing_folder();
end
if ~exist('acg_method', 'var') || isempty(acg_method)
    acg_method = 'overlap';
end
if ~exist('acg_count', 'var') || isempty(acg_count)
    acg_count = 'pairs';
end
if ~exist('checkpoint', 'var')
    checkpoint = '';
end
neuron_channel = channels_for_neurons(parsing_folder, neuron_session, neuron_cluster_id);
for condition_index = 1:numel(area_power_conditions)
    area_power_condition = area_power_conditions{condition_index};
    if strcmp(area_power_condition, 'low')
        area_power_values = low_power_delta;
    elseif strcmp(area_power_condition, 'high')
        area_power_values = high_power_delta;
    elseif strcmp(area_power_condition, 'all')
        if ~exist('all_power_delta', 'var') || numel(all_power_delta) ~= numel(neuron_session) ...
                || ~any(isfinite(all_power_delta))
            all_power_delta = population_summary_field( ...
                stratum_summary_path(checkpoint, acg_method, acg_count), ...
                neuron_session, neuron_cluster_id, 'score_all');
        end
        area_power_values = all_power_delta;
    else
        error('Plot_acg_population_logit:areaNest', ...
            'area_power_conditions accepts ''high'', ''low'', and ''all''.');
    end
    area_nest = nested_area_power(area_power_values, neuron_area, neuron_session, ...
        neuron_channel, area_power_condition);
    fprintf('Nested area comparison, %s power.\n', area_power_condition)
    for line_index = 1:numel(area_nest.lines)
        fprintf('%s\n', area_nest.lines{line_index})
    end
    if area_nest.ok
        draw_nested_area_power(area_nest, output_folder)
    end
    write_summary_section(output_folder, ...
        ['6. Nested area comparison of delta power, ', area_power_condition], ...
        join_summary_lines(area_nest.lines))
end

%% 7. Runs per neuron, spikes per run, and run length, by area
figure_section = 7;
% The upper row is every run with a finite spike count in DR, SC, LPAG,
% VLPAG, and DLPAG. The lower row keeps the runs that enter the ACG
% shuffle for neurons stored in the shuffle checkpoint. The spike panels
% are counts, not firing rates. The length panels are the mean duration of
% each neuron's runs, in seconds. This section can run after section 1.
if ~exist('output_folder', 'var')
    output_folder = '';
end
[output_folder, ~] = logit_folders(output_folder);
if ~exist('parsing_folder', 'var') || isempty(parsing_folder)
    parsing_folder = default_parsing_folder();
end
if ~exist('records', 'var') || isempty(records)
    if ~exist('checkpoint', 'var') || exist(checkpoint, 'file') ~= 2
        error('Plot_acg_population_nonoscillatory_description:runs', ...
            'The shuffle checkpoint is not in the workspace. Run section 1 first.');
    end
    stored_runs = load(checkpoint, 'shuffle_records', 'parameters');
    if ~isfield(stored_runs, 'shuffle_records')
        error('Plot_acg_population_nonoscillatory_description:runs', ...
            '%s has no shuffle records.', checkpoint);
    end
    records = stored_runs.shuffle_records;
end
if ~exist('stored', 'var') || ~isfield(stored, 'parameters')
    if exist('checkpoint', 'var') && exist(checkpoint, 'file') == 2
        stored = load(checkpoint, 'parameters');
    else
        stored = struct();
    end
end
run_areas = {'DR', 'SC', 'LPAG', 'VLPAG', 'DLPAG'};
run_counts = collect_area_run_counts(parsing_folder, records, stored, run_areas);
fprintf('Runs per neuron, all runs.\n')
for i_area = 1:numel(run_areas)
    fprintf('  %s: %d neurons, median %.3g runs.\n', run_areas{i_area}, ...
        numel(run_counts.all_runs{i_area}), median_or_nan(run_counts.all_runs{i_area}))
end
fprintf('Runs per neuron, ACG shuffle.\n')
for i_area = 1:numel(run_areas)
    fprintf('  %s: %d neurons, median %.3g runs.\n', run_areas{i_area}, ...
        numel(run_counts.shuffle_runs{i_area}), median_or_nan(run_counts.shuffle_runs{i_area}))
end
fprintf('Mean run length per neuron, all runs.\n')
for i_area = 1:numel(run_areas)
    fprintf('  %s: %d neurons, median %.3g s.\n', run_areas{i_area}, ...
        numel(run_counts.all_length{i_area}), median_or_nan(run_counts.all_length{i_area}))
end
fprintf('Mean run length per neuron, ACG shuffle.\n')
for i_area = 1:numel(run_areas)
    fprintf('  %s: %d neurons, median %.3g s.\n', run_areas{i_area}, ...
        numel(run_counts.shuffle_length{i_area}), median_or_nan(run_counts.shuffle_length{i_area}))
end
draw_area_count_figure(run_counts.all_runs, run_counts.shuffle_runs, run_areas, ...
    output_folder, 'Runs per neuron by area', 'Runs per neuron', ...
    {'Each point is one neuron. The bar is the mean.', ...
    'Upper row: every run with a finite spike count.', ...
    'Lower row: runs that enter the ACG shuffle.'})
draw_area_count_figure(run_counts.all_spikes, run_counts.shuffle_spikes, run_areas, ...
    output_folder, 'Spikes per run by area', 'Spikes per run', ...
    {'Each point is one run. The value is the spike count, not a firing rate.', ...
    'The bar is the mean.', ...
    'Upper row: every run with a finite spike count.', ...
    'Lower row: runs that enter the ACG shuffle.'})
draw_area_count_figure(run_counts.all_length, run_counts.shuffle_length, run_areas, ...
    output_folder, 'Mean run length per neuron by area', 'Mean run length (s)', ...
    {'Each point is one neuron. The value is the mean run length in seconds.', ...
    'The bar is the mean across neurons.', ...
    'Upper row: every run with a finite spike count and a finite duration.', ...
    'Lower row: runs that enter the ACG shuffle.'})
write_summary_section(output_folder, '7. Runs, spikes, and run length by area', join_summary_lines( ...
    'Areas are DR, SC, LPAG, VLPAG, and DLPAG. SupCol is counted as SC.', ...
    'A run is counted when RunNumSpikes is finite and at least zero.', ...
    'The spike panels use that count. They are not divided by run duration.', ...
    'The run-length panels are the mean duration of each neuron, in seconds.', ...
    'A run without a finite positive duration is left out of that mean.', ...
    'The shuffle rows keep neurons stored in the shuffle checkpoint.', ...
    'A shuffle run is a firing run with a finite autocorrelogram, plus a tail run when that tail is pooled.', ...
    run_counts.note, ...
    area_count_summary_lines('All runs, runs per neuron', run_areas, run_counts.all_runs), ...
    area_count_summary_lines('ACG shuffle, runs per neuron', run_areas, run_counts.shuffle_runs), ...
    area_count_summary_lines('All runs, spikes per run', run_areas, run_counts.all_spikes), ...
    area_count_summary_lines('ACG shuffle, spikes per run', run_areas, run_counts.shuffle_spikes), ...
    area_count_summary_lines('All runs, mean run length per neuron (s)', run_areas, run_counts.all_length), ...
    area_count_summary_lines('ACG shuffle, mean run length per neuron (s)', run_areas, run_counts.shuffle_length)))

%% 8. One neuron: observed ACG, percentile logit, and spectra
% Run this section alone. plot_one_neuron_only must be true.
% detail_neuron_id is the id printed on an example neuron, for example
% the number in "session id 12". detail_session is that session name.
% Leave detail_session empty when the id belongs to only one neuron.
% The percentile panels use the percentile-logit autocorrelogram that
% acg2features scores. Peaks and troughs are marked on the curves.
% Peak period, trough period, and the oscillation score are written on
% the percentile panels. Every feature is written to a text file named
% for the neuron. A non-oscillatory neuron also shows the gamma and
% difference-of-exponentials fits, with high and low power in separate
% autocorrelogram panels that share a y-axis.
plot_one_neuron_only = false;
detail_neuron_id = [];
detail_session = '';
if ~plot_one_neuron_only
    fprintf(['Section 8 is off. Set plot_one_neuron_only to true and ', ...
        'detail_neuron_id to an example neuron, then run this section.\n'])
else
if ~exist('output_folder', 'var')
    output_folder = '';
end
[output_folder, ~] = logit_folders(output_folder);
this_dir = fileparts(mfilename('fullpath'));
addpath(fileparts(this_dir));
addpath(this_dir);
if ~exist('neuron_session', 'var') || ~exist('neuron_cluster_id', 'var') ...
        || ~exist('neuron_type', 'var') || ~exist('lag', 'var') ...
        || ~exist('feature_table', 'var') || ~exist('osc_rows', 'var')
    error('Plot_acg_population_nonoscillatory_description:neuronDetail', ...
        'The population is not in the workspace. Run sections 1 and 3 first.');
end
if isempty(detail_neuron_id) || ~isscalar(detail_neuron_id) || ~isfinite(detail_neuron_id)
    error('Plot_acg_population_nonoscillatory_description:neuronDetail', ...
        'Set detail_neuron_id to the id printed on an example neuron.');
end
if ~exist('imagesc_sum_power_high', 'var') || ~exist('imagesc_sum_power_low', 'var')
    if exist('imagesc_logit', 'var')
        imagesc_sum_power_high = imagesc_logit.sum.power_high;
        imagesc_sum_power_low = imagesc_logit.sum.power_low;
    else
        error('Plot_acg_population_nonoscillatory_description:neuronDetail', ...
            'The percentile-logit autocorrelograms are not in the workspace. Run section 1 first.');
    end
end
if ~exist('neuron_area', 'var') || numel(neuron_area) ~= numel(neuron_type)
    neuron_area = repmat({''}, numel(neuron_type), 1);
end
if ~exist('example_smooth_half_s', 'var') || isempty(example_smooth_half_s)
    example_smooth_half_s = 0.06;
end
if ~exist('example_skip_abs_lag_s', 'var') || isempty(example_skip_abs_lag_s)
    example_skip_abs_lag_s = 0.02;
end
if ~exist('acg_method', 'var') || isempty(acg_method)
    acg_method = 'overlap';
end
if ~exist('acg_count', 'var') || isempty(acg_count)
    acg_count = 'pairs';
end
detail_row = find_detail_neuron(neuron_session, neuron_cluster_id, ...
    detail_session, detail_neuron_id);
if ~exist('classified_nonosc_rows', 'var')
    classified_nonosc = false(numel(neuron_type), 1);
    if exist('complete_rows', 'var')
        classified_nonosc(complete_rows) = true;
    end
    classified_nonosc(osc_rows) = false;
    if ~exist('osc_score', 'var') || numel(osc_score) ~= numel(neuron_type)
        osc_score = nan(numel(neuron_type), 1);
    end
    classified_nonosc_rows = oscillatory_member_rows(classified_nonosc, osc_score);
end
if exist('checkpoint', 'var')
    detail_summary_path = fullfile(fileparts(checkpoint), ...
        locking_summary_filename(false, acg_method, acg_count));
else
    detail_summary_path = '';
end
detail_bank = load_example_acg_bank(detail_summary_path);
[detail_real_lag, detail_real_high, detail_real_low, detail_found_high, detail_found_low] = ...
    example_stratum_curves(detail_bank, neuron_session{detail_row}, neuron_cluster_id(detail_row));
detail_real_high = smooth_example_acg(detail_real_lag, detail_real_high, ...
    example_smooth_half_s, example_skip_abs_lag_s);
detail_real_low = smooth_example_acg(detail_real_lag, detail_real_low, ...
    example_smooth_half_s, example_skip_abs_lag_s);
detail_group = 'not classified';
if any(osc_rows(:) == detail_row)
    detail_group = 'oscillatory';
elseif any(classified_nonosc_rows(:) == detail_row)
    detail_group = 'non-oscillatory';
end
if ~exist('feature_table_low', 'var') || isempty(feature_table_low)
    feature_table_low = table();
end
if detail_row > size(imagesc_sum_power_high, 1) || detail_row > size(imagesc_sum_power_low, 1)
    error('Plot_acg_population_nonoscillatory_description:neuronDetail', ...
        'The percentile-logit matrices do not have a row for this neuron.');
end
detail_file = draw_one_neuron_detail(output_folder, detail_row, ...
    neuron_session{detail_row}, neuron_cluster_id(detail_row), ...
    area_display_name(neuron_area{detail_row}), display_lock_label(neuron_type{detail_row}), ...
    detail_group, detail_real_lag, detail_real_high, detail_real_low, ...
    detail_found_high, detail_found_low, lag, ...
    imagesc_sum_power_high(detail_row, :), imagesc_sum_power_low(detail_row, :), ...
    feature_table, feature_table_low);
fprintf('Neuron detail features: %s\n', detail_file)
write_summary_section(output_folder, '8. One neuron detail', join_summary_lines( ...
    sprintf('Session %s, id %g, %s, %s, %s.', ...
        neuron_session{detail_row}, neuron_cluster_id(detail_row), ...
        area_display_name(neuron_area{detail_row}), ...
        display_lock_label(neuron_type{detail_row}), detail_group), ...
    'The observed autocorrelogram is the smoothed sum-to-1 curve from the locking summary.', ...
    'The percentile panels are the percentile-logit curves scored by acg2features.', ...
    'Peaks and troughs are the extrema inside the standard peak and trough windows.', ...
    'The oscillation score is the peak FFT magnitude in 2-5 Hz divided by the mean magnitude.', ...
    'Peak period, trough period, and that score are written on the percentile panels.', ...
    'Every feature is in the text file named for this neuron.', ...
    ['Feature file: ', detail_file]))
end


function counts = collect_area_run_counts(parsing_folder, records, stored, areas)
%COLLECT_AREA_RUN_COUNTS  Runs and spike counts for all runs and the shuffle.

counts.all_runs = cell(1, numel(areas));
counts.shuffle_runs = cell(1, numel(areas));
counts.all_spikes = cell(1, numel(areas));
counts.shuffle_spikes = cell(1, numel(areas));
counts.all_length = cell(1, numel(areas));
counts.shuffle_length = cell(1, numel(areas));
for i_area = 1:numel(areas)
    counts.all_runs{i_area} = zeros(0, 1);
    counts.shuffle_runs{i_area} = zeros(0, 1);
    counts.all_spikes{i_area} = zeros(0, 1);
    counts.shuffle_spikes{i_area} = zeros(0, 1);
    counts.all_length{i_area} = zeros(0, 1);
    counts.shuffle_length{i_area} = zeros(0, 1);
end
counts.note = 'The parsing folder was not read.';
if isempty(parsing_folder) || exist(parsing_folder, 'dir') ~= 7
    counts.note = sprintf('The parsing folder was not found at %s.', parsing_folder);
    return
end
files = parsing_mat_files(parsing_folder);
if isempty(files)
    counts.note = sprintf('No spike-train parsing file was found in %s.', parsing_folder);
    return
end
shuffle_keys = shuffle_record_keys(records);
settings = run_count_settings(stored);
seen_session = {};
found_shuffle = {};
n_neurons = 0;
for f = 1:numel(files)
    try
        loaded = load(files(f).path, 'parsing_struct');
    catch
        continue
    end
    if ~isfield(loaded, 'parsing_struct')
        continue
    end
    blocks = loaded.parsing_struct;
    for b = 1:numel(blocks)
        block = blocks(b);
        if ~isfield(block, 'animal_code') || ~isfield(block, 'cluster_info') ...
                || ~isfield(block, 'run_events_table_per_cell')
            continue
        end
        animal = strtrim(value_text(block.animal_code));
        if isempty(animal) || any(strcmp(seen_session, animal))
            continue
        end
        id_col = cluster_id_values(block.cluster_info);
        area_col = cluster_area_values(block.cluster_info);
        run_cell = block.run_events_table_per_cell;
        n_row = min([numel(id_col), numel(area_col), numel(run_cell)]);
        if n_row < 1
            continue
        end
        seen_session{end + 1} = animal; %#ok<AGROW>
        ppc_col = parsing_ppc_column(block);
        already_corrected = isfield(block, 'config') && isfield(block.config, 'acg_edge_corrected') ...
            && block.config.acg_edge_corrected;
        for nn = 1:n_row
            this_area = canonical_kept_area(area_col{nn}, areas);
            if isempty(this_area)
                continue
            end
            rt = run_cell{nn};
            if ~is_run_table(rt)
                continue
            end
            area_index = find(strcmp(areas, this_area), 1);
            this_key = neuron_keys({animal}, id_col(nn));
            [n_all, spikes_all, n_shuffle, spikes_shuffle, used_shuffle, ...
                mean_all, mean_shuffle] = neuron_run_spike_counts(rt, this_key{1}, ...
                shuffle_keys, settings, ppc_col, already_corrected);
            if n_all < 1
                continue
            end
            n_neurons = n_neurons + 1;
            counts.all_runs{area_index}(end + 1, 1) = n_all; %#ok<AGROW>
            counts.all_spikes{area_index} = [counts.all_spikes{area_index}; spikes_all(:)]; %#ok<AGROW>
            if isfinite(mean_all)
                counts.all_length{area_index}(end + 1, 1) = mean_all; %#ok<AGROW>
            end
            if used_shuffle && n_shuffle > 0
                found_shuffle{end + 1} = this_key{1}; %#ok<AGROW>
                counts.shuffle_runs{area_index}(end + 1, 1) = n_shuffle; %#ok<AGROW>
                counts.shuffle_spikes{area_index} = [counts.shuffle_spikes{area_index}; spikes_shuffle(:)]; %#ok<AGROW>
                if isfinite(mean_shuffle)
                    counts.shuffle_length{area_index}(end + 1, 1) = mean_shuffle; %#ok<AGROW>
                end
            end
        end
    end
    clear loaded
end
n_missing = numel(shuffle_keys);
if ~isempty(found_shuffle)
    n_missing = sum(~ismember(shuffle_keys, found_shuffle));
end
counts.note = sprintf(['Parsing sessions read: %d. Neurons with a finite spike count in the five areas: %d. ', ...
    'Shuffle-checkpoint neurons without a counted shuffle run: %d.'], ...
    numel(seen_session), n_neurons, n_missing);
end


function [n_all, spikes_all, n_shuffle, spikes_shuffle, used_shuffle, mean_all, mean_shuffle] = ...
    neuron_run_spike_counts(rt, key, shuffle_keys, settings, ppc_col, already_corrected)
spikes = double(rt.RunNumSpikes(:));
finite_count = isfinite(spikes) & spikes >= 0;
duration = description_run_lengths(rt);
if numel(duration) ~= numel(finite_count)
    duration = nan(numel(finite_count), 1);
end
timed = finite_count & isfinite(duration) & duration > 0;
n_all = nnz(finite_count);
spikes_all = spikes(finite_count);
mean_all = mean_or_nan(duration(timed));
n_shuffle = 0;
spikes_shuffle = zeros(0, 1);
mean_shuffle = NaN;
used_shuffle = any(strcmp(shuffle_keys, key));
if ~used_shuffle || n_all < 1
    return
end
keep = shuffle_run_mask(rt, finite_count, settings, ppc_col, already_corrected);
n_shuffle = nnz(keep);
spikes_shuffle = spikes(keep);
mean_shuffle = mean_or_nan(duration(keep & timed));
end


function keep = shuffle_run_mask(rt, finite_count, settings, ppc_col, already_corrected)
duration = description_run_lengths(rt);
acg = [];
if ismember('autoccorrelograms', rt.Properties.VariableNames)
    acg = double(rt.autoccorrelograms);
end
n_runs = numel(finite_count);
usable = finite_count & isfinite(duration) & duration > 0;
if size(acg, 1) == n_runs
    all_idx = usable & any(isfinite(acg), 2);
else
    all_idx = usable;
end
keep = all_idx;
if isempty(settings.edges) || size(acg, 1) ~= n_runs || size(acg, 2) ~= numel(settings.edges) - 1
    return
end
if ~strcmp(settings.method, 'overlap')
    return
end
ppc = nan(n_runs, 1);
if ismember('phase_entrainment', rt.Properties.VariableNames) ...
        && ~isempty(ppc_col) && size(rt.phase_entrainment, 2) >= ppc_col
    ppc = double(rt.phase_entrainment(:, ppc_col));
end
power = description_run_power(rt);
lock_use = combine_shuffle_use(acg, settings.edges, duration, ppc, ...
    settings.low_percent, settings.high_percent, already_corrected, settings.count);
power_use = combine_shuffle_use(acg, settings.edges, duration, power, ...
    settings.low_percent, settings.high_percent, already_corrected, settings.count);
keep = (all_idx | lock_use | power_use) & finite_count;
end


function use = combine_shuffle_use(acg, edges, duration, score, low_percent, high_percent, already_corrected, count_method)
use = false(size(duration));
try
    pooled = pool_period_acgs(acg, [], edges, duration, score, ...
        already_corrected, low_percent, high_percent, 'overlap', count_method);
catch
    return
end
if numel(pooled.all_index) == numel(use)
    use = pooled.all_index(:);
end
if pooled.n_low >= 1 && pooled.n_high >= 1 ...
        && any(isfinite(pooled.low)) && any(isfinite(pooled.high))
    use = use | pooled.low_index(:) | pooled.high_index(:);
end
end


function settings = run_count_settings(stored)
settings.low_percent = 25;
settings.high_percent = 75;
settings.method = 'overlap';
settings.count = 'pairs';
settings.edges = [];
if ~isstruct(stored) || ~isfield(stored, 'parameters')
    return
end
parameters = stored.parameters;
if isfield(parameters, 'low_percent') && isfinite(parameters.low_percent)
    settings.low_percent = parameters.low_percent;
end
if isfield(parameters, 'high_percent') && isfinite(parameters.high_percent)
    settings.high_percent = parameters.high_percent;
end
if isfield(parameters, 'acg_method') && ~isempty(parameters.acg_method)
    settings.method = char(string(parameters.acg_method));
end
if isfield(parameters, 'acg_count') && ~isempty(parameters.acg_count)
    settings.count = char(string(parameters.acg_count));
end
if isfield(parameters, 'n_bins') && isfield(parameters, 'summary_edge_start') ...
        && isfield(parameters, 'summary_edge_end') && parameters.n_bins >= 1
    settings.edges = linspace(parameters.summary_edge_start, ...
        parameters.summary_edge_end, parameters.n_bins + 1);
end
end


function keys = shuffle_record_keys(records)
keys = cell(0, 1);
if isempty(records)
    return
end
if ~iscell(records)
    records = num2cell(records(:));
end
sessions = cell(numel(records), 1);
ids = nan(numel(records), 1);
keep = false(numel(records), 1);
for i = 1:numel(records)
    rec = records{i};
    if ~isstruct(rec) || ~isfield(rec, 'session') || ~isfield(rec, 'cluster_id')
        continue
    end
    sessions{i} = value_text(rec.session);
    ids(i) = double(rec.cluster_id);
    keep(i) = true;
end
if ~any(keep)
    return
end
keys = neuron_keys(sessions(keep), ids(keep));
end


function id_col = cluster_id_values(info)
names = cluster_table_names(info);
id_name = first_present(names, {'cluster_id', 'id'});
if isempty(id_name)
    id_col = zeros(0, 1);
    return
end
id_col = double(cluster_table_column(info, id_name));
id_col = id_col(:);
end


function area_col = cluster_area_values(info)
names = cluster_table_names(info);
if ~any(strcmp(names, 'area'))
    area_col = {};
    return
end
raw = cluster_table_column(info, 'area');
if iscell(raw)
    area_col = raw(:);
    return
end
if isstring(raw) || iscategorical(raw)
    area_col = cellstr(raw(:));
    return
end
if ischar(raw)
    area_col = cellstr(raw);
    return
end
area_col = cell(numel(raw), 1);
for i = 1:numel(raw)
    area_col{i} = value_text(raw(i));
end
end


function col = parsing_ppc_column(block)
col = [];
if isfield(block, 'config') && isfield(block.config, 'phase_entrainment_fields')
    hit = find(strcmp(block.config.phase_entrainment_fields, 'PPC'), 1);
    if ~isempty(hit)
        col = hit;
        return
    end
end
if ~isfield(block, 'run_events_table_per_cell')
    return
end
for j = 1:numel(block.run_events_table_per_cell)
    rt = block.run_events_table_per_cell{j};
    if is_run_table(rt) && ismember('phase_entrainment', rt.Properties.VariableNames)
        if size(rt.phase_entrainment, 2) >= 5
            col = 5;
        end
        return
    end
end
end


function tf = is_run_table(rt)
tf = false;
if isempty(rt)
    return
end
try
    tf = istable(rt) && ismember('RunNumSpikes', rt.Properties.VariableNames);
catch
    tf = false;
end
end


function T = description_run_lengths(rt)
if ismember('RunLength', rt.Properties.VariableNames)
    T = double(rt.RunLength);
elseif ismember('RunStartTime', rt.Properties.VariableNames) ...
        && ismember('RunEndTime', rt.Properties.VariableNames)
    T = double(rt.RunEndTime) - double(rt.RunStartTime);
else
    T = nan(height(rt), 1);
end
T = T(:);
end


function power = description_run_power(rt)
if ~ismember('lfp_param', rt.Properties.VariableNames) || size(rt.lfp_param, 2) < 2
    power = nan(height(rt), 1);
    return
end
power = double(rt.lfp_param(:, 2)) .^ 2;
end


function draw_area_count_figure(upper, lower, areas, folder, figure_name, y_label, caption)
open_full_figure(figure_name)
subplot(2, 1, 1)
draw_area_count_row(upper, areas)
ylabel(y_label)
title('All runs')
subplot(2, 1, 2)
draw_area_count_row(lower, areas)
ylabel(y_label)
title('Runs used in the ACG shuffle')
xlabel('Area')
sgtitle([caption, {comparison_axis_note()}], 'Interpreter', 'none')
save_script_figure(folder)
end


function draw_area_count_row(groups, areas)
hold on
pooled = zeros(0, 1);
for i_area = 1:numel(areas)
    y = groups{i_area};
    y = y(isfinite(y));
    pooled = [pooled; y(:)]; %#ok<AGROW>
    draw_one_violin(i_area, y, area_count_color(areas{i_area}))
    if isempty(y)
        continue
    end
    point_x = i_area + violin_point_offset(numel(y));
    scatter(point_x, y, 12, [0 0 0], 'filled', ...
        'MarkerFaceAlpha', 0.35, 'MarkerEdgeColor', 'none')
end
set(gca, 'XTick', 1:numel(areas), 'XTickLabel', areas)
xlim([0.4, numel(areas) + 0.6])
apply_comparison_ylim(pooled)
grid on
box off
end


function color = area_count_color(name)
switch name
    case 'DR'
        color = [0.49 0.18 0.56];
    case 'SC'
        color = [0.20 0.45 0.80];
    case 'LPAG'
        color = [0.85 0.33 0.10];
    case 'VLPAG'
        color = [0.93 0.69 0.13];
    case 'DLPAG'
        color = [0.47 0.67 0.19];
    otherwise
        color = [0.45 0.45 0.45];
end
end


function lines = area_count_summary_lines(title, areas, groups)
lines = {title};
for i_area = 1:numel(areas)
    y = groups{i_area};
    y = y(isfinite(y));
    lines{end + 1} = sprintf('%s: n = %d, median = %.6g, mean = %.6g.', ...
        areas{i_area}, numel(y), median_or_nan(y), mean_or_nan(y)); %#ok<AGROW>
end
end


function value = median_or_nan(y)
y = y(isfinite(y));
if isempty(y)
    value = NaN;
else
    value = median(y);
end
end


function value = mean_or_nan(y)
y = y(isfinite(y));
if isempty(y)
    value = NaN;
else
    value = mean(y);
end
end


function draw_power_embedding(xy, group_id, shown, colors, labels, folder, figure_name, x_label, y_label, caption)
%DRAW_POWER_EMBEDDING  Colored oscillatory groups on one shared plane.
%
% shown selects group ids. 1 is oscillatory high power, 2 is the other
% high-power neurons, and 3 is oscillatory low power. Axis limits always
% use every row of xy, including groups that are not drawn.

open_full_figure(figure_name)
hold on
draw_order = [2 1 3];
draw_order = draw_order(ismember(draw_order, shown));
for g = draw_order
    draw_group_density(xy, xy(group_id == g, :), colors(g, :))
end
handles = gobjects(1, 0);
legend_labels = {};
for g = draw_order
    pts = xy(group_id == g, :);
    pts = pts(all(isfinite(pts), 2), :);
    if isempty(pts)
        continue
    end
    if g == 3
        marker = '^';
        marker_size = 28;
    else
        marker = 'o';
        marker_size = 18;
    end
    handles(end + 1) = scatter(pts(:, 1), pts(:, 2), marker_size, colors(g, :), ...
        'filled', 'Marker', marker, 'MarkerFaceAlpha', 0.85, ...
        'MarkerEdgeColor', 'none', 'DisplayName', labels{g}); %#ok<AGROW>
    legend_labels{end + 1} = labels{g}; %#ok<AGROW>
end
limits = embedding_axis_limits(xy);
if ~isempty(limits)
    xlim(limits(1:2))
    ylim(limits(3:4))
end
xlabel(x_label, 'Interpreter', 'none')
ylabel(y_label, 'Interpreter', 'none')
if ~isempty(handles)
    legend(handles, legend_labels, 'Location', 'best', 'Box', 'off', 'Interpreter', 'none')
end
grid on
box off
sgtitle(caption, 'Interpreter', 'none')
save_script_figure(folder)
end


function draw_group_density(all_xy, group_xy, face_color)
%DRAW_GROUP_DENSITY  Filled density bands for one group on the current axes.

all_xy = all_xy(all(isfinite(all_xy), 2), :);
group_xy = group_xy(all(isfinite(group_xy), 2), :);
if size(group_xy, 1) < 3 || isempty(all_xy)
    return
end
span = max(all_xy, [], 1) - min(all_xy, [], 1);
span(span <= 0) = 1;
pad = 0.05 * span;
x1 = linspace(min(all_xy(:, 1)) - pad(1), max(all_xy(:, 1)) + pad(1), 100);
x2 = linspace(min(all_xy(:, 2)) - pad(2), max(all_xy(:, 2)) + pad(2), 100);
[xg, yg] = meshgrid(x1, x2);
density = [];
try
    density = ksdensity(group_xy, [xg(:), yg(:)]);
catch
    density = [];
end
if isempty(density)
    return
end
density_grid = reshape(density, size(xg));
if ~any(density_grid(:) > 0)
    return
end
density_sorted = sort(density_grid(:), 'descend');
cumulative = cumsum(density_sorted) / sum(density_sorted);
probability_levels = 0.1:0.1:0.9;
thresholds = nan(size(probability_levels));
for level_n = 1:numel(probability_levels)
    level_index = find(cumulative >= probability_levels(level_n), 1, 'first');
    if ~isempty(level_index)
        thresholds(level_n) = density_sorted(level_index);
    end
end
thresholds = unique(thresholds(isfinite(thresholds)));
if numel(thresholds) < 2
    return
end
sorted_thresholds = sort(thresholds(:));
n_thresholds = numel(sorted_thresholds);
for band_n = (n_thresholds - 1):-1:1
    contourf(x1, x2, density_grid, ...
        sorted_thresholds([band_n band_n + 1]), ...
        'LineWidth', 0.5, 'FaceColor', face_color, ...
        'EdgeColor', 'none', ...
        'FaceAlpha', 0.28 + 0.42 * band_n / n_thresholds, ...
        'HandleVisibility', 'off');
end
end


function draw_iso_probability(all_xy, group_xy, face_color, highlight_xy, highlight_color)
%DRAW_ISO_PROBABILITY  Filled density bands for one group on a black cloud.
%
% The levels follow Figure 1 LDA: a kernel density on a shared grid, then
% the density values that enclose 10% to 90% of that density, in steps of
% 10%. Darker bands are the higher-density core. highlight_xy is drawn
% after the bands so those points stay visible on every panel.

if nargin < 4
    highlight_xy = zeros(0, 2);
    highlight_color = [0 0 0];
end
all_xy = all_xy(all(isfinite(all_xy), 2), :);
group_xy = group_xy(all(isfinite(group_xy), 2), :);
highlight_xy = highlight_xy(all(isfinite(highlight_xy), 2), :);
if isempty(all_xy) && isempty(highlight_xy)
    return
end
if ~isempty(all_xy)
    scatter(all_xy(:, 1), all_xy(:, 2), 12, [0 0 0], 'filled', ...
        'MarkerFaceAlpha', 0.4, 'MarkerEdgeColor', 'none')
    hold on
end
if size(group_xy, 1) >= 3 && ~isempty(all_xy)
    span = max(all_xy, [], 1) - min(all_xy, [], 1);
    span(span <= 0) = 1;
    pad = 0.05 * span;
    x1 = linspace(min(all_xy(:, 1)) - pad(1), max(all_xy(:, 1)) + pad(1), 100);
    x2 = linspace(min(all_xy(:, 2)) - pad(2), max(all_xy(:, 2)) + pad(2), 100);
    [xg, yg] = meshgrid(x1, x2);
    density = [];
    try
        density = ksdensity(group_xy, [xg(:), yg(:)]);
    catch
        density = [];
    end
    if ~isempty(density)
        density_grid = reshape(density, size(xg));
        if any(density_grid(:) > 0)
            density_sorted = sort(density_grid(:), 'descend');
            cumulative = cumsum(density_sorted) / sum(density_sorted);
            probability_levels = 0.1:0.1:0.9;
            thresholds = nan(size(probability_levels));
            for level_n = 1:numel(probability_levels)
                level_index = find(cumulative >= probability_levels(level_n), 1, 'first');
                if ~isempty(level_index)
                    thresholds(level_n) = density_sorted(level_index);
                end
            end
            thresholds = unique(thresholds(isfinite(thresholds)));
            if numel(thresholds) >= 2
                sorted_thresholds = sort(thresholds(:));
                n_thresholds = numel(sorted_thresholds);
                for band_n = (n_thresholds - 1):-1:1
                    contourf(x1, x2, density_grid, ...
                        sorted_thresholds([band_n band_n + 1]), ...
                        'LineWidth', 0.5, 'FaceColor', face_color, ...
                        'EdgeColor', 'none', ...
                        'FaceAlpha', 0.28 + 0.42 * band_n / n_thresholds);
                end
            end
        end
    end
end
if ~isempty(highlight_xy)
    scatter(highlight_xy(:, 1), highlight_xy(:, 2), 18, highlight_color, ...
        'filled', 'MarkerFaceAlpha', 0.95, 'MarkerEdgeColor', 'none')
end
end


function limits = embedding_axis_limits(xy)
xy = xy(all(isfinite(xy), 2), :);
span = max(xy, [], 1) - min(xy, [], 1);
span(span <= 0) = 1;
pad = 0.08 * span;
limits = [ ...
    min(xy(:, 1)) - pad(1), max(xy(:, 1)) + pad(1), ...
    min(xy(:, 2)) - pad(2), max(xy(:, 2)) + pad(2)];
end


function draw_one_violin(x_center, y, face_color)
%DRAW_ONE_VIOLIN  Kernel-density violin centered on a chosen x.
%
% The shape does not place the observations. Callers scatter those points
% at x positions they keep, so a later line can join a pair exactly.
% A long black bar marks the mean.

y = y(:);
y = y(isfinite(y));
if isempty(y)
    return
end
if numel(y) >= 2 && max(y) > min(y)
    density = [];
    try
        [density, support] = ksdensity(y, 'NumPoints', 100);
    catch
        density = [];
    end
    if ~isempty(density)
        density = density(:).';
        support = support(:).';
        if max(density) > 0
            half_width = 0.32;
            density = density / max(density) * half_width;
            fill([x_center + density, x_center - density(end:-1:1)], ...
                [support, support(end:-1:1)], face_color, ...
                'FaceAlpha', 0.22, 'EdgeColor', face_color, 'LineWidth', 1, ...
                'HandleVisibility', 'off')
        end
    end
end
draw_violin_mean_bar(x_center, y)
end


function draw_violin_mean_bar(x_center, y)
%DRAW_VIOLIN_MEAN_BAR  Long thick bar at the mean of one violin.

y = y(:);
y = y(isfinite(y));
if isempty(y)
    return
end
mean_value = mean(y);
plot([x_center - 0.36, x_center + 0.36], [mean_value, mean_value], ...
    'k', 'LineWidth', 2.8, 'HandleVisibility', 'off')
end


function s = empty_area_anova()
s = struct('feature', '', 'areas', {{}}, 'groups', {{}}, ...
    'n', [], 'mean', [], 'F', nan, 'df1', nan, 'df2', nan, ...
    'raw_p', nan, 'holm_p', nan, 'eta', nan, ...
    'pairs', empty_feature_stats(), 'pair_index', zeros(0, 2));
s.pairs(1) = [];
end


function [groups, names] = values_by_area(feature_table, neuron_area, feature_name, kept_areas, min_n)
values = feature_column(feature_table, feature_name);
labels = cell(numel(neuron_area), 1);
for i = 1:numel(neuron_area)
    labels{i} = area_display_name(neuron_area{i});
end
if nargin < 4 || isempty(kept_areas)
    kept_areas = {'SC', 'LPAG', 'VLPAG', 'DLPAG', 'DR'};
end
groups = {};
names = {};
for k = 1:numel(kept_areas)
    this_name = strtrim(char(kept_areas{k}));
    if isempty(this_name)
        continue
    end
    matched = strcmpi(labels, this_name);
    y = values(matched);
    y = y(isfinite(y));
    if numel(y) < min_n
        continue
    end
    shown = labels(matched);
    groups{end + 1} = y(:); %#ok<AGROW>
    names{end + 1} = shown{1}; %#ok<AGROW>
end
end


function tf = area_is_selected(label, kept_areas)
tf = false;
label = strtrim(char(label));
for k = 1:numel(kept_areas)
    if strcmpi(label, strtrim(char(kept_areas{k})))
        tf = true;
        return
    end
end
end


function values = feature_column(feature_table, name)
if strcmp(name, 'Peak1 - Peak2')
    values = feature_column(feature_table, 'Peak1') - feature_column(feature_table, 'Peak2');
    return
end
n = size(feature_table, 1);
if ~ismember(name, feature_table.Properties.VariableNames)
    values = nan(n, 1);
    return
end
values = double(feature_table{:, name});
values = values(:);
end


function stats = one_way_anova(groups)
%ONE_WAY_ANOVA  Between-area F test for one feature.

n_groups = numel(groups);
ns = zeros(1, n_groups);
means = nan(1, n_groups);
ss_within = 0;
all_y = zeros(0, 1);
for g = 1:n_groups
    y = groups{g}(:);
    y = y(isfinite(y));
    ns(g) = numel(y);
    if ns(g) > 0
        means(g) = mean(y);
        all_y = [all_y; y]; %#ok<AGROW>
    end
    if ns(g) > 1
        ss_within = ss_within + (ns(g) - 1) * var(y, 0);
    end
end
n_total = numel(all_y);
stats.n = ns;
stats.mean = means;
stats.df1 = n_groups - 1;
stats.df2 = n_total - n_groups;
stats.F = nan;
stats.p = nan;
stats.eta = nan;
if n_groups < 2 || stats.df2 < 1 || n_total < 1
    return
end
grand = mean(all_y);
ss_between = sum(ns .* (means - grand) .^ 2);
ss_total = ss_between + ss_within;
if ss_total > 0
    stats.eta = ss_between / ss_total;
end
if ss_within <= 0
    if ss_between > 0
        stats.F = inf;
        stats.p = 0;
        stats.eta = 1;
    else
        stats.F = 0;
        stats.p = 1;
        stats.eta = 0;
    end
    return
end
stats.F = (ss_between / stats.df1) / (ss_within / stats.df2);
stats.p = f_survival(stats.F, stats.df1, stats.df2);
end


function p = f_survival(F, df1, df2)
if ~isfinite(df1) || ~isfinite(df2) || df1 <= 0 || df2 <= 0
    p = nan;
    return
end
if ~isfinite(F)
    if F > 0
        p = 0;
    else
        p = nan;
    end
    return
end
if F < 0
    p = nan;
    return
end
p = betainc(df2 / (df2 + df1 * F), df2 / 2, df1 / 2);
end


function sample = two_way_sample(feature_table, neuron_area, neuron_type, feature_name, kept_areas)
%TWO_WAY_SAMPLE  Neurons kept for an area-by-cell-type ANOVA.

if nargin < 5 || isempty(kept_areas)
    kept_areas = {'SC', 'LPAG', 'VLPAG', 'DLPAG', 'DR'};
end
values = feature_column(feature_table, feature_name);
n = numel(values);
areas = cell(n, 1);
types = cell(n, 1);
keep = isfinite(values);
kept_types = {'Trough', 'Peak', 'Unlocked'};
for i = 1:n
    if i <= numel(neuron_area)
        areas{i} = area_display_name(neuron_area{i});
    else
        areas{i} = 'area unknown';
    end
    if i <= numel(neuron_type)
        types{i} = display_lock_label(neuron_type{i});
    else
        types{i} = 'Non-classified';
    end
    if ~keep(i)
        continue
    end
    if ~area_is_selected(areas{i}, kept_areas) || ~any(strcmp(types{i}, kept_types))
        keep(i) = false;
    end
end
sample.y = values(keep);
sample.area = areas(keep);
sample.type = types(keep);
sample.feature = feature_name;
preferred = cell(1, numel(kept_areas));
for k = 1:numel(kept_areas)
    preferred{k} = strtrim(char(kept_areas{k}));
end
sample.area_names = {};
for k = 1:numel(preferred)
    hit = find(strcmpi(sample.area, preferred{k}), 1);
    if ~isempty(hit)
        sample.area_names{end + 1} = sample.area{hit}; %#ok<AGROW>
    end
end
for i = 1:numel(sample.area)
    if ~any(strcmpi(sample.area_names, sample.area{i}))
        sample.area_names{end + 1} = sample.area{i}; %#ok<AGROW>
    end
end
sample.type_names = {};
for k = 1:numel(kept_types)
    if any(strcmp(sample.type, kept_types{k}))
        sample.type_names{end + 1} = kept_types{k}; %#ok<AGROW>
    end
end
end


function [area_idx, type_idx] = two_way_indices(sample)
area_idx = zeros(numel(sample.y), 1);
type_idx = zeros(numel(sample.y), 1);
for i = 1:numel(sample.y)
    area_idx(i) = find(strcmp(sample.area_names, sample.area{i}), 1);
    type_idx(i) = find(strcmp(sample.type_names, sample.type{i}), 1);
end
end


function model = two_way_anova(y, area_idx, type_idx, n_area, n_type, with_interaction)
%TWO_WAY_ANOVA  Area and cell type, with or without their interaction.
%
% Effect coding. With an interaction, each term is tested after the
% others. Without it, each main effect is tested after the other one.

model.ok = false;
model.note = '';
model.n = numel(y);
model.terms = empty_anova_term();
model.terms(1) = [];
if n_area < 2 || n_type < 2 || numel(y) < 4
    model.note = 'Fewer than two areas or two cell types had enough neurons.';
    return
end
y = y(:);
area_idx = area_idx(:);
type_idx = type_idx(:);
X = twoway_design(area_idx, type_idx, n_area, n_type, with_interaction);
n_a = n_area - 1;
n_t = n_type - 1;
area_cols = 2:(1 + n_a);
type_cols = (2 + n_a):(1 + n_a + n_t);
term_names = {'Area', 'Cell type'};
term_cols = {area_cols, type_cols};
if with_interaction
    term_names{end + 1} = 'Interaction'; %#ok<AGROW>
    term_cols{end + 1} = (2 + n_a + n_t):size(X, 2); %#ok<AGROW>
end
[rss_full, rank_full] = ols_rss(X, y);
df_error = numel(y) - rank_full;
if rank_full < size(X, 2)
    model.note = 'Some area and cell-type combinations are missing, so the model rank is reduced.';
end
if df_error < 1
    model.note = 'Too few neurons for the residual degrees of freedom.';
    return
end
model.ok = true;
model.terms = repmat(empty_anova_term(), numel(term_names), 1);
for k = 1:numel(term_names)
    keep = true(1, size(X, 2));
    keep(term_cols{k}) = false;
    [rss_reduced, rank_reduced] = ols_rss(X(:, keep), y);
    df1 = rank_full - rank_reduced;
    ss = rss_reduced - rss_full;
    scale = max([1, abs(rss_reduced), abs(rss_full)]);
    if ss < 0 && ss > -1e-8 * scale
        ss = 0;
    end
    model.terms(k).name = term_names{k};
    model.terms(k).df1 = df1;
    model.terms(k).df2 = df_error;
    if df1 < 1 || ss < 0
        continue
    end
    if rss_full <= 1e-10 * scale
        if ss > 1e-10 * scale
            model.terms(k).F = inf;
            model.terms(k).p = 0;
            model.terms(k).eta = 1;
        else
            model.terms(k).F = 0;
            model.terms(k).p = 1;
            model.terms(k).eta = 0;
        end
        continue
    end
    model.terms(k).F = (ss / df1) / (rss_full / df_error);
    model.terms(k).p = f_survival(model.terms(k).F, df1, df_error);
    model.terms(k).eta = ss / (ss + rss_full);
end
end


function s = empty_anova_term()
s = struct('name', '', 'F', nan, 'df1', nan, 'df2', nan, ...
    'p', nan, 'holm_p', nan, 'eta', nan);
end


function X = twoway_design(area_idx, type_idx, n_area, n_type, with_interaction)
n = numel(area_idx);
n_a = n_area - 1;
n_t = n_type - 1;
n_col = 1 + n_a + n_t;
if with_interaction
    n_col = n_col + n_a * n_t;
end
X = zeros(n, n_col);
X(:, 1) = 1;
for a = 1:n_a
    code = zeros(n, 1);
    code(area_idx == a) = 1;
    code(area_idx == n_area) = -1;
    X(:, 1 + a) = code;
end
for t = 1:n_t
    code = zeros(n, 1);
    code(type_idx == t) = 1;
    code(type_idx == n_type) = -1;
    X(:, 1 + n_a + t) = code;
end
if with_interaction
    col = 2 + n_a + n_t;
    for a = 1:n_a
        for t = 1:n_t
            X(:, col) = X(:, 1 + a) .* X(:, 1 + n_a + t);
            col = col + 1;
        end
    end
end
end


function [rss, xrank] = ols_rss(X, y)
y = y(:);
if isempty(X) || size(X, 2) < 1
    rss = sum((y - mean(y)) .^ 2);
    xrank = 0;
    return
end
beta = X \ y;
rss = sum((y - X * beta) .^ 2);
singular = svd(X);
if isempty(singular)
    xrank = 0;
    return
end
tol = max(size(X)) * eps(max(singular));
xrank = sum(singular > tol);
end


function models = assign_two_way_holm(models)
raw = [];
which_model = [];
which_term = [];
for j = 1:numel(models)
    for k = 1:numel(models{j}.terms)
        raw(end + 1) = models{j}.terms(k).p; %#ok<AGROW>
        which_model(end + 1) = j; %#ok<AGROW>
        which_term(end + 1) = k; %#ok<AGROW>
    end
end
adjusted = holm_sidak_adjust(raw);
for i = 1:numel(raw)
    models{which_model(i)}.terms(which_term(i)).holm_p = adjusted(i);
end
end


function draw_two_way_panels(samples, models, folder, figure_name, caption)
if isempty(samples)
    return
end
open_full_figure(figure_name)
n_cols = min(3, numel(samples));
tiledlayout(ceil(numel(samples) / n_cols), n_cols, ...
    'TileSpacing', 'compact', 'Padding', 'compact')
type_gap = 0.24;
for j = 1:numel(samples)
    nexttile
    hold on
    sample = samples{j};
    model = models{j};
    n_area = numel(sample.area_names);
    n_type = numel(sample.type_names);
    offsets = ((1:n_type) - (n_type + 1) / 2) * type_gap;
    for a = 1:n_area
        for t = 1:n_type
            mask = strcmp(sample.area, sample.area_names{a}) ...
                & strcmp(sample.type, sample.type_names{t});
            y = sample.y(mask);
            if isempty(y)
                continue
            end
            if numel(y) == 1
                x = a + offsets(t);
            else
                x = a + offsets(t) + linspace(-0.05, 0.05, numel(y));
            end
            scatter(x, y, 12, [0 0 0], 'filled', ...
                'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none')
            bar(a + offsets(t), mean(y), 0.2, 'FaceColor', lock_bar_color(sample.type_names{t}), ...
                'FaceAlpha', 0.45, 'EdgeColor', 'none')
            hold on
        end
    end
    if n_area > 0
        set(gca, 'XTick', 1:n_area, 'XTickLabel', sample.area_names)
        xlim([0.45, n_area + 0.55])
    end
    try
        set(gca, 'TickLabelInterpreter', 'none')
    catch
    end
    title(two_way_title(sample.feature, model), 'Interpreter', 'none')
    grid on
    box off
    apply_comparison_ylim(sample.y)
end
if ischar(caption)
    caption = {caption};
end
sgtitle([caption, {comparison_axis_note()}], 'Interpreter', 'none')
save_script_figure(folder)
end


function lines = two_way_title(feature_name, model)
if ~model.ok || isempty(model.terms)
    lines = {feature_name, 'Too few neurons'};
    return
end
lines = cell(1, numel(model.terms) + 1);
lines{1} = feature_name;
for k = 1:numel(model.terms)
    lines{k + 1} = sprintf('%s %s', model.terms(k).name, ...
        comparison_p_title(model.terms(k).p, model.terms(k).holm_p));
end
end


function text = two_way_report(samples, models, intro)
lines = intro;
for j = 1:numel(samples)
    model = models{j};
    if ~model.ok
        lines{end + 1} = sprintf('%s: %s', samples{j}.feature, model.note); %#ok<AGROW>
        continue
    end
    significant = false(1, numel(model.terms));
    for k = 1:numel(model.terms)
        significant(k) = isfinite(model.terms(k).holm_p) && model.terms(k).holm_p < 0.05;
    end
    if ~any(significant)
        lines{end + 1} = sprintf('%s   n = %d   no Holm-Sidak significant term', ...
            samples{j}.feature, model.n); %#ok<AGROW>
        continue
    end
    lines{end + 1} = sprintf('%s   n = %d', samples{j}.feature, model.n); %#ok<AGROW>
    if ~isempty(model.note)
        lines{end + 1} = ['  ', model.note]; %#ok<AGROW>
    end
    for k = 1:numel(model.terms)
        if ~significant(k)
            continue
        end
        term = model.terms(k);
        lines{end + 1} = sprintf('  %-14s F(%s, %s) = %s   partial eta2 = %s   raw p = %s   Holm-Sidak p = %s', ...
            term.name, stat_num(term.df1, '%.0f'), stat_num(term.df2, '%.0f'), ...
            stat_num(term.F, '%.4g'), stat_num(term.eta, '%.4g'), ...
            stat_num(term.p, '%.4g'), stat_num(term.holm_p, '%.4g')); %#ok<AGROW>
    end
end
text = strjoin(lines, newline);
end


function [X, y] = lock_classifier_data(feature_table, neuron_type, feature_names, osc_rows)
%LOCK_CLASSIFIER_DATA  Selected features for trough, peak, or unlocked neurons.

n = size(feature_table, 1);
X = nan(n, numel(feature_names));
for j = 1:numel(feature_names)
    column = feature_column(feature_table, feature_names{j});
    n_copy = min(n, numel(column));
    X(1:n_copy, j) = column(1:n_copy);
end
class_names = {'Trough', 'Peak', 'Unlocked'};
y = zeros(n, 1);
for i = 1:min(n, numel(neuron_type))
    hit = find(strcmp(class_names, display_lock_label(neuron_type{i})), 1);
    if ~isempty(hit)
        y(i) = hit;
    end
end
osc_keep = false(n, 1);
osc_rows = osc_rows(:);
osc_rows = osc_rows(osc_rows >= 1 & osc_rows <= n);
osc_keep(round(osc_rows)) = true;
keep = osc_keep & y > 0 & all(isfinite(X), 2);
X = X(keep, :);
y = y(keep);
end


function methods = classifier_method_list(method)
allowed = {'lda', 'naivebayes', 'svm', 'tree', 'logit'};
if isstring(method)
    method = cellstr(method);
elseif ischar(method)
    method = {method};
end
method = method(:)';
if numel(method) == 1 && strcmpi(method{1}, 'all')
    methods = allowed;
    return
end
methods = cell(1, numel(method));
for i = 1:numel(method)
    hit = strcmpi(allowed, method{i});
    if ~any(hit)
        error('Plot_acg_population_logit:classifier', ...
            'classifier_method must be all, lda, naivebayes, svm, tree, logit, or a list of those names.');
    end
    methods{i} = allowed{hit};
end
end


function text = classifier_method_text(method)
if iscell(method)
    text = strjoin(method, ', ');
    return
end
text = char(method);
end


function result = classifier_crossval(X, y, class_names, method)
%CLASSIFIER_CROSSVAL  Stratified cross-validated accuracy for one method.

result.ok = false;
result.note = '';
result.method = method;
result.method_label = classifier_method_label(method);
result.accuracy = nan;
result.neuron_accuracy = nan;
result.chance = nan;
result.n_folds = 0;
result.n = numel(y);
result.class_names = class_names;
result.counts = zeros(numel(class_names));
result.recall = nan(1, numel(class_names));
result.class_n = zeros(1, numel(class_names));
if ~classifier_method_available(method)
    result.note = 'This option needs the Statistics and Machine Learning Toolbox.';
    return
end
if isempty(y) || size(X, 2) < 1
    result.note = 'No neuron had a lock type and finite values on every selected feature.';
    return
end
for c = 1:numel(class_names)
    result.class_n(c) = sum(y == c);
end
present = find(result.class_n > 0);
if numel(present) < 2
    result.note = 'Fewer than two lock types had neurons with every selected feature.';
    return
end
result.n_folds = min(10, min(result.class_n(present)));
if result.n_folds < 2
    result.note = 'A lock type has fewer than two neurons, so cross-validation was not run.';
    return
end
folds = stratified_folds(y, result.n_folds);
prediction = nan(size(y));
for fold = 1:result.n_folds
    test = folds == fold;
    try
        predicted = classifier_predict(method, X(~test, :), y(~test), X(test, :));
        prediction(test) = predicted(:);
    catch err
        result.note = err.message;
        return
    end
end
result.ok = true;
result.neuron_accuracy = mean(prediction == y);
for c = 1:numel(class_names)
    for p = 1:numel(class_names)
        result.counts(c, p) = sum(y == c & prediction == p);
    end
    if result.class_n(c) > 0
        result.recall(c) = result.counts(c, c) / result.class_n(c);
    end
end
present_recall = result.recall(result.class_n > 0);
result.accuracy = mean(present_recall);
result.chance = 1 / numel(present_recall);
end


function folds = stratified_folds(y, n_folds)
folds = zeros(size(y));
classes = unique(y(:))';
for c = classes
    idx = find(y == c);
    for i = 1:numel(idx)
        folds(idx(i)) = mod(i - 1, n_folds) + 1;
    end
end
end


function label = classifier_method_label(method)
switch lower(method)
    case 'lda'
        label = 'Linear discriminant';
    case 'naivebayes'
        label = 'Gaussian naive Bayes';
    case 'svm'
        label = 'Medium Gaussian SVM';
    case 'tree'
        label = 'Classification tree';
    case 'logit'
        label = 'Multinomial logit';
    otherwise
        label = method;
end
end


function available = classifier_method_available(method)
switch lower(method)
    case {'lda', 'naivebayes', 'logit'}
        available = true;
    case 'svm'
        available = exist('fitcecoc', 'file') == 2 && exist('templateSVM', 'file') == 2;
    case 'tree'
        available = exist('fitctree', 'file') == 2;
    otherwise
        available = false;
end
end


function prediction = classifier_predict(method, X_train, y_train, X_test, weighting)
%CLASSIFIER_PREDICT  One fold. Features are standardized on the training fold.

if nargin < 5 || isempty(weighting)
    weighting = 'weighted';
end
n_class = max([y_train(:); 1]);
[prediction, ~, ~] = fold_predictions(method, X_train, y_train, X_test, weighting, n_class);
end


function weights = inverse_frequency_weights(y)
%INVERSE_FREQUENCY_WEIGHTS  Equal total weight per lock type, mean weight 1.

y = y(:);
weights = ones(size(y));
classes = unique(y);
n_class = numel(classes);
n = numel(y);
if n_class < 1 || n < 1
    return
end
for c = 1:n_class
    members = y == classes(c);
    weights(members) = n / (n_class * sum(members));
end
end


function shuffled = shared_label_shuffles(y, n_perm)
%SHARED_LABEL_SHUFFLES  One label permutation list for every model.

y = y(:);
shuffled = zeros(n_perm, numel(y));
for shuffle = 1:n_perm
    shuffled(shuffle, :) = y(randperm(numel(y))).';
end
end


function [populations, loaded] = try_load_lock_model_cache(file, version, seed, n_perm, methods, class_names, feature_names, feature_table, neuron_type, populations)
%TRY_LOAD_LOCK_MODEL_CACHE  Use a saved fit only when the conditions match.

loaded = false;
if exist(file, 'file') ~= 2
    fprintf('No saved lock-type model at %s. The fit will run.\n', file)
    return
end
stored = load(file, 'lock_model_cache');
if ~isfield(stored, 'lock_model_cache')
    fprintf(['%s has no lock_model_cache variable. The fit will run.\n'], file)
    return
end
reason = lock_model_cache_mismatch(stored.lock_model_cache, version, seed, ...
    n_perm, methods, class_names, feature_names, feature_table, neuron_type, populations);
if ~isempty(reason)
    fprintf('Saved lock-type model was not used: %s The fit will run.\n', reason)
    return
end
populations = stored.lock_model_cache.populations;
loaded = true;
fprintf(['Loaded lock-type models from %s (code version %d, %d shuffles). ', ...
    'The fit was not repeated.\n'], file, version, n_perm)
end


function reason = lock_model_cache_mismatch(cache, version, seed, n_perm, methods, class_names, feature_names, feature_table, neuron_type, populations)
reason = '';
if ~isstruct(cache) || ~isfield(cache, 'version') || cache.version ~= version
    reason = 'the code version differs.';
    return
end
if ~isfield(cache, 'seed') || cache.seed ~= seed
    reason = 'the random seed differs.';
    return
end
if ~isfield(cache, 'n_permutations') || cache.n_permutations ~= n_perm
    reason = 'the number of shuffles differs.';
    return
end
if ~isfield(cache, 'methods') || ~isequal(cache.methods, methods)
    reason = 'the classifier list differs.';
    return
end
if ~isfield(cache, 'class_names') || ~isequal(cache.class_names, class_names)
    reason = 'the lock-type names differ.';
    return
end
if ~isfield(cache, 'feature_names') || ~isequal(cache.feature_names, feature_names)
    reason = 'the feature list differs.';
    return
end
if ~isfield(cache, 'populations') || numel(cache.populations) ~= numel(populations)
    reason = 'the neuron groups differ.';
    return
end
for p = 1:numel(populations)
    saved = cache.populations{p};
    if ~isstruct(saved) || ~isfield(saved, 'name') || ~strcmp(saved.name, populations{p}.name)
        reason = 'a neuron group name differs.';
        return
    end
    [X, y] = lock_classifier_data(feature_table, neuron_type, feature_names, populations{p}.rows);
    if ~isfield(saved, 'X') || ~isfield(saved, 'y') || ~isequal(saved.X, X) || ~isequal(saved.y, y)
        reason = 'the neurons or their feature values differ.';
        return
    end
    if ~isfield(saved, 'grid') || ~lock_model_grid_complete(saved.grid, n_perm)
        reason = 'the saved fit is incomplete.';
        return
    end
end
end


function complete = lock_model_grid_complete(grid, n_perm)
complete = iscell(grid) && isequal(size(grid), [3, 3]);
if ~complete
    return
end
for i = 1:numel(grid)
    item = grid{i};
    if ~isstruct(item) || ~isfield(item, 'ok')
        complete = false;
        return
    end
    if item.ok && (~isfield(item, 'n_perm') || item.n_perm ~= n_perm)
        complete = false;
        return
    end
end
end


function write_lock_model_cache(file, version, seed, n_perm, methods, class_names, feature_names, populations)
lock_model_cache.version = version;
lock_model_cache.seed = seed;
lock_model_cache.n_permutations = n_perm;
lock_model_cache.methods = methods;
lock_model_cache.class_names = class_names;
lock_model_cache.feature_names = feature_names;
lock_model_cache.populations = populations;
save(file, 'lock_model_cache')
fprintf('Saved lock-type models to %s (code version %d).\n', file, version)
end


function [X, y] = staged_lock_data(feature_table, neuron_type, feature_names, rows, class_names)
%STAGED_LOCK_DATA  Features for one step of the two-stage lock classifier.
%
% The three-class codes are trough 1, peak 2, and unlocked 3. Locked versus
% unlocked keeps every classified neuron. Peak versus trough keeps only the
% peak and trough neurons.

[X3, y3] = lock_classifier_data(feature_table, neuron_type, feature_names, rows);
[X, y] = apply_stage_labels(X3, y3, class_names);
end


function [X, y] = apply_stage_labels(X, y3, class_names)
%APPLY_STAGE_LABELS  Recode the three lock types into one binary question.

y3 = y3(:);
if isequal(class_names, {'Unlocked', 'Locked'})
    y = ones(size(y3));
    y(y3 == 1 | y3 == 2) = 2;
    return
end
if isequal(class_names, {'Trough', 'Peak'})
    keep = y3 == 1 | y3 == 2;
    X = X(keep, :);
    y = y3(keep);
    return
end
error('Plot_acg_population_logit:classifier', ...
    'The two-stage classifier uses unlocked versus locked, or peak versus trough.');
end


function populations = fit_classifier_populations(populations, methods, n_perm)
%FIT_CLASSIFIER_POPULATIONS  Weighted, unweighted, and joint fits, plus shuffles.

for p = 1:numel(populations)
    class_names = populations{p}.class_names;
    X = populations{p}.X;
    y = populations{p}.y;
    fprintf('%s: %d neurons, %d features.\n', ...
        populations{p}.name, numel(y), size(X, 2))
    shuffled_labels = shared_label_shuffles(y, n_perm);
    model_grid = cell(3, numel(methods));
    for m = 1:numel(methods)
        method_label = classifier_method_label(methods{m});
        fprintf('%s, %s: real labels.\n', populations{p}.name, method_label)
        observed = classifier_weight_trio(X, y, class_names, methods{m});
        null_accuracy = nan(n_perm, 3);
        null_recall = nan(n_perm, 3, numel(class_names));
        if observed{1}.ok || observed{2}.ok
            shuffle_clock = tic;
            for shuffle = 1:n_perm
                shuffled = classifier_weight_trio(X, ...
                    shuffled_labels(shuffle, :).', class_names, methods{m});
                for row = 1:3
                    if shuffled{row}.ok
                        null_accuracy(shuffle, row) = shuffled{row}.accuracy;
                        null_recall(shuffle, row, :) = shuffled{row}.recall;
                    end
                end
                if shuffle == 1 || mod(shuffle, 25) == 0 || shuffle == n_perm
                    fprintf('%s, %s: shuffle %d of %d (%.0f s).\n', ...
                        populations{p}.name, method_label, shuffle, n_perm, toc(shuffle_clock))
                end
            end
        else
            fprintf('%s, %s: %s\n', populations{p}.name, method_label, observed{1}.note)
        end
        for row = 1:3
            recall_null = reshape(null_recall(:, row, :), n_perm, []);
            model_grid{row, m} = apply_shared_null(observed{row}, ...
                null_accuracy(:, row), recall_null);
        end
    end
    populations{p}.grid = model_grid;
    populations{p}.results = model_grid(:);
end
end


function [populations, loaded] = try_load_stage_model_cache(file, version, seed, n_perm, methods, feature_names, populations)
%TRY_LOAD_STAGE_MODEL_CACHE  Use a saved two-stage fit only when it matches.

loaded = false;
if exist(file, 'file') ~= 2
    fprintf('No saved two-stage lock model at %s. The fit will run.\n', file)
    return
end
stored = load(file, 'stage_model_cache');
if ~isfield(stored, 'stage_model_cache')
    fprintf('%s has no stage_model_cache variable. The fit will run.\n', file)
    return
end
reason = stage_model_cache_mismatch(stored.stage_model_cache, version, seed, ...
    n_perm, methods, feature_names, populations);
if ~isempty(reason)
    fprintf('Saved two-stage lock model was not used: %s The fit will run.\n', reason)
    return
end
populations = stored.stage_model_cache.populations;
loaded = true;
fprintf(['Loaded two-stage lock models from %s (code version %d, %d shuffles). ', ...
    'The fit was not repeated.\n'], file, version, n_perm)
end


function reason = stage_model_cache_mismatch(cache, version, seed, n_perm, methods, feature_names, populations)
reason = '';
if ~isstruct(cache) || ~isfield(cache, 'version') || cache.version ~= version
    reason = 'the code version differs.';
    return
end
if ~isfield(cache, 'seed') || cache.seed ~= seed
    reason = 'the random seed differs.';
    return
end
if ~isfield(cache, 'n_permutations') || cache.n_permutations ~= n_perm
    reason = 'the number of shuffles differs.';
    return
end
if ~isfield(cache, 'methods') || ~isequal(cache.methods, methods)
    reason = 'the classifier list differs.';
    return
end
if ~isfield(cache, 'feature_names') || ~isequal(cache.feature_names, feature_names)
    reason = 'the feature list differs.';
    return
end
if ~isfield(cache, 'populations') || numel(cache.populations) ~= numel(populations)
    reason = 'the neuron groups differ.';
    return
end
for p = 1:numel(populations)
    saved = cache.populations{p};
    if ~isstruct(saved) || ~isfield(saved, 'name') || ~strcmp(saved.name, populations{p}.name)
        reason = 'a neuron group name differs.';
        return
    end
    if ~isfield(saved, 'class_names') || ~isequal(saved.class_names, populations{p}.class_names)
        reason = 'a class list differs.';
        return
    end
    if ~isfield(saved, 'X') || ~isfield(saved, 'y') ...
            || ~isequal(saved.X, populations{p}.X) || ~isequal(saved.y, populations{p}.y)
        reason = 'the neurons or their feature values differ.';
        return
    end
    if ~isfield(saved, 'grid') || ~stage_model_grid_complete(saved.grid, n_perm, numel(methods))
        reason = 'the saved fit is incomplete.';
        return
    end
end
end


function complete = stage_model_grid_complete(grid, n_perm, n_methods)
complete = iscell(grid) && isequal(size(grid), [3, n_methods]);
if ~complete
    return
end
for i = 1:numel(grid)
    item = grid{i};
    if ~isstruct(item) || ~isfield(item, 'ok')
        complete = false;
        return
    end
    if item.ok && (~isfield(item, 'n_perm') || item.n_perm ~= n_perm)
        complete = false;
        return
    end
end
end


function write_stage_model_cache(file, version, seed, n_perm, methods, feature_names, populations)
stage_model_cache.version = version;
stage_model_cache.seed = seed;
stage_model_cache.n_permutations = n_perm;
stage_model_cache.methods = methods;
stage_model_cache.feature_names = feature_names;
stage_model_cache.populations = populations;
save(file, 'stage_model_cache')
fprintf('Saved two-stage lock models to %s (code version %d).\n', file, version)
end


function text = stage_classifier_report(feature_titles, feature_sources, method, n_perm, populations)
%STAGE_CLASSIFIER_REPORT  Summary for unlocked-versus-locked, then peak-versus-trough.

feature_lines = cell(1, numel(feature_titles));
for j = 1:numel(feature_titles)
    feature_lines{j} = sprintf('  %s, significant for %s.', feature_titles{j}, feature_sources{j});
end
lines = [{ ...
    'Two-stage prediction of lock type from the same high-power features as the three-class lock-type classifier.', ...
    'A feature is included when its one-way ANOVA Holm-Sidak p is below 0.05 for all classified neurons or for oscillatory neurons only.', ...
    'The selected features:'}, ...
    feature_lines, { ...
    'The first model separates unlocked neurons from locked neurons. Locked means peak or trough.', ...
    'That model uses every trough, peak, and unlocked neuron with finite values on every selected feature.', ...
    'The second model separates peak from trough.', ...
    'It is trained and tested only on peak and trough neurons. Unlocked neurons are not in that model.', ...
    'The two models are fit separately. The second model does not use the first model''s prediction.', ...
    'Naive Bayes, LDA, and the medium Gaussian SVM each have a weighted fit, an unweighted fit, and a joint decision.', ...
    'The weighted fit gives each neuron a weight equal to the inverse of its class count, scaled so the mean weight is 1.', ...
    'The unweighted fit gives every neuron the same weight.', ...
    'The joint decision mixes the two class probabilities. Each probability is scaled by that model''s mean class accuracy on the training fold.', ...
    'Each model is run on all classified neurons in its stage, and again on the oscillatory neurons only.', ...
    'Oscillatory neurons are cluster 1 from section 3.', ...
    'Non-classified cells are excluded.', ...
    'Accuracy is stratified cross-validation. Each class is split across the folds in stored order.', ...
    'Within each training fold the features are standardized.', ...
    'The accuracy of the whole model is the unweighted mean of the two class accuracies.', ...
    'The equal-class reference is 50%. A constant guess at one class scores that value on the mean accuracy.', ...
    sprintf('Figure columns, left to right: %s.', method), ...
    'Figure rows, top to bottom: weighted, unweighted, joint decision.', ...
    'svm is a Gaussian-kernel SVM with medium scale sqrt(number of features) and box constraint 1.', ...
    'naivebayes is Gaussian naive Bayes. lda is a linear discriminant.', ...
    sprintf('The permutation test draws %d shuffled label lists once per model and population.', n_perm), ...
    'The features stay fixed. The random stream is reset to 42 before the two-stage fit.', ...
    'A finished fit is saved as lock_stage_model_cache_nonosc_description.mat in the description estimate folder.', ...
    'The same code version, features, neurons, labels, and permutation count load that file instead of fitting again.', ...
    'p = (1 + number of shuffled accuracies at or above the real accuracy) / (1 + number of shuffles).', ...
    'A bar is filled when that permutation p is below 0.05. Otherwise only the border is drawn.'}];
for p = 1:numel(populations)
    lines{end + 1} = populations{p}.name; %#ok<AGROW>
    results = populations{p}.results;
    shared = [];
    for m = 1:numel(results)
        if results{m}.ok
            shared = results{m};
            break
        end
    end
    if ~isempty(shared)
        lines{end + 1} = sprintf('  Neurons: %d. Folds: %d.', shared.n, shared.n_folds); %#ok<AGROW>
        count_bits = cell(1, numel(shared.class_names));
        for c = 1:numel(shared.class_names)
            count_bits{c} = sprintf('%s %d', shared.class_names{c}, shared.class_n(c));
        end
        lines{end + 1} = ['  Class counts: ', strjoin(count_bits, ', ')]; %#ok<AGROW>
        lines{end + 1} = sprintf('  Equal-class reference: %.1f%%.', 100 * shared.chance); %#ok<AGROW>
    end
    for m = 1:numel(results)
        result = results{m};
        lines{end + 1} = ['  ', result.method_label]; %#ok<AGROW>
        if ~result.ok
            lines{end + 1} = ['    ', result.note]; %#ok<AGROW>
            continue
        end
        lines{end + 1} = sprintf('    Mean of the class accuracies: %.1f%%.', 100 * result.accuracy); %#ok<AGROW>
        lines{end + 1} = sprintf('    Neuron-weighted accuracy: %.1f%%.', 100 * result.neuron_accuracy); %#ok<AGROW>
        if result.n_perm < 1 || ~isfinite(result.perm_p)
            lines{end + 1} = ['    ', result.perm_note]; %#ok<AGROW>
        else
            lines{end + 1} = sprintf('    Permutation shuffles: %d.', result.n_perm); %#ok<AGROW>
            lines{end + 1} = sprintf('    Whole model null mean: %.1f%%.', 100 * result.null_mean); %#ok<AGROW>
            lines{end + 1} = sprintf('    Whole model null 95th percentile: %.1f%%.', 100 * result.null_p95); %#ok<AGROW>
            lines{end + 1} = sprintf('    Whole model permutation p, on the mean of the class accuracies: %.4g.', result.perm_p); %#ok<AGROW>
        end
        for c = 1:numel(result.class_names)
            lines{end + 1} = sprintf('    %-16s accuracy %s   null mean %s   null 95th %s   permutation p %s', ...
                result.class_names{c}, ...
                stat_num(100 * result.recall(c), '%.1f%%'), ...
                stat_num(100 * result.class_null_mean(c), '%.1f%%'), ...
                stat_num(100 * result.class_null_p95(c), '%.1f%%'), ...
                stat_num(result.class_perm_p(c), '%.4g')); %#ok<AGROW>
        end
        lines{end + 1} = '    Confusion counts, rows true and columns predicted:'; %#ok<AGROW>
        lines{end + 1} = labeled_number_matrix('True', result.class_names, ...
            result.class_names, result.counts, '%.0f'); %#ok<AGROW>
    end
end
text = strjoin(lines, newline);
end


function report_lock_model_population(population, class_names)
grid = population.grid;
for row = 1:size(grid, 1)
    for col = 1:size(grid, 2)
        result = grid{row, col};
        if result.ok
            fprintf(['%s, %s mean lock-type accuracy: %.1f%%. ', ...
                'Equal-type reference: %.1f%%. Neuron-weighted accuracy: %.1f%%. ', ...
                'Permutation p = %.3g.\n'], ...
                population.name, result.method_label, ...
                100 * result.accuracy, 100 * result.chance, ...
                100 * result.neuron_accuracy, result.perm_p)
            for c = 1:numel(class_names)
                fprintf('  %s accuracy: %.1f%%. Permutation p = %.3g.\n', ...
                    class_names{c}, 100 * result.recall(c), result.class_perm_p(c))
            end
        else
            fprintf('%s, %s: %s\n', population.name, result.method_label, result.note)
        end
    end
end
end


function results = classifier_weight_trio(X, y, class_names, method)
%CLASSIFIER_WEIGHT_TRIO  Weighted, unweighted, and joint decisions for one method.
%
% The joint decision mixes the two class probabilities. Each probability
% is scaled by that model's mean lock-type accuracy on the training fold.
% The test neuron's lock type is not an input.

row_names = {'Weighted', 'Unweighted', 'Joint decision'};
results = cell(3, 1);
for row = 1:3
    results{row} = empty_classifier_result(class_names, method, row_names{row});
end
if ~classifier_method_available(method)
    for row = 1:3
        results{row}.note = 'This option needs the Statistics and Machine Learning Toolbox.';
    end
    return
end
y = y(:);
n = numel(y);
n_class = numel(class_names);
if isempty(y) || size(X, 2) < 1
    for row = 1:3
        results{row}.note = 'No neuron had a lock type and finite values on every selected feature.';
    end
    return
end
for row = 1:3
    results{row}.n = n;
    for c = 1:n_class
        results{row}.class_n(c) = sum(y == c);
    end
end
present = find(results{1}.class_n > 0);
if numel(present) < 2
    for row = 1:3
        results{row}.note = 'Fewer than two lock types had neurons with every selected feature.';
    end
    return
end
n_folds = min(10, min(results{1}.class_n(present)));
if n_folds < 2
    for row = 1:3
        results{row}.note = 'A lock type has fewer than two neurons, so cross-validation was not run.';
    end
    return
end
folds = stratified_folds(y, n_folds);
prediction = nan(n, 3);
for fold = 1:n_folds
    test = folds == fold;
    train = ~test;
    try
        [pred_w, post_w, train_w] = fold_predictions(method, X(train, :), y(train), ...
            X(test, :), 'weighted', n_class);
        [pred_u, post_u, train_u] = fold_predictions(method, X(train, :), y(train), ...
            X(test, :), 'unweighted', n_class);
        acc_w = mean_lock_accuracy(y(train), train_w, n_class);
        acc_u = mean_lock_accuracy(y(train), train_u, n_class);
        prediction(test, 1) = pred_w;
        prediction(test, 2) = pred_u;
        prediction(test, 3) = mix_class_posteriors(post_w, post_u, acc_w, acc_u);
    catch err
        for row = 1:3
            results{row}.note = err.message;
        end
        return
    end
end
for row = 1:3
    results{row} = scored_prediction_result(results{row}, prediction(:, row), y, n_folds);
end
end


function prediction = mix_class_posteriors(post_w, post_u, acc_w, acc_u)
%MIX_CLASS_POSTERIORS  Scale each model's probabilities by its training accuracy.

if ~isfinite(acc_w) || acc_w < 0
    acc_w = 0;
end
if ~isfinite(acc_u) || acc_u < 0
    acc_u = 0;
end
if acc_w + acc_u <= 0
    acc_w = 1;
    acc_u = 1;
end
mixed = acc_w * post_w + acc_u * post_u;
[~, prediction] = max(mixed, [], 2);
prediction = prediction(:);
end


function accuracy = mean_lock_accuracy(y, prediction, n_class)
recalls = zeros(1, 0);
for c = 1:n_class
    members = y(:) == c;
    if any(members)
        recalls(end + 1) = mean(prediction(members) == c); %#ok<AGROW>
    end
end
if isempty(recalls)
    accuracy = nan;
    return
end
accuracy = mean(recalls);
end


function result = empty_classifier_result(class_names, method, row_name)
result.ok = false;
result.note = '';
result.method = method;
result.method_label = [row_name, ' ', classifier_method_label(method)];
result.accuracy = nan;
result.neuron_accuracy = nan;
result.chance = nan;
result.n_folds = 0;
result.n = 0;
result.class_names = class_names;
result.counts = zeros(numel(class_names));
result.recall = nan(1, numel(class_names));
result.class_n = zeros(1, numel(class_names));
result.n_perm = 0;
result.null_mean = nan;
result.null_p95 = nan;
result.perm_p = nan;
result.null_accuracy = zeros(0, 1);
result.null_recall = zeros(0, numel(class_names));
result.class_null_mean = nan(1, numel(class_names));
result.class_null_p95 = nan(1, numel(class_names));
result.class_perm_p = nan(1, numel(class_names));
result.perm_note = '';
end


function result = scored_prediction_result(result, prediction, y, n_folds)
prediction = prediction(:);
y = y(:);
if numel(prediction) ~= numel(y) || any(~isfinite(prediction))
    result.note = 'The classifier did not return a class for every neuron.';
    return
end
n_class = numel(result.class_names);
result.ok = true;
result.n_folds = n_folds;
result.neuron_accuracy = mean(prediction == y);
for c = 1:n_class
    for p = 1:n_class
        result.counts(c, p) = sum(y == c & prediction == p);
    end
    if result.class_n(c) > 0
        result.recall(c) = result.counts(c, c) / result.class_n(c);
    end
end
present_recall = result.recall(result.class_n > 0);
result.accuracy = mean(present_recall);
result.chance = 1 / numel(present_recall);
end


function result = apply_shared_null(result, null_accuracy, null_recall)
%APPLY_SHARED_NULL  Permutation p from one shared list of shuffled labels.

result.n_perm = 0;
result.null_mean = nan;
result.null_p95 = nan;
result.perm_p = nan;
result.null_accuracy = zeros(0, 1);
n_class = numel(result.class_names);
result.null_recall = zeros(0, n_class);
result.class_null_mean = nan(1, n_class);
result.class_null_p95 = nan(1, n_class);
result.class_perm_p = nan(1, n_class);
result.perm_note = '';
if ~result.ok
    result.perm_note = 'The permutation test was skipped because the classifier did not run.';
    return
end
kept = isfinite(null_accuracy);
null_accuracy = null_accuracy(kept);
null_recall = null_recall(kept, :);
result.n_perm = numel(null_accuracy);
result.null_accuracy = null_accuracy;
result.null_recall = null_recall;
if isempty(null_accuracy)
    result.perm_note = 'Every label shuffle failed, so the permutation p was not computed.';
    return
end
result.null_mean = mean(null_accuracy);
result.null_p95 = upper_percentile(null_accuracy, 0.95);
result.perm_p = permutation_p(null_accuracy, result.accuracy);
for c = 1:n_class
    samples = null_recall(isfinite(null_recall(:, c)), c);
    if isempty(samples) || ~isfinite(result.recall(c))
        continue
    end
    result.class_null_mean(c) = mean(samples);
    result.class_null_p95(c) = upper_percentile(samples, 0.95);
    result.class_perm_p(c) = permutation_p(samples, result.recall(c));
end
end


function [test_pred, test_post, train_pred] = fold_predictions(method, X_train, y_train, X_test, weighting, n_class)
%FOLD_PREDICTIONS  Fit one model and score the test rows and the training rows.

[X_train, X_test] = standardize_fold(X_train, X_test);
y_train = y_train(:);
if strcmpi(weighting, 'unweighted')
    weights = ones(numel(y_train), 1);
else
    weights = inverse_frequency_weights(y_train);
end
switch lower(method)
    case 'lda'
        [test_pred, test_post, train_pred] = lda_two_sets( ...
            X_train, y_train, X_test, weights, n_class);
    case 'naivebayes'
        [test_pred, test_post, train_pred] = naive_bayes_two_sets( ...
            X_train, y_train, X_test, weights, n_class);
    case 'svm'
        [test_pred, test_post, train_pred] = svm_two_sets( ...
            X_train, y_train, X_test, weights, n_class);
    otherwise
        error('Plot_acg_population_logit:classifier', ...
            'The joint comparison runs svm, naivebayes, and lda.');
end
end


function [X_train, X_test] = standardize_fold(X_train, X_test)
center = mean(X_train, 1);
scale = std(X_train, 0, 1);
scale(~isfinite(scale) | scale < eps(max(abs(center) + 1))) = 1;
X_train = (X_train - center) ./ scale;
X_test = (X_test - center) ./ scale;
end


function [test_pred, test_post, train_pred] = lda_two_sets(X_train, y_train, X_test, weights, n_class)
%LDA_TWO_SETS  One linear discriminant, scored on the test and training rows.

if exist('fitcdiscr', 'file') == 2
    weighted = max(weights) - min(weights) > 1e-10;
    try
        if weighted
            model = fitcdiscr(X_train, y_train, 'DiscrimType', 'linear', 'Weights', weights);
        else
            model = fitcdiscr(X_train, y_train, 'DiscrimType', 'linear');
        end
    catch
        if weighted
            model = fitcdiscr(X_train, y_train, 'DiscrimType', 'pseudoLinear', 'Prior', 'uniform');
        else
            model = fitcdiscr(X_train, y_train, 'DiscrimType', 'pseudoLinear');
        end
    end
    [test_pred, test_post] = posterior_from_model(model, X_test, n_class);
    [train_pred, ~] = posterior_from_model(model, X_train, n_class);
    return
end
[test_pred, test_post, train_pred] = lda_hand_rolled(X_train, y_train, X_test, weights, n_class);
end


function [test_pred, test_post, train_pred] = lda_hand_rolled(X_train, y_train, X_test, weights, n_class)
classes = unique(y_train(:))';
n_present = numel(classes);
n_feature = size(X_train, 2);
means = zeros(n_present, n_feature);
priors = zeros(n_present, 1);
covariance = zeros(n_feature, n_feature);
for c = 1:n_present
    rows = y_train == classes(c);
    priors(c) = sum(weights(rows)) / sum(weights);
    means(c, :) = mean(X_train(rows, :), 1);
    centered = X_train(rows, :) - means(c, :);
    class_df = max(sum(rows) - 1, 1);
    covariance = covariance + (centered' * centered) / class_df;
end
covariance = covariance / n_present;
ridge = 1e-6 * trace(covariance) / n_feature;
if ~isfinite(ridge) || ridge <= 0
    ridge = 1e-6;
end
covariance = covariance + ridge * eye(n_feature);
weighted_means = covariance \ means';
quadratic = 0.5 * sum(means' .* weighted_means, 1);
[test_pred, test_post] = prediction_from_scores( ...
    X_test * weighted_means - quadratic + log(max(priors, realmin)).', classes, n_class);
[train_pred, ~] = prediction_from_scores( ...
    X_train * weighted_means - quadratic + log(max(priors, realmin)).', classes, n_class);
end


function [test_pred, test_post, train_pred] = naive_bayes_two_sets(X_train, y_train, X_test, weights, n_class)
%NAIVE_BAYES_TWO_SETS  One Gaussian naive Bayes, scored on both row sets.

if exist('fitcnb', 'file') == 2
    weighted = max(weights) - min(weights) > 1e-10;
    try
        if weighted
            model = fitcnb(X_train, y_train, 'DistributionNames', 'normal', 'Weights', weights);
        else
            model = fitcnb(X_train, y_train, 'DistributionNames', 'normal');
        end
    catch
        if weighted
            model = fitcnb(X_train, y_train, 'DistributionNames', 'normal', 'Prior', 'uniform');
        else
            model = fitcnb(X_train, y_train, 'DistributionNames', 'normal');
        end
    end
    [test_pred, test_post] = posterior_from_model(model, X_test, n_class);
    [train_pred, ~] = posterior_from_model(model, X_train, n_class);
    return
end
classes = unique(y_train(:))';
n_present = numel(classes);
log_test = zeros(size(X_test, 1), n_present);
log_train = zeros(size(X_train, 1), n_present);
for c = 1:n_present
    rows = y_train == classes(c);
    mu = mean(X_train(rows, :), 1);
    sigma = var(X_train(rows, :), 0, 1);
    sigma(~isfinite(sigma) | sigma < 1e-6) = 1e-6;
    prior = sum(weights(rows)) / sum(weights);
    log_test(:, c) = log(max(prior, realmin)) ...
        - 0.5 * sum(((X_test - mu) ./ sqrt(sigma)) .^ 2, 2) ...
        - 0.5 * sum(log(2 * pi * sigma));
    log_train(:, c) = log(max(prior, realmin)) ...
        - 0.5 * sum(((X_train - mu) ./ sqrt(sigma)) .^ 2, 2) ...
        - 0.5 * sum(log(2 * pi * sigma));
end
[test_pred, test_post] = prediction_from_scores(log_test, classes, n_class);
[train_pred, ~] = prediction_from_scores(log_train, classes, n_class);
end


function [prediction, posterior] = naive_bayes_predict(X_train, y_train, X_test, weights, n_class)
%NAIVE_BAYES_PREDICT  Gaussian naive Bayes for one score matrix.

if nargin < 5 || isempty(n_class)
    n_class = max(y_train(:));
end
[prediction, posterior, ~] = naive_bayes_two_sets(X_train, y_train, X_test, weights, n_class);
end


function [test_pred, test_post, train_pred] = svm_two_sets(X_train, y_train, X_test, weights, n_class)
%SVM_TWO_SETS  One medium Gaussian SVM, scored on the test and training rows.

kernel_scale = sqrt(size(X_train, 2));
template = templateSVM('KernelFunction', 'gaussian', ...
    'KernelScale', kernel_scale, 'BoxConstraint', 1, 'Standardize', false);
model = fitcecoc(X_train, y_train, 'Learners', template, 'Weights', weights);
[test_pred, test_post] = svm_posterior(model, X_test, n_class);
[train_pred, ~] = svm_posterior(model, X_train, n_class);
end


function [prediction, posterior] = svm_posterior(model, X, n_class)
[prediction, neg_loss] = predict(model, X);
prediction = prediction(:);
posterior = align_posterior(softmax_rows(neg_loss), model.ClassNames(:), n_class);
end


function [prediction, posterior] = posterior_from_model(model, X, n_class)
[prediction, posterior] = predict(model, X);
prediction = prediction(:);
posterior = align_posterior(posterior, model.ClassNames(:), n_class);
end


function [prediction, posterior] = prediction_from_scores(scores, classes, n_class)
posterior = align_posterior(softmax_rows(scores), classes(:), n_class);
[~, prediction] = max(posterior, [], 2);
prediction = prediction(:);
end


function probability = softmax_rows(scores)
scores(~isfinite(scores)) = -inf;
scores = scores - max(scores, [], 2);
probability = exp(scores);
row_sum = sum(probability, 2);
row_sum(row_sum <= 0) = 1;
probability = probability ./ row_sum;
end


function aligned = align_posterior(posterior, classes, n_class)
aligned = zeros(size(posterior, 1), n_class);
classes = classes(:);
for c = 1:numel(classes)
    class_id = classes(c);
    if class_id >= 1 && class_id <= n_class
        aligned(:, class_id) = posterior(:, c);
    end
end
row_sum = sum(aligned, 2);
keep = row_sum > 0;
aligned(keep, :) = aligned(keep, :) ./ row_sum(keep);
end


function prediction = logit_predict(X_train, y_train, X_test, weights)
%LOGIT_PREDICT  Multinomial logistic regression.

if exist('mnrfit', 'file') == 2 && exist('mnrval', 'file') == 2 ...
        && max(weights) - min(weights) < 1e-10
    coefficients = mnrfit(X_train, y_train);
    probability = mnrval(coefficients, X_test);
    [~, pick] = max(probability, [], 2);
    classes = unique(y_train(:));
    prediction = classes(pick);
    prediction = prediction(:);
    return
end
prediction = logit_irls_predict(X_train, y_train, X_test, weights);
end


function prediction = logit_irls_predict(X_train, y_train, X_test, weights)
classes = unique(y_train(:));
n_class = numel(classes);
y_index = zeros(size(y_train));
for c = 1:n_class
    y_index(y_train == classes(c)) = c;
end
observation_weight = weights(:);
Z = [ones(size(X_train, 1), 1), X_train];
q = size(Z, 2);
n_coef = n_class - 1;
beta = zeros(q, n_coef);
penalty = 1e-4;
for iter = 1:40 %#ok<NASGU>
    eta = [Z * beta, zeros(size(X_train, 1), 1)];
    eta = eta - max(eta, [], 2);
    probability = exp(eta);
    probability = probability ./ sum(probability, 2);
    gradient = zeros(q * n_coef, 1);
    information = zeros(q * n_coef);
    for k = 1:n_coef
        gradient((k - 1) * q + (1:q)) = Z' * (observation_weight .* ...
            (double(y_index == k) - probability(:, k))) - penalty * beta(:, k);
        for m = 1:n_coef
            if k == m
                weight = probability(:, k) .* (1 - probability(:, k));
            else
                weight = -probability(:, k) .* probability(:, m);
            end
            information((k - 1) * q + (1:q), (m - 1) * q + (1:q)) = ...
                (Z .* (observation_weight .* weight))' * Z;
        end
    end
    information = information + penalty * eye(q * n_coef);
    step = information \ gradient;
    if ~all(isfinite(step))
        break
    end
    if max(abs(step)) > 5
        step = 5 * step / max(abs(step));
    end
    beta = beta + reshape(step, q, n_coef);
    if max(abs(step)) < 1e-8
        break
    end
end
eta = [([ones(size(X_test, 1), 1), X_test]) * beta, zeros(size(X_test, 1), 1)];
eta = eta - max(eta, [], 2);
probability = exp(eta);
probability = probability ./ sum(probability, 2);
[~, pick] = max(probability, [], 2);
prediction = classes(pick);
prediction = prediction(:);
end


function draw_paired_power_features(feature_table, feature_table_low, rows, ...
    comparison_names, comparison_titles, folder, population_name, caption, summary_title)
%DRAW_PAIRED_POWER_FEATURES  High versus low features for one neuron set.

rows = rows(:);
rows = rows(rows >= 1 & rows <= size(feature_table, 1));
high_names = feature_table.Properties.VariableNames;
low_names = feature_table_low.Properties.VariableNames;
high_compare = zeros(numel(rows), 0);
low_compare = zeros(numel(rows), 0);
compare_titles = {};
compare_group = {};
for j = 1:numel(comparison_names)
    this_name = comparison_names{j};
    if ~ismember(this_name, high_names) || ~ismember(this_name, low_names)
        continue
    end
    high_column = feature_table{rows, this_name};
    low_column = feature_table_low{rows, this_name};
    if ~isnumeric(high_column) || ~isnumeric(low_column)
        continue
    end
    high_compare(:, end + 1) = high_column; %#ok<AGROW>
    low_compare(:, end + 1) = low_column; %#ok<AGROW>
    compare_titles{end + 1} = comparison_titles{j}; %#ok<AGROW>
    compare_group{end + 1} = component_group_name(this_name); %#ok<AGROW>
end
if all(ismember({'Peak1', 'Peak2'}, high_names)) && all(ismember({'Peak1', 'Peak2'}, low_names))
    high_compare(:, end + 1) = feature_table{rows, 'Peak1'} - feature_table{rows, 'Peak2'}; %#ok<AGROW>
    low_compare(:, end + 1) = feature_table_low{rows, 'Peak1'} - feature_table_low{rows, 'Peak2'}; %#ok<AGROW>
    compare_titles{end + 1} = 'Peak1 - Peak2'; %#ok<AGROW>
    compare_group{end + 1} = 'oscillatory'; %#ok<AGROW>
end
if isempty(compare_titles)
    write_summary_section(folder, summary_title, join_summary_lines( ...
        sprintf('No paired feature comparison was drawn for %s.', population_name)))
    return
end
n_compare = numel(compare_titles);
paired_stats = repmat(empty_feature_stats(), n_compare, 1);
for j = 1:n_compare
    pair = isfinite(high_compare(:, j)) & isfinite(low_compare(:, j));
    paired_stats(j) = compare_two_samples(high_compare(pair, j), low_compare(pair, j), 'paired');
    paired_stats(j).feature = compare_titles{j};
    paired_stats(j).role = '';
end
paired_stats = assign_holm_by_group(paired_stats, compare_group);
component_groups = {'oscillatory', 'non-oscillatory'};
for g = 1:numel(component_groups)
    keep = find(strcmp(compare_group, component_groups{g}));
    if isempty(keep)
        continue
    end
    open_full_figure(['High versus low power, ', population_name, ', ', component_groups{g}, ' features'])
    n_compare_cols = 5;
    tiledlayout(ceil(numel(keep) / n_compare_cols), n_compare_cols, 'TileSpacing', 'compact')
    for ii = 1:numel(keep)
        j = keep(ii);
        nexttile
        high_vals = high_compare(:, j);
        low_vals = low_compare(:, j);
        pair = isfinite(high_vals) & isfinite(low_vals);
        hold on
        if any(pair)
            y_high = high_vals(pair);
            y_low = low_vals(pair);
            point_offset = violin_point_offset(numel(y_high));
            draw_one_violin(1, y_high, [0.84 0.37 0.00])
            draw_one_violin(2, y_low, [0.00 0.45 0.70])
            plot([1 + point_offset.'; 2 + point_offset.'], [y_high.'; y_low.'], ...
                '-', 'Color', [0.62 0.62 0.62], 'LineWidth', 0.3)
            plot([1 2], [mean(y_high), mean(y_low)], '-', 'Color', [0.1 0.1 0.1], ...
                'LineWidth', 2.4, 'HandleVisibility', 'off')
            draw_violin_mean_bar(1, y_high)
            draw_violin_mean_bar(2, y_low)
            scatter(1 + point_offset, y_high, 12, [0 0 0], 'filled', ...
                'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none')
            scatter(2 + point_offset, y_low, 12, [0 0 0], 'filled', ...
                'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none')
        end
        title({compare_titles{j}, comparison_p_title(paired_stats(j).raw_p, ...
            paired_stats(j).holm_p, two_group_correction_method())}, ...
            'Interpreter', 'none')
        xlim([0.4 2.6])
        set(gca, 'XTick', [1 2], 'XTickLabel', {'High power', 'Low power'})
        grid on
        if any(pair)
            apply_comparison_ylim([y_high; y_low])
        end
    end
    sgtitle({caption, [component_groups{g}, ' features only.'], ...
        'Thin lines join one neuron. Thick bars are means and the line between them.', ...
        two_group_correction_note(), ...
        comparison_axis_note()}, 'Interpreter', 'none')
    save_script_figure(folder)
    write_summary_section(folder, [summary_title, ', ', component_groups{g}, ' features'], ...
        feature_comparison_report(paired_stats(keep), 'paired', ...
        ['Paired t-tests. The same ', population_name, ' are compared at high and low power. ', caption]))
end
draw_power_pair_summary(high_compare, low_compare, compare_titles, ...
    compare_group, paired_stats, folder, population_name, caption)
end


function draw_power_pair_summary(high_values, low_values, titles, families, stats, folder, population_name, title_line)
%DRAW_POWER_PAIR_SUMMARY  Significant high-versus-low features for one neuron set.

holm_p = nan(numel(stats), 1);
for j = 1:numel(stats)
    holm_p(j) = stats(j).holm_p;
end
panels = significant_paired_bars(high_values, low_values, titles, families, holm_p);
draw_significant_group_bars(panels, '', {'High power', 'Low power'}, ...
    ['Paired t summary high versus low power ', population_name], { ...
    title_line, ...
    two_group_correction_keep_line(), ...
    '* p < 0.05, ** p < 0.01, *** p < 0.001.'});
save_script_figure(folder)
end


function draw_membership_bars(percent, observed, total, labels, test, folder, ...
    figure_name, y_label, title_lines, use_lock_colors)
shown = percent;
shown(~isfinite(shown)) = 0;
open_full_figure(figure_name)
hold on
legend_names = cell(1, numel(labels));
for k = 1:numel(labels)
    if use_lock_colors
        color = lock_bar_color(labels{k});
    else
        color = [0.20 0.45 0.80];
    end
    bar(k, shown(k), 'FaceColor', color, 'BarWidth', 0.8)
    legend_names{k} = sprintf('%s %d/%d', labels{k}, observed(k), total(k));
    if test.tested(k) && isfinite(test.holm_p(k))
        bar_text = sprintf('%d/%d\nHolm-Sidak p = %.3g', observed(k), total(k), test.holm_p(k));
    else
        bar_text = sprintf('%d/%d', observed(k), total(k));
    end
    text(k, min(shown(k) + 4, 112), bar_text, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'Interpreter', 'none')
end
if use_lock_colors
    legend(legend_names, 'Location', 'northeast', 'Box', 'off')
end
set(gca, 'XTick', 1:numel(labels), 'XTickLabel', labels)
try
    set(gca, 'TickLabelInterpreter', 'none')
catch
end
ylabel(y_label)
ylim([0 145])
title(title_lines, 'Interpreter', 'none')
box off
save_script_figure(folder)
end


function write_enrichment_summary(folder, title, labels, observed, total, test, ...
    denominator_note, alternative_note, extra_note, none_missing_line, missing_prefix)
lines = cell(1, numel(labels));
for k = 1:numel(labels)
    if test.tested(k)
        lines{k} = sprintf('%-16s %4d/%-4d  expected %7.2f  raw p %8.3g  Holm-Sidak p %8.3g', ...
            labels{k}, observed(k), total(k), test.expected(k), test.raw_p(k), test.holm_p(k));
    else
        lines{k} = sprintf('%-16s %4d/%-4d  not tested', labels{k}, observed(k), total(k));
    end
end
missing = labels(observed == 0);
if isempty(missing)
    missing_line = none_missing_line;
else
    missing_line = [missing_prefix, strjoin(missing, ', '), '.'];
end
if isfinite(test.chi2_p)
    chi_line = sprintf('Pearson chi-square across tested groups: chi2 = %.4g, df = %.0f, p = %.4g. Smallest expected cell = %.2f.', ...
        test.chi2, test.df, test.chi2_p, test.min_expected);
else
    chi_line = 'The chi-square test was not run. Fewer than two groups had analysed neurons.';
end
if isfinite(test.min_expected) && test.min_expected < 5
    chi_caution = 'An expected cell is below 5, so the chi-square p is a rough check. Use the Fisher p-values for each group.';
else
    chi_caution = 'The chi-square p asks whether the groups share one rate.';
end
write_summary_section(folder, title, join_summary_lines( ...
    denominator_note, ...
    'Each tested group is compared with the other analysed neurons by a one-sided Fisher exact test.', ...
    ['The alternative is ', alternative_note, '.'], ...
    'The expected count is the group size times the rate of all tested neurons.', ...
    'Holm-Sidak adjusts the Fisher p-values across the tested groups.', ...
    extra_note, chi_line, chi_caution, lines, missing_line))
end


function draw_example_neuron_pages(pop_rows, percentile_high, percentile_low, ...
    lag, example_bank, neuron_session, neuron_cluster_id, neuron_area, neuron_type, ...
    osc_score, feature_table, feature_table_low, example_names, ...
    folder, n_requested, neurons_per_figure, smooth_half_s, skip_abs_lag_s, bank_note, ...
    figure_prefix, summary_title, selection_lines)
pop_rows = pop_rows(:);
n_example = numel(pop_rows);
if n_example < 1
    write_summary_section(folder, summary_title, join_summary_lines( ...
        sprintf('n_example_neurons = %d. Drawn: 0.', n_requested), ...
        'No neuron outside VLPAG was available.', selection_lines))
    return
end
example_lines = cell(n_example, 1);
lag_limits = example_lag_limits(lag);
n_example_figures = ceil(n_example / neurons_per_figure);
n_example_cols = neurons_per_figure;
high_color = [0.75 0.22 0.18];
low_color = [0.15 0.35 0.70];
for page = 1:n_example_figures
    i0 = (page - 1) * neurons_per_figure + 1;
    i1 = min(page * neurons_per_figure, n_example);
    open_full_figure(sprintf('%s %d', figure_prefix, page))
    for k = 1:(i1 - i0 + 1)
        i = i0 + k - 1;
        pop_row = pop_rows(i);
        this_area = area_display_name(neuron_area{pop_row});
        lock_label = display_lock_label(neuron_type{pop_row});
        [acg_lag, acg_high, acg_low, found_high, found_low] = example_stratum_curves( ...
            example_bank, neuron_session{pop_row}, neuron_cluster_id(pop_row));
        acg_high = smooth_example_acg(acg_lag, acg_high, smooth_half_s, skip_abs_lag_s);
        acg_low = smooth_example_acg(acg_lag, acg_low, smooth_half_s, skip_abs_lag_s);
        pct_high = percentile_high(pop_row, :);
        pct_low = percentile_low(pop_row, :);
        shared_ylim = example_acg_ylim(acg_lag, [acg_high(:), acg_low(:)], lag_limits);
        subplot(2, n_example_cols, k)
        hold on
        if found_high
            plot(acg_lag, acg_high, 'Color', high_color, 'LineWidth', 1.4)
        end
        if found_low
            plot(acg_lag, acg_low, 'Color', low_color, 'LineWidth', 1.4)
        end
        if found_high || found_low
            xlim(lag_limits)
            ylim(shared_ylim)
            if k == 1
                legend_names = {};
                if found_high
                    legend_names{end + 1} = 'High 25% power'; %#ok<AGROW>
                end
                if found_low
                    legend_names{end + 1} = 'Low 25% power'; %#ok<AGROW>
                end
                legend(legend_names, 'Location', 'northeast', 'Box', 'off')
            end
        else
            text(0.5, 0.5, 'ACG not in summary', 'HorizontalAlignment', 'center')
            axis([0 1 0 1])
        end
        ylabel('Sum-to-1')
        title({sprintf('%s, %s', this_area, lock_label), ...
            sprintf('%s id %g', neuron_session{pop_row}, neuron_cluster_id(pop_row))}, ...
            'Interpreter', 'none')
        box off
        subplot(2, n_example_cols, n_example_cols + k)
        hold on
        plot(lag, pct_high, 'Color', high_color, 'LineWidth', 1.4)
        plot(lag, pct_low, 'Color', low_color, 'LineWidth', 1.4)
        xlim(lag_limits)
        ylim([0 100])
        xlabel('Lag (s)')
        ylabel('Percentile')
        box off
        example_lines{i} = example_neuron_summary(i, neuron_session{pop_row}, ...
            neuron_cluster_id(pop_row), this_area, lock_label, osc_score(pop_row), ...
            found_high, found_low, feature_table, feature_table_low, pop_row, example_names);
    end
    sgtitle({sprintf('Neurons %d-%d of %d. VLPAG is left out.', i0, i1, n_example), ...
        'Each column is one neuron. Top: high-power and low-power autocorrelograms.', ...
        'Bottom: high-power and low-power shuffle percentiles.', ...
        sprintf('Autocorrelogram Gaussian sigma = %g ms. Lags within %g ms of zero stay raw', ...
            1000 * smooth_half_s / 4, 1000 * skip_abs_lag_s)}, 'Interpreter', 'none')
    save_script_figure(folder)
end
write_summary_section(folder, summary_title, join_summary_lines( ...
    sprintf('n_example_neurons = %d. Drawn: %d. Neurons per figure: %d.', ...
        n_requested, n_example, neurons_per_figure), ...
    sprintf('Figures: %d. Each neuron is one column with two rows.', n_example_figures), ...
    'Top row: high-power and low-power autocorrelograms on one axes.', ...
    'Bottom row: high-power and low-power sum-to-1 shuffle percentiles on one axes.', ...
    sprintf('Example autocorrelograms use the percentile Gaussian, smooth_half = %g s, sigma = %g ms. Lags within %g s of zero stay raw', ...
        smooth_half_s, 1000 * smooth_half_s / 4, skip_abs_lag_s), ...
    selection_lines, bank_note, ...
    'Features are the high-power and low-power values for that neuron.', ...
    example_lines))
end


function draw_lock_classifier_percent(grid, folder, method, figure_name, population_name)
open_full_figure(figure_name)
[n_rows, n_cols] = size(grid);
for row = 1:n_rows
    for col = 1:n_cols
        subplot(n_rows, n_cols, (row - 1) * n_cols + col)
        result = grid{row, col};
        if ~result.ok
            axis off
            title(result.method_label, 'Interpreter', 'none')
            if ~isempty(result.note)
                text(0.5, 0.5, result.note, 'HorizontalAlignment', 'center', ...
                    'Interpreter', 'none')
            end
            continue
        end
        row_n = sum(result.counts, 2);
        percent = nan(size(result.counts));
        for r = 1:size(result.counts, 1)
            if row_n(r) > 0
                percent(r, :) = 100 * result.counts(r, :) / row_n(r);
            end
        end
        shown = percent;
        shown(~isfinite(shown)) = 0;
        imagesc(shown)
        set(gca, 'XTick', 1:numel(result.class_names), 'XTickLabel', result.class_names, ...
            'YTick', 1:numel(result.class_names), 'YTickLabel', result.class_names)
        try
            set(gca, 'TickLabelInterpreter', 'none')
        catch
        end
        colormap(gca, [linspace(0.97, 0.20, 64)', linspace(0.97, 0.45, 64)', linspace(0.97, 0.75, 64)'])
        clim([0 100])
        for r = 1:size(percent, 1)
            for c = 1:size(percent, 2)
                if isfinite(percent(r, c))
                    label = sprintf('%.0f%%', percent(r, c));
                else
                    label = '';
                end
                text(c, r, label, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle')
            end
        end
        xlabel('Predicted lock type')
        ylabel('True lock type')
        title({result.method_label, sprintf('Mean type accuracy %.1f%%', 100 * result.accuracy)}, ...
            'Interpreter', 'none')
        box off
    end
end
sgtitle({sprintf('%s. Columns: %s.', population_name, method), ...
    'Rows are weighted, unweighted, and the joint decision.', ...
    'Each value is a percent of its row. A row is one true lock type and sums to 100%.', ...
    'Columns are predicted lock type and are not normalized.'}, 'Interpreter', 'none')
save_script_figure(folder)
end


function draw_lock_classifier(grid, folder, method, figure_name, population_name)
open_full_figure(figure_name)
[n_rows, n_cols] = size(grid);
chance = nan;
for row = 1:n_rows
    for col = 1:n_cols
        subplot(n_rows, n_cols, (row - 1) * n_cols + col)
        result = grid{row, col};
        if ~result.ok
            axis off
            title(result.method_label, 'Interpreter', 'none')
            if ~isempty(result.note)
                text(0.5, 0.5, result.note, 'HorizontalAlignment', 'center', ...
                    'Interpreter', 'none')
            end
            continue
        end
        imagesc(result.counts)
        set(gca, 'XTick', 1:numel(result.class_names), 'XTickLabel', result.class_names, ...
            'YTick', 1:numel(result.class_names), 'YTickLabel', result.class_names)
        try
            set(gca, 'TickLabelInterpreter', 'none')
        catch
        end
        colormap(gca, [linspace(0.97, 0.20, 64)', linspace(0.97, 0.45, 64)', linspace(0.97, 0.75, 64)'])
        for r = 1:size(result.counts, 1)
            for c = 1:size(result.counts, 2)
                text(c, r, sprintf('%d', result.counts(r, c)), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle')
            end
        end
        xlabel('Predicted lock type')
        ylabel('True lock type')
        title({result.method_label, sprintf('Mean type accuracy %.1f%%', 100 * result.accuracy)}, ...
            'Interpreter', 'none')
        box off
        if ~isfinite(chance)
            chance = result.chance;
        end
    end
end
if isfinite(chance)
    chance_line = sprintf('Equal-type reference %.1f%%. Rows are the true lock type.', ...
        100 * chance);
else
    chance_line = 'Rows are the true lock type.';
end
sgtitle({sprintf('%s. Columns: %s.', population_name, method), ...
    'Rows are weighted, unweighted, and the joint decision.', chance_line}, ...
    'Interpreter', 'none')
save_script_figure(folder)
end


function text = lock_classifier_report(feature_titles, feature_sources, method, n_perm, populations)
feature_lines = cell(1, numel(feature_titles));
for j = 1:numel(feature_titles)
    feature_lines{j} = sprintf('  %s, significant for %s.', feature_titles{j}, feature_sources{j});
end
lines = [{ ...
    'Classifier of lock type from the high-power features that differ by lock type.', ...
    'A feature is included when its one-way ANOVA Holm-Sidak p is below 0.05 for all classified neurons or for oscillatory neurons only.', ...
    'Holm-Sidak is computed separately for oscillatory features and for non-oscillatory features, and separately for all classified neurons and for oscillatory neurons.', ...
    'The selected features:'}, ...
    feature_lines, { ...
    'Naive Bayes, LDA, and the medium Gaussian SVM each have a weighted fit, an unweighted fit, and a joint decision.', ...
    'The weighted fit gives each neuron a weight equal to the inverse of its lock-type count, scaled so the mean weight is 1.', ...
    'The unweighted fit gives every neuron the same weight.', ...
    'The joint decision mixes the two class probabilities. Each probability is scaled by that model''s mean lock-type accuracy on the training fold.', ...
    'The mix uses the ACG features only. The lock type of the neuron being classified is not an input.', ...
    'Each classifier is run on every trough, peak, and unlocked neuron, and again on the oscillatory neurons only.', ...
    'Oscillatory neurons are cluster 1 from section 3.', ...
    'Non-classified cells are excluded.', ...
    'A neuron is used only when every selected feature is finite.', ...
    'Accuracy is stratified cross-validation. Each class is split across the folds in stored order.', ...
    'Within each training fold the features are standardized.', ...
    'The accuracy of the whole model is the unweighted mean of the lock-type accuracies.', ...
    'Neuron-weighted accuracy counts every neuron once and is listed beside that mean.', ...
    'The equal-type reference is one divided by the number of lock types. A constant guess at one type scores that value on the mean accuracy.', ...
    sprintf('Figure columns, left to right: %s.', method), ...
    'Figure rows, top to bottom: weighted, unweighted, joint decision.', ...
    'A second figure shows the same matrices as percentages of the true lock type. Each row sums to 100%. Columns are not normalized.', ...
    'svm is a Gaussian-kernel SVM with medium scale sqrt(number of features) and box constraint 1.', ...
    'Three SVM classes are compared one against one. Its class probabilities are a softmax of the SVM scores.', ...
    'naivebayes is Gaussian naive Bayes. lda is a linear discriminant.', ...
    sprintf('The permutation test draws %d shuffled label lists once per population.', n_perm), ...
    'During the fit the command window reports each model and every 25th shuffle.', ...
    'A finished fit is saved as lock_type_model_cache_nonosc_description.mat in the description estimate folder.', ...
    'The same code version, features, neurons, labels, and permutation count load that file instead of fitting again.', ...
    'Every model in that population is tested on those same lists.', ...
    'The features stay fixed. The random stream is reset to 42 before the first population.', ...
    'The same shuffles give the p-value of each model and of each lock type.', ...
    'A lock-type accuracy is the fraction of neurons of that type that were classified as that type.', ...
    'p = (1 + number of shuffled accuracies at or above the real accuracy) / (1 + number of shuffles).', ...
    'A bar is filled when that permutation p is below 0.05. Otherwise only the border is drawn.'}];
for p = 1:numel(populations)
    lines{end + 1} = populations{p}.name; %#ok<AGROW>
    results = populations{p}.results;
    shared = [];
    for m = 1:numel(results)
        if results{m}.ok
            shared = results{m};
            break
        end
    end
    if ~isempty(shared)
        lines{end + 1} = sprintf('  Neurons: %d. Folds: %d.', shared.n, shared.n_folds); %#ok<AGROW>
        count_bits = cell(1, numel(shared.class_names));
        for c = 1:numel(shared.class_names)
            count_bits{c} = sprintf('%s %d', shared.class_names{c}, shared.class_n(c));
        end
        lines{end + 1} = ['  Class counts: ', strjoin(count_bits, ', ')]; %#ok<AGROW>
        lines{end + 1} = sprintf('  Equal-type reference: %.1f%%.', 100 * shared.chance); %#ok<AGROW>
    end
    for m = 1:numel(results)
        result = results{m};
        lines{end + 1} = ['  ', result.method_label]; %#ok<AGROW>
        if ~result.ok
            lines{end + 1} = ['    ', result.note]; %#ok<AGROW>
            continue
        end
        lines{end + 1} = sprintf('    Mean of the lock-type accuracies: %.1f%%.', 100 * result.accuracy); %#ok<AGROW>
        lines{end + 1} = sprintf('    Neuron-weighted accuracy: %.1f%%.', 100 * result.neuron_accuracy); %#ok<AGROW>
        if result.n_perm < 1 || ~isfinite(result.perm_p)
            lines{end + 1} = ['    ', result.perm_note]; %#ok<AGROW>
        else
            lines{end + 1} = sprintf('    Permutation shuffles: %d.', result.n_perm); %#ok<AGROW>
            lines{end + 1} = sprintf('    Whole model null mean: %.1f%%.', 100 * result.null_mean); %#ok<AGROW>
            lines{end + 1} = sprintf('    Whole model null 95th percentile: %.1f%%.', 100 * result.null_p95); %#ok<AGROW>
            lines{end + 1} = sprintf('    Whole model permutation p, on the mean of the lock-type accuracies: %.4g.', result.perm_p); %#ok<AGROW>
        end
        for c = 1:numel(result.class_names)
            lines{end + 1} = sprintf('    %-16s accuracy %s   null mean %s   null 95th %s   permutation p %s', ...
                result.class_names{c}, ...
                stat_num(100 * result.recall(c), '%.1f%%'), ...
                stat_num(100 * result.class_null_mean(c), '%.1f%%'), ...
                stat_num(100 * result.class_null_p95(c), '%.1f%%'), ...
                stat_num(result.class_perm_p(c), '%.4g')); %#ok<AGROW>
        end
        lines{end + 1} = '    Confusion counts, rows true and columns predicted:'; %#ok<AGROW>
        lines{end + 1} = labeled_number_matrix('True', result.class_names, ...
            result.class_names, result.counts, '%.0f'); %#ok<AGROW>
    end
end
text = strjoin(lines, newline);
end


function result = attach_accuracy_permutation(result, X, y, class_names, n_perm)
%ATTACH_ACCURACY_PERMUTATION  Label-shuffle null for the model and each lock type.

n_class = numel(result.class_names);
result.n_perm = 0;
result.null_mean = nan;
result.null_p95 = nan;
result.perm_p = nan;
result.null_accuracy = zeros(0, 1);
result.null_recall = zeros(0, n_class);
result.class_null_mean = nan(1, n_class);
result.class_null_p95 = nan(1, n_class);
result.class_perm_p = nan(1, n_class);
result.perm_note = '';
if ~result.ok
    result.perm_note = 'The permutation test was skipped because the classifier did not run.';
    return
end
if n_perm < 1
    result.perm_note = 'n_accuracy_permutations is below 1, so no shuffle was run.';
    return
end
null_accuracy = nan(n_perm, 1);
null_recall = nan(n_perm, n_class);
for shuffle = 1:n_perm
    shuffled = classifier_crossval(X, y(randperm(numel(y))), class_names, result.method);
    if shuffled.ok
        null_accuracy(shuffle) = shuffled.accuracy;
        null_recall(shuffle, :) = shuffled.recall(:).';
    end
end
kept = isfinite(null_accuracy);
null_accuracy = null_accuracy(kept);
null_recall = null_recall(kept, :);
result.n_perm = numel(null_accuracy);
result.null_accuracy = null_accuracy;
result.null_recall = null_recall;
if isempty(null_accuracy)
    result.perm_note = 'Every label shuffle failed, so the permutation p was not computed.';
    return
end
result.null_mean = mean(null_accuracy);
result.null_p95 = upper_percentile(null_accuracy, 0.95);
result.perm_p = permutation_p(null_accuracy, result.accuracy);
for c = 1:n_class
    samples = null_recall(isfinite(null_recall(:, c)), c);
    if isempty(samples) || ~isfinite(result.recall(c))
        continue
    end
    result.class_null_mean(c) = mean(samples);
    result.class_null_p95(c) = upper_percentile(samples, 0.95);
    result.class_perm_p(c) = permutation_p(samples, result.recall(c));
end
end


function p = permutation_p(null_values, observed)
p = (1 + sum(null_values >= observed - 1e-12)) / (1 + numel(null_values));
end


function value = upper_percentile(x, fraction)
x = sort(x(:));
if isempty(x)
    value = nan;
    return
end
index = max(1, ceil(fraction * numel(x)));
value = x(min(index, numel(x)));
end


function draw_accuracy_null(populations, folder, method)
for p = 1:numel(populations)
    open_full_figure(['Lock-type accuracy permutation, ', populations{p}.name])
    grid = populations{p}.grid;
    [n_rows, n_cols] = size(grid);
    for row = 1:n_rows
        for col = 1:n_cols
            subplot(n_rows, n_cols, (row - 1) * n_cols + col)
            result = grid{row, col};
            samples = result.null_accuracy;
            observed = result.accuracy;
            if ~result.ok || isempty(samples) || ~isfinite(observed)
                axis off
                title(result.method_label, 'Interpreter', 'none')
                if ~isempty(result.perm_note)
                    text(0.5, 0.5, result.perm_note, 'HorizontalAlignment', 'center', ...
                        'Interpreter', 'none')
                end
                continue
            end
            histogram(100 * samples, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none')
            hold on
            y_limit = ylim;
            plot(100 * [observed observed], y_limit, 'Color', [0.8 0.15 0.15], 'LineWidth', 1.6)
            xlabel('Mean of lock-type accuracies (%)')
            ylabel('Shuffles')
            title({sprintf('p = %.3g', result.perm_p), result.method_label}, ...
                'Interpreter', 'none')
            box off
        end
    end
    sgtitle({populations{p}.name, ...
        'Columns are SVM, naive Bayes, and LDA. Rows are weighted, unweighted, and the joint decision.', ...
        'All nine models use the same shuffled labels.', ...
        sprintf('Gray bars are label shuffles. The red line is the real mean accuracy. %s.', method)}, ...
        'Interpreter', 'none')
    save_script_figure(folder)
end
end


function draw_class_accuracy_bars(populations, folder)
for p = 1:numel(populations)
    open_full_figure(['Lock-type accuracy by cell type, ', populations{p}.name])
    grid = populations{p}.grid;
    [n_rows, n_cols] = size(grid);
    for row = 1:n_rows
        for col = 1:n_cols
            subplot(n_rows, n_cols, (row - 1) * n_cols + col)
            result = grid{row, col};
            if ~result.ok
                axis off
                title(result.method_label, 'Interpreter', 'none')
                if ~isempty(result.note)
                    text(0.5, 0.5, result.note, 'HorizontalAlignment', 'center', ...
                        'Interpreter', 'none')
                end
                continue
            end
            hold on
            y_top = 0;
            for c = 1:numel(result.class_names)
                if ~isfinite(result.recall(c))
                    continue
                end
                height = 100 * result.recall(c);
                color = lock_bar_color(result.class_names{c});
                significant = isfinite(result.class_perm_p(c)) && result.class_perm_p(c) < 0.05;
                if significant
                    bar(c, height, 0.72, 'FaceColor', color, 'EdgeColor', color, ...
                        'FaceAlpha', 0.9, 'LineWidth', 1.2)
                else
                    bar(c, height, 0.72, 'FaceColor', 'none', 'EdgeColor', color, ...
                        'LineWidth', 1.6)
                end
                if isfinite(result.class_perm_p(c))
                    text(c, height, sprintf('p = %.3g', result.class_perm_p(c)), ...
                        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                        'Interpreter', 'none')
                end
                y_top = max(y_top, height);
            end
            set(gca, 'XTick', 1:numel(result.class_names), 'XTickLabel', result.class_names)
            try
                set(gca, 'TickLabelInterpreter', 'none')
            catch
            end
            ylim([0, max(110, y_top + 15)])
            xlim([0.4, numel(result.class_names) + 0.6])
            ylabel('Accuracy (%)')
            title({result.method_label, sprintf('Mean p = %.3g', result.perm_p)}, ...
                'Interpreter', 'none')
            box off
        end
    end
    sgtitle({populations{p}.name, ...
        'Columns are SVM, naive Bayes, and LDA. Rows are weighted, unweighted, and the joint decision.', ...
        'Filled bars have permutation p < 0.05. Open bars do not.'}, ...
        'Interpreter', 'none')
    save_script_figure(folder)
end
end


function labels = lock_labels_for_rows(neuron_type, row_index)
labels = cell(numel(row_index), 1);
for i = 1:numel(row_index)
    row = row_index(i);
    if row >= 1 && row <= numel(neuron_type)
        labels{i} = display_lock_label(neuron_type{row});
    else
        labels{i} = 'Non-classified';
    end
end
end


function draw_lock_type_embedding(xy, lock_labels, folder, figure_name, x_label, y_label, caption)
names = {'Trough', 'Peak', 'Unlocked'};
open_full_figure(figure_name)
embedding_axes = gobjects(1, numel(names));
for g = 1:numel(names)
    embedding_axes(g) = subplot(1, numel(names), g);
    group_xy = xy(strcmp(lock_labels, names{g}), :);
    draw_iso_probability(xy, group_xy, lock_bar_color(names{g}), zeros(0, 2), [0 0 0])
    title(names{g}, 'Interpreter', 'none')
    xlabel(x_label, 'Interpreter', 'none')
    ylabel(y_label, 'Interpreter', 'none')
    grid on
    box off
end
limits = embedding_axis_limits(xy);
if ~isempty(limits)
    for g = 1:numel(names)
        set(embedding_axes(g), 'XLim', limits(1:2), 'YLim', limits(3:4))
    end
    linkaxes(embedding_axes, 'xy')
end
sgtitle(caption, 'Interpreter', 'none')
save_script_figure(folder)
end


function [groups, names] = values_by_lock(feature_table, neuron_type, feature_name, min_n, row_keep)
%VALUES_BY_LOCK  Feature values for trough, peak, and unlocked neurons.

values = feature_column(feature_table, feature_name);
if nargin < 5
    row_keep = [];
end
if nargin >= 5
    row_keep = row_keep(:);
    n = min(numel(values), numel(neuron_type));
    if isempty(row_keep)
        values = values([]);
        neuron_type = neuron_type([]);
    elseif islogical(row_keep)
        mask = false(n, 1);
        use = row_keep(1:min(numel(row_keep), n));
        mask(1:numel(use)) = use(:);
        values = values(mask);
        neuron_type = neuron_type(mask);
    else
        row_keep = unique(round(row_keep(row_keep >= 1 & row_keep <= n)), 'stable');
        values = values(row_keep);
        neuron_type = neuron_type(row_keep);
    end
end
kept = {'Trough', 'Peak', 'Unlocked'};
labels = cell(numel(neuron_type), 1);
for i = 1:numel(neuron_type)
    labels{i} = display_lock_label(neuron_type{i});
end
groups = {};
names = {};
for k = 1:numel(kept)
    y = values(strcmp(labels, kept{k}));
    y = y(isfinite(y));
    if numel(y) < min_n
        continue
    end
    groups{end + 1} = y(:); %#ok<AGROW>
    names{end + 1} = kept{k}; %#ok<AGROW>
end
end


function names = nonoscillatory_feature_names()
names = { ...
    'GammaAmplitude', 'GammaShape', 'GammaScale', 'GammaBaseline', ...
    'GammaR2', 'GammaRMSE', ...
    'DiffExpAmplitude', 'DiffExpRise', 'DiffExpDecay', 'DiffExpBaseline', ...
    'DiffExpR2', 'DiffExpRMSE', 'PeakAmplitude', 'AUC'};
end


function tf = is_nonoscillatory_feature(name)
tf = any(strcmp(name, nonoscillatory_feature_names()));
end


function group = component_group_name(name)
if is_nonoscillatory_feature(name)
    group = 'non-oscillatory';
else
    group = 'oscillatory';
end
end


function [osc_names, osc_titles, non_names, non_titles] = split_component_features(names, titles)
osc_names = {};
osc_titles = {};
non_names = {};
non_titles = {};
for j = 1:numel(names)
    if is_nonoscillatory_feature(names{j})
        non_names{end + 1} = names{j}; %#ok<AGROW>
        non_titles{end + 1} = titles{j}; %#ok<AGROW>
    else
        osc_names{end + 1} = names{j}; %#ok<AGROW>
        osc_titles{end + 1} = titles{j}; %#ok<AGROW>
    end
end
end


function stats = assign_holm_by_group(stats, groups)
labels = {'oscillatory', 'non-oscillatory'};
method = two_group_correction_method();
for g = 1:numel(labels)
    idx = find(strcmp(groups, labels{g}));
    if isempty(idx)
        continue
    end
    raw = nan(numel(idx), 1);
    for k = 1:numel(idx)
        raw(k) = stats(idx(k)).raw_p;
    end
    adjusted = adjust_comparison_p(raw, method);
    for k = 1:numel(idx)
        stats(idx(k)).holm_p = adjusted(k);
    end
end
end


function [kept_names, kept_titles, lines] = features_for_area_anova( ...
    feature_table, feature_table_low, osc_rows, nonosc_rows, paired_rows, names, titles)
%FEATURES_FOR_AREA_ANOVA  Features that separate groups or power levels.
%
% A feature is kept when either contrast has adjusted p below 0.05
% inside its feature family. The group contrast is an unpaired t-test of
% the high-power value. The power contrast is a paired t-test of high
% versus low power in the neurons that entered the split.

n = numel(names);
kept_names = {};
kept_titles = {};
power_ready = istable(feature_table_low) && ~isempty(feature_table_low) ...
    && height(feature_table_low) == height(feature_table);
if power_ready
    power_line = 'The power contrast pairs high and low power in every neuron that entered the split.';
else
    power_line = 'The low-power feature table was not available, so the power contrast was not run.';
end
lines = { ...
    ['A feature is kept when either contrast below has ', ...
        correction_display_name(two_group_correction_method()), ' p below 0.05.'], ...
    'Group contrast: unpaired t-test of the high-power value, oscillatory versus non-oscillatory neurons.', ...
    'Oscillatory neurons are cluster 1. Non-oscillatory neurons entered the split and are not cluster 1.', ...
    'Neurons that did not enter the split are in neither group.', ...
    'Power contrast: paired t-test of high versus low power.', ...
    power_line, ...
    'A neuron without both power values is left out of that feature''s paired test.', ...
    two_group_correction_note()};
if n == 0
    lines{end + 1} = 'No feature was available.'; %#ok<AGROW>
    return
end
group_stats = repmat(empty_feature_stats(), n, 1);
power_stats = group_stats;
groups = cell(1, n);
for j = 1:n
    high_values = feature_column(feature_table, names{j});
    group_stats(j) = compare_two_samples( ...
        high_values(osc_rows), high_values(nonosc_rows), 'unpaired');
    if power_ready
        low_values = feature_column(feature_table_low, names{j});
        power_stats(j) = compare_two_samples( ...
            high_values(paired_rows), low_values(paired_rows), 'paired');
    end
    groups{j} = component_group_name(names{j});
end
group_stats = assign_holm_by_group(group_stats, groups);
power_stats = assign_holm_by_group(power_stats, groups);
for j = 1:n
    group_hit = isfinite(group_stats(j).holm_p) && group_stats(j).holm_p < 0.05;
    power_hit = isfinite(power_stats(j).holm_p) && power_stats(j).holm_p < 0.05;
    if group_hit && power_hit
        decision = 'kept, both';
    elseif group_hit
        decision = 'kept, group';
    elseif power_hit
        decision = 'kept, power';
    else
        decision = 'left out';
    end
    if group_hit || power_hit
        kept_names{end + 1} = names{j}; %#ok<AGROW>
        kept_titles{end + 1} = titles{j}; %#ok<AGROW>
    end
    lines{end + 1} = sprintf(['%-28s %-12s family = %-16s ', ...
        'group t = %s   group p = %s   group adjusted = %s   ', ...
        'power t = %s   power p = %s   power adjusted = %s   ', ...
        'n oscillatory = %g   n non-oscillatory = %g   n paired = %g'], ...
        titles{j}, decision, groups{j}, ...
        stat_num(group_stats(j).t, '%.4g'), stat_num(group_stats(j).raw_p, '%.4g'), ...
        stat_num(group_stats(j).holm_p, '%.4g'), ...
        stat_num(power_stats(j).t, '%.4g'), stat_num(power_stats(j).raw_p, '%.4g'), ...
        stat_num(power_stats(j).holm_p, '%.4g'), ...
        group_stats(j).n1, group_stats(j).n2, power_stats(j).n1); %#ok<AGROW>
end
if isempty(kept_titles)
    lines{end + 1} = 'No feature was kept.'; %#ok<AGROW>
else
    lines{end + 1} = ['Kept: ', strjoin(kept_titles, ', '), '.']; %#ok<AGROW>
end
end


function anova = area_feature_anova(feature_table, neuron_area, feature_names, feature_titles, kept_areas)
if nargin < 5 || isempty(kept_areas)
    kept_areas = {'SC', 'LPAG', 'VLPAG', 'DLPAG', 'DR'};
end
n_features = numel(feature_names);
anova = repmat(empty_area_anova(), n_features, 1);
for j = 1:n_features
    [groups, names] = values_by_area(feature_table, neuron_area, ...
        feature_names{j}, kept_areas, 2);
    anova(j).feature = feature_titles{j};
    anova(j).areas = names;
    anova(j).groups = groups;
    stats = one_way_anova(groups);
    anova(j).n = stats.n;
    anova(j).mean = stats.mean;
    anova(j).F = stats.F;
    anova(j).df1 = stats.df1;
    anova(j).df2 = stats.df2;
    anova(j).raw_p = stats.p;
    anova(j).eta = stats.eta;
end
if n_features == 0
    return
end
adjusted = holm_sidak_adjust([anova.raw_p]);
for j = 1:n_features
    anova(j).holm_p = adjusted(j);
    names = anova(j).areas;
    groups = anova(j).groups;
    if ~isfinite(anova(j).holm_p) || anova(j).holm_p >= 0.05 || numel(names) < 2
        continue
    end
    pair_list = empty_feature_stats();
    pair_list(1) = [];
    pair_index = zeros(0, 2);
    for a = 1:numel(names)
        for b = a + 1:numel(names)
            pair = compare_two_samples(groups{a}, groups{b}, 'unpaired');
            pair.feature = sprintf('%s vs %s', names{a}, names{b});
            pair.role = anova(j).feature;
            pair_list(end + 1) = pair; %#ok<AGROW>
            pair_index(end + 1, :) = [a, b]; %#ok<AGROW>
        end
    end
    if isempty(pair_list)
        continue
    end
    pair_holm = holm_sidak_adjust([pair_list.raw_p]);
    for p = 1:numel(pair_list)
        pair_list(p).holm_p = pair_holm(p);
    end
    anova(j).pairs = pair_list;
    anova(j).pair_index = pair_index;
end
end


function draw_area_feature_figure(anova, folder, n_cols, figure_name, title_lines)
if isempty(anova)
    return
end
open_full_figure(figure_name)
n_features = numel(anova);
tiledlayout(ceil(n_features / n_cols), n_cols, 'TileSpacing', 'compact')
for j = 1:n_features
    nexttile
    hold on
    names = anova(j).areas;
    groups = anova(j).groups;
    for a = 1:numel(names)
        y = groups{a}(:);
        y = y(isfinite(y));
        if isempty(y)
            continue
        end
        scatter(a + violin_point_offset(numel(y)), y, 12, [0 0 0], 'filled', ...
            'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none')
    end
    for a = 1:numel(names)
        if ~isfinite(anova(j).mean(a))
            continue
        end
        bar(a, anova(j).mean(a), 0.55, 'FaceColor', area_bar_color(names{a}), ...
            'FaceAlpha', 0.45, 'EdgeColor', 'none')
        hold on
    end
    pooled = [];
    for a = 1:numel(groups)
        pooled = [pooled; groups{a}(:)]; %#ok<AGROW>
    end
    y_top = nan;
    if ~isempty(anova(j).pairs)
        show = find([anova(j).pairs.holm_p] < 0.05);
        if ~isempty(show)
            y_top = draw_sig_brackets(anova(j).pair_index(show, :), ...
                [anova(j).pairs(show).holm_p], pooled);
        end
    end
    if ~isempty(names)
        set(gca, 'XTick', 1:numel(names), 'XTickLabel', names)
        xlim([0.4, numel(names) + 0.6])
    end
    try
        set(gca, 'TickLabelInterpreter', 'none')
    catch
    end
    finish_comparison_axis(pooled, y_top)
    title({anova(j).feature, comparison_p_title(anova(j).raw_p, anova(j).holm_p)}, ...
        'Interpreter', 'none')
    grid on
    box off
end
if ischar(title_lines)
    title_lines = {title_lines};
end
sgtitle([title_lines, {comparison_axis_note()}], 'Interpreter', 'none')
save_script_figure(folder)
end


function [samples, with_models, without_models] = two_way_component_models( ...
    feature_table, neuron_area, neuron_type, all_names, all_titles, wanted_names, kept_areas)
if nargin < 7 || isempty(kept_areas)
    kept_areas = {'SC', 'LPAG', 'VLPAG', 'DLPAG', 'DR'};
end
samples = {};
with_models = {};
without_models = {};
for j = 1:numel(wanted_names)
    feature_index = find(strcmp(all_names, wanted_names{j}), 1);
    if isempty(feature_index)
        continue
    end
    sample = two_way_sample(feature_table, neuron_area, neuron_type, ...
        all_names{feature_index}, kept_areas);
    sample.feature = all_titles{feature_index};
    [area_idx, type_idx] = two_way_indices(sample);
    n_area = numel(sample.area_names);
    n_type = numel(sample.type_names);
    samples{end + 1} = sample; %#ok<AGROW>
    with_models{end + 1} = two_way_anova(sample.y, area_idx, type_idx, ...
        n_area, n_type, true); %#ok<AGROW>
    without_models{end + 1} = two_way_anova(sample.y, area_idx, type_idx, ...
        n_area, n_type, false); %#ok<AGROW>
end
with_models = assign_two_way_holm(with_models);
without_models = assign_two_way_holm(without_models);
end


function anova = lock_type_feature_anova(feature_table, neuron_type, feature_names, feature_titles, row_keep)
%LOCK_TYPE_FEATURE_ANOVA  One-way lock-type ANOVA for every high-power feature.

use_rows = nargin >= 5;
n_features = numel(feature_names);
anova = repmat(empty_area_anova(), n_features, 1);
for j = 1:n_features
    if use_rows
        [groups, names] = values_by_lock(feature_table, neuron_type, ...
            feature_names{j}, 2, row_keep);
    else
        [groups, names] = values_by_lock(feature_table, neuron_type, ...
            feature_names{j}, 2);
    end
    anova(j).feature = feature_titles{j};
    anova(j).areas = names;
    anova(j).groups = groups;
    stats = one_way_anova(groups);
    anova(j).n = stats.n;
    anova(j).mean = stats.mean;
    anova(j).F = stats.F;
    anova(j).df1 = stats.df1;
    anova(j).df2 = stats.df2;
    anova(j).raw_p = stats.p;
    anova(j).eta = stats.eta;
end
holm = holm_sidak_adjust([anova.raw_p]);
for j = 1:n_features
    anova(j).holm_p = holm(j);
    names = anova(j).areas;
    groups = anova(j).groups;
    if ~isfinite(anova(j).holm_p) || anova(j).holm_p >= 0.05 || numel(names) < 2
        continue
    end
    pair_list = empty_feature_stats();
    pair_list(1) = [];
    pair_index = zeros(0, 2);
    for a = 1:numel(names)
        for b = a + 1:numel(names)
            pair = compare_two_samples(groups{a}, groups{b}, 'unpaired');
            pair.feature = sprintf('%s vs %s', names{a}, names{b});
            pair.role = anova(j).feature;
            pair_list(end + 1) = pair; %#ok<AGROW>
            pair_index(end + 1, :) = [a, b]; %#ok<AGROW>
        end
    end
    if isempty(pair_list)
        continue
    end
    pair_holm = holm_sidak_adjust([pair_list.raw_p]);
    for p = 1:numel(pair_list)
        pair_list(p).holm_p = pair_holm(p);
    end
    anova(j).pairs = pair_list;
    anova(j).pair_index = pair_index;
end
end


function draw_lock_feature_figure(anova, folder, n_cols, figure_name, title_lines)
if isempty(anova)
    return
end
open_full_figure(figure_name)
n_features = numel(anova);
tiledlayout(ceil(n_features / n_cols), n_cols, 'TileSpacing', 'compact')
for j = 1:n_features
    nexttile
    hold on
    names = anova(j).areas;
    groups = anova(j).groups;
    for a = 1:numel(names)
        y = groups{a}(:);
        y = y(isfinite(y));
        if isempty(y)
            continue
        end
        scatter(a + violin_point_offset(numel(y)), y, 12, [0 0 0], 'filled', ...
            'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none')
    end
    for a = 1:numel(names)
        if ~isfinite(anova(j).mean(a))
            continue
        end
        bar(a, anova(j).mean(a), 0.55, 'FaceColor', lock_bar_color(names{a}), ...
            'FaceAlpha', 0.45, 'EdgeColor', 'none')
        hold on
    end
    pooled = [];
    for a = 1:numel(groups)
        pooled = [pooled; groups{a}(:)]; %#ok<AGROW>
    end
    y_top = nan;
    if ~isempty(anova(j).pairs)
        show = find([anova(j).pairs.holm_p] < 0.05);
        if ~isempty(show)
            y_top = draw_sig_brackets(anova(j).pair_index(show, :), ...
                [anova(j).pairs(show).holm_p], pooled);
        end
    end
    if ~isempty(names)
        set(gca, 'XTick', 1:numel(names), 'XTickLabel', names)
        xlim([0.4, numel(names) + 0.6])
    end
    try
        set(gca, 'TickLabelInterpreter', 'none')
    catch
    end
    finish_comparison_axis(pooled, y_top)
    p_text = comparison_p_title(anova(j).raw_p, anova(j).holm_p);
    title({anova(j).feature, p_text}, 'Interpreter', 'none')
    grid on
    box off
end
if ischar(title_lines)
    title_lines = {title_lines};
end
sgtitle([title_lines, {comparison_axis_note()}], 'Interpreter', 'none')
save_script_figure(folder)
end


function [names, titles, sources] = significant_lock_features(anova_all, anova_osc, feature_names, feature_titles)
%SIGNIFICANT_LOCK_FEATURES  Features with a lock-type difference in either set.

names = {};
titles = {};
sources = {};
for j = 1:numel(feature_names)
    in_all = isfinite(anova_all(j).holm_p) && anova_all(j).holm_p < 0.05;
    in_osc = isfinite(anova_osc(j).holm_p) && anova_osc(j).holm_p < 0.05;
    if ~(in_all || in_osc)
        continue
    end
    names{end + 1} = feature_names{j}; %#ok<AGROW>
    titles{end + 1} = feature_titles{j}; %#ok<AGROW>
    if in_all && in_osc
        sources{end + 1} = 'all classified neurons and oscillatory neurons'; %#ok<AGROW>
    elseif in_all
        sources{end + 1} = 'all classified neurons'; %#ok<AGROW>
    else
        sources{end + 1} = 'oscillatory neurons'; %#ok<AGROW>
    end
end
end


function color = lock_bar_color(name)
switch name
    case 'Trough'
        color = [0.20 0.45 0.80];
    case 'Peak'
        color = [0.85 0.25 0.20];
    case 'Unlocked'
        color = [0.18 0.62 0.18];
    case 'Locked'
        color = [0.55 0.30 0.70];
    otherwise
        color = [0.75 0.75 0.75];
end
end


function color = area_bar_color(name)
switch name
    case 'SC'
        color = [0.20 0.45 0.80];
    case 'LPAG'
        color = [0.85 0.33 0.10];
    case 'VLPAG'
        color = [0.93 0.69 0.13];
    case 'DLPAG'
        color = [0.47 0.67 0.19];
    case 'DR'
        color = [0.49 0.18 0.56];
    otherwise
        color = [0.45 0.45 0.45];
end
end


function y_top = draw_sig_brackets(index_pairs, p_values, y_values)
%DRAW_SIG_BRACKETS  Stacked lines and stars for significant area pairs.

y_values = y_values(isfinite(y_values));
y_top = nan;
if isempty(y_values) || isempty(index_pairs)
    return
end
if numel(y_values) >= 8
    y_hi = prctile(y_values, 95);
    y_span_lo = prctile(y_values, 5);
else
    y_hi = max(y_values);
    y_span_lo = min(y_values);
end
span = y_hi - y_span_lo;
if span <= 0
    span = max(abs(y_hi), 1);
end
step = 0.16 * span;
tick = 0.035 * span;
base = y_hi + 0.1 * span;
distance = index_pairs(:, 2) - index_pairs(:, 1);
[~, order] = sort(distance);
index_pairs = index_pairs(order, :);
p_values = p_values(order);
y_top = base;
for r = 1:size(index_pairs, 1)
    y = base + (r - 1) * step;
    x1 = index_pairs(r, 1);
    x2 = index_pairs(r, 2);
    plot([x1, x1, x2, x2], [y - tick, y, y, y - tick], 'k-', 'LineWidth', 1.1, ...
        'HandleVisibility', 'off')
    text((x1 + x2) / 2, y, star_text(p_values(r)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'Interpreter', 'none')
    y_top = y + 0.12 * span;
end
end


function label = star_text(p)
if ~isfinite(p) || p >= 0.05
    label = '';
elseif p < 0.001
    label = '***';
elseif p < 0.01
    label = '**';
else
    label = '*';
end
end


function text = area_feature_report(area_anova, intro)
%AREA_FEATURE_REPORT  ANOVA and, when it is significant, its pairwise tests.

if nargin < 2 || isempty(intro)
    intro = { ...
        'One-way ANOVA of each high-power oscillatory feature, with brain area as the factor.', ...
        'The areas are area_comparison_areas. Neurons in any other area are excluded.', ...
        'An area is included in a feature only when it has at least two finite values.', ...
        'Holm-Sidak adjusts the ANOVA p-values across features.', ...
        'Pairwise equal-variance t-tests are run only when that ANOVA Holm-Sidak p is below 0.05.', ...
        'Those pairs are then Holm-Sidak adjusted within the feature. Stars use that adjusted p.'};
end
lines = intro;
for j = 1:numel(area_anova)
    row = area_anova(j);
    if isempty(row.areas)
        n_text = 'none';
    else
        n_bits = cell(1, numel(row.areas));
        for a = 1:numel(row.areas)
            n_bits{a} = sprintf('%s %g', row.areas{a}, row.n(a));
        end
        n_text = strjoin(n_bits, ', ');
    end
    lines{end + 1} = sprintf('%-28s F(%s, %s) = %s   eta2 = %s   raw p = %s   Holm-Sidak p = %s   n: %s', ...
        row.feature, stat_num(row.df1, '%.0f'), stat_num(row.df2, '%.0f'), ...
        stat_num(row.F, '%.4g'), stat_num(row.eta, '%.4g'), ...
        stat_num(row.raw_p, '%.4g'), stat_num(row.holm_p, '%.4g'), n_text); %#ok<AGROW>
    if ~isfinite(row.holm_p) || row.holm_p >= 0.05
        lines{end + 1} = '  Pairwise tests were not run.'; %#ok<AGROW>
        continue
    end
    for p = 1:numel(row.pairs)
        pair = row.pairs(p);
        lines{end + 1} = sprintf('  %-20s t = %s   df = %s   d = %s   raw p = %s   Holm-Sidak p = %s', ...
            pair.feature, stat_num(pair.t, '%.4g'), stat_num(pair.df, '%.0f'), ...
            stat_num(pair.effect, '%.4g'), stat_num(pair.raw_p, '%.4g'), ...
            stat_num(pair.holm_p, '%.4g')); %#ok<AGROW>
    end
end
text = strjoin(lines, newline);
end


function draw_silhouette(score, cluster_id)
%DRAW_SILHOUETTE  Horizontal silhouette bars in the current axes.
%
% silhouette returns values and does not draw when those values are
% saved. This draws one bar per neuron, longest first within each cluster.

score = score(:);
cluster_id = cluster_id(:);
ok = isfinite(score) & isfinite(cluster_id);
score = score(ok);
cluster_id = cluster_id(ok);
hold on
if isempty(score)
    text(0.5, 0.5, 'No silhouette values', 'HorizontalAlignment', 'center')
    axis([0 1 0 1])
    return
end
groups = unique(cluster_id);
colors = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.49 0.18 0.56];
y_cursor = 0;
tick_at = zeros(1, numel(groups));
tick_label = cell(1, numel(groups));
for g = 1:numel(groups)
    this_score = sort(score(cluster_id == groups(g)), 'descend');
    n_this = numel(this_score);
    y_pos = y_cursor + (1:n_this).';
    color = colors(mod(g - 1, size(colors, 1)) + 1, :);
    barh(y_pos, this_score, 1, 'FaceColor', color, 'EdgeColor', 'none')
    hold on
    tick_at(g) = y_cursor + (n_this + 1) / 2;
    tick_label{g} = sprintf('%g', groups(g));
    y_cursor = y_cursor + n_this;
end
plot([0 0], [0, y_cursor + 1], '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.8)
ylim([0, y_cursor + 1])
low = min(0, min(score));
xlim([low - 0.05 * max(1 + abs(low), eps), 1])
set(gca, 'YTick', tick_at, 'YTickLabel', tick_label, 'YDir', 'reverse')
xlabel('Silhouette value')
ylabel('Cluster')
box off
end


function result = area_enrichment(area_label, area_observed, area_total)
%AREA_ENRICHMENT  One-sided Fisher tests for extra oscillatory neurons.

n = numel(area_label);
result.expected = nan(1, n);
result.raw_p = nan(1, n);
result.holm_p = nan(1, n);
result.tested = false(1, n);
result.chi2 = nan;
result.df = nan;
result.chi2_p = nan;
result.min_expected = nan;
named = true(1, n);
for k = 1:n
    if strcmp(area_label{k}, 'area unknown') || area_total(k) < 1
        named(k) = false;
    end
end
osc_all = sum(area_observed(named));
n_all = sum(area_total(named));
non_all = n_all - osc_all;
for k = 1:n
    if ~named(k) || n_all < 1
        continue
    end
    result.tested(k) = true;
    a = area_observed(k);
    b = area_total(k) - a;
    c = osc_all - a;
    d = non_all - b;
    result.expected(k) = area_total(k) * osc_all / n_all;
    result.raw_p(k) = fisher_exact_greater(a, b, c, d);
end
result.holm_p = holm_sidak_adjust(result.raw_p);
if sum(named) >= 2 && osc_all > 0 && non_all > 0
    observed = [area_observed(named); area_total(named) - area_observed(named)];
    expected = [area_total(named) * osc_all / n_all; ...
        area_total(named) * non_all / n_all];
    result.min_expected = min(expected(:));
    result.chi2 = sum((observed(:) - expected(:)) .^ 2 ./ expected(:));
    result.df = sum(named) - 1;
    result.chi2_p = chi2_survival(result.chi2, result.df);
end
end


function p = fisher_exact_greater(a, b, c, d)
%FISHER_EXACT_GREATER  One-sided probability of at least a oscillatory neurons.

a = round(a);
b = round(b);
c = round(c);
d = round(d);
population = a + b + c + d;
oscillatory = a + c;
drawn = a + b;
if population < 1 || drawn < 0 || oscillatory < 0 || drawn > population
    p = nan;
    return
end
lo = max(0, drawn - (population - oscillatory));
hi = min(drawn, oscillatory);
logs = -inf(hi - lo + 1, 1);
for k = lo:hi
    logs(k - lo + 1) = log_choose(oscillatory, k) ...
        + log_choose(population - oscillatory, drawn - k) ...
        - log_choose(population, drawn);
end
largest = max(logs);
if ~isfinite(largest)
    p = nan;
    return
end
weights = exp(logs - largest);
weights = weights / sum(weights);
p = sum(weights((lo:hi).' >= a));
end


function value = log_choose(n, k)
if k < 0 || n < 0 || k > n
    value = -inf;
    return
end
value = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1);
end


function p = chi2_survival(x, df)
if ~isfinite(x) || ~isfinite(df) || df < 1 || x < 0
    p = nan;
    return
end
p = gammainc(x / 2, df / 2, 'upper');
end


function adjusted = holm_sidak_adjust(raw_p)
%HOLM_SIDAK_ADJUST  Step-down Holm-Sidak adjusted p-values.
%
% Used by the ANOVA, area, and correlation families. The oscillatory
% versus non-oscillatory tests and the high versus low power tests use
% adjust_comparison_p instead.

adjusted = adjust_comparison_p(raw_p, 'holm-sidak');
end


function method = two_group_correction_method()
%TWO_GROUP_CORRECTION_METHOD  Correction for the two feature-family contrasts.

method = 'holm';
try
    value = evalin('base', 'comparison_correction');
catch
    return
end
if isempty(value)
    return
end
[~, method] = adjust_comparison_p(0, value);
end


function label = correction_display_name(method)
[~, method] = adjust_comparison_p(0, method);
switch method
    case 'holm'
        label = 'Holm';
    case 'holm-sidak'
        label = 'Holm-Sidak';
    case 'bonferroni'
        label = 'Bonferroni';
    otherwise
        label = 'Benjamini-Hochberg';
end
end


function text = two_group_correction_note()
method = two_group_correction_method();
label = correction_display_name(method);
switch method
    case 'holm'
        text = [label, ' adjusts each family. These tests share neurons, so this step-down Bonferroni correction does not assume independence.'];
    case 'holm-sidak'
        text = [label, ' adjusts each family. This step-down Sidak correction assumes the tests are independent.'];
    case 'bonferroni'
        text = [label, ' adjusts each family. This single-step correction does not assume independence.'];
    otherwise
        text = [label, ' adjusts each family. This controls the false-discovery rate when dependence is positive.'];
end
end


function text = two_group_correction_keep_line()
text = sprintf(['Only features with %s p < 0.05 in that family. ', ...
    'Bars are group means of the within-feature z-score.'], ...
    correction_display_name(two_group_correction_method()));
end


function offset = violin_point_offset(n_points)
%VIOLIN_POINT_OFFSET  Fixed x offsets inside a violin.
%
% The same offset vector is used for both members of a pair, so the line
% and the two scatters share one x on each side.

if n_points <= 1
    offset = zeros(n_points, 1);
    return
end
offset = linspace(-0.12, 0.12, n_points).';
end


function path = save_oscillatory_label_table(folder, session, cluster_id, osc_member, complete_rows)
%SAVE_OSCILLATORY_LABEL_TABLE  Session and neuron id with the oscillatory label.

n = numel(osc_member);
if numel(session) ~= n || numel(cluster_id) ~= n
    error('Plot_acg_population_logit:cluster', ...
        'The session and neuron id must have one entry per population neuron.');
end
if exist(folder, 'dir') ~= 7
    mkdir(folder);
end
session_text = cell(n, 1);
for i = 1:n
    session_text{i} = value_text(session{i});
end
classification = repmat({'not classified'}, n, 1);
classified = false(n, 1);
classified(complete_rows) = true;
classification(classified & ~osc_member(:)) = {'non-oscillatory'};
classification(osc_member(:)) = {'oscillatory'};
labels = table((1:n)', session_text, double(cluster_id(:)), osc_member(:), classification, ...
    'VariableNames', {'population_row', 'session', 'neuron_id', 'oscillatory', 'classification'});
path = fullfile(folder, 'oscillatory_neuron_labels_nonosc_description.csv');
writetable(labels, path);
fprintf('Saved %s\n', path)
end


function [session, area, cluster_id] = neuron_identity_from_records(records, record_index)
%NEURON_IDENTITY_FROM_RECORDS  Session, area, and cluster id in population order.

n = numel(record_index);
session = cell(n, 1);
area = cell(n, 1);
cluster_id = nan(n, 1);
for i = 1:n
    record = records{record_index(i)};
    session{i} = record_text(record, 'session');
    area{i} = record_text(record, 'area');
    cluster_id(i) = record_number(record, 'cluster_id');
end
end


function [power_high, power_low, power_all] = stratum_mean_delta(records, record_index)
%STRATUM_MEAN_DELTA  Mean channel delta power of the high, low, and all-run sets.
%
% score_high is the mean of the squared median delta-band envelopes of
% the runs at or above that neuron's 75th percentile. score_low is the
% same mean for the runs at or below the 25th percentile. score_all is
% that mean over every run with a finite score. Older checkpoints have
% no score_all, and those entries stay NaN.

n = numel(record_index);
power_high = nan(n, 1);
power_low = nan(n, 1);
power_all = nan(n, 1);
for i = 1:n
    record = records{record_index(i)};
    if ~isstruct(record) || ~isfield(record, 'power') || ~isstruct(record.power)
        continue
    end
    power_high(i) = scalar_power_field(record.power, 'score_high');
    power_low(i) = scalar_power_field(record.power, 'score_low');
    power_all(i) = scalar_power_field(record.power, 'score_all');
end
end


function value = scalar_power_field(power, field_name)
value = nan;
if ~isfield(power, field_name)
    return
end
raw = power.(field_name);
if isnumeric(raw) && isscalar(raw)
    value = double(raw);
end
end


function m = finite_mean(x)
x = x(isfinite(x));
if isempty(x)
    m = NaN;
    return
end
m = mean(x);
end


function scale = choose_gap_scale(raw_gap, log_gap)
%CHOOSE_GAP_SCALE  Use the high-minus-low scale with smaller absolute skewness.

scale.skew_raw = moment_skewness(raw_gap);
scale.skew_log = moment_skewness(log_gap);
if isfinite(scale.skew_log) && abs(scale.skew_log) < abs(scale.skew_raw)
    scale.name = 'log';
    scale.reason = sprintf(['Absolute skewness is %.3f for the raw gap and %.3f for the log gap. ', ...
        'The log gap is less skewed, so the model uses log(high) minus log(low).'], ...
        abs(scale.skew_raw), abs(scale.skew_log));
    return
end
scale.name = 'raw';
scale.reason = sprintf(['Absolute skewness is %.3f for the raw gap and %.3f for the log gap. ', ...
    'The raw gap is less skewed, so the model uses high minus low.'], ...
    abs(scale.skew_raw), abs(scale.skew_log));
end


function g = moment_skewness(x)
x = x(:);
x = x(isfinite(x));
if numel(x) < 3
    g = nan;
    return
end
sigma = std(x, 0);
if ~isfinite(sigma) || sigma == 0
    g = 0;
    return
end
g = mean(((x - mean(x)) / sigma) .^ 3);
end


function fit = fit_power_feature_model(y, X, names, cluster_id, weights)
%FIT_POWER_FEATURE_MODEL  Weighted least squares with an intercept column.
%
% cluster_id groups rows that belong to one neuron. When it is present,
% the standard errors are cluster-robust, using the same G/(G-1) factor
% and G - p degrees of freedom as the locking-period oscillation fits.
% weights give each neuron total weight 1 when a neuron has two strata.

y = y(:);
n = size(X, 1);
if nargin < 5 || isempty(weights)
    weights = ones(n, 1);
end
weights = weights(:);
if numel(weights) ~= n || any(~isfinite(weights)) || any(weights < 0) || sum(weights) <= 0
    error('Plot_acg_population_logit:powerModel', ...
        'The weight vector must have one non-negative entry per row.');
end
if nargin < 4
    cluster_id = [];
end
A = [ones(n, 1), X];
fit.names = [{'Intercept'}, names];
fit.n = n;
fit.p = size(A, 2);
fit.df_resid = n - fit.p;
fit.df1 = fit.p - 1;
fit.clustered = ~isempty(cluster_id);
fit.n_clusters = nan;
fit.df = fit.df_resid;
sw = sqrt(weights);
Aw = A .* sw;
yw = y .* sw;
fit.beta = Aw \ yw;
fit.beta = fit.beta(:);
resid = y - A * fit.beta;
ss_res = sum(weights .* resid .^ 2);
y_bar = sum(weights .* y) / sum(weights);
ss_tot = sum(weights .* (y - y_bar) .^ 2);
if ss_tot > 0
    fit.rsq = 1 - ss_res / ss_tot;
else
    fit.rsq = nan;
end
if fit.df_resid > 0 && n > 1 && ss_tot > 0
    fit.adj_rsq = 1 - (ss_res / fit.df_resid) / (ss_tot / (n - 1));
    fit.sigma = sqrt(ss_res / fit.df_resid);
else
    fit.adj_rsq = nan;
    fit.sigma = nan;
end
fit.se = nan(fit.p, 1);
fit.t = nan(fit.p, 1);
fit.p_value = nan(fit.p, 1);
fit.F = nan;
fit.F_p = nan;
xtx = Aw' * Aw;
fit.collinear = ~isfinite(rcond(xtx)) || rcond(xtx) < 1e-8;
fit.ss_model = ss_tot - ss_res;
fit.resid_skew = moment_skewness(resid);
if fit.collinear
    return
end
if ~fit.clustered
    if fit.df > 0 && fit.sigma > 0
        covariance = (fit.sigma ^ 2) * inv(xtx);
        fit.se = sqrt(max(diag(covariance), 0));
        fit.t = fit.beta ./ fit.se;
        for i = 1:fit.p
            fit.p_value(i) = two_sided_t_p(fit.t(i), fit.df);
        end
    end
    if fit.df > 0 && fit.df1 > 0 && ss_res > 0
        fit.F = (fit.ss_model / fit.df1) / (ss_res / fit.df);
        fit.F_p = f_survival(fit.F, fit.df1, fit.df);
    end
    return
end
cluster_id = cluster_id(:);
if numel(cluster_id) ~= n
    error('Plot_acg_population_logit:powerModel', ...
        'The cluster id must have one entry per row.');
end
ids = unique(cluster_id);
G = numel(ids);
fit.n_clusters = G;
fit.df = G - fit.p;
bread = inv(xtx);
meat = zeros(fit.p, fit.p);
for i = 1:G
    in = cluster_id == ids(i);
    score = A(in, :)' * (weights(in) .* resid(in));
    meat = meat + score * score';
end
if G > 1
    meat = meat * (G / (G - 1));
end
V = bread * meat * bread;
V = (V + V') / 2;
fit.se = sqrt(max(real(diag(V)), 0));
fit.t = fit.beta ./ fit.se;
fit.t(~isfinite(fit.se) | fit.se <= 0) = nan;
if fit.df >= 1
    for i = 1:fit.p
        fit.p_value(i) = two_sided_t_p(fit.t(i), fit.df);
    end
end
if fit.df >= 1 && fit.df1 > 0
    contrast_rows = fit.df1;
    R = [zeros(contrast_rows, 1), eye(contrast_rows)];
    contrast = R * fit.beta;
    middle = R * V * R';
    if all(isfinite(contrast))
        wald = real(contrast' * pinv(middle) * contrast);
        fit.F = wald / fit.df1;
        fit.F_p = f_survival(fit.F, fit.df1, fit.df);
    end
end
end


function result = fit_within_neuron_gap(gap_raw, gap_log, gap_x, names, sample_name)
%FIT_WITHIN_NEURON_GAP  Power gap on predictor gaps, plus their correlation.

gap_raw = gap_raw(:);
gap_log = gap_log(:);
names = names(:)';
if size(gap_x, 1) ~= numel(gap_raw) || numel(gap_log) ~= numel(gap_raw)
    error('Plot_acg_population_logit:powerModel', ...
        'The power-gap rows and the predictor rows do not match.');
end
if size(gap_x, 1) < 3
    error('Plot_acg_population_logit:powerModel', ...
        'Too few neurons for the gap model (%s).', sample_name);
end
keep = columns_with_tail_change(gap_x);
if ~any(keep)
    error('Plot_acg_population_logit:powerModel', ...
        'No predictor changes between the tails for %s.', sample_name);
end
dropped = names(~keep);
names = names(keep);
gap_x = gap_x(:, keep);
if isempty(dropped)
    result.dropped_line = 'Every listed predictor has some high-minus-low change.';
else
    result.dropped_line = ['Left out because the high-minus-low change has no variance: ', ...
        strjoin(dropped, ', '), '.'];
end
if size(gap_x, 1) < numel(names) + 2
    error('Plot_acg_population_logit:powerModel', ...
        'Too few neurons for the predictors that remain (%s).', sample_name);
end
result.scale = choose_gap_scale(gap_raw, gap_log);
if strcmp(result.scale.name, 'log')
    result.outcome = gap_log;
    result.outcome_label = 'log high minus log low delta power';
else
    result.outcome = gap_raw;
    result.outcome_label = 'high minus low delta power';
end
result.fit = fit_power_feature_model(result.outcome, gap_x, names);
result.predictors = gap_x;
result.names = names;
result.n = size(gap_x, 1);
result.correlation = corr(gap_x);
result.correlation_lines = correlation_table_lines(result.correlation, names);
result.sample_name = sample_name;
end


function print_gap_model(result)
fprintf('%s. n = %d.\n', result.sample_name, result.n)
fprintf('%s\n', result.dropped_line)
fprintf('Skewness of the raw gap: %.3f. Skewness of the log gap: %.3f.\n', ...
    result.scale.skew_raw, result.scale.skew_log)
fprintf('%s\n', result.scale.reason)
fprintf('Model outcome: %s. R^2 = %.3f. Adjusted R^2 = %.3f. F(%g,%g) = %.3f, p = %.3g.\n', ...
    result.outcome_label, result.fit.rsq, result.fit.adj_rsq, ...
    result.fit.df1, result.fit.df, result.fit.F, result.fit.F_p)
for i = 1:numel(result.fit.names)
    fprintf('  %-18s  coefficient %.4g  SE %.4g  t %.3f  p %.3g\n', ...
        result.fit.names{i}, result.fit.beta(i), result.fit.se(i), ...
        result.fit.t(i), result.fit.p_value(i))
end
fprintf('Predictor correlations:\n')
for i = 1:numel(result.correlation_lines)
    fprintf('%s\n', result.correlation_lines{i})
end
end


function lines = gap_fit_lines(result)
coeff = cell(numel(result.fit.names), 1);
for i = 1:numel(result.fit.names)
    coeff{i} = sprintf('%-18s %12.4g %12.4g %10.3f %10.3g', ...
        result.fit.names{i}, result.fit.beta(i), result.fit.se(i), ...
        result.fit.t(i), result.fit.p_value(i));
end
lines = [{ ...
    result.dropped_line, ...
    sprintf('Skewness of the raw gap: %.3f.', result.scale.skew_raw), ...
    sprintf('Skewness of the log gap: %.3f.', result.scale.skew_log), ...
    result.scale.reason, ...
    sprintf('Fitted outcome: %s.', result.outcome_label), ...
    sprintf('R^2 = %.3f. Adjusted R^2 = %.3f. F(%g, %g) = %.3f. p = %.3g.', ...
        result.fit.rsq, result.fit.adj_rsq, result.fit.df1, result.fit.df, ...
        result.fit.F, result.fit.F_p), ...
    sprintf('%-18s %12s %12s %10s %10s', 'Term', 'Coefficient', 'SE', 't', 'p')}, ...
    coeff(:)', { ...
    'Pearson correlation of the predictors:', ...
    }, result.correlation_lines(:)'];
if result.fit.collinear
    lines{end + 1} = 'The predictor columns are collinear, so the slope standard errors are not reported.';
end
end


function lines = correlation_table_lines(correlation, names)
names = names(:)';
n = numel(names);
width = max(cellfun(@numel, names));
width = max(width, 6);
header = blanks(width);
for j = 1:n
    header = [header, ' ', sprintf('%*s', width, names{j})]; %#ok<AGROW>
end
lines = cell(n + 2, 1);
lines{1} = header;
for i = 1:n
    row = sprintf('%*s', width, names{i});
    for j = 1:n
        row = [row, ' ', sprintf('%*.3f', width, correlation(i, j))]; %#ok<AGROW>
    end
    lines{i + 1} = row;
end
off = abs(correlation);
off(1:n + 1:end) = -inf;
[peak, idx] = max(off(:));
if isempty(idx) || ~isfinite(peak)
    lines{n + 2} = 'No off-diagonal correlation could be computed.';
    return
end
[row_i, col_i] = ind2sub([n, n], idx);
lines{n + 2} = sprintf( ...
    'Largest absolute correlation off the diagonal: %s and %s, r = %.3f.', ...
    names{row_i}, names{col_i}, correlation(row_i, col_i));
end


function draw_power_gap_scale(raw_gap, log_gap, scale, folder, figure_name)
if nargin < 5 || isempty(figure_name)
    figure_name = 'Delta power gap scale';
end
open_full_figure(figure_name)
subplot(1, 2, 1)
histogram(raw_gap, 'FaceColor', [0.25 0.35 0.55], 'EdgeColor', 'none')
xlabel('High minus low delta power')
ylabel('Neurons')
title(sprintf('Raw gap, skewness %.3f', scale.skew_raw), 'Interpreter', 'none')
box off
subplot(1, 2, 2)
histogram(log_gap, 'FaceColor', [0.75 0.45 0.25], 'EdgeColor', 'none')
xlabel('log high minus log low delta power')
ylabel('Neurons')
title(sprintf('Log gap, skewness %.3f', scale.skew_log), 'Interpreter', 'none')
box off
sgtitle({scale.reason, sprintf('The model uses the %s gap.', scale.name)}, ...
    'Interpreter', 'none')
save_script_figure(folder)
end


function draw_regressor_correlation(correlation, names, folder, figure_name)
open_full_figure(figure_name)
heatmap(names, names, correlation, 'ColorLimits', [-1 1])
title('Pearson correlation of the high-minus-low predictors')
save_script_figure(folder)
end


function draw_power_model_coefficients(fit, outcome_label, folder, figure_name)
if nargin < 4 || isempty(figure_name)
    figure_name = 'Within-neuron delta power gap';
end
open_full_figure(figure_name)
shown = 2:numel(fit.names);
hold on
for i = 1:numel(shown)
    k = shown(i);
    if strcmp(fit.names{k}, 'FiringRate')
        color = [0.75 0.42 0.18];
    else
        color = [0.25 0.35 0.55];
    end
    plot([i i], fit.beta(k) + fit.se(k) * [-1.96 1.96], 'Color', color, 'LineWidth', 1.4)
    plot(i, fit.beta(k), 'o', 'MarkerFaceColor', color, 'MarkerEdgeColor', color)
end
plot([0.5, numel(shown) + 0.5], [0 0], 'Color', [0.5 0.5 0.5])
set(gca, 'XTick', 1:numel(shown), 'XTickLabel', fit.names(shown))
try
    set(gca, 'TickLabelInterpreter', 'none')
    xtickangle(30)
catch
end
ylabel(['Coefficient on ', outcome_label])
box off
sgtitle({sprintf('%s. R^2 = %.3f. F p = %.3g.', outcome_label, fit.rsq, fit.F_p), ...
    'Navy is a high-minus-low autocorrelogram feature.', ...
    'Orange is FiringRate, the high-minus-low firing rate in spikes/s.', ...
    'The intercept is the power gap when every predictor change is zero. It is not drawn.', ...
    'Whiskers are the coefficient plus or minus 1.96 standard errors.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
end


function path = stratum_summary_path(checkpoint, method, count)
if ~isempty(checkpoint)
    path = fullfile(fileparts(checkpoint), ...
        locking_summary_filename(false, method, count));
    return
end
path = fullfile(default_parsing_folder(), ...
    locking_summary_filename(false, method, count));
end


function [low, high] = population_stratum_rates(summary_path, session, cluster_id)
%POPULATION_STRATUM_RATES  Tail rates aligned to the population rows.
%
% Unmatched neurons, and neurons without a positive rate in both tails,
% are NaN.

n_pop = numel(cluster_id);
low = nan(n_pop, 1);
high = nan(n_pop, 1);
if isempty(summary_path) || exist(summary_path, 'file') ~= 2
    error('Plot_acg_population_logit:powerModel', ...
        'The locking summary was not found at %s.', summary_path);
end
try
    stored = load(summary_path, 'power_acg');
catch
    error('Plot_acg_population_logit:powerModel', ...
        'The locking summary could not be read.');
end
if ~isfield(stored, 'power_acg') || ~isfield(stored.power_acg, 'all_neurons')
    error('Plot_acg_population_logit:powerModel', ...
        'The summary has no power_acg.all_neurons.');
end
block = stored.power_acg.all_neurons;
if ~isfield(block, 'rate_low') || ~isfield(block, 'rate_high') ...
        || ~isfield(block, 'session') || ~isfield(block, 'cluster_id')
    error('Plot_acg_population_logit:powerModel', ...
        'The power summary has no session, cluster id, rate_low, and rate_high.');
end
rate_low = double(block.rate_low(:));
rate_high = double(block.rate_high(:));
n = min(numel(rate_low), numel(rate_high));
summary_keys = neuron_keys(block.session, block.cluster_id);
n = min(n, numel(summary_keys));
pop_keys = neuron_keys(session, cluster_id);
[found, loc] = ismember(pop_keys, summary_keys(1:n));
use = found(:) & loc(:) >= 1 & loc(:) <= n;
low(use) = rate_low(loc(use));
high(use) = rate_high(loc(use));
bad = ~(isfinite(low) & isfinite(high) & low > 0 & high > 0);
low(bad) = nan;
high(bad) = nan;
end


function [high_table, low_table, note] = observed_acg_feature_tables(summary_path, session, cluster_id)
%OBSERVED_ACG_FEATURE_TABLES  Oscillatory features of the smoothed observed ACG.
%
% The curves are the sum-to-1 high-power and low-power autocorrelograms in
% the locking summary. Positive and negative lags are averaged. The result
% is smoothed with the example-plot Gaussian before acg2features. Rows
% follow the population order. An unmatched neuron is NaN.

high_table = table();
low_table = table();
note = ['Observed features use the example-plot Gaussian: half-width 0.06 s, ', ...
    'standard deviation one quarter of that width, lags within 0.02 s of zero left raw.'];
smooth_half_s = 0.06;
skip_abs_lag_s = 0.02;
n_pop = numel(cluster_id);
if isempty(summary_path) || exist(summary_path, 'file') ~= 2
    note = 'The locking summary was not found, so the observed autocorrelogram features were not extracted.';
    return
end
try
    stored = load(summary_path, 'power_acg');
catch
    note = 'The locking summary could not be read, so the observed autocorrelogram features were not extracted.';
    return
end
if ~isfield(stored, 'power_acg') || ~isfield(stored.power_acg, 'all_neurons') ...
        || ~isfield(stored.power_acg, 'centers')
    note = 'The summary has no power_acg.all_neurons curves, so the observed features were not extracted.';
    return
end
block = stored.power_acg.all_neurons;
if ~isfield(block, 'high') || ~isfield(block, 'low') ...
        || ~isfield(block, 'session') || ~isfield(block, 'cluster_id')
    note = 'The power summary has no high and low autocorrelograms, so the observed features were not extracted.';
    return
end
centers = double(stored.power_acg.centers(:).');
high_curves = double(block.high);
low_curves = double(block.low);
if size(high_curves, 2) ~= numel(centers) || size(low_curves, 2) ~= numel(centers) ...
        || size(high_curves, 1) ~= size(low_curves, 1)
    note = 'The observed autocorrelograms do not share one lag axis, so their features were not extracted.';
    return
end
[high_fold, pos_lag] = mirror_acg_matrix(high_curves, centers);
[low_fold, ~] = mirror_acg_matrix(low_curves, centers);
if numel(pos_lag) < 10
    note = 'The observed autocorrelogram has too few positive lags, so its features were not extracted.';
    return
end
high_smooth = smooth_observed_matrix(high_fold, pos_lag, smooth_half_s, skip_abs_lag_s);
low_smooth = smooth_observed_matrix(low_fold, pos_lag, smooth_half_s, skip_abs_lag_s);
high_source = acg2features(high_smooth, pos_lag);
low_source = acg2features(low_smooth, pos_lag);
high_source = append_nonosc_features(high_source, high_smooth, pos_lag);
low_source = append_nonosc_features(low_source, low_smooth, pos_lag);
summary_keys = neuron_keys(block.session, block.cluster_id);
if isempty(summary_keys) || size(high_source, 1) < 1
    note = 'The power summary has no observed autocorrelogram rows, so their features were not extracted.';
    return
end
n_src = min([size(high_curves, 1), size(high_source, 1), size(low_source, 1), numel(summary_keys)]);
pop_keys = neuron_keys(session, cluster_id);
if numel(pop_keys) ~= n_pop
    note = 'Session and cluster id do not match the population rows, so the observed features were not aligned.';
    return
end
[found, loc] = ismember(pop_keys, summary_keys(1:n_src));
high_table = align_feature_rows(high_source, loc, found, n_pop, n_src);
low_table = align_feature_rows(low_source, loc, found, n_pop, n_src);
note = sprintf(['%s Matched %d of %d population neurons to the observed curves.'], ...
    note, sum(found(:) & loc(:) >= 1 & loc(:) <= n_src), n_pop);
end


function smoothed = smooth_observed_matrix(curves, pos_lag, smooth_half_s, skip_abs_lag_s)
smoothed = nan(size(curves));
n_col = min(size(curves, 2), numel(pos_lag));
for i = 1:size(curves, 1)
    smoothed(i, 1:n_col) = smooth_example_acg( ...
        pos_lag(1:n_col), curves(i, 1:n_col), smooth_half_s, skip_abs_lag_s);
end
end


function [pop, pos_lag, note] = lock_type_observed_acg(checkpoint, method, count, ...
    session, cluster_id, smooth_half_s, skip_abs_lag_s)
%LOCK_TYPE_OBSERVED_ACG  All-runs observed ACG, smoothed, in population order.

summary_path = stratum_summary_path(checkpoint, method, count);
[pop, pos_lag, note] = smoothed_observed_named(summary_path, session, ...
    cluster_id, 'all', smooth_half_s, skip_abs_lag_s);
end


function [pop, pos_lag, note] = smoothed_observed_named( ...
    summary_path, session, cluster_id, curve_name, smooth_half_s, skip_abs_lag_s)
%SMOOTHED_OBSERVED_NAMED  One Gaussian-filtered observed curve in population order.
%
% Positive lags are averaged with the matching negative lag, then smoothed
% with the example-plot Gaussian. Unmatched neurons are NaN.

if nargin < 5 || isempty(smooth_half_s)
    smooth_half_s = 0.06;
end
if nargin < 6 || isempty(skip_abs_lag_s)
    skip_abs_lag_s = 0.02;
end
n_pop = numel(cluster_id);
pop = zeros(0, 0);
pos_lag = zeros(1, 0);
note = sprintf(['Observed curves use the example-plot Gaussian: half-width %.3g s, ', ...
    'standard deviation one quarter of that width, lags within %.3g s of zero left raw.'], ...
    smooth_half_s, skip_abs_lag_s);
if isempty(summary_path) || exist(summary_path, 'file') ~= 2
    note = 'The locking summary was not found, so the observed autocorrelograms were not drawn.';
    return
end
try
    stored = load(summary_path, 'power_acg');
catch
    note = 'The locking summary could not be read, so the observed autocorrelograms were not drawn.';
    return
end
if ~isfield(stored, 'power_acg') || ~isfield(stored.power_acg, 'all_neurons') ...
        || ~isfield(stored.power_acg, 'centers')
    note = 'The summary has no power_acg.all_neurons curves, so the observed autocorrelograms were not drawn.';
    return
end
block = stored.power_acg.all_neurons;
if ~isfield(block, curve_name) || ~isfield(block, 'session') || ~isfield(block, 'cluster_id')
    note = sprintf(['The power summary has no %s autocorrelogram, ', ...
        'so the observed lock-type figures were not drawn.'], curve_name);
    return
end
centers = double(stored.power_acg.centers(:).');
raw_curves = double(block.(curve_name));
if size(raw_curves, 2) ~= numel(centers)
    note = 'The observed autocorrelograms do not share one lag axis, so they were not drawn.';
    return
end
[folded, pos_lag] = mirror_acg_matrix(raw_curves, centers);
if numel(pos_lag) < 10
    pos_lag = zeros(1, 0);
    note = 'The observed autocorrelogram has too few positive lags, so it was not drawn.';
    return
end
smoothed = smooth_observed_matrix(folded, pos_lag, smooth_half_s, skip_abs_lag_s);
summary_keys = neuron_keys(block.session, block.cluster_id);
pop_keys = neuron_keys(session, cluster_id);
n_src = min(size(smoothed, 1), numel(summary_keys));
if n_src < 1 || numel(pop_keys) ~= n_pop
    pos_lag = zeros(1, 0);
    pop = zeros(0, 0);
    note = 'The observed autocorrelograms could not be aligned to the population, so they were not drawn.';
    return
end
[found, loc] = ismember(pop_keys, summary_keys(1:n_src));
use = found(:) & loc(:) >= 1 & loc(:) <= n_src;
pop = nan(n_pop, numel(pos_lag));
if any(use)
    pop(use, :) = smoothed(loc(use), 1:numel(pos_lag));
end
note = sprintf('%s Matched %d of %d population neurons on the %s curve.', ...
    note, sum(use), n_pop, curve_name);
end


function [high_pop, low_pop, pos_lag, note] = smoothed_observed_population( ...
    summary_path, session, cluster_id, smooth_half_s, skip_abs_lag_s)
%SMOOTHED_OBSERVED_POPULATION  Gaussian-filtered observed ACG in population order.
%
% Positive lags are averaged with the matching negative lag, then smoothed
% with the example-plot Gaussian. Unmatched neurons are NaN.

if nargin < 4 || isempty(smooth_half_s)
    smooth_half_s = 0.06;
end
if nargin < 5 || isempty(skip_abs_lag_s)
    skip_abs_lag_s = 0.02;
end
n_pop = numel(cluster_id);
high_pop = zeros(0, 0);
low_pop = zeros(0, 0);
pos_lag = zeros(1, 0);
note = sprintf(['Observed curves use the example-plot Gaussian: half-width %.3g s, ', ...
    'standard deviation one quarter of that width, lags within %.3g s of zero left raw.'], ...
    smooth_half_s, skip_abs_lag_s);
if isempty(summary_path) || exist(summary_path, 'file') ~= 2
    note = 'The locking summary was not found, so the observed autocorrelograms were not drawn.';
    return
end
try
    stored = load(summary_path, 'power_acg');
catch
    note = 'The locking summary could not be read, so the observed autocorrelograms were not drawn.';
    return
end
if ~isfield(stored, 'power_acg') || ~isfield(stored.power_acg, 'all_neurons') ...
        || ~isfield(stored.power_acg, 'centers')
    note = 'The summary has no power_acg.all_neurons curves, so the observed autocorrelograms were not drawn.';
    return
end
block = stored.power_acg.all_neurons;
if ~isfield(block, 'high') || ~isfield(block, 'low') ...
        || ~isfield(block, 'session') || ~isfield(block, 'cluster_id')
    note = 'The power summary has no high and low autocorrelograms, so they were not drawn.';
    return
end
centers = double(stored.power_acg.centers(:).');
high_curves = double(block.high);
low_curves = double(block.low);
if size(high_curves, 2) ~= numel(centers) || size(low_curves, 2) ~= numel(centers) ...
        || size(high_curves, 1) ~= size(low_curves, 1)
    note = 'The observed autocorrelograms do not share one lag axis, so they were not drawn.';
    return
end
[high_fold, pos_lag] = mirror_acg_matrix(high_curves, centers);
[low_fold, ~] = mirror_acg_matrix(low_curves, centers);
if numel(pos_lag) < 10
    pos_lag = zeros(1, 0);
    note = 'The observed autocorrelogram has too few positive lags, so it was not drawn.';
    return
end
high_smooth = smooth_observed_matrix(high_fold, pos_lag, smooth_half_s, skip_abs_lag_s);
low_smooth = smooth_observed_matrix(low_fold, pos_lag, smooth_half_s, skip_abs_lag_s);
summary_keys = neuron_keys(block.session, block.cluster_id);
pop_keys = neuron_keys(session, cluster_id);
n_src = min([size(high_smooth, 1), size(low_smooth, 1), numel(summary_keys)]);
if n_src < 1 || numel(pop_keys) ~= n_pop
    pos_lag = zeros(1, 0);
    note = 'The observed autocorrelograms could not be aligned to the population, so they were not drawn.';
    return
end
[found, loc] = ismember(pop_keys, summary_keys(1:n_src));
use = found(:) & loc(:) >= 1 & loc(:) <= n_src;
high_pop = nan(n_pop, numel(pos_lag));
low_pop = high_pop;
if any(use)
    high_pop(use, :) = high_smooth(loc(use), 1:numel(pos_lag));
    low_pop(use, :) = low_smooth(loc(use), 1:numel(pos_lag));
end
note = sprintf('%s Matched %d of %d population neurons.', note, sum(use), n_pop);
end


function aligned = align_feature_rows(source, loc, found, n_pop, n_src)
aligned = source(1, :);
if n_pop < 1
    aligned(1, :) = [];
    return
end
aligned = repmat(aligned, n_pop, 1);
aligned{:, :} = NaN;
use = found(:) & loc(:) >= 1 & loc(:) <= n_src;
if any(use)
    aligned(use, :) = source(loc(use), :);
end
if ismember('NeuronIndex', aligned.Properties.VariableNames)
    aligned.NeuronIndex = (1:n_pop)';
end
end


function n = observed_feature_finite_count(feature_table)
n = 0;
if isempty(feature_table) || size(feature_table, 1) < 1
    return
end
if ~ismember('Baseline', feature_table.Properties.VariableNames)
    return
end
n = sum(isfinite(feature_table.Baseline));
end


function write_population_feature_csv(folder, file_name, feature_table, session, cluster_id)
if isempty(folder) || isempty(feature_table) || size(feature_table, 1) < 1
    return
end
if exist(folder, 'dir') ~= 7
    mkdir(folder);
end
out = feature_table;
if numel(session) == size(out, 1) && numel(cluster_id) == size(out, 1)
    out.Session = session(:);
    out.ClusterId = double(cluster_id(:));
end
writetable(out, fullfile(folder, file_name));
end


function report_raw_osc_gap(gap_raw, gap_log, gap_x, names, sample_name, ...
    output_folder, section_title, intro, figure_stem)
%REPORT_RAW_OSC_GAP  One delta-power model on raw smoothed oscillatory features.

gap_raw = gap_raw(:);
gap_log = gap_log(:);
names = names(:)';
n = numel(gap_raw);
min_n = numel(names) + 2;
if n < min_n || isempty(names) || size(gap_x, 1) ~= n
    write_summary_section(output_folder, section_title, join_summary_lines( ...
        intro, ...
        sprintf('Too few neurons (%d) for %d predictors. The model was not fit.', ...
            n, numel(names))));
    fprintf('%s was not fit. Neurons: %d.\n', section_title, n)
    return
end
if ~any(columns_with_tail_change(gap_x))
    write_summary_section(output_folder, section_title, join_summary_lines( ...
        intro, ...
        'No predictor changes between the tails, so the model was not fit.'));
    fprintf('%s was not fit. No predictor variance.\n', section_title)
    return
end
result = fit_within_neuron_gap(gap_raw, gap_log, gap_x, names, sample_name);
fprintf('%s\n', section_title)
print_gap_model(result)
draw_power_gap_scale(gap_raw, gap_log, result.scale, output_folder, ...
    ['Delta power gap scale, ', figure_stem])
draw_power_model_coefficients(result.fit, result.outcome_label, output_folder, ...
    ['Within-neuron delta power gap, ', figure_stem])
partial = draw_ceteris_paribus(result, output_folder, ...
    ['Ceteris paribus, delta power gap, ', figure_stem])
draw_regressor_correlation(result.correlation, result.names, output_folder, ...
    ['Delta power gap predictor correlations, ', figure_stem])
write_summary_section(output_folder, section_title, join_summary_lines( ...
    intro, ...
    'A predictor with p below 0.05 is plotted against the power gap while every other predictor is fixed at its mean.', ...
    partial, ...
    result.dropped_line, ...
    sprintf('Neurons in the model: %d.', result.n), ...
    gap_fit_lines(result)))
end


function report = feature_change_vs_rate(gap_x, names)
%FEATURE_CHANGE_VS_RATE  Relate each feature gap to the firing-rate gap.

names = names(:)';
rate_col = find(strcmp(names, 'FiringRate'), 1);
report.n = 0;
report.lines = {'FiringRate is not among the predictors, so the feature comparison was not run.'};
if isempty(rate_col)
    return
end
rate = gap_x(:, rate_col);
feature_names = names;
feature_names(rate_col) = [];
features = gap_x;
features(:, rate_col) = [];
n_features = numel(feature_names);
pearson = nan(n_features, 1);
pearson_p = nan(n_features, 1);
spearman = nan(n_features, 1);
spearman_p = nan(n_features, 1);
slope = nan(n_features, 1);
slope_se = nan(n_features, 1);
slope_p = nan(n_features, 1);
rsq = nan(n_features, 1);
for j = 1:n_features
    x = features(:, j);
    ok = isfinite(x) & isfinite(rate);
    n = sum(ok);
    pearson(j) = column_pearson(x(ok), rate(ok));
    pearson_p(j) = correlation_p(pearson(j), n);
    spearman(j) = column_pearson(average_rank(x(ok)), average_rank(rate(ok)));
    spearman_p(j) = correlation_p(spearman(j), n);
    if n >= 3
        fit = fit_power_feature_model(x(ok), rate(ok), {'FiringRate'});
        slope(j) = fit.beta(2);
        slope_se(j) = fit.se(2);
        slope_p(j) = fit.p_value(2);
        rsq(j) = fit.rsq;
    end
end
holm = holm_sidak_adjust(pearson_p);
report.n = sum(isfinite(rate));
report.names = feature_names;
report.rate = rate;
report.features = features;
report.pearson = pearson;
report.pearson_p = pearson_p;
report.holm = holm;
report.slope = slope;
report.slope_se = slope_se;
report.lines = cell(n_features + 1, 1);
report.lines{1} = sprintf('%-18s %8s %10s %10s %8s %10s %10s %10s %8s', ...
    'Feature', 'Pearson', 'p', 'Holm', 'Spearman', 'p', 'Slope', 'SE', 'R^2');
for j = 1:n_features
    report.lines{j + 1} = sprintf('%-18s %8.3f %10.3g %10.3g %8.3f %10.3g %10.3g %10.3g %8.3f', ...
        feature_names{j}, pearson(j), pearson_p(j), holm(j), ...
        spearman(j), spearman_p(j), slope(j), slope_se(j), rsq(j));
end
end


function r = column_pearson(a, b)
a = a(:) - mean(a);
b = b(:) - mean(b);
denom = sqrt(sum(a .^ 2) * sum(b .^ 2));
if ~(denom > 0)
    r = nan;
    return
end
r = sum(a .* b) / denom;
end


function p = correlation_p(r, n)
if n < 3 || ~isfinite(r)
    p = nan;
    return
end
if abs(r) >= 1
    p = 0;
    return
end
tstat = r * sqrt((n - 2) / (1 - r ^ 2));
p = two_sided_t_p(tstat, n - 2);
end


function ranks = average_rank(x)
x = x(:);
n = numel(x);
ranks = nan(n, 1);
if n == 0
    return
end
[sorted, order] = sort(x);
ranks_in_order = zeros(n, 1);
k = 1;
while k <= n
    j = k;
    while j < n && sorted(j + 1) == sorted(k)
        j = j + 1;
    end
    ranks_in_order(k:j) = (k + j) / 2;
    k = j + 1;
end
ranks(order) = ranks_in_order;
end


function draw_feature_rate_link(report, folder, figure_name)
if nargin < 3 || isempty(figure_name)
    figure_name = 'Feature change versus firing-rate change';
end
if ~isfield(report, 'pearson') || isempty(report.pearson)
    return
end
open_full_figure(figure_name)
hold on
for i = 1:numel(report.pearson)
    significant = isfinite(report.pearson_p(i)) && report.pearson_p(i) < 0.05;
    if significant
        color = [0.85 0.15 0.15];
    else
        color = [0 0 0];
    end
    plot(i, report.pearson(i), 'o', 'MarkerFaceColor', color, ...
        'MarkerEdgeColor', color, 'MarkerSize', 8)
    if isfinite(report.pearson_p(i))
        text(i, report.pearson(i), sprintf('p = %.3g', report.pearson_p(i)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'Interpreter', 'none', 'Color', color)
    end
end
plot([0.5, numel(report.pearson) + 0.5], [0 0], 'Color', [0.5 0.5 0.5])
set(gca, 'XTick', 1:numel(report.names), 'XTickLabel', report.names)
try
    set(gca, 'TickLabelInterpreter', 'none')
    xtickangle(30)
catch
end
ylabel('Pearson r, feature change vs firing-rate change')
ylim([-1.25 1.35])
box off
sgtitle({'Each correlation uses one neuron with both power tails.', ...
    'The feature change and the firing-rate change are high minus low.', ...
    'Red marks a Pearson p below 0.05. The number above each dot is that p.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
end


function note = draw_ceteris_paribus(result, folder, figure_name)
%DRAW_CETERIS_PARIBUS  One panel per significant slope, other predictors at their means.

note = 'No slope has p below 0.05, so the ceteris paribus figure was not drawn.';
if ~isfield(result, 'fit') || ~isfield(result, 'predictors')
    return
end
fit = result.fit;
X = result.predictors;
y = result.outcome(:);
if size(X, 2) ~= numel(fit.names) - 1 || size(X, 1) ~= numel(y)
    return
end
significant = find(fit.p_value(2:end) < 0.05);
if isempty(significant)
    return
end
n_panels = numel(significant);
n_cols = min(3, n_panels);
n_rows = ceil(n_panels / n_cols);
open_full_figure(figure_name)
tiledlayout(n_rows, n_cols, 'TileSpacing', 'compact')
predictor_means = mean(X, 1);
for s = 1:n_panels
    nexttile
    column = significant(s);
    [x_line, y_line, x_pts, y_pts] = ceteris_paribus_curve(y, X, fit.beta, column, predictor_means);
    hold on
    plot(x_pts, y_pts, 'o', 'MarkerFaceColor', [0.25 0.25 0.25], ...
        'MarkerEdgeColor', 'none', 'MarkerSize', 5)
    plot(x_line, y_line, 'Color', [0.75 0.15 0.15], 'LineWidth', 1.6)
    xlabel(fit.names{column + 1}, 'Interpreter', 'none')
    ylabel(result.outcome_label, 'Interpreter', 'none')
    title(sprintf('p = %.3g', fit.p_value(column + 1)), 'Interpreter', 'none')
    box off
end
shown_names = fit.names(significant + 1);
sgtitle({figure_name, ...
    'Each panel varies one predictor. The others stay at their mean.', ...
    'Points are the power gap after that adjustment. The line is the model.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
note = sprintf(['Ceteris paribus panels, other predictors fixed at their mean: %s. ', ...
    'A panel is drawn when that slope has p below 0.05.'], strjoin(shown_names, ', '));
end


function [x_line, y_line, x_pts, y_pts] = ceteris_paribus_curve(y, X, beta, column, predictor_means)
%CETERIS_PARIBUS_CURVE  Outcome against one predictor, others fixed at their means.

y = y(:);
beta = beta(:);
n_predictors = size(X, 2);
others = true(1, n_predictors);
others(column) = false;
x_pts = X(:, column);
adjustment = zeros(numel(y), 1);
if any(others)
    other_beta = beta(find(others) + 1);
    adjustment = (X(:, others) - predictor_means(others)) * other_beta;
end
y_pts = y - adjustment;
x_line = linspace(min(x_pts), max(x_pts), 40).';
held = 0;
if any(others)
    held = predictor_means(others) * beta(find(others) + 1);
end
y_line = beta(1) + beta(column + 1) * x_line + held;
end


function note = draw_feature_rate_scatter(report, folder, figure_name)
%DRAW_FEATURE_RATE_SCATTER  Significant feature changes against the firing-rate change.

if nargin < 3 || isempty(figure_name)
    figure_name = 'Significant feature changes versus firing-rate change';
end
note = 'No feature has a Pearson p below 0.05, so the scatter was not drawn.';
if ~isfield(report, 'pearson_p') || ~isfield(report, 'features') || isempty(report.features)
    return
end
significant = find(report.pearson_p(:).' < 0.05);
if isempty(significant)
    return
end
n_panels = numel(significant);
n_cols = min(3, n_panels);
n_rows = ceil(n_panels / n_cols);
open_full_figure(figure_name)
tiledlayout(n_rows, n_cols, 'TileSpacing', 'compact')
for s = 1:n_panels
    nexttile
    j = significant(s);
    x = report.rate;
    y = report.features(:, j);
    ok = isfinite(x) & isfinite(y);
    hold on
    plot(x(ok), y(ok), 'o', 'MarkerFaceColor', [0.25 0.25 0.25], ...
        'MarkerEdgeColor', 'none', 'MarkerSize', 5)
    if isfinite(report.slope(j))
        x_line = linspace(min(x(ok)), max(x(ok)), 40);
        intercept = mean(y(ok)) - report.slope(j) * mean(x(ok));
        plot(x_line, intercept + report.slope(j) * x_line, ...
            'Color', [0.85 0.15 0.15], 'LineWidth', 1.6)
    end
    xlabel('Firing-rate change (spikes/s)')
    ylabel(report.names{j}, 'Interpreter', 'none')
    title(sprintf('Pearson p = %.3g', report.pearson_p(j)), 'Interpreter', 'none')
    box off
end
sgtitle({'Significant feature changes against the firing-rate change.', ...
    'Each point is one neuron. The line is that feature change regressed on the firing-rate change.', ...
    'A panel is included when the Pearson p is below 0.05.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
note = sprintf('Scatter panels for Pearson p below 0.05: %s.', ...
    strjoin(report.names(significant), ', '));
end


function values = population_summary_field(summary_path, session, cluster_id, field_name)
%POPULATION_SUMMARY_FIELD  One saved power-summary column, aligned to the population.

n = min(numel(session), numel(cluster_id));
values = nan(n, 1);
if isempty(summary_path) || exist(summary_path, 'file') ~= 2
    error('Plot_acg_population_logit:areaNest', ...
        'The locking summary was not found at %s.', summary_path);
end
try
    stored = load(summary_path, 'power_acg');
catch
    error('Plot_acg_population_logit:areaNest', ...
        'The locking summary could not be read.');
end
if ~isfield(stored, 'power_acg') || ~isfield(stored.power_acg, 'all_neurons')
    error('Plot_acg_population_logit:areaNest', ...
        'The summary has no power_acg.all_neurons.');
end
block = stored.power_acg.all_neurons;
if ~isfield(block, field_name) || ~isfield(block, 'session') || ~isfield(block, 'cluster_id')
    error('Plot_acg_population_logit:areaNest', ...
        'The power summary has no %s aligned by session and cluster id.', field_name);
end
score = double(block.(field_name)(:));
summary_keys = neuron_keys(block.session, block.cluster_id);
n_score = min(numel(score), numel(summary_keys));
pop_keys = neuron_keys(session(1:n), cluster_id(1:n));
[found, loc] = ismember(pop_keys, summary_keys(1:n_score));
use = found(:) & loc(:) >= 1 & loc(:) <= n_score;
values(use) = score(loc(use));
if ~any(isfinite(values))
    error('Plot_acg_population_logit:areaNest', ...
        'No population neuron matched a finite %s in the power summary.', field_name);
end
end


function feature_table = append_nonosc_features(feature_table, acg, lag)
%APPEND_NONOSC_FEATURES  Add the gamma, difference-of-exponentials, peak, and AUC columns.

names = { ...
    'GammaAmplitude', 'GammaShape', 'GammaScale', 'GammaBaseline', ...
    'GammaR2', 'GammaRMSE', ...
    'DiffExpAmplitude', 'DiffExpRise', 'DiffExpDecay', 'DiffExpBaseline', ...
    'DiffExpR2', 'DiffExpRMSE', 'PeakAmplitude', 'AUC'};
if all(ismember(names, feature_table.Properties.VariableNames))
    return
end
extra = acg_nonoscillatory_components(acg, lag);
if height(extra) ~= height(feature_table)
    error('Plot_acg_population_nonoscillatory_description:nonosc', ...
        'The non-oscillatory fit returned %d rows for %d autocorrelograms.', ...
        height(extra), height(feature_table));
end
for j = 1:numel(names)
    feature_table.(names{j}) = extra.(names{j});
end
end


function keep = columns_with_tail_change(gap_x)
%COLUMNS_WITH_TAIL_CHANGE  Predictors whose high-minus-low values are not constant.
%
% Each column is judged on its own scale. A huge constant column does not
% make a smaller change in another column look like zero.

n_col = size(gap_x, 2);
keep = false(1, n_col);
if isempty(gap_x) || size(gap_x, 1) < 2
    return
end
for j = 1:n_col
    column = gap_x(:, j);
    column = column(isfinite(column));
    if numel(column) < 2
        continue
    end
    column_scale = max(1, max(abs(column)));
    keep(j) = std(column, 0) > eps(column_scale);
end
end


function limits = comparison_ylim(values)
%COMPARISON_YLIM  Window that keeps the central cloud of a comparison panel.

values = values(isfinite(values(:)));
if isempty(values)
    limits = [0 1];
    return
end
if numel(values) >= 8
    low = prctile(values, 5);
    high = prctile(values, 95);
else
    low = min(values);
    high = max(values);
end
span = high - low;
if ~isfinite(span) || span <= 0
    span = max(abs(high), 1);
end
pad = 0.15 * span;
limits = [low - pad, high + pad];
end


function apply_comparison_ylim(values)
limits = comparison_ylim(values);
if all(isfinite(limits)) && limits(2) > limits(1)
    ylim(limits);
end
end


function finish_comparison_axis(values, y_top)
limits = comparison_ylim(values);
if nargin >= 2 && isfinite(y_top)
    limits(2) = max(limits(2), y_top);
end
if all(isfinite(limits)) && limits(2) > limits(1)
    ylim(limits);
end
end


function [feature_table, feature_table_low, lines] = screen_extreme_features( ...
    feature_table, feature_table_low, n_shuffles)
%SCREEN_EXTREME_FEATURES  Drop pathological feature values for 2000 shuffles.
%
% A 2000-permutation logit can make one fit parameter enormous. That single
% number sets the scale of a standardized PCA and pulls t-tests and ANOVAs.
% A value is removed when its absolute size is more than 20 times the 95th
% percentile of the absolute values in that column, and it also sits outside
% the 1st to 99th percentile. The cell becomes NaN. The 500-permutation run
% is left unchanged.

if ~isfinite(n_shuffles) || n_shuffles ~= 2000
    lines = {['Outlier values were kept. This screen runs only when the ', ...
        'checkpoint has 2000 permutations.']};
    return
end
[feature_table, high_lines] = drop_extreme_feature_values(feature_table, 'high power');
high_lines = high_lines(:).';
lines = [{['2000-permutation screen. A feature value is set to NaN when it is ', ...
    'more than 20 times the 95th percentile of absolute values in that column ', ...
    'and outside the 1st to 99th percentile. Those cells leave the PCA, t-SNE, ', ...
    'and any test that requires a finite value.']}, high_lines];
if isempty(feature_table_low) || size(feature_table_low, 1) < 1
    lines{end + 1} = 'The low-power feature table was not screened.'; %#ok<AGROW>
    return
end
[feature_table_low, low_lines] = drop_extreme_feature_values(feature_table_low, 'low power');
lines = [lines, low_lines(:).'];
end


function [feature_table, lines] = drop_extreme_feature_values(feature_table, power_name)
lines = {sprintf('%s: no extreme feature value was removed.', power_name)};
if isempty(feature_table) || size(feature_table, 1) < 1
    return
end
names = feature_table.Properties.VariableNames;
removed_lines = cell(1, 0);
for j = 1:numel(names)
    column = feature_table.(names{j});
    if ~isnumeric(column) || size(column, 2) ~= 1
        continue
    end
    column = double(column(:));
    finite = isfinite(column);
    if nnz(finite) < 20
        continue
    end
    observed = column(finite);
    fence = max(1, 20 * prctile(abs(observed), 95));
    low = prctile(observed, 1);
    high = prctile(observed, 99);
    extreme = finite & abs(column) > fence & (column < low | column > high);
    if ~any(extreme)
        continue
    end
    removed = column(extreme);
    column(extreme) = NaN;
    feature_table.(names{j}) = column;
    removed_lines{end + 1} = sprintf( ...
        '%s, %s: removed %d value(s). Largest absolute value removed: %.6g. Fence: %.6g.', ...
        power_name, names{j}, nnz(extreme), max(abs(removed)), fence); %#ok<AGROW>
end
if ~isempty(removed_lines)
    lines = removed_lines;
end
end


function note = comparison_axis_note()
note = ['When a panel has at least eight points, the vertical axis is the 5th to 95th percentile. ', ...
    'A few extreme points stay outside the frame.'];
end


function limit = correlation_color_limit(correlation)
%CORRELATION_COLOR_LIMIT  80% of the largest absolute correlation off the diagonal.

n = size(correlation, 1);
limit = 1;
if n < 2
    return
end
values = abs(correlation(~eye(n)));
values = values(isfinite(values));
if isempty(values)
    return
end
limit = 0.8 * max(values);
if ~isfinite(limit) || limit <= 0
    limit = 1;
end
end


function map = correlation_colormap()
%CORRELATION_COLORMAP  Blue, white, red. White is zero correlation.

n = 256;
half = n / 2;
rising = linspace(0, 1, half)';
falling = linspace(1, 0, half)';
blue = [rising, rising, ones(half, 1)];
red = [ones(half, 1), falling, falling];
map = [blue; red];
end


function lines = correlation_pair_lines(names, correlation, p_values)
lines = cell(0, 1);
n = numel(names);
for r = 1:n
    for c = r + 1:n
        lines{end + 1, 1} = sprintf('%-28s vs %-28s  r = %8.3f  p = %.4g', ...
            names{r}, names{c}, correlation(r, c), p_values(r, c)); %#ok<AGROW>
    end
end
if isempty(lines)
    lines = {'No off-diagonal pairs.'};
end
end


function text = comparison_p_title(raw_p, holm_p, method)
%COMPARISON_P_TITLE  Raw p and adjusted p for a comparison panel.
if nargin < 3 || isempty(method)
    label = 'Holm-Sidak';
else
    label = correction_display_name(method);
end
if ~isfinite(raw_p) && ~isfinite(holm_p)
    text = 'Too few neurons';
    return
end
text = sprintf('raw p = %.3g, %s p = %.3g', raw_p, label, holm_p);
end


function root = experiment_data_root()
root = ['\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\' ...
    'NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data'];
end


function folder = logit_result_folder()
%LOGIT_RESULT_FOLDER  Neuron table, population matrices, and the lock-type cache.
folder = fullfile(experiment_data_root(), 'Analysis results', 'acg population nonoscillatory description');
end


function [figure_folder, estimate_folder] = logit_folders(figure_folder)
%LOGIT_FOLDERS  Use the output_folder given by the caller for figures.
estimate_folder = logit_result_folder();
if isempty(figure_folder)
    error('Plot_acg_population_logit:outputFolder', ...
        ['Set output_folder to the folder where figures should be saved, ' ...
        'then run this section.']);
end
figure_folder = char(figure_folder);
if exist(figure_folder, 'dir') ~= 7
    mkdir(figure_folder);
end
if exist(estimate_folder, 'dir') ~= 7
    mkdir(estimate_folder);
end
end


function path = logit_prep_file(estimate_folder, figure_folder)
%LOGIT_PREP_FILE  Population matrices for this non-oscillatory script.
% The figure folder is unused. The original prep file is not read.
if nargin < 2
    figure_folder = ''; %#ok<NASGU>
end
path = fullfile(estimate_folder, 'acg_population_nonosc_description_prep.mat');
end


function path = lock_cache_file(estimate_folder, figure_folder)
%LOCK_CACHE_FILE  Lock-type fit for this non-oscillatory script.
% The figure folder is unused. The original model cache is not read.
if nargin < 2
    figure_folder = ''; %#ok<NASGU>
end
path = fullfile(estimate_folder, 'lock_type_model_cache_nonosc_description.mat');
end


function path = stage_cache_file(estimate_folder, figure_folder)
%STAGE_CACHE_FILE  Two-stage lock fit for this non-oscillatory script.
% The figure folder is unused. The three-class model cache is not read.
if nargin < 2
    figure_folder = ''; %#ok<NASGU>
end
path = fullfile(estimate_folder, 'lock_stage_model_cache_nonosc_description.mat');
end


function folder = default_parsing_folder()
folder = fullfile(experiment_data_root(), 'Analysis results', 'spike train parsing');
end


function channel = channels_for_neurons(parsing_folder, session, cluster_id)
%CHANNELS_FOR_NEURONS  Channel number from the parsing cluster tables.
%
% The stored channel number is used as-is. Neurons with the same session
% and the same number are treated as one channel.

n = min(numel(session), numel(cluster_id));
channel = nan(n, 1);
if isempty(parsing_folder) || exist(parsing_folder, 'dir') ~= 7
    error('Plot_acg_population_logit:areaNest', ...
        'The parsing folder was not found at %s.', parsing_folder);
end
files = parsing_mat_files(parsing_folder);
if isempty(files)
    error('Plot_acg_population_logit:areaNest', ...
        'No spike-train parsing file was found in %s.', parsing_folder);
end
map_keys = cell(0, 1);
map_channel = zeros(0, 1);
seen_session = {};
for f = 1:numel(files)
    try
        stored = load(files(f).path, 'parsing_struct');
    catch
        continue
    end
    if ~isfield(stored, 'parsing_struct')
        continue
    end
    blocks = stored.parsing_struct;
    for b = 1:numel(blocks)
        block = blocks(b);
        if ~isfield(block, 'animal_code') || ~isfield(block, 'cluster_info')
            continue
        end
        animal = strtrim(value_text(block.animal_code));
        if isempty(animal) || any(strcmp(seen_session, animal))
            continue
        end
        [id_col, ch_col] = cluster_channel_columns(block.cluster_info);
        if isempty(id_col)
            continue
        end
        seen_session{end + 1} = animal; %#ok<AGROW>
        n_row = min(numel(id_col), numel(ch_col));
        new_keys = neuron_keys(repmat({animal}, n_row, 1), id_col(1:n_row));
        map_keys = [map_keys; new_keys]; %#ok<AGROW>
        map_channel = [map_channel; double(ch_col(1:n_row))]; %#ok<AGROW>
    end
    clear stored
end
if isempty(map_keys)
    error('Plot_acg_population_logit:areaNest', ...
        'The parsing files have no cluster channel column.');
end
pop_keys = neuron_keys(session(1:n), cluster_id(1:n));
[found, loc] = ismember(pop_keys, map_keys);
use = found(:) & loc(:) >= 1;
channel(use) = map_channel(loc(use));
end


function files = parsing_mat_files(parsing_folder)
files = struct('path', {}, 'name', {});
combined = fullfile(parsing_folder, 'spike_train_parsing_structure.mat');
if exist(combined, 'file') == 2
    files(end + 1) = struct('path', combined, ...
        'name', 'spike_train_parsing_structure.mat'); %#ok<AGROW>
end
flist = dir(fullfile(parsing_folder, '*spike_train_parsing*.mat'));
skip = {'spike_train_parsing_structure.mat', 'spike_train_parsing_animal_names.mat', ...
    'spike_train_parsing_animal_names_v1.mat'};
for f = 1:numel(flist)
    if ismember(flist(f).name, skip)
        continue
    end
    files(end + 1) = struct( ...
        'path', fullfile(flist(f).folder, flist(f).name), ...
        'name', flist(f).name); %#ok<AGROW>
end
end


function [id_col, ch_col] = cluster_channel_columns(info)
id_col = [];
ch_col = [];
names = cluster_table_names(info);
if isempty(names)
    return
end
id_name = first_present(names, {'cluster_id', 'id'});
ch_name = first_present(names, {'ch', 'channel'});
if isempty(id_name) || isempty(ch_name)
    return
end
id_col = double(cluster_table_column(info, id_name));
ch_col = double(cluster_table_column(info, ch_name));
end


function names = cluster_table_names(info)
names = {};
if isstruct(info)
    names = fieldnames(info);
    return
end
if exist('istable', 'file') == 2
    try
        if istable(info)
            names = info.Properties.VariableNames;
        end
    catch
    end
end
end


function column = cluster_table_column(info, name)
if isstruct(info)
    column = info.(name);
else
    column = info.(name);
end
column = column(:);
end


function name = first_present(names, candidates)
name = '';
for i = 1:numel(candidates)
    if any(strcmp(names, candidates{i}))
        name = candidates{i};
        return
    end
end
end


function result = nested_area_power(power, area, session, channel, condition)
%NESTED_AREA_POWER  Area test after collapsing the nested repeated measures.
%
% Neurons on one channel are averaged. Those channel means, within one
% area in one session, are then averaged. Area is tested on that
% session-area table after a session term.

result.ok = false;
result.condition = condition;
if strcmp(condition, 'all')
    condition_label = 'all runs';
else
    condition_label = [condition, '-power tail'];
end
result.condition_label = condition_label;
result.lines = {['Condition: ', condition_label, '.']};
if strcmp(condition, 'all')
    result.lines{end + 1} = ['All-runs power is the mean delta power of every run with a finite score. ', ...
        'Those runs are not restricted to the outer power percentiles.'];
end
n = min([numel(power), numel(area), numel(session), numel(channel)]);
power = power(1:n);
area = area(1:n);
session = session(1:n);
channel = channel(1:n);
area = area_labels(area);
session = session_labels(session);
positive = isfinite(power) & power > 0;
scale = choose_level_scale(power(positive));
if strcmp(scale.name, 'log')
    analyzed = nan(size(power));
    analyzed(positive) = log(power(positive));
    scale_label = ['log ', condition_label, ' delta power'];
else
    analyzed = power;
    scale_label = [condition_label, ' delta power'];
end
result.scale_label = scale_label;
packed = collapse_to_session_area(analyzed, area, session, channel);
result.packed = packed;
result.lines = [result.lines, { ...
    'Individual neuron values are not the rows of the test. Neurons that share a session and a channel are averaged first.', ...
    'Those channel means that share a session and an area are then averaged. Each remaining row is one area in one session.', ...
    'The model has a separate intercept for each session, because sessions differ in overall power.', ...
    'Area is tested after those session intercepts. The error is the remaining variation of the area differences across sessions.', ...
    'The figure subtracts the fitted session intercept from each point.', ...
    'When the area test is below 0.05, every area pair is compared in the same model.', ...
    'Holm-Sidak adjusts those pairs. A line and stars are drawn for each pair that stays below 0.05.', ...
    sprintf('Neurons with a finite %s value and a known channel: %d.', condition_label, packed.n_neurons), ...
    sprintf('Channels: %d. Session-area rows: %d.', packed.n_channels, numel(packed.y)), ...
    sprintf('Neurons with no channel match: %d.', packed.n_unmatched), ...
    sprintf('Channels whose neurons were not all labeled with one area: %d. Those channels use the majority area.', ...
        packed.n_area_conflict), ...
    scale.reason, ...
    sprintf('Fitted values: %s.', scale_label)}];
if numel(packed.y) < 4 || numel(unique(packed.area)) < 2 || numel(unique(packed.session)) < 2
    result.lines{end + 1} = 'Too few session-area rows, areas, or sessions for the nested area test.';
    return
end
tested = test_session_area(packed.y, packed.area, packed.session, ...
    packed.row_channels, packed.row_neurons);
result.ok = tested.ok;
result.tested = tested;
result.lines = [result.lines, tested.lines];
end


function labels = area_labels(raw)
labels = cell(numel(raw), 1);
for i = 1:numel(raw)
    labels{i} = area_display_name(raw{i});
end
end


function labels = session_labels(raw)
labels = cell(numel(raw), 1);
for i = 1:numel(raw)
    labels{i} = strtrim(value_text(raw{i}));
end
end


function scale = choose_level_scale(y)
y = y(isfinite(y));
scale.skew_raw = moment_skewness(y);
scale.skew_log = nan;
scale.name = 'raw';
if numel(y) < 3 || any(y <= 0) || ~isfinite(scale.skew_raw)
    scale.reason = 'The power is not positive for every used neuron, so the nested test uses the power itself.';
    return
end
scale.skew_log = moment_skewness(log(y));
if isfinite(scale.skew_log) && abs(scale.skew_log) < abs(scale.skew_raw)
    scale.name = 'log';
    scale.reason = sprintf(['Absolute skewness is %.3f for the power and %.3f for its logarithm. ', ...
        'The logarithm is less skewed, so the nested test uses log power. ', ...
        'The logarithm is taken before the channel and session-area averages.'], ...
        abs(scale.skew_raw), abs(scale.skew_log));
    return
end
scale.reason = sprintf(['Absolute skewness is %.3f for the power and %.3f for its logarithm. ', ...
    'The power is less skewed, so the nested test uses the power itself.'], ...
    abs(scale.skew_raw), abs(scale.skew_log));
end


function packed = collapse_to_session_area(y, area, session, channel)
y = y(:);
channel = channel(:);
area = area(:);
session = session(:);
n = numel(y);
known = isfinite(y) & isfinite(channel) & ~strcmp(area, 'area unknown');
for i = 1:n
    if isempty(session{i})
        known(i) = false;
    end
end
packed.n_neurons = sum(known);
packed.n_unmatched = sum(isfinite(y) & ~isfinite(channel));
channel_key = cell(n, 1);
for i = 1:n
    if ~known(i)
        channel_key{i} = '';
        continue
    end
    channel_key{i} = [session{i}, '|', rate_id_text(channel(i))];
end
keys = unique(channel_key(known), 'stable');
n_channel = numel(keys);
channel_y = nan(n_channel, 1);
channel_area = cell(n_channel, 1);
channel_session = cell(n_channel, 1);
channel_n = zeros(n_channel, 1);
n_conflict = 0;
for c = 1:n_channel
    in = known & strcmp(channel_key, keys{c});
    channel_y(c) = mean(y(in));
    channel_n(c) = sum(in);
    channel_area{c} = majority_label(area(in));
    channel_session{c} = session{find(in, 1)};
    if numel(unique(area(in))) > 1
        n_conflict = n_conflict + 1;
    end
end
packed.n_channels = n_channel;
packed.n_area_conflict = n_conflict;
pair_key = cell(n_channel, 1);
for c = 1:n_channel
    pair_key{c} = [channel_session{c}, '|', channel_area{c}];
end
if n_channel == 0
    pairs = cell(0, 1);
else
    pairs = unique(pair_key, 'stable');
end
n_pair = numel(pairs);
packed.y = nan(n_pair, 1);
packed.area = cell(n_pair, 1);
packed.session = cell(n_pair, 1);
packed.row_channels = zeros(n_pair, 1);
packed.row_neurons = zeros(n_pair, 1);
for p = 1:n_pair
    in = strcmp(pair_key, pairs{p});
    packed.y(p) = mean(channel_y(in));
    packed.row_channels(p) = sum(in);
    packed.row_neurons(p) = sum(channel_n(in));
    hit = find(in, 1);
    packed.area{p} = channel_area{hit};
    packed.session{p} = channel_session{hit};
end
end


function label = majority_label(labels)
labels = labels(:);
levels = unique(labels);
counts = zeros(numel(levels), 1);
for i = 1:numel(levels)
    counts(i) = sum(strcmp(labels, levels{i}));
end
[~, pick] = max(counts);
label = levels{pick};
end


function tested = test_session_area(y, area, session, n_channels, n_neurons)
y = y(:);
area_levels = sort(unique(area));
session_levels = sort(unique(session));
n_area = numel(area_levels);
n_session = numel(session_levels);
X = session_area_design(area, area_levels, session, session_levels);
[rss_full, rank_full] = ols_rss(X, y);
n_a = n_area - 1;
keep = true(1, size(X, 2));
keep(2:(1 + n_a)) = false;
[rss_reduced, rank_reduced] = ols_rss(X(:, keep), y);
df1 = rank_full - rank_reduced;
df2 = numel(y) - rank_full;
tested.ok = df1 >= 1 && df2 >= 1;
tested.areas = area_levels;
tested.y = y;
tested.area = area;
tested.session = session;
tested.lines = { ...
    sprintf('Areas: %d. Sessions: %d. Session-area rows: %d.', n_area, n_session, numel(y)), ...
    sprintf('%-12s %8s %8s %8s %12s', 'Area', 'Sessions', 'Channels', 'Neurons', 'Raw mean')};
tested.lines{end + 1} = 'The raw mean still includes each session''s power level.';
for a = 1:n_area
    in = strcmp(area, area_levels{a});
    tested.lines{end + 1} = sprintf('%-12s %8d %8d %8d %12.4g', ...
        area_levels{a}, numel(unique(session(in))), sum(n_channels(in)), ...
        sum(n_neurons(in)), mean(y(in))); %#ok<AGROW>
end
if ~tested.ok
    tested.lines{end + 1} = 'The session and area terms do not leave a residual, so the area test was not computed.';
    return
end
ss = rss_reduced - rss_full;
scale = max([1, abs(rss_reduced), abs(rss_full)]);
if ss < 0 && ss > -1e-8 * scale
    ss = 0;
end
if rss_full <= 1e-10 * scale && ss > 1e-10 * scale
    F = inf;
    p = 0;
else
    F = (ss / df1) / (rss_full / df2);
    p = f_survival(F, df1, df2);
end
tested.F = F;
tested.df1 = df1;
tested.df2 = df2;
tested.p = p;
tested.lines{end + 1} = sprintf(['Area after the session intercepts: F(%g, %g) = %.3f, p = %.3g. ', ...
    'This is the nested test of area differences.'], df1, df2, F, p);
beta = X \ y;
n_s = n_session - 1;
session_cols = (2 + n_a):(1 + n_a + n_s);
tested.adjusted = y - X(:, session_cols) * beta(session_cols);
sigma2 = rss_full / df2;
xtx = X' * X;
if ~isfinite(rcond(xtx)) || rcond(xtx) < 1e-8
    C = pinv(xtx);
else
    C = inv(xtx);
end
C = sigma2 * C;
area_cov = C(2:(1 + n_a), 2:(1 + n_a));
area_beta = beta(2:(1 + n_a));
effect = [area_beta; -sum(area_beta)];
se = nan(n_area, 1);
for a = 1:n_a
    se(a) = sqrt(max(real(area_cov(a, a)), 0));
end
contrast = -ones(n_a, 1);
se(n_area) = sqrt(max(real(contrast' * area_cov * contrast), 0));
tstat = effect ./ se;
tstat(~isfinite(se) | se <= 0) = nan;
raw_p = nan(n_area, 1);
for a = 1:n_area
    raw_p(a) = two_sided_t_p(tstat(a), df2);
end
holm = holm_sidak_adjust(raw_p);
tested.effect = effect;
tested.area_level = beta(1) + effect;
tested.lines{end + 1} = ['Each area level is the intercept plus that area''s deviation. ', ...
    'The deviation is the area minus the unweighted mean of the areas, after the session intercepts.'];
tested.lines{end + 1} = sprintf('%-12s %12s %12s %12s %10s %10s %10s', ...
    'Area', 'Level', 'Deviation', 'SE', 't', 'p', 'Holm');
for a = 1:n_area
    tested.lines{end + 1} = sprintf('%-12s %12.4g %12.4g %12.4g %10.3f %10.3g %10.3g', ...
        area_levels{a}, tested.area_level(a), effect(a), se(a), tstat(a), raw_p(a), holm(a)); %#ok<AGROW>
end
n_pairs = n_area * (n_area - 1) / 2;
pair_index = zeros(n_pairs, 2);
pair_diff = nan(n_pairs, 1);
pair_se = nan(n_pairs, 1);
pair_raw = nan(n_pairs, 1);
k = 0;
for a = 1:n_area
    for b = a + 1:n_area
        k = k + 1;
        pair_index(k, :) = [a, b];
        contrast = area_pair_contrast(a, b, n_a);
        difference = contrast' * area_beta;
        pair_se_k = sqrt(max(real(contrast' * area_cov * contrast), 0));
        pair_diff(k) = difference;
        pair_se(k) = pair_se_k;
        if pair_se_k > 0
            pair_raw(k) = two_sided_t_p(difference / pair_se_k, df2);
        elseif difference ~= 0
            pair_raw(k) = 0;
        else
            pair_raw(k) = 1;
        end
    end
end
run_pairs = isfinite(p) && p < 0.05;
tested.pair_index = zeros(0, 2);
tested.pair_holm = zeros(0, 1);
if ~run_pairs
    tested.lines{end + 1} = 'Pairwise area comparisons were not run, because the area test was not below 0.05.';
    return
end
pair_holm = holm_sidak_adjust(pair_raw);
tested.pair_index = pair_index;
tested.pair_holm = pair_holm(:);
tested.lines{end + 1} = ['Pairwise differences are area levels from the same model. ', ...
    'Holm-Sidak adjusts those pairs. The figure draws a line and stars when the adjusted p is below 0.05.'];
tested.lines{end + 1} = sprintf('%-28s %12s %12s %10s %10s %10s', ...
    'Pair', 'Difference', 'SE', 't', 'p', 'Holm');
for k = 1:n_pairs
    if pair_se(k) > 0
        t_pair = pair_diff(k) / pair_se(k);
    elseif pair_diff(k) ~= 0
        t_pair = inf;
    else
        t_pair = 0;
    end
    tested.lines{end + 1} = sprintf('%-28s %12.4g %12.4g %10.3f %10.3g %10.3g', ...
        sprintf('%s vs %s', area_levels{pair_index(k, 1)}, area_levels{pair_index(k, 2)}), ...
        pair_diff(k), pair_se(k), t_pair, pair_raw(k), pair_holm(k)); %#ok<AGROW>
end
end


function contrast = area_pair_contrast(first_area, second_area, n_coded)
%AREA_PAIR_CONTRAST  Coefficients for the first area level minus the second.
%
% The last area is the omitted effect-coded level, equal to minus the sum
% of the coded area coefficients.

contrast = zeros(n_coded, 1);
if first_area <= n_coded
    contrast(first_area) = contrast(first_area) + 1;
else
    contrast = contrast - 1;
end
if second_area <= n_coded
    contrast(second_area) = contrast(second_area) - 1;
else
    contrast = contrast + 1;
end
end


function X = session_area_design(area, area_levels, session, session_levels)
n = numel(area);
n_a = numel(area_levels) - 1;
n_s = numel(session_levels) - 1;
X = zeros(n, 1 + n_a + n_s);
X(:, 1) = 1;
for a = 1:n_a
    code = zeros(n, 1);
    code(strcmp(area, area_levels{a})) = 1;
    code(strcmp(area, area_levels{end})) = -1;
    X(:, 1 + a) = code;
end
for s = 1:n_s
    code = zeros(n, 1);
    code(strcmp(session, session_levels{s})) = 1;
    code(strcmp(session, session_levels{end})) = -1;
    X(:, 1 + n_a + s) = code;
end
end


function draw_nested_area_power(result, folder)
open_full_figure(['Delta power by area, ', result.condition])
areas = result.tested.areas;
hold on
for a = 1:numel(areas)
    in = strcmp(result.tested.area, areas{a});
    values = result.tested.adjusted(in);
    x = a + violin_point_offset(numel(values));
    color = area_bar_color(areas{a});
    plot(x, values, 'o', 'MarkerFaceColor', color, 'MarkerEdgeColor', 'none')
    plot([a - 0.25, a + 0.25], result.tested.area_level(a) * [1 1], ...
        'Color', [0.1 0.1 0.1], 'LineWidth', 1.6)
end
y_top = nan;
if isfield(result.tested, 'pair_holm') && any(result.tested.pair_holm < 0.05)
    show = result.tested.pair_holm < 0.05;
    y_top = draw_sig_brackets(result.tested.pair_index(show, :), ...
        result.tested.pair_holm(show), result.tested.adjusted);
end
xlim([0.4, numel(areas) + 0.6])
set(gca, 'XTick', 1:numel(areas), 'XTickLabel', areas)
try
    set(gca, 'TickLabelInterpreter', 'none')
catch
end
ylabel(['Session-adjusted ', result.scale_label])
box off
finish_comparison_axis(result.tested.adjusted, y_top)
sgtitle({sprintf('%s. Area after session intercepts: F(%g, %g) = %.3f, p = %.3g.', ...
    result.condition_label, result.tested.df1, result.tested.df2, ...
    result.tested.F, result.tested.p), ...
    'Each point is one session, after that session intercept is subtracted.', ...
    'It starts as the mean of the channel means in that area.', ...
    'The line is the area level from the model.', ...
    'A connecting line and stars mark a pair whose Holm-Sidak p is below 0.05.', ...
    comparison_axis_note()}, ...
    'Interpreter', 'none')
save_script_figure(folder)
end


function report = load_stratum_firing_rates(summary_path, session, cluster_id)
%LOAD_STRATUM_FIRING_RATES  Paired rates from the saved power summary.
%
% rate_low and rate_high are the duration-weighted firing rates of the
% runs in each power tail. model_fr is that rate for the runs that enter
% the all-runs autocorrelogram.

report.low = zeros(0, 1);
report.high = zeros(0, 1);
report.all_rate = zeros(0, 1);
report.lines = {['Summary: ', summary_path]};
if isempty(summary_path) || exist(summary_path, 'file') ~= 2
    report.lines{end + 1} = 'The locking summary was not found, so the stratum firing rates were not read.';
    return
end
try
    stored = load(summary_path, 'power_acg');
catch
    report.lines{end + 1} = 'The locking summary could not be read.';
    return
end
if ~isfield(stored, 'power_acg') || ~isfield(stored.power_acg, 'all_neurons')
    report.lines{end + 1} = 'The summary has no power_acg.all_neurons.';
    return
end
block = stored.power_acg.all_neurons;
if ~isfield(block, 'rate_low') || ~isfield(block, 'rate_high')
    report.lines{end + 1} = 'The power summary has no rate_low and rate_high.';
    return
end
low = double(block.rate_low(:));
high = double(block.rate_high(:));
if isfield(block, 'model_fr') && numel(block.model_fr) == numel(low)
    all_rate = double(block.model_fr(:));
    all_name = 'all-runs autocorrelogram';
    all_detail = ['model_fr is the spike count of the runs that enter the all-runs autocorrelogram, ', ...
        'divided by the summed duration of those runs.'];
elseif isfield(block, 'rate_all')
    all_rate = double(block.rate_all(:));
    all_name = 'all firing runs';
    all_detail = ['rate_all is the spike count of every firing run, divided by the summed duration. ', ...
        'The summary has no model_fr for the all-runs autocorrelogram alone.'];
else
    report.lines{end + 1} = 'The power summary has no model_fr or rate_all.';
    return
end
n = min([numel(low), numel(high), numel(all_rate)]);
low = low(1:n);
high = high(1:n);
all_rate = all_rate(1:n);
if isempty(session)
    keep = true(n, 1);
    match_line = sprintf(['Neurons in the power summary: %d. Population identifiers were not ', ...
        'in the workspace, so every summary neuron is included.'], n);
elseif ~isfield(block, 'session') || ~isfield(block, 'cluster_id')
    keep = true(n, 1);
    match_line = sprintf(['Neurons in the power summary: %d. The summary has no session and ', ...
        'cluster id, so every summary neuron is included.'], n);
else
    summary_keys = neuron_keys(block.session, block.cluster_id);
    if numel(summary_keys) < n
        keep = false(n, 1);
    else
        keep = ismember(summary_keys(1:n), neuron_keys(session, cluster_id));
    end
    match_line = sprintf('Neurons in the power summary: %d. Matched to this population: %d.', ...
        n, sum(keep));
end
ok = keep & isfinite(low) & isfinite(high) & isfinite(all_rate) ...
    & low > 0 & high > 0 & all_rate > 0;
report.low = low(ok);
report.high = high(ok);
report.all_rate = all_rate(ok);
report.lines = [report.lines, { ...
    'These rates are already stored on the power-split summary. They are not estimated again.', ...
    'Low-power rate: spikes in runs at or below the neuron''s 25th percentile of delta power, divided by the summed duration of those runs.', ...
    'High-power rate: the same quantity for runs at or above the 75th percentile.', ...
    all_detail, ...
    match_line, ...
    sprintf('Neurons with a positive rate in the low-power tail, the high-power tail, and the %s: %d.', ...
        all_name, numel(report.low))}];
if numel(report.low) < 2
    report.lines{end + 1} = 'Fewer than two neurons have all three rates, so the comparison stops here.';
    return
end
report.lines = [report.lines, { ...
    sprintf('Median low-power rate: %.4g sp/s. Median high-power rate: %.4g sp/s. Median %s rate: %.4g sp/s.', ...
        median(report.low), median(report.high), all_name, median(report.all_rate)), ...
    sprintf('Mean low-power rate: %.4g sp/s. Mean high-power rate: %.4g sp/s. Mean %s rate: %.4g sp/s.', ...
        mean(report.low), mean(report.high), all_name, mean(report.all_rate)), ...
    'Four paired tests are reported for each comparison. All four use the same neurons.', ...
    'The paired t-test asks whether the mean of the log ratio is zero. That is equal geometric means.', ...
    'The Wilcoxon signed-rank test asks whether those paired log differences are symmetric around zero.', ...
    'The sign test asks whether each rate is the higher one equally often. Ties are left out. Its p-value is the exact two-sided binomial probability.', ...
    'The Kolmogorov-Smirnov test asks whether the two firing-rate distributions match. Its p-value comes from swapping the two rates inside each neuron, 4999 times, with random seed 1. The reported p is one plus the number of swaps at least as large, divided by one plus the number of swaps.'}, ...
    ratio_lines('High power', 'low power', report.high, report.low), ...
    ratio_lines(all_name, 'low power', report.all_rate, report.low), ...
    ratio_lines(all_name, 'high power', report.all_rate, report.high)];
end


function lines = ratio_lines(name_a, name_b, a, b)
ratio = a(:) ./ b(:);
tests = paired_rate_tests(a, b);
within_two = mean(ratio >= 0.5 & ratio <= 2);
within_one_half = mean(ratio >= (2 / 3) & ratio <= 1.5);
lines = { ...
    sprintf(['%s / %s: median %.3g. Geometric mean %.3g. ', ...
        'Within a factor of 2: %.1f%%. Within a factor of 1.5: %.1f%%.'], ...
        name_a, name_b, median(ratio), exp(mean(log(ratio))), ...
        100 * within_two, 100 * within_one_half), ...
    sprintf('Paired t, log(%s) minus log(%s): mean %.4g, t %.3f, df %.0f, p %.3g.', ...
        name_a, name_b, tests.t.difference, tests.t.t, tests.t.df, tests.t.raw_p), ...
    sprintf('Wilcoxon signed-rank on that log difference: p %.3g.', tests.signrank_p), ...
    sprintf('Sign test: %s higher in %d neurons, %s higher in %d, ties %d, p %.3g.', ...
        name_a, tests.n_pos, name_b, tests.n_neg, tests.n_tie, tests.sign_p), ...
    sprintf('Paired permutation Kolmogorov-Smirnov: D %.3g, p %.3g.', ...
        tests.ks_d, tests.ks_p)};
end


function keys = neuron_keys(session, cluster_id)
if ischar(session)
    session = cellstr(session);
elseif isstring(session)
    session = cellstr(session);
end
session = session(:);
cluster_id = double(cluster_id(:));
n = min(numel(session), numel(cluster_id));
keys = cell(n, 1);
for i = 1:n
    label = session{i};
    if isstring(label)
        label = char(label);
    end
    if ~ischar(label)
        label = '';
    end
    keys{i} = [strtrim(label), '|', rate_id_text(cluster_id(i))];
end
end


function text = rate_id_text(value)
if isfinite(value) && value == round(value)
    text = sprintf('%.0f', value);
else
    text = sprintf('%.12g', value);
end
end


function tests = paired_rate_tests(a, b)
%PAIRED_RATE_TESTS  Location and distribution tests for one paired rate comparison.
%
% The t-test and the signed-rank test use log(a) minus log(b). The sign
% test uses the sign of a minus b. The Kolmogorov-Smirnov p-value swaps
% the two rates inside each neuron.

a = a(:);
b = b(:);
tests.t = compare_two_samples(log(a), log(b), 'paired');
tests.signrank_p = paired_log_signrank_p(a, b);
[tests.sign_p, tests.n_pos, tests.n_neg, tests.n_tie] = paired_sign_p(a, b);
[tests.ks_d, tests.ks_p] = paired_exchange_ks(a, b);
end


function p = paired_log_signrank_p(a, b)
log_a = log(a(:));
log_b = log(b(:));
if exist('paired_signrank_p', 'file') == 2
    try
        p = paired_signrank_p(log_a, log_b, 'both');
        if isfinite(p)
            return
        end
    catch
    end
end
p = signed_rank_normal_p(log_a - log_b);
end


function p = signed_rank_normal_p(d)
d = d(isfinite(d) & d ~= 0);
n = numel(d);
if n < 2
    p = nan;
    return
end
magnitude = abs(d);
[~, order] = sort(magnitude);
ranks = zeros(n, 1);
tie_cubic = 0;
k = 1;
while k <= n
    j = k;
    while j < n && magnitude(order(j + 1)) == magnitude(order(k))
        j = j + 1;
    end
    ranks(order(k:j)) = (k + j) / 2;
    t = j - k + 1;
    if t > 1
        tie_cubic = tie_cubic + t ^ 3 - t;
    end
    k = j + 1;
end
w_pos = sum(ranks(d > 0));
mu = n * (n + 1) / 4;
sigma2 = n * (n + 1) * (2 * n + 1) / 24 - tie_cubic / 48;
sigma = sqrt(max(sigma2, 0));
if sigma <= 0
    p = nan;
    return
end
delta = w_pos - mu;
z = (delta - 0.5 * sign(delta)) / sigma;
if delta == 0
    z = 0;
end
p = min(1, erfc(abs(z) / sqrt(2)));
end


function [p, n_pos, n_neg, n_tie] = paired_sign_p(a, b)
d = a(:) - b(:);
d = d(isfinite(d));
n_pos = sum(d > 0);
n_neg = sum(d < 0);
n_tie = sum(d == 0);
n = n_pos + n_neg;
if n < 1
    p = nan;
    return
end
p = min(1, 2 * binomial_cdf(min(n_pos, n_neg), n, 0.5));
end


function cdf = binomial_cdf(k, n, probability)
if k < 0
    cdf = 0;
    return
end
if k >= n
    cdf = 1;
    return
end
cdf = 1 - betainc(probability, k + 1, n - k);
end


function [D, p] = paired_exchange_ks(a, b)
a = a(:);
b = b(:);
ok = isfinite(a) & isfinite(b);
a = a(ok);
b = b(ok);
n = numel(a);
D = two_sample_ks(a, b);
n_perm = 4999;
if n < 2 || D == 0
    p = 1;
    return
end
previous = rng;
rng(1, 'twister');
extreme = 0;
for i = 1:n_perm
    swap = rand(n, 1) < 0.5;
    perm_a = a;
    perm_b = b;
    perm_a(swap) = b(swap);
    perm_b(swap) = a(swap);
    if two_sample_ks(perm_a, perm_b) + eps(D) >= D
        extreme = extreme + 1;
    end
end
rng(previous);
p = (extreme + 1) / (n_perm + 1);
end


function D = two_sample_ks(a, b)
sa = sort(a(:));
sb = sort(b(:));
n = numel(sa);
m = numel(sb);
if n == 0 || m == 0
    D = nan;
    return
end
i = 1;
j = 1;
D = 0;
while i <= n || j <= m
    if j > m || (i <= n && sa(i) <= sb(j))
        x = sa(i);
    else
        x = sb(j);
    end
    while i <= n && sa(i) == x
        i = i + 1;
    end
    while j <= m && sb(j) == x
        j = j + 1;
    end
    D = max(D, abs((i - 1) / n - (j - 1) / m));
end
end


function draw_stratum_rate_figure(low, high, folder)
open_full_figure('Power stratum firing rates')
low = low(:);
high = high(:);
ratio = high ./ low;
tests = paired_rate_tests(high, low);
subplot(1, 2, 1)
hold on
span = [min([low; high]), max([low; high])];
if ~(span(2) > span(1))
    span = span(1) * [0.5 2];
end
plot(span, span, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1)
plot(low, high, 'o', 'MarkerSize', 5, 'MarkerFaceColor', [0.25 0.35 0.55], ...
    'MarkerEdgeColor', 'none')
set(gca, 'XScale', 'log', 'YScale', 'log')
xlim(span)
ylim(span)
xlabel('Low-power firing rate (spikes/s)')
ylabel('High-power firing rate (spikes/s)')
title(sprintf('Median high/low = %.3g', median(ratio)), 'Interpreter', 'none')
box off
subplot(1, 2, 2)
histogram(log2(ratio), 'FaceColor', [0.25 0.35 0.55], 'EdgeColor', 'none')
hold on
yl = ylim;
plot([0 0], yl, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1)
xlabel('log2(high-power rate / low-power rate)')
ylabel('Neurons')
title({sprintf('Paired t p %.3g. Signed-rank p %.3g.', tests.t.raw_p, tests.signrank_p), ...
    sprintf('Sign test p %.3g. Permutation KS p %.3g.', tests.sign_p, tests.ks_p)}, ...
    'Interpreter', 'none')
box off
sgtitle({'Each point is one neuron. The dashed line is equal firing rate.', ...
    'The four p-values test whether the low-power and high-power rates match.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
end


function text = record_text(record, field_name)
text = '';
if ~isfield(record, field_name) || isempty(record.(field_name))
    return
end
text = value_text(record.(field_name));
end


function number = record_number(record, field_name)
number = nan;
if ~isfield(record, field_name) || isempty(record.(field_name))
    return
end
value = record.(field_name);
if iscell(value)
    if isempty(value)
        return
    end
    value = value{1};
end
if isnumeric(value) && isfinite(value)
    number = double(value);
end
end


function text = value_text(value)
if iscell(value)
    if isempty(value)
        text = '';
        return
    end
    value = value{1};
end
text = strtrim(char(value(:).'));
end


function label = display_lock_label(raw)
name = lower(value_text(raw));
if strcmp(name, 'trough')
    label = 'Trough';
elseif strcmp(name, 'peak')
    label = 'Peak';
elseif strcmp(name, 'nonentrained')
    label = 'Unlocked';
elseif isempty(name)
    label = 'Non-classified';
else
    label = value_text(raw);
end
end


function bank = load_example_acg_bank(summary_path)
%LOAD_EXAMPLE_ACG_BANK  Mirrored high-power and low-power autocorrelograms.

bank = empty_acg_bank('The locking summary file was not found, so the original autocorrelograms are not drawn.');
if isempty(summary_path) || exist(summary_path, 'file') ~= 2
    return
end
try
    stored = load(summary_path, 'power_acg');
catch
    bank.note = 'The locking summary file could not be read.';
    return
end
if isfield(stored, 'power_acg') && has_neuron_curve(stored.power_acg, 'high')
    low_name = '';
    if has_neuron_curve(stored.power_acg, 'low')
        low_name = 'low';
    end
    note = ['High-power and low-power sum-to-1 autocorrelograms, positive lags, both sides averaged.'];
    if isempty(low_name)
        note = [note, ' The summary has no low-power curve.'];
    end
    bank = bank_from_curves(stored.power_acg.all_neurons, stored.power_acg.centers, ...
        'high', low_name, note);
    return
end
try
    stored = load(summary_path, 'locking_acg');
catch
    bank.note = 'The locking summary file could not be read.';
    return
end
if isfield(stored, 'locking_acg') && has_neuron_curve(stored.locking_acg, 'all')
    bank = bank_from_curves(stored.locking_acg.all_neurons, stored.locking_acg.centers, ...
        'all', '', ...
        ['The power-stratum curves were not in the summary. ', ...
        'The high-power row uses the all-runs autocorrelogram, positive lags, both sides averaged.']);
    return
end
bank.note = 'The summary file has no per-neuron autocorrelogram.';
end


function ok = has_neuron_curve(summary, curve_name)
ok = isfield(summary, 'all_neurons') && isfield(summary.all_neurons, curve_name) ...
    && isfield(summary, 'centers') && ~isempty(summary.all_neurons.(curve_name));
end


function bank = empty_acg_bank(note)
bank.lag = zeros(1, 0);
bank.high = zeros(0, 0);
bank.low = zeros(0, 0);
bank.session = {};
bank.cluster_id = zeros(0, 1);
bank.note = note;
end


function bank = bank_from_curves(block, centers, high_name, low_name, note)
bank = empty_acg_bank(note);
centers = double(centers(:).');
high_curves = double(block.(high_name));
if size(high_curves, 2) ~= numel(centers)
    bank.note = 'The autocorrelogram width does not match its lag axis.';
    return
end
[bank.high, bank.lag] = mirror_acg_matrix(high_curves, centers);
bank.low = nan(size(bank.high));
if ~isempty(low_name) && isfield(block, low_name)
    low_curves = double(block.(low_name));
    if size(low_curves, 2) == numel(centers) && size(low_curves, 1) == size(high_curves, 1)
        [bank.low, ~] = mirror_acg_matrix(low_curves, centers);
    end
end
if iscell(block.session)
    bank.session = block.session(:);
else
    bank.session = cellstr(block.session);
end
bank.cluster_id = double(block.cluster_id(:));
end


function [folded, pos_lag] = mirror_acg_matrix(curves, centers)
%MIRROR_ACG_MATRIX  Average each positive lag with its negative-lag partner.

centers = double(centers(:).');
pos = find(centers > 0);
neg = find(centers < 0);
neg = neg(end:-1:1);
n = min(numel(pos), numel(neg));
pos = pos(1:n);
neg = neg(1:n);
if n < 1 || max(abs(centers(pos) + centers(neg))) > 1e-6
    folded = zeros(size(curves, 1), 0);
    pos_lag = zeros(1, 0);
    return
end
folded = (curves(:, pos) + curves(:, neg)) / 2;
pos_lag = centers(pos);
end


function [acg_lag, acg_high, acg_low, found_high, found_low] = example_stratum_curves(bank, session, cluster_id)
acg_lag = bank.lag;
acg_high = nan(1, numel(bank.lag));
acg_low = acg_high;
found_high = false;
found_low = false;
row = find_example_neuron(bank, session, cluster_id);
if isempty(row) || row > size(bank.high, 1)
    return
end
acg_high = bank.high(row, :);
found_high = any(isfinite(acg_high));
if row <= size(bank.low, 1)
    acg_low = bank.low(row, :);
    found_low = any(isfinite(acg_low));
end
end


function row = find_example_neuron(bank, session, cluster_id)
row = [];
if isempty(bank.cluster_id) || ~isfinite(cluster_id)
    return
end
session = value_text(session);
for i = 1:numel(bank.cluster_id)
    if abs(bank.cluster_id(i) - double(cluster_id)) < 1e-6 ...
            && strcmp(value_text(bank.session{i}), session)
        row = i;
        return
    end
end
end


function name = area_display_name(raw)
name = strtrim(value_text(raw));
if isempty(name)
    name = 'area unknown';
end
end


function tf = is_skipped_example_area(raw, skip_name)
tf = strcmpi(strtrim(value_text(raw)), strtrim(skip_name));
end


function [percent, observed, total, label] = area_osc_rate(neuron_area, osc_rows)
%AREA_OSC_RATE  Percent of analysed neurons in each area that are oscillatory.

preferred = {'SC', 'LPAG', 'VLPAG', 'DLPAG', 'DR'};
names = cell(numel(neuron_area), 1);
for i = 1:numel(neuron_area)
    names{i} = area_display_name(neuron_area{i});
end
label = cell(1, 0);
for k = 1:numel(preferred)
    if any(strcmp(names, preferred{k}))
        label{end + 1} = preferred{k}; %#ok<AGROW>
    end
end
for i = 1:numel(names)
    if ~any(strcmp(label, names{i}))
        label{end + 1} = names{i}; %#ok<AGROW>
    end
end
n = numel(label);
observed = zeros(1, n);
total = zeros(1, n);
if isempty(osc_rows)
    osc_names = {};
else
    osc_names = names(osc_rows);
end
for k = 1:n
    total(k) = sum(strcmp(names, label{k}));
    observed(k) = sum(strcmp(osc_names, label{k}));
end
percent = nan(1, n);
has_cells = total > 0;
percent(has_cells) = 100 * observed(has_cells) ./ total(has_cells);
end


function position = example_positions(osc_rows, neuron_area, n_requested, skip_area)
%EXAMPLE_POSITIONS  Oscillatory rows to draw, skipping one area.
%
% position indexes osc_rows. The strongest oscillatory neuron in every
% other area is kept. More neurons are added in modulation order until
% n_requested, and the area representatives are kept even past that count.

if nargin < 3 || isempty(n_requested)
    n_requested = 0;
end
eligible = zeros(0, 1);
for i = 1:numel(osc_rows)
    if ~is_skipped_example_area(neuron_area{osc_rows(i)}, skip_area)
        eligible(end + 1, 1) = i; %#ok<AGROW>
    end
end
covered = cell(1, 0);
reps = zeros(0, 1);
for k = 1:numel(eligible)
    name = area_display_name(neuron_area{osc_rows(eligible(k))});
    if ~any(strcmp(covered, name))
        covered{end + 1} = name; %#ok<AGROW>
        reps(end + 1, 1) = eligible(k); %#ok<AGROW>
    end
end
position = reps(:);
target = max(n_requested, numel(reps));
for k = 1:numel(eligible)
    if numel(position) >= target
        break
    end
    if ~any(position == eligible(k))
        position(end + 1, 1) = eligible(k); %#ok<AGROW>
    end
end
position = sort(position(:));
end


function x_lim = example_lag_limits(lag)
lag = double(lag(isfinite(lag)));
if isempty(lag)
    x_lim = [0 1];
    return
end
span = max(max(lag) - min(lag), eps);
pad = 0.02 * span;
x_lim = [min(lag) - pad, max(lag) + pad];
if min(lag) >= 0
    x_lim(1) = 0;
end
end


function y = smooth_example_acg(x, y, smooth_half_s, skip_abs_lag_s)
%SMOOTH_EXAMPLE_ACG  Same Gaussian as the shuffle-percentile autocorrelogram.
%
% smooth_half_s is the full width used by Analyze_locking_period_acg.
% The standard deviation is one quarter of that width. Lags at and within
% skip_abs_lag_s of zero are left raw, matching smooth_positive_acg.

y = double(y(:)).';
x = double(x(:));
n = min(numel(x), numel(y));
x = x(1:n);
y = y(1:n);
if n < 3 || ~isfinite(smooth_half_s) || smooth_half_s <= 0
    return
end
bin_s = median(diff(x));
if ~isfinite(bin_s) || bin_s <= 0
    return
end
smooth_n = max(1, round(smooth_half_s / bin_s));
if smooth_n <= 1
    return
end
if ~isfinite(skip_abs_lag_s) || skip_abs_lag_s < 0
    skip_abs_lag_s = 0;
end
keep = x > skip_abs_lag_s;
if any(keep)
    y(keep) = gaussian_smooth_acg(y(keep), smooth_n / 4);
end
end


function y_lim = example_acg_ylim(acg_lag, acg_y, lag_limits)
%EXAMPLE_ACG_YLIM  Scale one or more autocorrelograms without the near-zero peak.
%
% acg_y has one curve per column. Every column uses acg_lag.

acg_lag = double(acg_lag(:));
acg_y = example_acg_columns(acg_lag, acg_y);
in_window = acg_lag >= lag_limits(1) & acg_lag <= lag_limits(2);
tail = in_window & acg_lag >= 0.05;
values = acg_y(tail, :);
values = values(isfinite(values(:)));
if numel(values) < 5
    shown = acg_y(in_window, :);
    values = shown(isfinite(shown(:)));
end
if isempty(values)
    y_lim = [0 1];
    return
end
lo = min(values);
hi = max(values);
span = hi - lo;
if span <= 1e-6 * max(abs(hi), 1)
    span = max(abs(hi), eps);
end
pad = 0.08 * span;
y_lim = [lo - pad, hi + pad];
end


function curves = example_acg_columns(acg_lag, acg_y)
%EXAMPLE_ACG_COLUMNS  Curves as columns aligned to acg_lag.

n = numel(acg_lag);
acg_y = double(acg_y);
if isvector(acg_y)
    flat = acg_y(:);
    if numel(flat) == n
        curves = flat;
        return
    end
    if n > 0 && mod(numel(flat), n) == 0
        curves = reshape(flat, n, []);
        return
    end
    curves = nan(n, 1);
    n_copy = min(n, numel(flat));
    curves(1:n_copy) = flat(1:n_copy);
    return
end
if size(acg_y, 1) == n
    curves = acg_y;
    return
end
if size(acg_y, 2) == n
    curves = acg_y.';
    return
end
curves = nan(n, size(acg_y, 2));
n_copy = min(n, size(acg_y, 1));
curves(1:n_copy, :) = acg_y(1:n_copy, :);
end


function row = find_detail_neuron(neuron_session, neuron_cluster_id, session_query, id_query)
%FIND_DETAIL_NEURON  One population row for an example-figure id.

ids = double(neuron_cluster_id(:));
match = abs(ids - double(id_query)) < 1e-6;
session_query = strtrim(char(session_query));
if ~isempty(session_query)
    wanted = lower(session_query);
    for i = 1:numel(match)
        if ~match(i)
            continue
        end
        match(i) = strcmp(lower(strtrim(value_text(neuron_session{i}))), wanted);
    end
end
hits = find(match);
if numel(hits) == 1
    row = hits;
    return
end
if isempty(hits)
    error('Plot_acg_population_nonoscillatory_description:neuronDetail', ...
        'No neuron has id %g. Use the id printed on an example figure.', double(id_query));
end
shown = cell(1, min(8, numel(hits)));
for k = 1:numel(shown)
    shown{k} = value_text(neuron_session{hits(k)});
end
error('Plot_acg_population_nonoscillatory_description:neuronDetail', ...
    'Id %g matches %d neurons (%s). Set detail_session to one of those sessions.', ...
    double(id_query), numel(hits), strjoin(shown, ', '));
end


function file_path = draw_one_neuron_detail(folder, row, session, cluster_id, ...
    area_label, lock_label, group_name, real_lag, real_high, real_low, ...
    found_high, found_low, pct_lag, pct_high, pct_low, feature_table, feature_table_low)
%DRAW_ONE_NEURON_DETAIL  Observed and percentile-logit curves, plus spectra.

high_color = [0.75 0.22 0.18];
low_color = [0.15 0.35 0.70];
real_high_rhythm = rhythm_on_positive(real_high, real_lag, found_high);
real_low_rhythm = rhythm_on_positive(real_low, real_lag, found_low);
pct_high_rhythm = rhythm_on_positive(pct_high, pct_lag, true);
pct_low_rhythm = rhythm_on_positive(pct_low, pct_lag, true);
[gamma_high, diff_high] = component_curves(pct_lag, feature_table, row);
[gamma_low, diff_low] = component_curves(pct_lag, feature_table_low, row);
separate = strcmp(group_name, 'non-oscillatory');
open_full_figure(sprintf('Neuron detail %s id %g', session, cluster_id))
if separate
    tiledlayout(2, 3, 'TileSpacing', 'compact')
    real_high_ax = nexttile;
    draw_detail_acg(real_lag, real_high, high_color, real_high_rhythm, found_high, '')
    title('Observed high power', 'Interpreter', 'none')
    ylabel('Sum-to-1')
    real_low_ax = nexttile;
    draw_detail_acg(real_lag, real_low, low_color, real_low_rhythm, found_low, '')
    title('Observed low power', 'Interpreter', 'none')
    apply_shared_ylim([real_high_ax, real_low_ax], real_lag, ...
        {real_high, real_low}, {real_high_rhythm, real_low_rhythm})
    nexttile
    draw_detail_spectra(real_high_rhythm, real_low_rhythm, high_color, low_color, ...
        'Observed spectrum')
    pct_high_ax = nexttile;
    draw_detail_acg(pct_lag, pct_high, high_color, pct_high_rhythm, true, 'Autocorrelogram')
    draw_component_overlay(pct_lag, gamma_high, diff_high)
    show_detail_legend()
    title({'Percentile logit, high power', rhythm_caption(pct_high_rhythm)}, ...
        'Interpreter', 'none')
    ylabel('Percentile logit')
    pct_low_ax = nexttile;
    draw_detail_acg(pct_lag, pct_low, low_color, pct_low_rhythm, true, 'Autocorrelogram')
    draw_component_overlay(pct_lag, gamma_low, diff_low)
    show_detail_legend()
    title({'Percentile logit, low power', rhythm_caption(pct_low_rhythm)}, ...
        'Interpreter', 'none')
    apply_shared_ylim([pct_high_ax, pct_low_ax], pct_lag, ...
        {pct_high, pct_low, gamma_high, gamma_low, diff_high, diff_low}, ...
        {pct_high_rhythm, pct_low_rhythm})
    nexttile
    draw_detail_spectra(pct_high_rhythm, pct_low_rhythm, high_color, low_color, ...
        'Percentile-logit spectrum')
else
    tiledlayout(2, 2, 'TileSpacing', 'compact')
    real_ax = nexttile;
    hold on
    draw_detail_acg(real_lag, real_high, high_color, real_high_rhythm, found_high, 'High power')
    draw_detail_acg(real_lag, real_low, low_color, real_low_rhythm, found_low, 'Low power')
    title('Observed autocorrelogram', 'Interpreter', 'none')
    ylabel('Sum-to-1')
    show_detail_legend()
    apply_shared_ylim(real_ax, real_lag, {real_high, real_low}, ...
        {real_high_rhythm, real_low_rhythm})
    nexttile
    draw_detail_spectra(real_high_rhythm, real_low_rhythm, high_color, low_color, ...
        'Observed spectrum')
    pct_ax = nexttile;
    hold on
    draw_detail_acg(pct_lag, pct_high, high_color, pct_high_rhythm, true, 'High power')
    draw_detail_acg(pct_lag, pct_low, low_color, pct_low_rhythm, true, 'Low power')
    title({'Percentile logit', ...
        ['High: ', rhythm_caption(pct_high_rhythm)], ...
        ['Low: ', rhythm_caption(pct_low_rhythm)]}, 'Interpreter', 'none')
    ylabel('Percentile logit')
    show_detail_legend()
    apply_shared_ylim(pct_ax, pct_lag, {pct_high, pct_low}, ...
        {pct_high_rhythm, pct_low_rhythm})
    nexttile
    draw_detail_spectra(pct_high_rhythm, pct_low_rhythm, high_color, low_color, ...
        'Percentile-logit spectrum')
end
sgtitle({sprintf('%s, id %g, %s, %s, %s', session, cluster_id, area_label, lock_label, group_name), ...
    'Circles are peaks. Triangles are troughs. The spectrum is the oscillation-score FFT.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
file_path = write_detail_feature_file(folder, session, cluster_id, area_label, ...
    lock_label, group_name, feature_table, feature_table_low, row);
end


function show_detail_legend()
lines = findobj(gca, 'Type', 'line');
keep = gobjects(0);
for k = 1:numel(lines)
    if strcmpi(get(lines(k), 'HandleVisibility'), 'on')
        keep(end + 1) = lines(k); %#ok<AGROW>
    end
end
if isempty(keep)
    return
end
legend(keep(end:-1:1), 'Location', 'northeast', 'Box', 'off')
end


function draw_detail_acg(lag, curve, color, rhythm, found, display_name)
%DRAW_DETAIL_ACG  One autocorrelogram and its peak and trough markers.

if nargin < 6
    display_name = '';
end
if ~found || isempty(curve)
    return
end
lag = double(lag(:)).';
curve = double(curve(:)).';
n = min(numel(lag), numel(curve));
hold on
line_handle = plot(lag(1:n), curve(1:n), 'Color', color, 'LineWidth', 1.4);
if isempty(display_name)
    set(line_handle, 'HandleVisibility', 'off')
else
    set(line_handle, 'DisplayName', display_name)
end
mark_rhythm_extrema(rhythm, color, lag, curve)
xlabel('Lag (s)')
box off
end


function mark_rhythm_extrema(rhythm, color, lag, curve)
if ~isstruct(rhythm)
    return
end
peaks = isfinite(rhythm.PeakLags) & isfinite(rhythm.PeakValues);
troughs = isfinite(rhythm.TroughLags) & isfinite(rhythm.TroughValues);
if any(peaks)
    plot(rhythm.PeakLags(peaks), rhythm.PeakValues(peaks), 'o', ...
        'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 7, ...
        'HandleVisibility', 'off')
    mark_mirrored_extrema(rhythm.PeakLags(peaks), color, lag, curve, 'o')
end
if any(troughs)
    plot(rhythm.TroughLags(troughs), rhythm.TroughValues(troughs), 'v', ...
        'Color', color, 'MarkerFaceColor', 'w', 'MarkerSize', 7, ...
        'HandleVisibility', 'off')
    mark_mirrored_extrema(rhythm.TroughLags(troughs), color, lag, curve, 'v')
end
end


function mark_mirrored_extrema(positive_lags, color, lag, curve, marker)
query = -double(positive_lags(:));
value = curve_at(lag, curve, query);
keep = isfinite(query) & isfinite(value) & query < 0;
if ~any(keep)
    return
end
if strcmp(marker, 'o')
    face = color;
else
    face = 'w';
end
plot(query(keep), value(keep), marker, 'Color', color, ...
    'MarkerFaceColor', face, 'MarkerSize', 7, 'HandleVisibility', 'off')
end


function value = curve_at(lag, curve, query)
lag = double(lag(:));
curve = double(curve(:));
n = min(numel(lag), numel(curve));
ok = isfinite(lag(1:n)) & isfinite(curve(1:n));
value = nan(numel(query), 1);
if nnz(ok) < 2
    return
end
x = lag(ok);
y = curve(ok);
[x, order] = sort(x);
y = y(order);
keep = [true; diff(x) > 0];
if nnz(keep) < 2
    return
end
value = interp1(x(keep), y(keep), double(query(:)), 'linear', nan);
end


function text = rhythm_caption(rhythm)
text = sprintf('peak period %s s, trough period %s s, score %s', ...
    detail_num(rhythm.PeakInterval), detail_num(rhythm.TroughInterval), ...
    detail_num(rhythm.OscillationScore));
end


function text = detail_num(value)
if isempty(value) || ~isscalar(value) || ~isfinite(value)
    text = 'n/a';
    return
end
text = sprintf('%.3g', value);
end


function draw_component_overlay(lag, gamma_y, diff_y)
lag = double(lag(:)).';
hold on
if any(isfinite(gamma_y))
    plot(lag, gamma_y(:).', '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.2, ...
        'DisplayName', 'Gamma')
end
if any(isfinite(diff_y))
    plot(lag, diff_y(:).', ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.4, ...
        'DisplayName', 'Difference of exponentials')
end
end


function draw_detail_spectra(high_rhythm, low_rhythm, high_color, low_color, panel_title)
hold on
drew_high = plot_detail_spectrum(high_rhythm, high_color, 'High power');
drew_low = plot_detail_spectrum(low_rhythm, low_color, 'Low power');
if ~(drew_high || drew_low)
    axis off
    title(panel_title, 'Interpreter', 'none')
    text(0.5, 0.5, 'The spectrum was not estimated.', ...
        'HorizontalAlignment', 'center', 'Interpreter', 'none')
    return
end
yl = ylim;
patch([2 5 5 2], [yl(1) yl(1) yl(2) yl(2)], [0.85 0.85 0.85], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.4, 'HandleVisibility', 'off')
mark_dominant_frequency(high_rhythm, high_color, yl)
mark_dominant_frequency(low_rhythm, low_color, yl)
uistack(findobj(gca, 'Type', 'patch'), 'bottom')
xlabel('Frequency (Hz)')
ylabel('Magnitude')
title({panel_title, 'Gray band is 2-5 Hz. Dashed lines are the band peaks.'}, ...
    'Interpreter', 'none')
show_detail_legend()
box off
end


function drew = plot_detail_spectrum(rhythm, color, display_name)
drew = false;
if ~isstruct(rhythm) || isempty(rhythm.SpectrumFrequencyHz) || isempty(rhythm.SpectrumMagnitude)
    return
end
freq = rhythm.SpectrumFrequencyHz(:);
mag = rhythm.SpectrumMagnitude(:);
n = min(numel(freq), numel(mag));
ok = isfinite(freq(1:n)) & isfinite(mag(1:n));
if ~any(ok)
    return
end
plot(freq(ok), mag(ok), 'Color', color, 'LineWidth', 1.4, 'DisplayName', display_name)
drew = true;
end


function mark_dominant_frequency(rhythm, color, yl)
if ~isstruct(rhythm) || ~isfinite(rhythm.DominantFrequencyHz)
    return
end
plot([rhythm.DominantFrequencyHz, rhythm.DominantFrequencyHz], yl, '--', ...
    'Color', color, 'LineWidth', 1, 'HandleVisibility', 'off')
end


function apply_shared_ylim(axes_handle, lag, curves, rhythms)
lag = double(lag(:));
n = numel(lag);
cols = nan(n, numel(curves));
for k = 1:numel(curves)
    curve = double(curves{k}(:));
    m = min(n, numel(curve));
    cols(1:m, k) = curve(1:m);
end
x_lim = example_lag_limits(lag);
y_lim = example_acg_ylim(lag, cols, x_lim);
extra = zeros(0, 1);
for k = 1:numel(rhythms)
    if ~isstruct(rhythms{k})
        continue
    end
    extra = [extra; rhythms{k}.PeakValues(isfinite(rhythms{k}.PeakValues))]; %#ok<AGROW>
    extra = [extra; rhythms{k}.TroughValues(isfinite(rhythms{k}.TroughValues))]; %#ok<AGROW>
end
if ~isempty(extra)
    y_lim(1) = min(y_lim(1), min(extra));
    y_lim(2) = max(y_lim(2), max(extra));
    span = y_lim(2) - y_lim(1);
    if span <= 1e-6 * max(abs(y_lim(2)), 1)
        span = max(abs(y_lim(2)), 1);
    end
    y_lim = y_lim + [-0.08, 0.08] * span;
end
for k = 1:numel(axes_handle)
    xlim(axes_handle(k), x_lim)
    ylim(axes_handle(k), y_lim)
end
end


function rhythm = rhythm_on_positive(curve, lag, found)
rhythm = empty_detail_rhythm();
if ~found || isempty(curve) || isempty(lag)
    rhythm.note = 'This curve was not available.';
    return
end
curve = double(curve(:)).';
lag = double(lag(:)).';
n = min(numel(curve), numel(lag));
pos = lag(1:n) > 0 & isfinite(lag(1:n));
if nnz(pos) < 10
    rhythm.note = 'Too few positive lags.';
    return
end
try
    scored = quantify_acg_rhythmicity(curve(pos).', lag(pos).');
catch
    rhythm.note = 'The rhythmicity function did not accept this curve.';
    return
end
rhythm.PeakLags = scored.PeakLags;
rhythm.TroughLags = scored.TroughLags;
rhythm.PeakValues = scored.PeakValues;
rhythm.TroughValues = scored.TroughValues;
rhythm.PeakInterval = scored.PeakInterval;
rhythm.TroughInterval = scored.TroughInterval;
rhythm.OscillationScore = scored.OscillationScore;
rhythm.DominantFrequencyHz = scored.DominantFrequencyHz;
rhythm.SpectrumFrequencyHz = scored.SpectrumFrequencyHz;
rhythm.SpectrumMagnitude = scored.SpectrumMagnitude;
end


function rhythm = empty_detail_rhythm()
rhythm = struct( ...
    'PeakLags', nan(2, 1), 'TroughLags', nan(2, 1), ...
    'PeakValues', nan(2, 1), 'TroughValues', nan(2, 1), ...
    'PeakInterval', nan, 'TroughInterval', nan, ...
    'OscillationScore', nan, 'DominantFrequencyHz', nan, ...
    'SpectrumFrequencyHz', zeros(0, 1), 'SpectrumMagnitude', zeros(0, 1), ...
    'note', '');
end


function [gamma_y, diff_y] = component_curves(lag, feature_table, row)
lag = double(lag(:)).';
gamma_y = nan(size(lag));
diff_y = nan(size(lag));
pos = lag > 0 & isfinite(lag);
if ~any(pos) || isempty(feature_table) || row < 1 || row > size(feature_table, 1)
    return
end
t = lag(pos);
amplitude = table_feature_value(feature_table, row, 'GammaAmplitude');
shape = table_feature_value(feature_table, row, 'GammaShape');
scale = table_feature_value(feature_table, row, 'GammaScale');
baseline = table_feature_value(feature_table, row, 'GammaBaseline');
if all(isfinite([amplitude, shape, scale, baseline]))
    gamma_y(pos) = baseline + amplitude * detail_gamma_kernel(t, shape, scale);
end
amplitude = table_feature_value(feature_table, row, 'DiffExpAmplitude');
rise = table_feature_value(feature_table, row, 'DiffExpRise');
decay = table_feature_value(feature_table, row, 'DiffExpDecay');
baseline = table_feature_value(feature_table, row, 'DiffExpBaseline');
if all(isfinite([amplitude, rise, decay, baseline])) && decay > rise
    diff_y(pos) = baseline + amplitude * (exp(-t ./ decay) - exp(-t ./ rise));
end
end


function g = detail_gamma_kernel(t, shape, scale)
log_g = (shape - 1) * log(t) - t ./ scale;
log_g(t <= 0) = -inf;
log_g(log_g > 40) = 40;
g = exp(log_g);
g(~isfinite(g)) = 0;
peak = max(g);
if peak > 0
    g = g / peak;
end
end


function file_path = write_detail_feature_file(folder, session, cluster_id, ...
    area_label, lock_label, group_name, feature_table, feature_table_low, row)
if exist(folder, 'dir') ~= 7
    mkdir(folder);
end
file_path = fullfile(folder, [detail_file_stem(session, cluster_id), '.txt']);
names = detail_feature_names(feature_table, feature_table_low);
fid = fopen(file_path, 'w');
if fid < 0
    error('Plot_acg_population_nonoscillatory_description:neuronDetail', ...
        'Could not write %s.', file_path);
end
cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'Session: %s\n', session);
fprintf(fid, 'Neuron id: %g\n', cluster_id);
fprintf(fid, 'Area: %s\n', area_label);
fprintf(fid, 'Lock: %s\n', lock_label);
fprintf(fid, 'Group: %s\n\n', group_name);
fprintf(fid, '%-42s %14s %14s\n', 'Feature', 'high power', 'low power');
for j = 1:numel(names)
    fprintf(fid, '%-42s %14s %14s\n', names{j}, ...
        feature_cell(table_feature_value(feature_table, row, names{j})), ...
        feature_cell(table_feature_value(feature_table_low, row, names{j})));
end
end


function text = feature_cell(value)
if isempty(value) || ~isscalar(value) || ~isfinite(value)
    text = 'n/a';
    return
end
text = sprintf('%.6g', value);
end


function names = detail_feature_names(feature_table, feature_table_low)
names = feature_names_of(feature_table);
if isempty(names)
    names = feature_names_of(feature_table_low);
end
names = names(~strcmp(names, 'NeuronIndex'));
if all(ismember({'Peak1', 'Peak2'}, names)) && ~any(strcmp(names, 'Peak1 - Peak2'))
    names{end + 1} = 'Peak1 - Peak2'; %#ok<AGROW>
end
end


function names = feature_names_of(feature_table)
names = {};
if isempty(feature_table)
    return
end
try
    names = feature_table.Properties.VariableNames;
catch
    names = {};
end
if ~iscell(names)
    names = {};
end
names = names(:).';
end


function stem = detail_file_stem(session, cluster_id)
raw = sprintf('%s_id_%g', value_text(session), double(cluster_id));
stem = regexprep(raw, '[^\w.-]+', '_');
stem = regexprep(stem, '^_|_$', '');
if isempty(stem)
    stem = 'neuron';
end
end


function text = example_neuron_summary(index, session, cluster_id, area_label, ...
    lock_label, modulation, found_high, found_low, feature_table, feature_table_low, row, names)
header = sprintf('Neuron %d   session %s   id %g   area %s   lock %s   modulation %.4g', ...
    index, session, cluster_id, area_label, lock_label, modulation);
lines = {header};
if ~found_high
    lines{end + 1} = 'High-power autocorrelogram was not matched in the summary file.'; %#ok<AGROW>
end
if ~found_low
    lines{end + 1} = 'Low-power autocorrelogram was not matched in the summary file.'; %#ok<AGROW>
end
lines{end + 1} = sprintf('%-42s %14s %14s', 'Feature', 'high power', 'low power'); %#ok<AGROW>
for j = 1:numel(names)
    high_value = table_feature_value(feature_table, row, names{j});
    low_value = table_feature_value(feature_table_low, row, names{j});
    lines{end + 1} = sprintf('%-42s %14s %14s', names{j}, ...
        stat_num(high_value, '%.4g'), stat_num(low_value, '%.4g')); %#ok<AGROW>
end
lines{end + 1} = ''; %#ok<AGROW>
text = strjoin(lines, newline);
end


function value = table_feature_value(feature_table, row, name)
value = nan;
if isempty(feature_table)
    return
end
if strcmp(name, 'Peak1 - Peak2')
    value = table_feature_value(feature_table, row, 'Peak1') ...
        - table_feature_value(feature_table, row, 'Peak2');
    return
end
names = feature_table.Properties.VariableNames;
if ~ismember(name, names)
    return
end
column = feature_table{row, name};
if isnumeric(column) && isscalar(column) && isfinite(column)
    value = double(column);
end
end


function fig = open_full_figure(name)
%OPEN_FULL_FIGURE  White figure that fills the screen.

fig = figure('Name', name, 'Color', 'w');
make_figure_fullscreen(fig)
end


function make_figure_fullscreen(fig)
set(fig, 'Units', 'normalized', 'OuterPosition', [0 0 1 1])
if isprop(fig, 'WindowState')
    set(fig, 'WindowState', 'maximized')
end
end


function square_plot_boxes(fig)
%SQUARE_PLOT_BOXES  Keep each panel square inside the full-screen figure.

ax = findall(fig, 'Type', 'axes');
for k = 1:numel(ax)
    this_class = class(ax(k));
    if ~isempty(strfind(this_class, 'ColorBar'))
        continue
    end
    tag = '';
    try
        tag = get(ax(k), 'Tag');
    catch
    end
    if strcmpi(tag, 'legend') || strcmpi(tag, 'Colorbar') ...
            || strcmpi(tag, 'wide-bars')
        continue
    end
    try
        axis(ax(k), 'square')
    catch
    end
end
charts = findall(fig, 'Type', 'heatmap');
for k = 1:numel(charts)
    square_chart_position(charts(k))
end
end


function square_chart_position(chart)
try
    pos = get(chart, 'Position');
catch
    return
end
if numel(pos) < 4 || min(pos(3:4)) <= 0
    return
end
side = min(pos(3), pos(4));
pos(1) = pos(1) + (pos(3) - side) / 2;
pos(2) = pos(2) + (pos(4) - side) / 2;
pos(3) = side;
pos(4) = side;
try
    set(chart, 'Position', pos)
catch
end
end


function [checkpoint, lines] = choose_saved_shuffle(folder, n_shuffles, method, count_method)
%CHOOSE_SAVED_SHUFFLE  Newest saved checkpoint for one permutation count.
%
% The standard name is locking_period_acg_shuffle_nN.mat. A locked save
% can sit beside it as _v2, _v3, and so on. When more than one of those
% files exists, the newest modification time is used. An equal time keeps
% the higher version number.

base_name = shuffle_checkpoint_filename(n_shuffles, method, count_method);
[~, base] = fileparts(base_name);
listing = dir(fullfile(folder, [base, '*.mat']));
keep = false(numel(listing), 1);
for i = 1:numel(listing)
    name = listing(i).name;
    exact = strcmp(name, [base, '.mat']);
    versioned = ~isempty(regexp(name, ...
        ['^', regexptranslate('escape', base), '_v\d+\.mat$'], 'once'));
    keep(i) = exact || versioned;
end
listing = listing(keep);
if isempty(listing)
    error('Plot_acg_population_logit:checkpoint', ...
        ['No %d-permutation checkpoint in %s. Expected %s, or a copy ', ...
        'whose name ends in _v2, _v3, and so on.'], ...
        n_shuffles, folder, base_name);
end
stamps = zeros(numel(listing), 1);
versions = zeros(numel(listing), 1);
for i = 1:numel(listing)
    if isfield(listing, 'datenum') && ~isempty(listing(i).datenum)
        stamps(i) = listing(i).datenum;
    else
        stamps(i) = datenum(listing(i).date);
    end
    token = regexp(listing(i).name, '_v(\d+)\.mat$', 'tokens', 'once');
    if isempty(token)
        versions(i) = 1;
    else
        versions(i) = str2double(token{1});
    end
end
[~, order] = sortrows([stamps, versions], [-1, -2]);
listing = listing(order);
stamps = stamps(order);
checkpoint = fullfile(folder, listing(1).name);
lines = { ...
    sprintf('Permutation count requested: %d.', n_shuffles), ...
    sprintf('Checkpoint used: %s', checkpoint), ...
    sprintf('That file was last modified %s.', datestr(stamps(1)))};
if numel(listing) > 1
    lines{end + 1} = sprintf(['More than one %d-permutation checkpoint was found. ', ...
        'The newest file was used.'], n_shuffles); %#ok<AGROW>
    lines{end + 1} = 'Other copies:'; %#ok<AGROW>
    for i = 2:numel(listing)
        lines{end + 1} = sprintf('  %s (modified %s)', ...
            fullfile(folder, listing(i).name), datestr(stamps(i))); %#ok<AGROW>
    end
else
    lines{end + 1} = 'This was the only saved copy of that permutation count.'; %#ok<AGROW>
end
for i = 1:numel(lines)
    fprintf('%s\n', lines{i})
end
end


function lines = struct_parameter_lines(parameters)
if ~isstruct(parameters) || numel(parameters) ~= 1
    lines = {'The checkpoint has no parameter struct.'};
    return
end
fields = fieldnames(parameters);
lines = cell(numel(fields), 1);
for i = 1:numel(fields)
    lines{i} = sprintf('%s: %s', fields{i}, parameter_value_text(parameters.(fields{i})));
end
end


function text = parameter_value_text(value)
if ischar(value)
    text = value;
    return
end
if isstring(value)
    text = strjoin(cellstr(value(:)), ', ');
    return
end
if iscell(value)
    if isempty(value)
        text = '';
        return
    end
    parts = cell(1, numel(value));
    for k = 1:numel(value)
        parts{k} = parameter_value_text(value{k});
    end
    text = strjoin(parts, ', ');
    return
end
if isnumeric(value) || islogical(value)
    value = double(value(:).');
    if isempty(value)
        text = '[]';
    elseif isscalar(value)
        if isfinite(value) && value == round(value) && abs(value) < 1e12
            text = sprintf('%.0f', value);
        else
            text = sprintf('%.6g', value);
        end
    elseif numel(value) <= 8
        text = strtrim(sprintf('%.6g ', value));
    else
        text = sprintf('%.6g ... %.6g (%d values)', value(1), value(end), numel(value));
    end
    return
end
text = class(value);
end


function write_summary_opening(folder, title, body)
%WRITE_SUMMARY_OPENING  Write one summary block and keep it first in the file.

write_summary_section(folder, title, body);
path = fullfile(folder, 'analysis_summary_nonosc_description.txt');
previous = fileread(path);
if ~text_ends_with(previous, newline)
    previous = [previous, newline];
end
starts = regexp(previous, '(?m)^-------\r?\n');
if numel(starts) < 2
    return
end
starts = [starts, numel(previous) + 1];
opening = '';
rest = cell(1, 0);
for k = 1:numel(starts) - 1
    chunk = previous(starts(k):starts(k + 1) - 1);
    lines = regexp(chunk, '\r?\n', 'split');
    this_title = '';
    if numel(lines) >= 2
        this_title = lines{2};
    end
    if strcmp(this_title, title)
        opening = chunk;
    else
        rest{end + 1} = chunk; %#ok<AGROW>
    end
end
if isempty(opening)
    return
end
fid = fopen(path, 'w');
if fid < 0
    error('Plot_acg_population_logit:summary', 'Could not write %s.', path);
end
fwrite(fid, [opening, rest{:}]);
fclose(fid);
end


function text = join_summary_lines(varargin)
%JOIN_SUMMARY_LINES  One summary string from text and from a row or column of lines.

lines = cell(1, 0);
for k = 1:nargin
    piece = varargin{k};
    if iscell(piece)
        piece = piece(:).';
    else
        piece = {piece};
    end
    lines = [lines, piece]; %#ok<AGROW>
end
text = strjoin(lines, newline);
end


function save_script_figure(folder)
%SAVE_SCRIPT_FIGURE  Write the current figure as a vector svg and a jpg.
%
% print -vector keeps every mark as a path. Without it, a figure with
% many elements is stored as an image inside the svg file.

if nargin < 1 || isempty(folder)
    return
end
if exist(folder, 'dir') ~= 7
    mkdir(folder);
end
fig = gcf;
make_figure_fullscreen(fig)
square_plot_boxes(fig)
drawnow
[section_n, figure_n] = next_saved_figure_index();
current_name = strtrim(get(fig, 'Name'));
if isempty(current_name)
    current_name = sprintf('figure %d', double(get(fig, 'Number')));
end
name = saved_figure_file_stem(section_n, figure_n, current_name);
set(fig, 'PaperPositionMode', 'auto')
svg_path = fullfile(folder, [name, '.svg']);
jpg_path = fullfile(folder, [name, '.jpg']);
print(fig, '-vector', '-dsvg', svg_path)
print(fig, jpg_path, '-djpeg', '-r200')
fprintf('Saved %s\n', svg_path)
fprintf('Saved %s\n', jpg_path)
end


function [section_n, figure_n] = next_saved_figure_index()
%NEXT_SAVED_FIGURE_INDEX  Section label and the running figure total.
%
% figure_section and figure_count live in the base workspace. Section 1
% sets the count to zero. Every saved figure adds one, including figures
% saved from a later section.

section_n = base_figure_number('figure_section', 0);
figure_n = base_figure_number('figure_count', 0) + 1;
assignin('base', 'figure_count', figure_n);
end


function value = base_figure_number(name, fallback)
value = fallback;
try
    value = evalin('base', name);
catch
    value = fallback;
end
if ~isscalar(value) || ~isfinite(value)
    value = fallback;
end
value = round(double(value));
end


function name = saved_figure_file_stem(section_n, figure_n, current_name)
%SAVED_FIGURE_FILE_STEM  Section XX Figure YYY, then the current figure name.
%
% YYY is the running total, not the count inside the section.

label = sprintf('Section %02d Figure %03d %s', section_n, figure_n, current_name);
name = regexprep(label, '[^\w]+', '_');
name = regexprep(name, '^_|_$', '');
if isempty(name)
    name = sprintf('Section_%02d_Figure_%03d', section_n, figure_n);
end
name = ['nonosc_description_', name];
end


function write_summary_section(folder, title, body)
%WRITE_SUMMARY_SECTION  Replace one titled block in analysis_summary_nonosc_description.txt.

if nargin < 1 || isempty(folder)
    return
end
if exist(folder, 'dir') ~= 7
    mkdir(folder);
end
if ~text_ends_with(body, newline)
    body = [body, newline];
end
block = ['-------', newline, title, newline, '--', newline, body, newline];
path = fullfile(folder, 'analysis_summary_nonosc_description.txt');
if exist(path, 'file') == 2
    updated = replace_summary_block(fileread(path), title, block);
else
    updated = block;
end
fid = fopen(path, 'w');
if fid < 0
    error('Plot_acg_population_logit:summary', 'Could not write %s.', path);
end
fwrite(fid, updated);
fclose(fid);
fprintf('Wrote %s\n', path)
end


function updated = replace_summary_block(previous, title, block)
%REPLACE_SUMMARY_BLOCK  Swap the block whose title line matches.

if ~text_ends_with(previous, newline)
    previous = [previous, newline];
end
starts = regexp(previous, '(?m)^-------\r?\n');
if isempty(starts)
    updated = [previous, block];
    return
end
starts = [starts, numel(previous) + 1];
kept = cell(1, numel(starts) - 1);
replaced = false;
for k = 1:numel(starts) - 1
    chunk = previous(starts(k):starts(k + 1) - 1);
    lines = regexp(chunk, '\r?\n', 'split');
    this_title = '';
    if numel(lines) >= 2
        this_title = lines{2};
    end
    if strcmp(this_title, title)
        kept{k} = block;
        replaced = true;
    else
        kept{k} = chunk;
    end
end
if ~replaced
    kept{end + 1} = block;
end
updated = [kept{:}];
end


function tf = text_ends_with(text, suffix)
n_suffix = numel(suffix);
tf = numel(text) >= n_suffix && strcmp(text(end - n_suffix + 1:end), suffix);
end


function write_section_2_summary(folder, correlation_names, split_feature_names, ...
    n_neurons, n_complete, ...
    n_excluded, feature_correlation, feature_correlation_p, pca_explained, perplexity_values, ...
    counts_before, counts_after, kmeans_sizes, ward_sizes, ...
    mean_sil_kmeans, mean_sil_ward, cluster_method_label, ...
    kmeans_modulation, ward_modulation, cluster_stats, shown_group)

pca_lines = cell(numel(pca_explained), 1);
cumulative = cumsum(pca_explained(:));
for k = 1:numel(pca_explained)
    pca_lines{k} = sprintf('PC%-2d %7.2f%%    cumulative %7.2f%%', ...
        k, pca_explained(k), cumulative(k));
end
perplexity_text = sprintf('%g ', perplexity_values);
perplexity_text = strtrim(perplexity_text);
write_summary_section(folder, '2. Features kept for the split', join_summary_lines( ...
    ['Output folder: ', folder], ...
    'Figures from this section are saved there as jpg and svg.', ...
    sprintf('Neurons in the feature table: %d', n_neurons), ...
    sprintf('Complete rows used in PCA, t-SNE, and the split: %d', n_complete), ...
    sprintf('Rows excluded for a missing oscillatory feature: %d', n_excluded), ...
    ['Features in the split: ', strjoin(split_feature_names, ', ')], ...
    'PCA, t-SNE, k-means, and Ward use only these oscillatory features.', ...
    'Non-oscillatory features do not define the oscillatory group. They stay in the group comparisons, the counts, the ANOVAs, and the models.', ...
    ['Correlation features, oscillatory and non-oscillatory: ', strjoin(correlation_names, ', ')], ...
    'Pearson correlation of those features. Each pair uses the split rows that have both values.', ...
    sprintf(['The figure color scale runs to %.3f, which is 80%% of the largest absolute correlation off the diagonal. A larger correlation uses the end of the scale.'], ...
        correlation_color_limit(feature_correlation)), ...
    'Correlation r:', ...
    labeled_number_matrix('Feature', correlation_names, correlation_names, feature_correlation, '%.3f'), ...
    'Uncorrected p-value of each correlation:', ...
    labeled_number_matrix('Feature', correlation_names, correlation_names, feature_correlation_p, '%.3g'), ...
    'Each off-diagonal pair, with r and its uncorrected p-value:', ...
    correlation_pair_lines(correlation_names, feature_correlation, feature_correlation_p)))
write_summary_section(folder, '2. PCA', join_summary_lines( ...
    'PCA of the standardized oscillatory features that entered the split.', ...
    'Variance explained:', pca_lines))
write_summary_section(folder, '2. t-SNE', join_summary_lines( ...
    't-SNE of the same standardized oscillatory features. Distance: Euclidean. Seed: 42.', ...
    ['Perplexities: ', perplexity_text]))
write_summary_section(folder, '2. K-means and Ward', join_summary_lines( ...
    'Both splits use two groups. The count figure is drawn before relabeling.', ...
    'K-means by Ward, before relabeling:', ...
    labeled_number_matrix('K-means', {'cluster 1', 'cluster 2'}, ...
        {'Ward 1', 'Ward 2'}, counts_before, '%.0f'), ...
    'After relabeling, cluster 1 is the higher-modulation group in each split.', ...
    sprintf('K-means sizes: cluster 1 = %d, cluster 2 = %d', kmeans_sizes(1), kmeans_sizes(2)), ...
    sprintf('K-means mean standardized modulation: cluster 1 = %.4g, cluster 2 = %.4g', ...
        kmeans_modulation(1), kmeans_modulation(2)), ...
    sprintf('Ward sizes: cluster 1 = %d, cluster 2 = %d', ward_sizes(1), ward_sizes(2)), ...
    sprintf('Ward mean standardized modulation: cluster 1 = %.4g, cluster 2 = %.4g', ...
        ward_modulation(1), ward_modulation(2)), ...
    'K-means by Ward, after relabeling:', ...
    labeled_number_matrix('K-means', {'cluster 1', 'cluster 2'}, ...
        {'Ward 1', 'Ward 2'}, counts_after, '%.0f'), ...
    sprintf('Mean silhouette, Euclidean: k-means = %.4g, Ward = %.4g', ...
        mean_sil_kmeans, mean_sil_ward), ...
    ['The oscillatory group is ', cluster_method_label, ' cluster 1.']))
component_labels = {'oscillatory', 'non-oscillatory'};
for g = 1:numel(component_labels)
    if isempty(cluster_stats) || isempty(shown_group)
        these_rows = cluster_stats([]);
    else
        these_rows = cluster_stats(strcmp(shown_group, component_labels{g}));
    end
    write_summary_section(folder, ...
        ['2. Feature comparison, oscillatory versus non-oscillatory, ', ...
        component_labels{g}, ' features'], ...
        feature_comparison_report(these_rows, 'unpaired'))
end
end


function [feature_table, feature_table_low, source_name] = select_classification_features( ...
    use_observed, percentile_high, percentile_low, observed_high, observed_low, n_neurons)
%SELECT_CLASSIFICATION_FEATURES  Feature tables for the split and the classifiers.

if use_observed
    source_name = 'Gaussian-filtered observed autocorrelogram';
    feature_table = observed_high;
    feature_table_low = observed_low;
    if isempty(feature_table) || size(feature_table, 1) ~= n_neurons ...
            || isempty(feature_table_low) || size(feature_table_low, 1) ~= n_neurons
        error('Plot_acg_population_nonoscillatory_description:classifyFeatures', ...
            ['classify_on_observed_acg is true, but the Gaussian-filtered observed ', ...
            'features do not have one row per neuron. Run section 1 where the locking summary can be read, ', ...
            'or set classify_on_observed_acg to false.']);
    end
else
    source_name = 'percentile logit';
    feature_table = percentile_high;
    feature_table_low = percentile_low;
end
end


function [high_table, low_table, source_name] = power_comparison_features( ...
    use_observed, fallback_high, fallback_low, percentile_high, percentile_low, ...
    observed_high, observed_low, n_shuffles)
%POWER_COMPARISON_FEATURES  High and low tables for the paired feature figures.
%
% The copies are screened here and are not written back onto the
% classification tables.

if use_observed
    source_name = 'Gaussian-filtered observed autocorrelogram';
    high_table = observed_high;
    low_table = observed_low;
else
    source_name = 'percentile logit';
    if ~isempty(percentile_high) && size(percentile_high, 1) > 0 ...
            && ~isempty(percentile_low) && size(percentile_low, 1) > 0
        high_table = percentile_high;
        low_table = percentile_low;
    else
        high_table = fallback_high;
        low_table = fallback_low;
    end
end
if isempty(high_table) || size(high_table, 1) < 1 ...
        || isempty(low_table) || size(low_table, 1) < 1
    error('Plot_acg_population_nonoscillatory_description:powerComparison', ...
        ['The %s features are not available for the high-versus-low comparison. ', ...
        'Run section 1, or change compare_power_on_observed_acg.'], source_name);
end
[high_table, low_table, ~] = screen_extreme_features(high_table, low_table, n_shuffles);
end


function matched = draw_observed_power_pair(high_pop, low_pop, lag, rows, ...
    group_name, n_population, folder)
%DRAW_OBSERVED_POWER_PAIR  High and low observed ACG, image above the mean.

rows = rows(:);
group_high = high_pop(rows, :);
group_low = low_pop(rows, :);
panels = {group_high, group_low};
titles = {'High 25% power', 'Low 25% power'};
image_limit = observed_image_limit(lag, [group_high; group_low]);
x_lim = example_lag_limits(lag);
high_mean = mean(group_high, 1, 'omitnan');
low_mean = mean(group_low, 1, 'omitnan');
y_lim = example_acg_ylim(lag, [high_mean(:), low_mean(:)], x_lim);
means = {high_mean, low_mean};
n = numel(rows);
matched = 0;
for i = 1:n
    if any(isfinite(group_high(i, :))) || any(isfinite(group_low(i, :)))
        matched = matched + 1;
    end
end
open_full_figure(['Observed ACG, ', group_name, ', high and low power'])
for c = 1:2
    subplot(2, 2, c)
    if n < 1
        title({titles{c}, sprintf('%s/n = 0/%d', group_name, n_population)})
        axis off
    elseif n == 1
        imagesc(lag, [0.5 1.5], panels{c})
        ylim([0.5 1.5])
        xlim(x_lim)
        set(gca, 'CLim', image_limit)
        colormap(gca, observed_sequential_map())
        ylabel('Neuron')
        title({titles{c}, sprintf('%s/n = %d/%d', group_name, n, n_population)})
        box off
    else
        imagesc(lag, 1:n, panels{c})
        set(gca, 'YTick', [1 n])
        xlim(x_lim)
        set(gca, 'CLim', image_limit)
        colormap(gca, observed_sequential_map())
        ylabel('Neuron')
        title({titles{c}, sprintf('%s/n = %d/%d', group_name, n, n_population)})
        box off
    end
    if c == 2 && n >= 1
        colorbar
    end
    subplot(2, 2, 2 + c)
    hold on
    if n >= 1
        plot(lag, means{c}, 'k', 'LineWidth', 2.4)
    end
    xlim(x_lim)
    ylim(y_lim)
    xlabel('Lag (s)')
    ylabel('Mean sum-to-1')
    box off
end
figure_group = group_name;
figure_group(1) = upper(figure_group(1));
sgtitle({[figure_group, ' neurons, Gaussian-filtered autocorrelogram'], ...
    'Each image is above its mean. Positive lags, both sides averaged.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
end


function [h, p] = draw_observed_power_difference(high_pop, low_pop, lag, rows, ...
    group_name, n_population, folder)
%DRAW_OBSERVED_POWER_DIFFERENCE  Paired high-minus-low observed ACG.

rows = rows(:);
group_high = high_pop(rows, :);
group_low = low_pop(rows, :);
difference = group_high - group_low;
n = size(difference, 1);
x_lim = example_lag_limits(lag);
image_limit = observed_difference_limit(lag, difference);
mean_difference = mean(difference, 1, 'omitnan');
h = false(1, numel(lag));
p = nan(1, numel(lag));
if n >= 2
    [h, p] = ttest(group_high, group_low);
    h = h(:).';
    p = p(:).';
    if numel(h) ~= numel(lag)
        h = false(1, numel(lag));
        p = nan(1, numel(lag));
    end
end
open_full_figure(['Observed ACG, ', group_name, ', high minus low power'])
subplot(2, 1, 1)
if n < 1
    title('No neurons')
    axis off
elseif n == 1
    imagesc(lag, [0.5 1.5], difference)
    ylim([0.5 1.5])
    xlim(x_lim)
    set(gca, 'CLim', image_limit)
    colormap(gca, observed_diverging_map())
    ylabel('Neuron')
    title({[group_name, ', high 25% power minus low 25% power'], ...
        sprintf('n = %d/%d', n, n_population)})
    colorbar
    box off
else
    imagesc(lag, 1:n, difference)
    set(gca, 'YTick', [1 n])
    xlim(x_lim)
    set(gca, 'CLim', image_limit)
    colormap(gca, observed_diverging_map())
    ylabel('Neuron')
    title({[group_name, ', high 25% power minus low 25% power'], ...
        sprintf('n = %d/%d', n, n_population)})
    colorbar
    box off
end
subplot(2, 1, 2)
hold on
plot(lag([1 end]), [0 0], ':', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off')
if n >= 1 && any(isfinite(mean_difference))
    plot(lag, mean_difference, 'k', 'LineWidth', 1.8)
    significant = h == 1 & isfinite(mean_difference);
    plot(lag(significant), mean_difference(significant), '.', ...
        'Color', [0.7 0.25 0.25], 'MarkerSize', 14)
end
xlim(x_lim)
ylim(observed_difference_mean_limit(mean_difference))
xlabel('Lag (s)')
ylabel('Mean difference')
title('Red marks a paired difference at p < 0.05')
box off
figure_group = group_name;
figure_group(1) = upper(figure_group(1));
sgtitle({[figure_group, ' neurons, high power minus low power'], ...
    'Gaussian-filtered sum-to-1 autocorrelogram.'}, 'Interpreter', 'none')
save_script_figure(folder)
end


function line = observed_difference_line(lag, h, p, group_name, n_group)
n_sig = sum(h(:) == 1);
finite_p = isfinite(p);
if any(finite_p)
    [min_p, local_index] = min(p(finite_p));
    finite_index = find(finite_p);
    min_lag = lag(finite_index(local_index));
    line = sprintf(['%s, n = %d. Paired t-tests across %d lag bins. ', ...
        '%d bins have uncorrected p < 0.05. Smallest uncorrected p = %.4g at lag %.3f s.'], ...
        group_name, n_group, numel(lag), n_sig, min_p, min_lag);
else
    line = sprintf('%s, n = %d. No paired lag test was run.', group_name, n_group);
end
end


function image_limit = observed_image_limit(lag, curves)
lag = double(lag(:)).';
curves = double(curves);
n = min(size(curves, 2), numel(lag));
use = lag(1:n) >= 0.05;
values = curves(:, use);
values = values(isfinite(values(:)));
if isempty(values)
    image_limit = [0 1];
    return
end
lo = min(values);
hi = max(values);
if lo >= 0
    lo = 0;
end
if hi <= lo
    hi = lo + 1;
end
image_limit = [lo, hi];
end


function image_limit = observed_difference_limit(lag, difference)
lag = double(lag(:)).';
difference = double(difference);
n = min(size(difference, 2), numel(lag));
use = lag(1:n) >= 0.05;
values = difference(:, use);
values = values(isfinite(values(:)));
if isempty(values)
    image_limit = [-1 1];
    return
end
peak = max(abs(values));
if ~isfinite(peak) || peak <= 0
    peak = 1;
end
image_limit = [-peak, peak];
end


function y_lim = observed_difference_mean_limit(mean_difference)
values = double(mean_difference(isfinite(mean_difference)));
if isempty(values)
    y_lim = [-1 1];
    return
end
peak = max(abs([values(:); 0]));
if ~isfinite(peak) || peak <= 0
    peak = 1;
end
y_lim = [-1.08, 1.08] * peak;
end


function color_map = observed_sequential_map()
n = 256;
color_map = [linspace(0.97, 0.12, n)', linspace(0.97, 0.32, n)', ...
    linspace(0.97, 0.62, n)'];
end


function color_map = observed_diverging_map()
half = 128;
color_map = [ ...
    linspace(0.15, 0.96, half)', linspace(0.28, 0.96, half)', linspace(0.70, 0.96, half)'; ...
    linspace(0.96, 0.70, half)', linspace(0.96, 0.18, half)', linspace(0.96, 0.18, half)'];
end


function draw_oscillatory_acg_spectra(osc_rows, curves, folder, load_note, ...
    source_line, spectrum_line, pair_title)
%DRAW_OSCILLATORY_ACG_SPECTRA  Mean spectrum of the oscillatory autocorrelograms.
%
% curves holds the all, high, and low autocorrelograms already chosen for
% the other section 4 figures, with lag. The first figure is the all-runs
% spectrum. The second figure stacks the high-power image, the low-power
% image, and both means. Rows follow osc_rows, strongest modulation first.

f_grid = 0.25:0.25:12;
delta_lag = [0.2 0.5];
f_band = [1 / delta_lag(2), 1 / delta_lag(1)];
centers = double(curves.lag(:)).';
n_neurons = size(curves.all, 1);
osc_rows = osc_rows(:);
osc_rows = osc_rows(isfinite(osc_rows) & osc_rows >= 1 & osc_rows <= n_neurons);
if isempty(centers) || size(curves.all, 2) ~= numel(centers) ...
        || size(curves.high, 2) ~= numel(centers) ...
        || size(curves.low, 2) ~= numel(centers)
    note = ['The autocorrelograms do not share one lag axis, ', ...
        'so the spectra were not drawn.'];
    if ~isempty(load_note)
        note = [load_note, ' ', note];
    end
    write_spectrum_skip(folder, note)
    fprintf('%s\n', note)
    return
end
if isempty(osc_rows)
    note = 'No oscillatory neurons, so the autocorrelogram spectra were not drawn.';
    write_spectrum_skip(folder, note)
    fprintf('%s\n', note)
    return
end
all_curves = curves.all(osc_rows, :);
high_curves = curves.high(osc_rows, :);
low_curves = curves.low(osc_rows, :);
all_power = acg_spectrum_stack(all_curves, centers, delta_lag, f_grid);
high_power = acg_spectrum_stack(high_curves, centers, delta_lag, f_grid);
low_power = acg_spectrum_stack(low_curves, centers, delta_lag, f_grid);
spectrum_norm_method = 'none';
[all_norm, all_range] = normalize_spectrum_like_score(all_curves, centers, delta_lag, f_grid, spectrum_norm_method);
[high_norm, high_range] = normalize_spectrum_like_score(high_curves, centers, delta_lag, f_grid, spectrum_norm_method);
[low_norm, low_range] = normalize_spectrum_like_score(low_curves, centers, delta_lag, f_grid, spectrum_norm_method);
all_flat = remove_spectrum_aperiodic(all_power, f_grid);
high_flat = remove_spectrum_aperiodic(high_power, f_grid);
low_flat = remove_spectrum_aperiodic(low_power, f_grid);
norm_range = join_frequency_ranges(all_range, high_range, low_range);
draw_one_spectrum(all_norm, all_flat, f_grid, f_band, norm_range, folder, ...
    'ACG spectrum, oscillatory', source_line, spectrum_line, ...
    [0.15 0.15 0.15], '4. Oscillatory autocorrelogram spectrum', load_note)
draw_power_spectra(high_norm, low_norm, high_flat, low_flat, f_grid, f_band, ...
    norm_range, folder, load_note, spectrum_line, pair_title)
end


function [curves, note] = observed_display_spectra(checkpoint, method, count, ...
    session, cluster_id, n_neurons, smooth_half_s, skip_abs_lag_s)
%OBSERVED_DISPLAY_SPECTRA  Gaussian-filtered curves used by the section 4 figures.
%
% Positive lags are the displayed curves. They are reflected so the folded
% spectrum is the spectrum of that positive side.

curves.all = [];
curves.high = [];
curves.low = [];
curves.lag = [];
if isempty(session) || isempty(cluster_id) || numel(session) ~= n_neurons ...
        || numel(cluster_id) ~= n_neurons
    note = ['Session and neuron id are not in the workspace, ', ...
        'so the observed autocorrelogram spectra were not drawn.'];
    return
end
summary_path = stratum_summary_path(checkpoint, method, count);
[all_curves, all_lag, all_note] = smoothed_observed_named(summary_path, ...
    session, cluster_id, 'all', smooth_half_s, skip_abs_lag_s);
[high_curves, low_curves, pair_lag, pair_note] = smoothed_observed_population( ...
    summary_path, session, cluster_id, smooth_half_s, skip_abs_lag_s);
note = sprintf(['%s %s The spectra use the Gaussian-filtered observed ', ...
    'autocorrelogram, the same curves drawn in the other section 4 figures.'], ...
    all_note, pair_note);
all_lag = double(all_lag(:)).';
pair_lag = double(pair_lag(:)).';
if isempty(all_lag) || isempty(pair_lag) || numel(all_lag) ~= numel(pair_lag) ...
        || max(abs(all_lag - pair_lag)) > 1e-9 ...
        || size(all_curves, 1) ~= n_neurons || size(high_curves, 1) ~= n_neurons ...
        || size(low_curves, 1) ~= n_neurons
    return
end
[curves.all, curves.lag] = reflect_positive_acg(all_curves, all_lag);
[curves.high, ~] = reflect_positive_acg(high_curves, pair_lag);
[curves.low, ~] = reflect_positive_acg(low_curves, pair_lag);
if isempty(curves.lag) || size(curves.all, 2) ~= numel(curves.lag) ...
        || size(curves.high, 2) ~= numel(curves.lag) ...
        || size(curves.low, 2) ~= numel(curves.lag)
    curves.lag = [];
end
end


function write_spectrum_skip(folder, note)
write_summary_section(folder, '4. Oscillatory autocorrelogram spectrum', ...
    join_summary_lines(note))
write_summary_section(folder, ...
    '4. Oscillatory autocorrelogram spectrum, high and low power', ...
    join_summary_lines(note))
end


function draw_one_spectrum(power_stack, flat_stack, f_grid, f_band, norm_range, ...
    folder, figure_name, source_line, spectrum_line, color, summary_title, load_note)
%DRAW_ONE_SPECTRUM  Power beside the aperiodic-removed spectrum.
%
% Each column puts the neuron image above the mean. The left column is
% the selected power: unnormalized, or divided by the full-spectrum mean.
% The right column is the unnormalized power after its aperiodic fit is
% removed.

power_interval = acg_mean_interval(power_stack);
flat_interval = acg_mean_interval(flat_stack);
n = size(power_stack, 1);
n_power = spectrum_row_count(power_stack);
n_flat = spectrum_row_count(flat_stack);
power_label = spectrum_power_label(norm_range);
open_full_figure(figure_name)
subplot(2, 2, 1)
draw_spectrum_image(power_stack, f_grid, 'Neuron', observed_sequential_map())
if n_power >= 1
    colorbar
end
title({source_line, power_label, sprintf('n = %d, with a spectrum %d', n, n_power)})
subplot(2, 2, 2)
draw_spectrum_image(flat_stack, f_grid, 'Neuron', observed_diverging_map(), ...
    spectrum_residual_limit(flat_stack))
if n_flat >= 1
    colorbar
end
title({'Aperiodic removed', sprintf('n = %d, with a spectrum %d', n, n_flat)})
subplot(2, 2, 3)
hold on
power_lim = spectrum_mean_limit(power_interval);
shown_lim = spectrum_shown_limit(power_lim, norm_range);
shade_spectrum_band(f_band, power_lim)
if n_power >= 1
    draw_mean_interval(f_grid, power_interval, color)
end
mark_normalization_range(norm_range, shown_lim, f_grid([1 end]))
xlim(f_grid([1 end]))
ylim(shown_lim)
xlabel('Frequency (Hz)')
ylabel(power_label)
box off
subplot(2, 2, 4)
hold on
flat_lim = spectrum_mean_limit(flat_interval);
shade_spectrum_band(f_band, flat_lim)
if n_flat >= 1
    draw_mean_interval(f_grid, flat_interval, color)
end
xlim(f_grid([1 end]))
ylim(flat_lim)
xlabel('Frequency (Hz)')
ylabel('Log10 power minus aperiodic fit')
box off
sgtitle({source_line, ...
    spectrum_left_caption(norm_range), ...
    'Right: aperiodic fit removed from the unnormalized power.', ...
    'The image is above the mean. The band is the 95% confidence interval. Gold is 2-5 Hz.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
write_summary_section(folder, summary_title, join_summary_lines( ...
    load_note, ...
    source_line, ...
    'Each row is one oscillatory neuron. The order is strongest modulation first.', ...
    spectrum_line, ...
    spectrum_normalization_lines(norm_range), ...
    'The right column is log10 of the unnormalized power minus its aperiodic fit.', ...
    'The aperiodic fit is not given a normalized spectrum.', ...
    'The band is the 95% t confidence interval of the mean at that frequency.', ...
    'A frequency with fewer than two finite neurons has no interval.', ...
    sprintf('Gold band: %.3g to %.3g Hz.', f_band(1), f_band(2)), ...
    sprintf('Oscillatory neurons: %d. Power spectra: %d. Aperiodic-removed spectra: %d.', ...
        n, n_power, n_flat)))
end


function draw_power_spectra(high_power, low_power, high_flat, low_flat, ...
    f_grid, f_band, norm_range, folder, load_note, spectrum_line, pair_title)
%DRAW_POWER_SPECTRA  High, low, and both means, with the aperiodic column.

high_interval = acg_mean_interval(high_power);
low_interval = acg_mean_interval(low_power);
high_flat_interval = acg_mean_interval(high_flat);
low_flat_interval = acg_mean_interval(low_flat);
n = size(high_power, 1);
n_high = spectrum_row_count(high_power);
n_low = spectrum_row_count(low_power);
n_high_flat = spectrum_row_count(high_flat);
n_low_flat = spectrum_row_count(low_flat);
power_limit = spectrum_image_limit([high_power; low_power]);
flat_limit = spectrum_residual_limit([high_flat; low_flat]);
power_lim = spectrum_mean_limit(high_interval, low_interval);
shown_lim = spectrum_shown_limit(power_lim, norm_range);
power_label = spectrum_power_label(norm_range);
flat_lim = spectrum_mean_limit(high_flat_interval, low_flat_interval);
open_full_figure('ACG spectrum, oscillatory, high and low power')
subplot(3, 2, 1)
draw_spectrum_image(high_power, f_grid, 'Neuron', observed_sequential_map(), power_limit)
if n_high >= 1
    colorbar
end
title({'High 25% delta power', power_label, ...
    sprintf('n = %d, with a spectrum %d', n, n_high)})
subplot(3, 2, 2)
draw_spectrum_image(high_flat, f_grid, 'Neuron', observed_diverging_map(), flat_limit)
if n_high_flat >= 1
    colorbar
end
title({'High 25% delta power', 'Aperiodic removed', ...
    sprintf('n = %d, with a spectrum %d', n, n_high_flat)})
subplot(3, 2, 3)
draw_spectrum_image(low_power, f_grid, 'Neuron', observed_sequential_map(), power_limit)
if n_low >= 1
    colorbar
end
title({'Low 25% delta power', power_label, ...
    sprintf('n = %d, with a spectrum %d', n, n_low)})
subplot(3, 2, 4)
draw_spectrum_image(low_flat, f_grid, 'Neuron', observed_diverging_map(), flat_limit)
if n_low_flat >= 1
    colorbar
end
title({'Low 25% delta power', 'Aperiodic removed', ...
    sprintf('n = %d, with a spectrum %d', n, n_low_flat)})
subplot(3, 2, 5)
hold on
shade_spectrum_band(f_band, power_lim)
draw_spectrum_mean(f_grid, high_interval, [0.85 0.25 0.20], 'High 25% power')
draw_spectrum_mean(f_grid, low_interval, [0.20 0.45 0.75], 'Low 25% power')
mark_normalization_range(norm_range, shown_lim, f_grid([1 end]))
xlim(f_grid([1 end]))
ylim(shown_lim)
xlabel('Frequency (Hz)')
ylabel(power_label)
legend('Location', 'northeast')
box off
subplot(3, 2, 6)
hold on
shade_spectrum_band(f_band, flat_lim)
draw_spectrum_mean(f_grid, high_flat_interval, [0.85 0.25 0.20], 'High 25% power')
draw_spectrum_mean(f_grid, low_flat_interval, [0.20 0.45 0.75], 'Low 25% power')
xlim(f_grid([1 end]))
ylim(flat_lim)
xlabel('Frequency (Hz)')
ylabel('Log10 power minus aperiodic fit')
legend('Location', 'northeast')
box off
sgtitle({pair_title, ...
    spectrum_pair_caption(norm_range), ...
    'Right column: the unnormalized power with its aperiodic fit removed.', ...
    'The band around each mean is the 95% confidence interval. The gold band is 2-5 Hz.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
write_summary_section(folder, ...
    '4. Oscillatory autocorrelogram spectrum, high and low power', join_summary_lines( ...
    load_note, ...
    'Oscillatory neurons only. The image order is strongest modulation first.', ...
    'The right column removes the aperiodic fit.', ...
    'High power is the upper image and low power is the middle image. The lower panel draws both means.', ...
    'Each band is the 95% t confidence interval of that mean.', ...
    'The two images in one column share one color range.', ...
    spectrum_line, ...
    spectrum_pair_normalization_lines(norm_range), ...
    'The right column fits the aperiodic component on the unnormalized power.', ...
    sprintf('Gold band: %.3g to %.3g Hz.', f_band(1), f_band(2)), ...
    sprintf(['Oscillatory neurons: %d. High-power spectra: %d. Low-power spectra: %d. ', ...
        'High-power aperiodic-removed spectra: %d. Low-power aperiodic-removed spectra: %d.'], ...
        n, n_high, n_low, n_high_flat, n_low_flat)))
end


function draw_spectrum_image(stack, f_grid, y_label, color_map, image_limit)
n = size(stack, 1);
if n < 1 || ~any(isfinite(stack(:)))
    title('No spectrum')
    axis off
    return
end
if nargin < 5 || isempty(image_limit)
    image_limit = spectrum_image_limit(stack);
end
if n == 1
    imagesc(f_grid, [0.5 1.5], stack)
    ylim([0.5 1.5])
else
    imagesc(f_grid, 1:n, stack)
    set(gca, 'YTick', [1 n])
end
xlim(f_grid([1 end]))
set(gca, 'CLim', image_limit)
colormap(gca, color_map)
xlabel('Frequency (Hz)')
ylabel(y_label)
box off
end


function draw_spectrum_mean(f_grid, interval, color, label)
f_grid = double(f_grid(:)).';
keep = isfinite(interval.mean) & isfinite(interval.low) & isfinite(interval.high);
if any(keep)
    x = f_grid(keep);
    fill([x, fliplr(x)], [interval.low(keep), fliplr(interval.high(keep))], color, ...
        'FaceAlpha', 0.28, 'EdgeColor', 'none', 'HandleVisibility', 'off')
end
plot(f_grid, interval.mean, 'Color', color, 'LineWidth', 2.2, 'DisplayName', label)
end


function shade_spectrum_band(f_band, y_lim)
patch([f_band(1) f_band(2) f_band(2) f_band(1)], ...
    [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], [0.95 0.85 0.40], ...
    'FaceAlpha', 0.35, 'EdgeColor', 'none', 'HandleVisibility', 'off')
end


function f_range = join_frequency_ranges(varargin)
%JOIN_FREQUENCY_RANGES  Smallest and largest frequency across ranges.

values = [];
for k = 1:nargin
    one = double(varargin{k}(:)).';
    if numel(one) == 2 && all(isfinite(one))
        values = [values, one]; %#ok<AGROW>
    end
end
if isempty(values)
    f_range = [nan nan];
    return
end
f_range = [min(values), max(values)];
end


function yes = spectrum_uses_mean(f_range)
yes = numel(f_range) == 2 && all(isfinite(f_range)) && f_range(2) > f_range(1);
end


function label = spectrum_power_label(f_range)
if spectrum_uses_mean(f_range)
    label = 'Power / full-spectrum mean';
    return
end
label = 'Power';
end


function y_lim = spectrum_shown_limit(y_lim, f_range)
if spectrum_uses_mean(f_range)
    y_lim = spectrum_range_headroom(y_lim);
end
end


function caption = spectrum_left_caption(f_range)
if spectrum_uses_mean(f_range)
    caption = ['Left: power divided by the mean of the full spectrum, ', ...
        'as in OscillationScore. The bar names the frequencies in that mean.'];
    return
end
caption = 'Left: power, with no normalization.';
end


function caption = spectrum_pair_caption(f_range)
if spectrum_uses_mean(f_range)
    caption = ['Left column: each tail divided by the mean of its own full spectrum, ', ...
        'as in OscillationScore.'];
    return
end
caption = 'Left column: power, with no normalization.';
end


function lines = spectrum_normalization_lines(f_range)
if spectrum_uses_mean(f_range)
    lines = { ...
        'The left column divides each spectrum by the mean power of its full transform.', ...
        'That mean is the same reference OscillationScore uses for its whole spectrum.', ...
        sprintf('The mean uses %.3g to %.3g Hz. The panel marks that range.', ...
            f_range(1), f_range(2))};
    return
end
lines = {'The left column is power, with no normalization.'};
end


function lines = spectrum_pair_normalization_lines(f_range)
if spectrum_uses_mean(f_range)
    lines = { ...
        'High power and low power are each divided by the mean of their own full spectrum.', ...
        sprintf('That mean uses %.3g to %.3g Hz. The mean panel marks that range.', ...
            f_range(1), f_range(2))};
    return
end
lines = {'High power and low power are plotted with no normalization.'};
end


function y_lim = spectrum_range_headroom(y_lim)
span = y_lim(2) - y_lim(1);
if ~isfinite(span) || span <= 0
    return
end
y_lim(2) = y_lim(2) + 0.18 * span;
end


function mark_normalization_range(f_range, y_lim, visible)
%MARK_NORMALIZATION_RANGE  Bar and label for the frequencies in the mean.
%
% The bar stays inside the plotted frequencies. The label names the full
% range that entered the mean, including frequencies beyond the axis.

if numel(f_range) ~= 2 || any(~isfinite(f_range)) || f_range(2) <= f_range(1)
    return
end
span = y_lim(2) - y_lim(1);
if ~isfinite(span) || span <= 0
    return
end
left = f_range(1);
right = f_range(2);
if numel(visible) == 2 && all(isfinite(visible))
    left = max(left, visible(1));
    right = min(right, visible(2));
end
if ~(right > left)
    return
end
y = y_lim(2) - 0.07 * span;
tick = 0.02 * span;
color = [0.10 0.30 0.55];
plot([left right], [y y], 'Color', color, 'LineWidth', 2.2, ...
    'HandleVisibility', 'off')
plot([left left], [y - tick, y + tick], 'Color', color, ...
    'LineWidth', 1.4, 'HandleVisibility', 'off')
plot([right right], [y - tick, y + tick], 'Color', color, ...
    'LineWidth', 1.4, 'HandleVisibility', 'off')
text(mean([left right]), y - tick, ...
    sprintf('Mean of %.3g-%.3g Hz', f_range(1), f_range(2)), ...
    'Color', color, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', 8, 'Interpreter', 'none', 'HandleVisibility', 'off')
end


function y_lim = spectrum_mean_limit(varargin)
values = 0;
for k = 1:nargin
    interval = varargin{k};
    band = [interval.low, interval.high, interval.mean];
    values = [values, band(isfinite(band))]; %#ok<AGROW>
end
if numel(values) < 2
    y_lim = [0 1];
    return
end
lo = min(values);
hi = max(values);
if hi <= lo
    hi = lo + 1;
end
pad = 0.08 * (hi - lo);
y_lim = [min(0, lo - pad), hi + pad];
end


function image_limit = spectrum_image_limit(stack)
values = double(stack(isfinite(stack)));
if isempty(values)
    image_limit = [0 1];
    return
end
lo = min(values);
hi = max(values);
if lo > 0
    lo = 0;
end
if hi <= lo
    hi = lo + 1;
end
image_limit = [lo, hi];
end


function image_limit = spectrum_residual_limit(stack)
values = double(stack(isfinite(stack)));
if isempty(values)
    image_limit = [-1 1];
    return
end
peak = max(abs(values));
if ~isfinite(peak) || peak <= 0
    peak = 1;
end
image_limit = [-peak, peak];
end


function n = spectrum_row_count(stack)
if isempty(stack)
    n = 0;
    return
end
n = sum(any(isfinite(stack), 2));
end


function style = lock_acg_style(source, y_label, image_limit, color_map, ...
    symmetric_y, file_label)
style.source = source;
style.y_label = y_label;
style.image_limit = image_limit;
style.color_map = color_map;
style.symmetric_y = logical(symmetric_y);
style.file_label = file_label;
end


function draw_lock_type_acg(acg, lag, neuron_type, group_rows, group_name, ...
    folder, style)
%DRAW_LOCK_TYPE_ACG  Mean all-runs curve by lock type, image above the mean.
%
% group_rows selects one population, oscillatory or non-oscillatory.
% A logical mask keeps the population row order. Each column is one lock
% type inside that population. style chooses the percentile logit or the
% Gaussian-filtered observed autocorrelogram.

names = {'Trough', 'Peak', 'Unlocked'};
n_type = numel(names);
lag = double(lag(:)).';
group_rows = selected_population_rows(group_rows, numel(neuron_type));
curves = cell(1, n_type);
intervals = cell(1, n_type);
y_abs = max(abs(style.image_limit));
band_columns = zeros(numel(lag), 0);
for k = 1:n_type
    keep = false(numel(group_rows), 1);
    for i = 1:numel(group_rows)
        keep(i) = strcmp(display_lock_label(neuron_type{group_rows(i)}), names{k});
    end
    curves{k} = acg(group_rows(keep), :);
    intervals{k} = acg_mean_interval(curves{k});
    band = [intervals{k}.low, intervals{k}.high, intervals{k}.mean];
    peak = max(abs(band(isfinite(band))));
    if isfinite(peak)
        y_abs = max(y_abs, peak);
    end
    band_columns = [band_columns, intervals{k}.mean(:), ...
        intervals{k}.low(:), intervals{k}.high(:)]; %#ok<AGROW>
end
if style.symmetric_y
    y_lim = [-1.08, 1.08] * y_abs;
    x_lim = lag([1 end]);
else
    x_lim = example_lag_limits(lag);
    y_lim = example_acg_ylim(lag, band_columns, x_lim);
end
open_full_figure(['ACG by lock type, ', group_name, ', ', style.file_label])
count_lines = cell(1, n_type);
for k = 1:n_type
    this_acg = curves{k};
    n = size(this_acg, 1);
    count_lines{k} = sprintf('%s n = %d', names{k}, n);
    subplot(2, n_type, k)
    if n < 1
        title({names{k}, 'n = 0'})
        axis off
    elseif n == 1
        imagesc(lag, [0.5 1.5], this_acg)
        ylim([0.5 1.5])
        if style.symmetric_y
            axis tight
        end
        xlim(x_lim)
        set(gca, 'CLim', style.image_limit)
        colormap(gca, style.color_map)
        ylabel('Neuron')
        title({names{k}, sprintf('n = %d', n)})
        box off
    else
        imagesc(lag, 1:n, this_acg)
        set(gca, 'YTick', [1 n])
        if style.symmetric_y
            axis tight
        end
        xlim(x_lim)
        set(gca, 'CLim', style.image_limit)
        colormap(gca, style.color_map)
        ylabel('Neuron')
        title({names{k}, sprintf('n = %d', n)})
        box off
    end
    if k == n_type && n >= 1
        colorbar
    end
    subplot(2, n_type, n_type + k)
    hold on
    plot(x_lim, [0 0], ':', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off')
    if n >= 1
        draw_mean_interval(lag, intervals{k}, lock_bar_color(names{k}))
    end
    xlim(x_lim)
    ylim(y_lim)
    xlabel('Lag (s)')
    ylabel(style.y_label)
    box off
end
sgtitle({[style.source, ', ', group_name, ' neurons, by lock type.'], ...
    'The image is above the mean. The band is the 95% confidence interval of the mean.', ...
    'Trough, peak, and unlocked neurons are separate columns. Unclassified neurons are left out.'}, ...
    'Interpreter', 'none')
save_script_figure(folder)
write_summary_section(folder, ['4. Mean autocorrelogram by lock type, ', group_name], ...
    join_summary_lines( ...
    [style.source, ', ', group_name, ' neurons.'], ...
    'Each column is one lock type. The image keeps the population row order.', ...
    'The band is the 95% t confidence interval of the mean at that lag.', ...
    'A lag with fewer than two finite neurons has no interval.', ...
    'Unclassified neurons are left out.', ...
    sprintf('Neurons in this group: %d.', numel(group_rows)), ...
    count_lines))
end


function rows = selected_population_rows(group_rows, n_neurons)
group_rows = group_rows(:);
if islogical(group_rows)
    if numel(group_rows) ~= n_neurons
        error('Plot_acg_population_logit:lockrows', ...
            'The group mask must have one entry per neuron.')
    end
    rows = find(group_rows);
    return
end
if any(~isfinite(group_rows)) || any(group_rows < 1) || any(group_rows > n_neurons)
    error('Plot_acg_population_logit:lockrows', ...
        'A group row is outside the population.')
end
rows = group_rows;
end


function draw_mean_interval(lag, interval, color)
lag = double(lag(:)).';
keep = isfinite(interval.mean) & isfinite(interval.low) & isfinite(interval.high);
if any(keep)
    x = lag(keep);
    fill([x, fliplr(x)], [interval.low(keep), fliplr(interval.high(keep))], color, ...
        'FaceAlpha', 0.28, 'EdgeColor', 'none', 'HandleVisibility', 'off')
end
plot(lag, interval.mean, 'Color', color, 'LineWidth', 2.2, 'HandleVisibility', 'off')
end


function [cycle_n, cycle_r, cycle_p] = draw_power_logit_pair(logit, rows, columns, titles, ...
    group_name, n_group, n_population, lag, color_limit, color_map, ...
    first_peak_lag, first_trough_lag, second_peak_lag, second_trough_lag, ...
    scale_name, order_note, folder)
%DRAW_POWER_LOGIT_PAIR  High-power and low-power logit image above the mean.

n_cols = numel(columns);
n_rows = 2;
cycle_n = nan(1, n_cols);
cycle_r = nan(1, n_cols);
cycle_p = nan(1, n_cols);
y_limit = color_limit;
for c = 1:n_cols
    column_mean = mean(logit.sum.(columns{c})(rows, :), 1, 'omitnan');
    column_peak = max(abs(column_mean(isfinite(column_mean))));
    if isfinite(column_peak)
        y_limit = max(y_limit, column_peak);
    end
end
y_limit = y_limit * 1.08;
open_full_figure(['ACG population logit, ', group_name, ', ', scale_name])
for c = 1:n_cols
    this_logit = logit.sum.(columns{c})(rows, :);
    n = size(this_logit, 1);
    subplot(n_rows, n_cols, c)
    if n < 1
        title({titles{c}, sprintf('%s/n = 0/%d', group_name, n_population)})
        axis off
    elseif n == 1
        imagesc(lag, [0.5 1.5], this_logit)
        ylim([0.5 1.5])
        axis tight
        clim([-color_limit color_limit])
        colormap(gca, color_map)
        ylabel('Neuron')
        title({titles{c}, sprintf('%s/n = %d/%d', group_name, n_group, n_population)})
        box off
    else
        imagesc(lag, 1:n, this_logit)
        set(gca, 'YTick', [1 n])
        axis tight
        clim([-color_limit color_limit])
        colormap(gca, color_map)
        ylabel('Neuron')
        title({titles{c}, sprintf('%s/n = %d/%d', group_name, n_group, n_population)})
        box off
    end
    if c == n_cols && n >= 1
        colorbar
    end
    if n >= 1
        first_diff = mean(this_logit(:, first_peak_lag), 2, 'omitnan') ...
            - mean(this_logit(:, first_trough_lag), 2, 'omitnan');
        second_diff = mean(this_logit(:, second_peak_lag), 2, 'omitnan') ...
            - mean(this_logit(:, second_trough_lag), 2, 'omitnan');
        finite_pair = isfinite(first_diff) & isfinite(second_diff);
        cycle_n(c) = sum(finite_pair);
        if sum(finite_pair) >= 3
            [r_mat, p_mat] = corrcoef(first_diff(finite_pair), second_diff(finite_pair));
            cycle_r(c) = r_mat(1, 2);
            cycle_p(c) = p_mat(1, 2);
        end
    end
    subplot(n_rows, n_cols, n_cols + c)
    hold on
    plot(lag([1 end]), [0 0], ':', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off')
    if n >= 1
        plot(lag, mean(this_logit, 1, 'omitnan'), 'k', 'LineWidth', 2.4)
    end
    xlabel('Lag (s)')
    ylabel('Mean logit')
    ylim([-y_limit y_limit])
    box off
end
figure_group = group_name;
figure_group(1) = upper(figure_group(1));
sgtitle({[figure_group, ' neurons, ', scale_name], order_note}, 'Interpreter', 'none')
save_script_figure(folder)
end


function lines = cycle_summary_lines(titles, cycle_n, cycle_r, cycle_p)
lines = cell(1, numel(titles));
for c = 1:numel(titles)
    if ~isfinite(cycle_r(c))
        lines{c} = sprintf('%-32s n = %.0f    too few neurons for r', ...
            titles{c}, cycle_n(c));
    else
        lines{c} = sprintf('%-32s n = %.0f    r = %.4g    uncorrected p = %.4g', ...
            titles{c}, cycle_n(c), cycle_r(c), cycle_p(c));
    end
end
end


function write_section_4_summary(folder, column_title, cycle_n, cycle_r, cycle_p, ...
    lag, high_vs_low_h, high_vs_low_p, n_osc, ...
    n_osc_high, n_other_high, n_osc_low_pca, n_osc_low_tsne, n_omitted, ...
    embed_perplexity, paired_stats, compare_group, lock_type_label, ...
    type_observed, type_total, type_percent, compare_on_observed)

if nargin < 22 || isempty(compare_on_observed)
    compare_on_observed = false;
end

cycle_lines = cycle_summary_lines(column_title, cycle_n, cycle_r, cycle_p);
n_sig = sum(high_vs_low_h(:) == 1);
finite_p = isfinite(high_vs_low_p);
if any(finite_p)
    [min_p, local_index] = min(high_vs_low_p(finite_p));
    finite_index = find(finite_p);
    min_lag = lag(finite_index(local_index));
    lag_line = sprintf(['Paired t-tests across %d lag bins. %d bins have uncorrected p < 0.05. ', ...
        'Smallest uncorrected p = %.4g at lag %.3f s.'], numel(lag), n_sig, min_p, min_lag);
else
    lag_line = sprintf('No paired lag test was run. Oscillatory neurons: %d.', n_osc);
end
type_lines = cell(1, numel(lock_type_label));
for k = 1:numel(lock_type_label)
    type_lines{k} = sprintf('%-16s %d/%d   %.1f%%', lock_type_label{k}, ...
        type_observed(k), type_total(k), type_percent(k));
end
if compare_on_observed
    image_lines = { ...
        'compare_power_on_observed_acg is true, so the percentile-logit images were not drawn.', ...
        'The mean autocorrelogram in this run is the Gaussian-filtered observed curve.'};
    difference_lines = { ...
        'The lag difference is the Gaussian-filtered observed autocorrelogram, high power minus low power.', ...
        'Each lag is a paired t-test of the same oscillatory neurons.', ...
        'Red points on the figure mark uncorrected p < 0.05.', ...
        'These lag tests are not part of the multiple-comparison correction used for the feature panels.', ...
        lag_line};
    pair_line = ['Paired t-tests on the Gaussian-filtered observed autocorrelogram. ', ...
        'The same oscillatory neurons are compared at high and low power.'];
else
    image_lines = { ...
        'The logit figure is two columns, high power and low power, and two rows, the neuron image and the mean logit.', ...
        'Pearson correlation of the first cycle (peak minus trough) with the second cycle is reported here and is not drawn.', ...
        'The p-values are uncorrected and are not in the Holm-Sidak family.'};
    image_lines = [image_lines, cycle_lines];
    difference_lines = { ...
        'Each lag is a paired t-test of the same oscillatory neurons, high power minus low power, on the percentile logit.', ...
        'Red points on the figure mark uncorrected p < 0.05.', ...
        'These lag tests are not part of the multiple-comparison correction used for the feature panels.', ...
        lag_line};
    pair_line = ['Paired t-tests on the percentile logit. ', ...
        'The same oscillatory neurons are compared at high and low power.'];
end
write_summary_section(folder, '4. Oscillatory logit figure', join_summary_lines( ...
    ['Output folder: ', folder], ...
    'Figures from this section are saved there as jpg and svg.', ...
    image_lines))
write_summary_section(folder, '4. High power minus low power across lag', join_summary_lines( ...
    difference_lines))
write_summary_section(folder, '4. Low-power points in the PCA and t-SNE', join_summary_lines( ...
    'One PCA and one t-SNE are fit on the high-power neurons plus the oscillatory neurons at low power.', ...
    'The oscillatory and non-oscillatory figures, and the lock-type figures, use that shared plane.', ...
    'One PCA figure and one t-SNE figure draw only the high-power neurons. Another pair draws those same points and adds the low-power oscillatory neurons as triangles.', ...
    'Orange is oscillatory at high power. Purple is non-oscillatory at high power. Blue triangles are oscillatory at low power.', ...
    'Green is reserved for unlocked neurons on the lock-type figures.', ...
    sprintf('Oscillatory high power: %d. Other high-power neurons: %d. Oscillatory low power included: %d. Omitted for missing low-power features: %d.', ...
        n_osc_high, n_other_high, n_osc_low_pca, n_omitted), ...
    sprintf('Shared t-SNE perplexity: %g. Low-power rows in that t-SNE: %d.', ...
        embed_perplexity, n_osc_low_tsne)))
component_labels = {'oscillatory', 'non-oscillatory'};
for g = 1:numel(component_labels)
    if isempty(paired_stats) || isempty(compare_group)
        these_rows = paired_stats([]);
    else
        these_rows = paired_stats(strcmp(compare_group, component_labels{g}));
    end
    write_summary_section(folder, ...
        ['4. Feature comparison, high versus low power, ', component_labels{g}, ' features'], ...
        feature_comparison_report(these_rows, 'paired', pair_line))
end
write_summary_section(folder, '4. Oscillatory share of each lock type', join_summary_lines( ...
    'Percent of each lock type that belongs to the oscillatory group.', ...
    'The label is observed/total.', ...
    type_lines))
end


function text = feature_comparison_report(rows, kind, population_line)
label = correction_display_name(two_group_correction_method());
adjusted_line = ['raw p is uncorrected. ', label, ' p is adjusted across the rows in this table.'];
title_line = ['The panel title shows the raw p and the ', label, ' p.'];
keep_line = ['The summary figure keeps a feature when its ', label, ' p is below 0.05.'];
star_line = ['Stars on that figure use the ', label, ' p.'];
if strcmp(kind, 'paired')
    if nargin < 3 || isempty(population_line)
        population_line = 'Paired t-tests. The same oscillatory neurons are compared at high and low power.';
    end
    intro = { ...
        population_line, ...
        't uses the mean of (high - low) and the standard deviation of those differences.', ...
        'df = n - 1.', ...
        'Cohen dz = mean(high - low) / standard deviation of (high - low).', ...
        'Power is the two-sided probability of p < 0.05 if the true effect equals the observed t.', ...
        adjusted_line, ...
        'Oscillatory features and non-oscillatory features are separate tables.', ...
        title_line, ...
        keep_line, ...
        'Its bars are the high-power and low-power means of the within-feature z-score, and the neurons are dots.', ...
        star_line, ...
        'A blank t means fewer than two complete pairs. That row is left out of the correction.'};
    header = sprintf('%-42s %6s %12s %12s %12s %10s %8s %10s %12s %14s %8s', ...
        'Feature', 'n', 'mean high', 'mean low', 'high-low', 't', 'df', ...
        'Cohen dz', 'raw p', [label, ' p'], 'power');
else
    intro = { ...
        'Unpaired equal-variance t-tests. Group 1 is the oscillatory cluster. Group 2 is the other cluster.', ...
        't = (mean 1 - mean 2) / pooled standard error.', ...
        'df = n1 + n2 - 2.', ...
        'Cohen d = (mean 1 - mean 2) / pooled standard deviation.', ...
        'Power is the two-sided probability of p < 0.05 if the true effect equals the observed t.', ...
        adjusted_line, ...
        'Oscillatory features and non-oscillatory features are separate tables.', ...
        title_line, ...
        keep_line, ...
        'Its bars are the group means of the within-feature z-score, and the neurons are dots.', ...
        star_line, ...
        'A blank t means one group has fewer than two finite values. That row is left out of the correction.'};
    header = sprintf('%-42s %-22s %6s %6s %12s %12s %12s %10s %8s %10s %12s %14s %8s', ...
        'Feature', 'role', 'n1', 'n2', 'mean 1', 'mean 2', 'mean 1-2', 't', 'df', ...
        'Cohen d', 'raw p', [label, ' p'], 'power');
end
lines = [intro, {header}];
if isempty(rows)
    lines{end + 1} = 'No feature was compared.';
else
    for j = 1:numel(rows)
        lines{end + 1} = format_feature_row(rows(j), kind); %#ok<AGROW>
    end
end
text = strjoin(lines, newline);
end


function line = format_feature_row(row, kind)
if strcmp(kind, 'paired')
    line = sprintf('%-42s %6s %12s %12s %12s %10s %8s %10s %12s %14s %8s', ...
        row.feature, stat_num(row.n1, '%.0f'), stat_num(row.mean1, '%.4g'), ...
        stat_num(row.mean2, '%.4g'), stat_num(row.difference, '%.4g'), ...
        stat_num(row.t, '%.4g'), stat_num(row.df, '%.0f'), ...
        stat_num(row.effect, '%.4g'), stat_num(row.raw_p, '%.4g'), ...
        stat_num(row.holm_p, '%.4g'), stat_num(row.power, '%.3f'));
else
    line = sprintf('%-42s %-22s %6s %6s %12s %12s %12s %10s %8s %10s %12s %14s %8s', ...
        row.feature, row.role, stat_num(row.n1, '%.0f'), stat_num(row.n2, '%.0f'), ...
        stat_num(row.mean1, '%.4g'), stat_num(row.mean2, '%.4g'), ...
        stat_num(row.difference, '%.4g'), stat_num(row.t, '%.4g'), ...
        stat_num(row.df, '%.0f'), stat_num(row.effect, '%.4g'), ...
        stat_num(row.raw_p, '%.4g'), stat_num(row.holm_p, '%.4g'), ...
        stat_num(row.power, '%.3f'));
end
end


function text = stat_num(value, fmt)
if isempty(value) || isnan(value)
    text = '';
    return
end
text = sprintf(fmt, value);
end


function text = labeled_number_matrix(corner, row_labels, col_labels, values, fmt)
header = sprintf('%-16s', corner);
for c = 1:numel(col_labels)
    header = [header, sprintf('%12s', col_labels{c})]; %#ok<AGROW>
end
lines = {header};
for r = 1:numel(row_labels)
    line = sprintf('%-16s', row_labels{r});
    for c = 1:numel(col_labels)
        line = [line, sprintf('%12s', sprintf(fmt, values(r, c)))]; %#ok<AGROW>
    end
    lines{end + 1} = line; %#ok<AGROW>
end
text = strjoin(lines, newline);
end


function s = empty_feature_stats()
s = struct('feature', '', 'role', '', 'n1', 0, 'n2', 0, ...
    'mean1', nan, 'mean2', nan, 'difference', nan, ...
    't', nan, 'df', nan, 'effect', nan, ...
    'raw_p', nan, 'holm_p', nan, 'power', nan);
end


function s = compare_two_samples(y1, y2, mode)
%COMPARE_TWO_SAMPLES  t, df, effect size, raw p, and observed power.

s = empty_feature_stats();
y1 = y1(:);
y2 = y2(:);
if strcmp(mode, 'paired')
    pair = isfinite(y1) & isfinite(y2);
    y1 = y1(pair);
    y2 = y2(pair);
else
    y1 = y1(isfinite(y1));
    y2 = y2(isfinite(y2));
end
s.n1 = numel(y1);
s.n2 = numel(y2);
if s.n1 > 0
    s.mean1 = mean(y1);
end
if s.n2 > 0
    s.mean2 = mean(y2);
end
if strcmp(mode, 'paired')
    if s.n1 < 2
        return
    end
    difference = y1 - y2;
    s.difference = mean(difference);
    s.df = s.n1 - 1;
    sd_difference = std(difference, 0);
    s = fill_t_effect(s, s.difference, sd_difference, s.df, 1 / s.n1);
    return
end
if isfinite(s.mean1) && isfinite(s.mean2)
    s.difference = s.mean1 - s.mean2;
end
if s.n1 < 2 || s.n2 < 2
    return
end
s.df = s.n1 + s.n2 - 2;
pooled_variance = ((s.n1 - 1) * var(y1, 0) + (s.n2 - 1) * var(y2, 0)) / s.df;
if pooled_variance < 0
    pooled_variance = 0;
end
s = fill_t_effect(s, s.difference, sqrt(pooled_variance), s.df, 1 / s.n1 + 1 / s.n2);
end


function s = fill_t_effect(s, difference, scale, df, variance_factor)
%FILL_T_EFFECT  Shared t, effect size, p, and power for one comparison.
%
% scale is the pooled standard deviation, or the standard deviation of
% the paired differences. variance_factor is 1/n1+1/n2, or 1/n for pairs.

if scale == 0
    if difference == 0
        s.t = 0;
        s.effect = 0;
        s.raw_p = 1;
        s.power = observed_t_power(0, df);
    else
        s.t = sign(difference) * inf;
        s.effect = s.t;
        s.raw_p = 0;
        s.power = 1;
    end
    return
end
s.effect = difference / scale;
s.t = difference / (scale * sqrt(variance_factor));
s.raw_p = two_sided_t_p(s.t, df);
s.power = observed_t_power(s.t, df);
end


function p = two_sided_t_p(tstat, df)
if ~isfinite(df) || df <= 0
    p = nan;
    return
end
if ~isfinite(tstat)
    p = 0;
    return
end
if tstat == 0
    p = 1;
    return
end
x = df / (df + tstat ^ 2);
p = betainc(x, df / 2, 0.5);
p = min(max(p, 0), 1);
end


function tc = t_critical(tail_p, df)
x = betaincinv(2 * tail_p, df / 2, 0.5);
tc = sqrt(df * (1 - x) / x);
end


function power = observed_t_power(tstat, df)
%OBSERVED_T_POWER  Two-sided power at alpha 0.05 for the observed t.

if ~isfinite(df) || df <= 0
    power = nan;
    return
end
if ~isfinite(tstat)
    power = 1;
    return
end
tcrit = t_critical(0.025, df);
power = noncentral_t_cdf(-tcrit, df, tstat) + (1 - noncentral_t_cdf(tcrit, df, tstat));
power = min(max(power, 0), 1);
end


function cdf = noncentral_t_cdf(t, df, ncp)
%NONCENTRAL_T_CDF  Probability integral of the noncentral t distribution.

if ~isfinite(df) || df <= 0 || ~isfinite(ncp)
    cdf = nan;
    return
end
if t == inf
    cdf = 1;
    return
end
if t == -inf
    cdf = 0;
    return
end
vmax = df + 20 * sqrt(2 * df) + 80;
n_points = 20000;
step = vmax / n_points;
v = ((1:n_points) - 0.5) * step;
log_pdf = (df / 2 - 1) * log(v) - v / 2 - (df / 2) * log(2) - gammaln(df / 2);
z = t * sqrt(v / df) - ncp;
phi = 0.5 * erfc(-z / sqrt(2));
cdf = sum(phi .* exp(log_pdf)) * step;
cdf = min(max(cdf, 0), 1);
end
