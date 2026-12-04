%% Estimate_play_session_lpag_animal_gaussian_centers
% Mid-LPAG periodic bumps, fit per animal and leaving one animal out.
%
% Analyse_play_session_lpag_spectra.m pools every mid-LPAG Fourier bump
% and fits a Gaussian mixture to the bump means. Each bump is a FOOOF
% Gaussian: center frequency (the mean), amplitude (height in log10
% power), and standard deviation. This script keeps that representation
% and repeats the same BIC search twice:
%   1. once on each animal, pooling that animal's recording days and shanks
%   2. once with each animal removed and every other animal kept
% The pooled sample is fit again with the same code so its selected count
% can be compared with those splits. BIC still chooses among at most 10
% Gaussians. The delta band is 1-4 Hz. A component centered below 8 Hz is
% judged with the same weight, Ashman D, and BIC-improvement rule as the
% pooled analysis.
%
% The spectra and FOOOF fits are not recomputed. Run
% Estimate_play_session_lpag_spectra.m first. Run add_repo_paths once in
% this MATLAB session. Then run
% Analyse_play_session_lpag_animal_gaussian_centers.m to draw the fits.
%
% An interrupted run is continued from
% play_session_lpag_animal_gaussian_center_mixtures.mat. A split whose
% saved centers still match is kept.

%% Sample, spectrum, and model selection
saving_folder = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology\Data\' ...
    'Analysis results\psth power by frequency and behavior'];

% Fourier is the spectrum used for the pooled mid-LPAG mixture.
%   spectral_method = 'Welch';
spectral_method = 'Fourier';

% The all-animal fit uses the same search as the two splits.
fit_pooled = true;

% true keeps a finished split whose centers are unchanged.
resume_partial_fit = true;

% Same delta band and low-frequency cutoff as the pooled analysis.
delta_band = [1 4];
low_frequency_threshold_hz = 8;
histogram_bin_hz = 1;

% The cap is 10, not the 20 used for the regional mixtures, so each
% split searches the same component counts as the pooled mid-LPAG fit.
mixture_options = struct( ...
    'max_components', 10, ...
    'replicates', 50, ...
    'max_iter', 2000, ...
    'regularization', 1e-4, ...
    'minimum_observations_per_component', 5, ...
    'minimum_effective_membership', 3, ...
    'random_seed', 1);

fit_options = struct( ...
    'delta_band', delta_band, ...
    'threshold_hz', low_frequency_threshold_hz, ...
    'mixture', mixture_options);
fit_options = lpag_center_mixture_options(fit_options);

input_file = fullfile(saving_folder, ...
    'play_session_lpag_periodic_aperiodic_spectra.mat');
output_file = fullfile(saving_folder, ...
    'play_session_lpag_animal_gaussian_center_mixtures.mat');
if exist(input_file, 'file') ~= 2
    error(['No mid-LPAG spectra at %s. Run ' ...
        'Estimate_play_session_lpag_spectra.m first.'], input_file);
end

%% Load the saved periodic bumps
fprintf('Loading %s\n', input_file);
drawnow;
loaded = load(input_file, 'play_session_lpag_spectra');
if ~isfield(loaded, 'play_session_lpag_spectra') || ...
        isempty(loaded.play_session_lpag_spectra)
    error(['%s has no play_session_lpag_spectra.'], input_file);
end
play_session_lpag_spectra = loaded.play_session_lpag_spectra;
clear loaded
frequency = spectrum_frequency(play_session_lpag_spectra);
bump_table = lpag_periodic_bump_table( ...
    play_session_lpag_spectra, spectral_method);
clear play_session_lpag_spectra
groups = lpag_center_mixture_splits(bump_table);
fprintf(['%d %s bumps from %d animals. Per-animal fits: %d. ' ...
    'Leave-one-animal-out fits: %d.\n'], ...
    height(bump_table), spectral_method, numel(groups.animals), ...
    numel(groups.per_animal), numel(groups.leave_one_animal_out));
drawnow;

%% Resume finished splits when the centers still match
saved_splits = repmat(groups.pooled, 0, 1);
settings_match = false;
if resume_partial_fit && exist(output_file, 'file') == 2
    fprintf('Checking %s for finished splits.\n', output_file);
    drawnow;
    loaded_result = load(output_file, 'lpag_animal_gaussian_centers');
    if isfield(loaded_result, 'lpag_animal_gaussian_centers') && ...
            saved_settings_match( ...
            loaded_result.lpag_animal_gaussian_centers, fit_options, ...
            spectral_method)
        saved_splits = saved_split_list( ...
            loaded_result.lpag_animal_gaussian_centers);
        settings_match = true;
        fprintf(['Resuming. A split is kept only when its saved ' ...
            'centers match the bumps loaded now.\n']);
    else
        fprintf(['Saved settings differ, or the file has no mixture ' ...
            'result. Every split will be fit.\n']);
    end
    drawnow;
end

result = struct();
result.spectral_method = spectral_method;
result.group_unit = 'animal';
result.delta_band = fit_options.delta_band;
result.threshold_hz = fit_options.threshold_hz;
result.minimum_component_weight = fit_options.minimum_component_weight;
result.minimum_ashman_d = fit_options.minimum_ashman_d;
result.minimum_bic_improvement = fit_options.minimum_bic_improvement;
result.histogram_bin_hz = histogram_bin_hz;
result.mixture_options = fit_options.mixture;
result.frequency = frequency;
result.bump_table = bump_table;
result.animals = groups.animals;
result.per_animal = keep_saved_fits(groups.per_animal, saved_splits);
result.leave_one_animal_out = keep_saved_fits( ...
    groups.leave_one_animal_out, saved_splits);
result.pooled = [];
result.fit_pooled = fit_pooled;
result.summary = table();
result.component_summary = table();
if fit_pooled
    result.pooled = keep_saved_fits(groups.pooled, saved_splits);
end
if settings_match || exist(output_file, 'file') ~= 2
    save_lpag_animal_result(output_file, result);
end

%% Fit each animal, then each leave-one-out sample
frequency_limits = frequency([1 end]);
result.per_animal = fit_lpag_splits(result.per_animal, ...
    frequency_limits, fit_options, output_file, result, 'per_animal');
result.leave_one_animal_out = fit_lpag_splits( ...
    result.leave_one_animal_out, frequency_limits, fit_options, ...
    output_file, result, 'leave_one_animal_out');
if fit_pooled
    result.pooled = fit_lpag_splits(result.pooled, frequency_limits, ...
        fit_options, output_file, result, 'pooled');
end

[result.summary, result.component_summary] = ...
    lpag_center_mixture_summary(splits_in_result(result));
save_lpag_animal_result(output_file, result);
fprintf('\nMid-LPAG Gaussian-center mixtures:\n');
disp(result.summary)
disp(['Saved ', output_file])

function frequency = spectrum_frequency(play_session_lpag_spectra)
frequency = [];
for recording_n = 1:numel(play_session_lpag_spectra)
    recording = play_session_lpag_spectra(recording_n);
    if ~isfield(recording, 'frequency') || isempty(recording.frequency)
        continue
    end
    this_frequency = recording.frequency(:).';
    if isempty(frequency)
        frequency = this_frequency;
    elseif numel(frequency) ~= numel(this_frequency) || ...
            max(abs(frequency - this_frequency)) > 1e-9
        error('lpagAnimalGaussianCenters:frequency', ...
            'Frequency grids differ between saved recordings.');
    end
end
if isempty(frequency)
    frequency = 0.1:0.1:40;
end
end

function match = saved_settings_match(saved, fit_options, spectral_method)
match = isstruct(saved) && isfield(saved, 'mixture_options') && ...
    isequaln(saved.mixture_options, fit_options.mixture) && ...
    isfield(saved, 'delta_band') && ...
    isequal(saved.delta_band, fit_options.delta_band) && ...
    isfield(saved, 'threshold_hz') && ...
    isequal(saved.threshold_hz, fit_options.threshold_hz) && ...
    isfield(saved, 'minimum_component_weight') && ...
    isequal(saved.minimum_component_weight, ...
        fit_options.minimum_component_weight) && ...
    isfield(saved, 'minimum_ashman_d') && ...
    isequal(saved.minimum_ashman_d, fit_options.minimum_ashman_d) && ...
    isfield(saved, 'minimum_bic_improvement') && ...
    isequal(saved.minimum_bic_improvement, ...
        fit_options.minimum_bic_improvement) && ...
    isfield(saved, 'spectral_method') && ...
    strcmp(saved.spectral_method, spectral_method);
end

function saved_splits = saved_split_list(saved)
saved_splits = saved.per_animal(:);
if isfield(saved, 'leave_one_animal_out') && ...
        ~isempty(saved.leave_one_animal_out)
    saved_splits = [saved_splits; saved.leave_one_animal_out(:)];
end
if isfield(saved, 'pooled') && isstruct(saved.pooled) && ...
        ~isempty(saved.pooled)
    saved_splits = [saved_splits; saved.pooled(:)];
end
end

function splits = keep_saved_fits(splits, saved_splits)
for split_n = 1:numel(splits)
    kept = reusable_fit(saved_splits, splits(split_n).name, ...
        splits(split_n).centers(:));
    if ~isempty(kept)
        splits(split_n).fit = kept;
    end
end
end

function splits = fit_lpag_splits(splits, frequency_limits, ...
        fit_options, output_file, result, field_name)
for split_n = 1:numel(splits)
    if split_already_fit(splits(split_n))
        fprintf('%s: saved fit kept.\n', splits(split_n).name);
        report_lpag_split(splits(split_n));
        continue
    end
    these_options = fit_options;
    these_options.progress_label = splits(split_n).name;
    splits(split_n).fit = fit_lpag_center_mixture( ...
        splits(split_n).centers(:), splits(split_n).amplitudes(:), ...
        splits(split_n).gaussian_sds(:), frequency_limits, these_options);
    report_lpag_split(splits(split_n));
    result.(field_name) = splits;
    save_lpag_animal_result(output_file, result);
    drawnow;
end
end

function ready = split_already_fit(split)
ready = isfield(split, 'fit') && isstruct(split.fit) && ...
    isfield(split.fit, 'status') && ~isempty(split.fit.status) && ...
    ~strcmp(split.fit.status, 'not fitted');
end

function kept = reusable_fit(saved_splits, name, centers)
kept = [];
if isempty(saved_splits)
    return
end
for split_n = 1:numel(saved_splits)
    if ~isfield(saved_splits(split_n), 'name') || ...
            ~strcmp(saved_splits(split_n).name, name)
        continue
    end
    if ~isfield(saved_splits(split_n), 'fit') || ...
            ~isstruct(saved_splits(split_n).fit)
        return
    end
    candidate = saved_splits(split_n).fit;
    if ~isfield(candidate, 'status') || ...
            strcmp(candidate.status, 'not fitted') || ...
            ~isfield(candidate, 'center_frequencies')
        return
    end
    saved_centers = double(candidate.center_frequencies(:));
    centers = double(centers(:));
    if numel(saved_centers) ~= numel(centers) || ...
            (~isempty(centers) && max(abs(saved_centers - centers)) > 1e-9)
        return
    end
    kept = candidate;
    return
end
end

function save_lpag_animal_result(output_file, result)
lpag_animal_gaussian_centers = result; %#ok<NASGU>
save(output_file, 'lpag_animal_gaussian_centers', '-v7.3');
end

function splits = splits_in_result(result)
splits = result.per_animal(:);
if ~isempty(result.leave_one_animal_out)
    splits = [splits; result.leave_one_animal_out(:)];
end
if isstruct(result.pooled) && ~isempty(result.pooled)
    splits = [splits; result.pooled(:)];
end
end

function report_lpag_split(split)
if ~isfield(split, 'fit') || ~isstruct(split.fit)
    fprintf('%s: not fitted.\n', split.name);
    return
end
if isfield(split.fit, 'conclusion') && ~isempty(split.fit.conclusion)
    fprintf('%s: %s\n', split.name, split.fit.conclusion);
else
    fprintf('%s: %s\n', split.name, split.fit.status);
end
if isfield(split.fit, 'status') && strcmp(split.fit.status, 'fitted') && ...
        isfield(split.fit, 'best_component_table')
    disp(split.fit.best_component_table)
end
end
