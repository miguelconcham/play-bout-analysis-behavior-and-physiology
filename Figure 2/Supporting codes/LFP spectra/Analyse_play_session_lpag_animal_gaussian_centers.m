%% Analyse_play_session_lpag_animal_gaussian_centers
% Draw the per-animal and leave-one-animal-out mid-LPAG mixtures saved by
% Estimate_play_session_lpag_animal_gaussian_centers.m.
%
% Each row is one split. The left panel is BIC and AIC across the number
% of Gaussians. The middle panel is the distribution of bump means and
% the selected mixture. The blue band is the delta range. The right panel
% is FOOOF amplitude against center frequency, colored by the selected
% component. A separate figure shows the BIC choice for every animal and
% every leave-one-out sample. Blue means the selected mixture has a
% component centered in delta.

%% Saved mixtures
saving_folder = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology\Data\' ...
    'Analysis results\psth power by frequency and behavior'];

% A bump is colored as a member of a component when that posterior is at
% least this value and strictly higher than the others.
minimum_assignment_posterior = 0.5;
amplitude_confidence_level = 0.95;

output_file = fullfile(saving_folder, ...
    'play_session_lpag_animal_gaussian_center_mixtures.mat');
if exist(output_file, 'file') ~= 2
    error(['No saved animal mixtures at %s. Run ' ...
        'Estimate_play_session_lpag_animal_gaussian_centers.m first.'], ...
        output_file);
end
loaded = load(output_file, 'lpag_animal_gaussian_centers');
if ~isfield(loaded, 'lpag_animal_gaussian_centers')
    error('lpagAnimalGaussianCenters:savedFile', ...
        '%s has no lpag_animal_gaussian_centers.', output_file);
end
result = loaded.lpag_animal_gaussian_centers;
splits = splits_in_result(result);
[summary, components] = lpag_center_mixture_summary(splits);
fprintf('Mid-LPAG Gaussian-center mixtures:\n');
disp(summary);
if ~isempty(components)
    disp(components)
end
for split_n = 1:numel(splits)
    report_saved_split(splits(split_n));
end

frequency_limits = frequency_limits_of(result);
threshold_hz = 8;
if isfield(result, 'threshold_hz') && ~isempty(result.threshold_hz)
    threshold_hz = result.threshold_hz;
end
delta_band = [1 4];
if isfield(result, 'delta_band') && ~isempty(result.delta_band)
    delta_band = result.delta_band;
end
histogram_bin_hz = 1;
if isfield(result, 'histogram_bin_hz') && ~isempty(result.histogram_bin_hz)
    histogram_bin_hz = result.histogram_bin_hz;
end
spectral_method = 'Fourier';
if isfield(result, 'spectral_method') && ~isempty(result.spectral_method)
    spectral_method = char(string(result.spectral_method));
end
group_noun = 'animal';
if isfield(result, 'group_unit') && ~isempty(result.group_unit)
    group_noun = char(string(result.group_unit));
end

if isfield(result, 'per_animal') && ~isempty(result.per_animal)
    draw_lpag_splits(result.per_animal, frequency_limits, threshold_hz, ...
        delta_band, histogram_bin_hz, spectral_method, ...
        minimum_assignment_posterior, amplitude_confidence_level, ...
        'animal', 'Mid-LPAG Gaussian centers per animal');
end
if isfield(result, 'leave_one_animal_out') && ...
        ~isempty(result.leave_one_animal_out)
    draw_lpag_splits(result.leave_one_animal_out, frequency_limits, ...
        threshold_hz, delta_band, histogram_bin_hz, spectral_method, ...
        minimum_assignment_posterior, amplitude_confidence_level, ...
        'left-out animal', ...
        'Mid-LPAG Gaussian centers leave one animal out');
end
if isfield(result, 'pooled') && isstruct(result.pooled) && ...
        ~isempty(result.pooled)
    draw_lpag_splits(result.pooled, frequency_limits, threshold_hz, ...
        delta_band, histogram_bin_hz, spectral_method, ...
        minimum_assignment_posterior, amplitude_confidence_level, ...
        'sample', 'Mid-LPAG Gaussian centers, all animals');
end
plot_lpag_mixture_counts(summary, group_noun);

function draw_lpag_splits(splits, frequency_limits, threshold_hz, ...
        delta_band, histogram_bin_hz, spectral_method, ...
        minimum_assignment_posterior, amplitude_confidence_level, ...
        row_label, figure_name)
rows = lpag_mixture_plot_rows(splits);
if isempty(rows)
    return
end
% The regional plot takes eight inputs. The figure name, row label, and
% delta band are applied afterward so this script does not depend on a
% later optional argument.
figure_handle = plot_region_gaussian_centers(rows, frequency_limits, ...
    'BIC', threshold_hz, histogram_bin_hz, spectral_method, ...
    minimum_assignment_posterior, amplitude_confidence_level);
set(figure_handle, 'Name', figure_name);
sgtitle(animal_mixture_title(spectral_method, row_label));
shade_delta_on_density_axes(figure_handle, delta_band);
end

function title_text = animal_mixture_title(spectral_method, row_label)
if isempty(spectral_method)
    title_text = sprintf( ...
        ['Gaussian bump centers and heights by %s | ' ...
        'BIC selects the mixture'], row_label);
else
    title_text = sprintf( ...
        ['%s Gaussian bump centers and heights by %s | ' ...
        'BIC selects the mixture'], spectral_method, row_label);
end
end

function shade_delta_on_density_axes(figure_handle, delta_band)
if isempty(delta_band) || numel(delta_band) ~= 2 || ...
        ~all(isfinite(delta_band(:)))
    return
end
band = double(delta_band(:).');
axes_handles = findall(figure_handle, 'Type', 'axes');
for axes_n = 1:numel(axes_handles)
    this_axes = axes_handles(axes_n);
    label = get(get(this_axes, 'YLabel'), 'String');
    if iscell(label)
        label = strjoin(label, ' ');
    end
    if ~strcmp(char(string(label)), 'Probability density')
        continue
    end
    band_limits = get(this_axes, 'YLim');
    band_patch = patch('Parent', this_axes, ...
        'XData', [band(1) band(2) band(2) band(1)], ...
        'YData', [band_limits(1) band_limits(1) band_limits(2) band_limits(2)], ...
        'FaceColor', [0.75 0.85 0.95], 'EdgeColor', 'none', ...
        'FaceAlpha', 0.35, 'HandleVisibility', 'off');
    uistack(band_patch, 'bottom');
end
end

function splits = splits_in_result(result)
splits = result.per_animal(:);
if isfield(result, 'leave_one_animal_out') && ...
        ~isempty(result.leave_one_animal_out)
    splits = [splits; result.leave_one_animal_out(:)];
end
if isfield(result, 'pooled') && isstruct(result.pooled) && ...
        ~isempty(result.pooled)
    splits = [splits; result.pooled(:)];
end
end

function frequency_limits = frequency_limits_of(result)
if isfield(result, 'frequency') && numel(result.frequency) >= 2
    frequency_limits = result.frequency([1 end]);
else
    frequency_limits = [0.1 40];
end
end

function report_saved_split(split)
if ~isfield(split, 'fit') || ~isstruct(split.fit)
    fprintf('%s: not fitted.\n', split.name);
    return
end
best_n = NaN;
if isfield(split.fit, 'best_n_components')
    best_n = split.fit.best_n_components;
end
fprintf('%s: %s', split.name, split.fit.status);
if isfinite(best_n)
    fprintf(', %g Gaussians', best_n);
end
fprintf('.\n');
if isfield(split.fit, 'conclusion') && ~isempty(split.fit.conclusion)
    fprintf('  %s\n', split.fit.conclusion);
end
end
