%% Plot_play_session_lpag_fooof_examples
% Example FOOOF decompositions for animals with a fitted delta Gaussian.
%
% Run Estimate_play_session_lpag_spectra.m first. By default, this script
% searches the saved session-level FOOOF fits and uses up to four animals
% that have a Gaussian centered in delta. For each animal it draws the
% session with the highest fitted 1-5 Hz Gaussian.
%
% Each animal gets a four-panel figure: the original decomposition, the
% aperiodic-subtracted spectrum, the spectrum after additionally removing
% theta, and the distribution of Gaussian centers across all of that
% animal's sessions. Gaussians in delta, theta, the first theta harmonic,
% and gamma are summed within their band to keep the decomposition
% readable. Components outside those bands are drawn separately in gray.

%% Inputs and example selection
saving_folder = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology\Data\' ...
    'Analysis results\psth power by frequency and behavior'];

% Leave empty to select fitted animals automatically. To request particular
% examples, use area-table names such as {'Batch1Dual1', 'Batch2Single2'}.
example_animals = {};
maximum_examples = 4;
show_full_model = true;
x_lim = [0 40];
theta_band = [6 12];
delta_band = [1 5];
theta_harmonic_band = [12 24];
gamma_band = [30 50];
component_group_limits = [ ...
    delta_band; theta_band; theta_harmonic_band; gamma_band];
component_group_names = { ...
    'Delta mixture', 'Theta mixture', ...
    'Theta harmonic mixture', 'Gamma mixture'};
component_group_colors = [ ...
    0.8 0 0; ...
    0 0 0.8; ...
    0.55 0 0.75; ...
    0 0.65 0];
center_histogram_bin_hz = 1;

spectra_file = fullfile(saving_folder, ...
    'play_session_lpag_periodic_aperiodic_spectra.mat');
mixture_file = fullfile(saving_folder, ...
    'play_session_lpag_animal_gaussian_center_mixtures.mat');

if exist(spectra_file, 'file') ~= 2
    error(['No saved LPAG spectra at %s. Run ' ...
        'Estimate_play_session_lpag_spectra.m first.'], spectra_file);
end
spectra_loaded = load(spectra_file, 'play_session_lpag_spectra');
if ~isfield(spectra_loaded, 'play_session_lpag_spectra') || ...
        isempty(spectra_loaded.play_session_lpag_spectra)
    error('The saved play_session_lpag_spectra structure is empty.');
end

spectra = spectra_loaded.play_session_lpag_spectra;
clear spectra_loaded

spectral_method = 'Fourier';
if exist(mixture_file, 'file') == 2
    mixture_loaded = load(mixture_file, 'lpag_animal_gaussian_centers');
    if isfield(mixture_loaded, 'lpag_animal_gaussian_centers')
        mixture_result = mixture_loaded.lpag_animal_gaussian_centers;
        if isfield(mixture_result, 'spectral_method') && ...
                ~isempty(mixture_result.spectral_method)
            spectral_method = char(string(mixture_result.spectral_method));
        end
    end
    clear mixture_loaded mixture_result
end
method_field = lower(spectral_method);

automatic_selection = isempty(example_animals);
if automatic_selection
    example_animals = animals_in_spectra(spectra);
else
    example_animals = cellstr(string(example_animals(:)));
end
if isempty(example_animals)
    error('The saved LPAG spectra contain no animals.');
end

examples = collect_delta_examples( ...
    spectra, example_animals, method_field, delta_band, ...
    ~automatic_selection);
if isempty(examples)
    error(['None of the selected animals has an individual %s FOOOF ' ...
        'Gaussian centered in %g-%g Hz.'], spectral_method, ...
        delta_band(1), delta_band(2));
end

% Automatic selection favors the clearest delta examples. Explicit animal
% lists retain the order supplied above.
if automatic_selection
    [~, order] = sort([examples.delta_height], 'descend');
    examples = examples(order);
end
if maximum_examples < numel(examples)
    examples = examples(1:min(maximum_examples, numel(examples)));
end

fprintf('FOOOF examples (%s):\n', spectral_method);
for example_n = 1:numel(examples)
    fprintf('  %s | %s | session %d | delta Gaussian %.2f Hz\n', ...
        examples(example_n).animal, examples(example_n).recording, ...
        examples(example_n).session_index, ...
        examples(example_n).delta_center);
end

%% Four-panel decomposition for each selected animal
for example_n = 1:numel(examples)
    example = examples(example_n);
    components = gaussian_components( ...
        example.frequency, example.gaussians);
    component_groups = center_group_rows( ...
        example.gaussians(:, 1), component_group_limits);
    theta_rows = component_groups(:, 2);
    theta_fit = sum(components(:, theta_rows), 2);
    periodic_fit = sum(components, 2);
    non_theta_fit = periodic_fit - theta_fit;

    figure_handle = figure('Name', sprintf( ...
        'Mid-LPAG FOOOF decomposition: %s', example.animal), ...
        'Color', 'w');
    layout = tiledlayout(figure_handle, 2, 2, ...
        'TileSpacing', 'compact', 'Padding', 'compact');

    % Raw log10 spectrum.
    axes_handle = nexttile(layout);
    plot_data_curve(axes_handle, example.frequency, example.log_power, ...
        'Original spectrum');
    hold(axes_handle, 'on');
    plot(axes_handle, example.frequency, example.aperiodic_fit, '--', ...
        'Color', [0.45 0.45 0.45], 'LineWidth', 1.7, ...
        'DisplayName', 'Final aperiodic fit');
    plot_grouped_components(axes_handle, example.frequency, ...
        example.gaussians, components, component_groups, ...
        component_group_names, component_group_colors, ...
        example.aperiodic_fit, true(1, 4), true);
    if show_full_model
        plot(axes_handle, example.frequency, example.full_fit, ':', ...
            'Color', [0 0.35 0.75], 'LineWidth', 2, ...
            'DisplayName', 'Full FOOOF model');
    end
    shade_frequency_band(axes_handle, delta_band);
    ylabel(axes_handle, 'log_{10} power');
    title(axes_handle, 'Original spectrum and FOOOF model');
    finish_spectrum_axes(axes_handle, x_lim);

    % Remove only the final aperiodic fit.
    axes_handle = nexttile(layout);
    plot_data_curve(axes_handle, example.frequency, ...
        example.log_power - example.aperiodic_fit, ...
        'Aperiodic-subtracted spectrum');
    hold(axes_handle, 'on');
    plot_grouped_components(axes_handle, example.frequency, ...
        example.gaussians, components, component_groups, ...
        component_group_names, component_group_colors, ...
        zeros(size(example.frequency)), true(1, 4), false);
    if show_full_model
        plot(axes_handle, example.frequency, periodic_fit, ':', ...
            'Color', [0 0.35 0.75], 'LineWidth', 2, ...
            'DisplayName', 'All periodic components');
    end
    yline(axes_handle, 0, ':', 'HandleVisibility', 'off');
    shade_frequency_band(axes_handle, delta_band);
    ylabel(axes_handle, 'Power above aperiodic fit');
    title(axes_handle, 'Aperiodic component subtracted');
    finish_spectrum_axes(axes_handle, x_lim);

    % Remove the final aperiodic fit and the pooled theta components.
    axes_handle = nexttile(layout);
    plot_data_curve(axes_handle, example.frequency, ...
        example.log_power - example.aperiodic_fit - theta_fit, ...
        'Spectrum minus aperiodic and theta');
    hold(axes_handle, 'on');
    plot_grouped_components(axes_handle, example.frequency, ...
        example.gaussians, components, component_groups, ...
        component_group_names, component_group_colors, ...
        zeros(size(example.frequency)), [true false true true], false);
    if show_full_model
        plot(axes_handle, example.frequency, non_theta_fit, ':', ...
            'Color', [0.25 0.25 0.25], 'LineWidth', 2, ...
            'DisplayName', 'Remaining periodic model');
    end
    yline(axes_handle, 0, ':', 'HandleVisibility', 'off');
    shade_frequency_band(axes_handle, delta_band);
    ylabel(axes_handle, 'Residual log_{10} power');
    title(axes_handle, sprintf( ...
        'Aperiodic and theta (%g-%g Hz) subtracted', ...
        theta_band(1), theta_band(2)));
    finish_spectrum_axes(axes_handle, x_lim);

    % Pool Gaussian centers over all saved sessions for this animal.
    axes_handle = nexttile(layout);
    plot_center_histogram(axes_handle, example.all_centers, x_lim, ...
        center_histogram_bin_hz, component_group_limits, ...
        component_group_colors);
    hold(axes_handle, 'on');
    shade_frequency_band(axes_handle, delta_band);
    xlim(axes_handle, x_lim);
    xlabel(axes_handle, 'Gaussian center frequency (Hz)');
    ylabel(axes_handle, 'Count');
    title(axes_handle, sprintf( ...
        'All animal Gaussian centers (n = %d, %d sessions)', ...
        numel(example.all_centers), example.n_center_sessions));
    box(axes_handle, 'off');

    title(layout, {sprintf('Mid-LPAG %s FOOOF: %s', ...
        spectral_method, example.animal), sprintf( ...
        '%s, session %d | R^2 = %.2f', example.recording, ...
        example.session_index, example.r_squared)}, ...
        'Interpreter', 'none');
end

function animals = animals_in_spectra(spectra)
animals = cell(0, 1);
for recording_n = 1:numel(spectra)
    animals{end + 1, 1} = lpag_animal_name(spectra(recording_n)); %#ok<AGROW>
end
animals = unique(animals, 'stable');
end

function examples = collect_delta_examples( ...
        spectra, animals, method_field, delta_band, warn_when_missing)
empty_example = struct( ...
    'animal', '', 'recording', '', 'recording_index', NaN, ...
    'session_index', NaN, 'frequency', zeros(0, 1), ...
    'log_power', zeros(0, 1), 'aperiodic_fit', zeros(0, 1), ...
    'full_fit', zeros(0, 1), 'gaussians', zeros(0, 3), ...
    'r_squared', NaN, 'delta_center', NaN, 'delta_height', NaN, ...
    'all_centers', zeros(0, 1), 'n_center_sessions', 0);
examples = repmat(empty_example, 0, 1);

for animal_n = 1:numel(animals)
    animal = animals{animal_n};
    best = empty_example;
    all_centers = zeros(0, 1);
    n_center_sessions = 0;
    for recording_n = 1:numel(spectra)
        recording = spectra(recording_n);
        if ~strcmp(lpag_animal_name(recording), animal) || ...
                ~isfield(recording, 'sessions')
            continue
        end
        for session_n = 1:numel(recording.sessions)
            session = recording.sessions(session_n);
            if ~isfield(session, method_field) || ...
                    ~isfield(session.(method_field), 'fooof')
                continue
            end
            fitted = session.(method_field).fooof;
            if ~isfield(fitted, 'gaussian_params') || ...
                    isempty(fitted.gaussian_params)
                continue
            end
            gaussians = double(fitted.gaussian_params(:, 1:3));
            finite_centers = gaussians(isfinite(gaussians(:, 1)), 1);
            all_centers = [all_centers; finite_centers]; %#ok<AGROW>
            n_center_sessions = n_center_sessions + 1;
            in_delta = isfinite(gaussians(:, 1)) & ...
                gaussians(:, 1) >= delta_band(1) & ...
                gaussians(:, 1) <= delta_band(2);
            if ~any(in_delta)
                continue
            end
            [delta_height, local_index] = max(gaussians(in_delta, 2));
            delta_rows = find(in_delta);
            delta_row = delta_rows(local_index);
            if isempty(best.animal) || delta_height > best.delta_height
                best = make_example(recording, recording_n, session, ...
                    session_n, method_field, gaussians, ...
                    gaussians(delta_row, 1), delta_height);
            end
        end
    end
    if ~isempty(best.animal)
        best.all_centers = all_centers;
        best.n_center_sessions = n_center_sessions;
        examples(end + 1, 1) = best; %#ok<AGROW>
    elseif warn_when_missing
        warning('lpagFooofExamples:noDeltaSession', ...
            '%s has no saved session with a fitted delta Gaussian.', animal);
    end
end
end

function example = make_example(recording, recording_n, session, ...
        session_n, method_field, gaussians, delta_center, delta_height)
fitted_spectrum = session.(method_field);
fitted = fitted_spectrum.fooof;
required = {'log10_mean_power'};
if ~all(isfield(fitted_spectrum, required)) || ...
        ~all(isfield(fitted, {'aperiodic_fit', 'full_fit'}))
    error(['The saved spectrum lacks log10_mean_power, aperiodic_fit, or ' ...
        'full_fit. Re-run Estimate_play_session_lpag_spectra.m.']);
end

example = struct();
example.animal = lpag_animal_name(recording);
example.recording = char(string(recording.animal_name));
example.recording_index = recording_n;
example.session_index = session_n;
example.frequency = double(recording.frequency(:));
example.log_power = double(fitted_spectrum.log10_mean_power(:));
example.aperiodic_fit = double(fitted.aperiodic_fit(:));
example.full_fit = double(fitted.full_fit(:));
example.gaussians = gaussians;
example.r_squared = NaN;
if isfield(fitted, 'r_squared') && ~isempty(fitted.r_squared)
    example.r_squared = double(fitted.r_squared);
end
example.delta_center = delta_center;
example.delta_height = delta_height;

n_frequency = numel(example.frequency);
if any([numel(example.log_power), numel(example.aperiodic_fit), ...
        numel(example.full_fit)] ~= n_frequency)
    error('Saved FOOOF vectors do not match the frequency vector.');
end
end

function components = gaussian_components(frequency, gaussians)
components = zeros(numel(frequency), size(gaussians, 1));
for gaussian_n = 1:size(gaussians, 1)
    parameters = gaussians(gaussian_n, :);
    components(:, gaussian_n) = parameters(2) .* exp( ...
        -(frequency - parameters(1)).^2 ./ (2 .* parameters(3).^2));
end
end

function group_rows = center_group_rows(centers, group_limits)
centers = centers(:);
group_rows = false(numel(centers), size(group_limits, 1));
already_grouped = false(numel(centers), 1);
for group_n = 1:size(group_limits, 1)
    group_rows(:, group_n) = ~already_grouped & ...
        centers >= group_limits(group_n, 1) & ...
        centers <= group_limits(group_n, 2);
    already_grouped = already_grouped | group_rows(:, group_n);
end
end

function plot_data_curve(axes_handle, frequency, values, display_name)
plot(axes_handle, frequency, values, ...
    'Color', [0.1 0.1 0.1], 'LineWidth', 1.4, ...
    'DisplayName', display_name);
end

function plot_grouped_components(axes_handle, frequency, gaussians, ...
        components, group_rows, group_names, group_colors, baseline, ...
        include_groups, show_group_frequencies)
ungrouped_rows = find(~any(group_rows, 2));
for gaussian_n = ungrouped_rows.'
    plot(axes_handle, frequency, baseline + components(:, gaussian_n), ...
        'Color', [0.4 0.4 0.4], 'LineWidth', 1.3, ...
        'DisplayName', sprintf( ...
        'Gaussian %.2f Hz', gaussians(gaussian_n, 1)));
end
for group_n = 1:size(group_rows, 2)
    these_rows = group_rows(:, group_n);
    if ~include_groups(group_n) || ~any(these_rows)
        continue
    end
    plot(axes_handle, frequency, ...
        baseline + sum(components(:, these_rows), 2), ...
        'Color', group_colors(group_n, :), 'LineWidth', 1.8, ...
        'DisplayName', group_display_name( ...
        group_names{group_n}, gaussians(these_rows, 1), ...
        show_group_frequencies));
end
end

function label = group_display_name(name, centers, show_frequencies)
if ~show_frequencies
    label = sprintf('%s (%d Gaussians)', name, numel(centers));
    return
end
center_labels = arrayfun(@(center) sprintf('%.2f', center), ...
    centers(:).', 'UniformOutput', false);
label = sprintf('%s (%d Gaussians: %s Hz)', ...
    name, numel(centers), strjoin(center_labels, ', '));
end

function plot_center_histogram(axes_handle, centers, x_limits, ...
        bin_width, group_limits, group_colors)
edges = x_limits(1):bin_width:x_limits(2);
if isempty(edges) || edges(end) < x_limits(2)
    edges(end + 1) = x_limits(2);
end
[counts, edges] = histcounts(centers, edges);
bin_centers = edges(1:end - 1) + diff(edges) ./ 2;
bar_colors = repmat([0.4 0.4 0.4], numel(bin_centers), 1);
group_rows = center_group_rows(bin_centers, group_limits);
for group_n = 1:size(group_rows, 2)
    bar_colors(group_rows(:, group_n), :) = ...
        repmat(group_colors(group_n, :), nnz(group_rows(:, group_n)), 1);
end
bar_handle = bar(axes_handle, bin_centers, counts, 1, ...
    'FaceColor', 'flat', 'EdgeColor', 'w');
bar_handle.CData = bar_colors;
end

function finish_spectrum_axes(axes_handle, x_limits)
xlim(axes_handle, x_limits);
xlabel(axes_handle, 'Frequency (Hz)');
box(axes_handle, 'off');
legend(axes_handle, 'Location', 'best', 'FontSize', 7);
end

function shade_frequency_band(axes_handle, band)
y_limits = ylim(axes_handle);
band_patch = patch(axes_handle, [band(1) band(2) band(2) band(1)], ...
    [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
    [0.75 0.85 0.95], 'EdgeColor', 'none', 'FaceAlpha', 0.35, ...
    'HandleVisibility', 'off');
uistack(band_patch, 'bottom');
end
