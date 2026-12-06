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
% animal's sessions. Multiple 1-5 Hz or 6-12 Hz Gaussians are summed and
% drawn as one delta or theta mixture to keep the decomposition readable.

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
theta_band = [6 12];
delta_band = [1 5];
component_band_limits = [1 5; 6 12; 30 50];
component_band_colors = [0.8 0 0; 0 0 0.8; 0 0.8 0];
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
    delta_rows = centers_in_band(example.gaussians, delta_band);
    theta_rows = centers_in_band(example.gaussians, theta_band);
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
        example.gaussians, components, delta_rows, theta_rows, ...
        example.aperiodic_fit, component_band_limits, ...
        component_band_colors, true, true);
    if show_full_model
        plot(axes_handle, example.frequency, example.full_fit, ':', ...
            'Color', [0 0.35 0.75], 'LineWidth', 2, ...
            'DisplayName', 'Full FOOOF model');
    end
    shade_frequency_band(axes_handle, delta_band);
    ylabel(axes_handle, 'log_{10} power');
    title(axes_handle, 'Original spectrum and FOOOF model');
    finish_spectrum_axes(axes_handle, example.frequency);

    % Remove only the final aperiodic fit.
    axes_handle = nexttile(layout);
    plot_data_curve(axes_handle, example.frequency, ...
        example.log_power - example.aperiodic_fit, ...
        'Aperiodic-subtracted spectrum');
    hold(axes_handle, 'on');
    plot_grouped_components(axes_handle, example.frequency, ...
        example.gaussians, components, delta_rows, theta_rows, ...
        zeros(size(example.frequency)), component_band_limits, ...
        component_band_colors, true, true);
    if show_full_model
        plot(axes_handle, example.frequency, periodic_fit, ':', ...
            'Color', [0 0.35 0.75], 'LineWidth', 2, ...
            'DisplayName', 'All periodic components');
    end
    yline(axes_handle, 0, ':', 'HandleVisibility', 'off');
    shade_frequency_band(axes_handle, delta_band);
    ylabel(axes_handle, 'Power above aperiodic fit');
    title(axes_handle, 'Aperiodic component subtracted');
    finish_spectrum_axes(axes_handle, example.frequency);

    % Remove the final aperiodic fit and the pooled theta components.
    axes_handle = nexttile(layout);
    plot_data_curve(axes_handle, example.frequency, ...
        example.log_power - example.aperiodic_fit - theta_fit, ...
        'Spectrum minus aperiodic and theta');
    hold(axes_handle, 'on');
    plot_grouped_components(axes_handle, example.frequency, ...
        example.gaussians, components, delta_rows, theta_rows, ...
        zeros(size(example.frequency)), component_band_limits, ...
        component_band_colors, true, false);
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
    finish_spectrum_axes(axes_handle, example.frequency);

    % Pool Gaussian centers over all saved sessions for this animal.
    axes_handle = nexttile(layout);
    histogram(axes_handle, example.all_centers, ...
        'BinWidth', center_histogram_bin_hz, ...
        'FaceColor', [0.35 0.35 0.35], 'EdgeColor', 'w');
    hold(axes_handle, 'on');
    shade_frequency_band(axes_handle, delta_band);
    xlim(axes_handle, example.frequency([1 end]));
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

function in_band = centers_in_band(gaussians, band)
in_band = gaussians(:, 1) >= band(1) & gaussians(:, 1) <= band(2);
end

function plot_data_curve(axes_handle, frequency, values, display_name)
plot(axes_handle, frequency, values, ...
    'Color', [0.1 0.1 0.1], 'LineWidth', 1.4, ...
    'DisplayName', display_name);
end

function plot_grouped_components(axes_handle, frequency, gaussians, ...
        components, delta_rows, theta_rows, baseline, band_limits, ...
        band_colors, include_delta, include_theta)
ungrouped_rows = find(~delta_rows & ~theta_rows);
for gaussian_n = ungrouped_rows.'
    color = color_for_center( ...
        gaussians(gaussian_n, 1), band_limits, band_colors);
    plot(axes_handle, frequency, baseline + components(:, gaussian_n), ...
        'Color', color, 'LineWidth', 1.3, ...
        'DisplayName', sprintf( ...
        'Gaussian %.2f Hz', gaussians(gaussian_n, 1)));
end
if include_delta && any(delta_rows)
    delta_color = color_for_center( ...
        mean(gaussians(delta_rows, 1)), band_limits, band_colors);
    plot(axes_handle, frequency, ...
        baseline + sum(components(:, delta_rows), 2), ...
        'Color', delta_color, 'LineWidth', 1.8, ...
        'DisplayName', sprintf( ...
        'Delta mixture (%d Gaussians)', nnz(delta_rows)));
end
if include_theta && any(theta_rows)
    theta_color = color_for_center( ...
        mean(gaussians(theta_rows, 1)), band_limits, band_colors);
    plot(axes_handle, frequency, ...
        baseline + sum(components(:, theta_rows), 2), ...
        'Color', theta_color, 'LineWidth', 1.8, ...
        'DisplayName', sprintf( ...
        'Theta mixture (%d Gaussians)', nnz(theta_rows)));
end
end

function color = color_for_center(center, band_limits, band_colors)
band_n = find(center >= band_limits(:, 1) & ...
    center <= band_limits(:, 2), 1, 'first');
if isempty(band_n)
    color = [0.1 0.1 0.1];
else
    color = band_colors(band_n, :);
end
end

function finish_spectrum_axes(axes_handle, frequency)
xlim(axes_handle, frequency([1 end]));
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
