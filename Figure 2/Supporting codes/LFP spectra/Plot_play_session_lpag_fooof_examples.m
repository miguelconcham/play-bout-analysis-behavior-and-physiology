%% Plot_play_session_lpag_fooof_examples
% Example FOOOF decompositions for animals with a delta component in the
% per-animal Gaussian-center mixture.
%
% Run Estimate_play_session_lpag_spectra.m and
% Estimate_play_session_lpag_animal_gaussian_centers.m first. By default,
% this script uses up to four animals whose selected per-animal mixture has
% a component centered in delta. For each animal it draws the session with
% the highest fitted 1-4 Hz Gaussian.
%
% Each panel shows the original log10 spectrum, final aperiodic fit, full
% FOOOF model, and every fitted Gaussian added individually to the final
% aperiodic fit. The latter representation keeps all curves on the same
% log10-power axis as the original spectrum.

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

spectra_file = fullfile(saving_folder, ...
    'play_session_lpag_periodic_aperiodic_spectra.mat');
mixture_file = fullfile(saving_folder, ...
    'play_session_lpag_animal_gaussian_center_mixtures.mat');

if exist(spectra_file, 'file') ~= 2
    error(['No saved LPAG spectra at %s. Run ' ...
        'Estimate_play_session_lpag_spectra.m first.'], spectra_file);
end
if exist(mixture_file, 'file') ~= 2
    error(['No saved animal mixtures at %s. Run ' ...
        'Estimate_play_session_lpag_animal_gaussian_centers.m first.'], ...
        mixture_file);
end

spectra_loaded = load(spectra_file, 'play_session_lpag_spectra');
mixture_loaded = load(mixture_file, 'lpag_animal_gaussian_centers');
if ~isfield(spectra_loaded, 'play_session_lpag_spectra') || ...
        isempty(spectra_loaded.play_session_lpag_spectra)
    error('The saved play_session_lpag_spectra structure is empty.');
end
if ~isfield(mixture_loaded, 'lpag_animal_gaussian_centers')
    error('%s has no lpag_animal_gaussian_centers.', mixture_file);
end

spectra = spectra_loaded.play_session_lpag_spectra;
mixture_result = mixture_loaded.lpag_animal_gaussian_centers;
clear spectra_loaded mixture_loaded

spectral_method = 'Fourier';
if isfield(mixture_result, 'spectral_method') && ...
        ~isempty(mixture_result.spectral_method)
    spectral_method = char(string(mixture_result.spectral_method));
end
method_field = lower(spectral_method);

delta_band = [1 4];
if isfield(mixture_result, 'delta_band') && ...
        numel(mixture_result.delta_band) == 2
    delta_band = double(mixture_result.delta_band(:).');
end

automatic_selection = isempty(example_animals);
if automatic_selection
    example_animals = animals_with_delta_mixture(mixture_result);
else
    example_animals = cellstr(string(example_animals(:)));
end
if isempty(example_animals)
    error(['No fitted per-animal mixture has a delta component. Check the ' ...
        'saved mixture summary or set example_animals explicitly.']);
end

examples = collect_delta_examples( ...
    spectra, example_animals, method_field, delta_band);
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

%% Original spectrum, final aperiodic fit, and individual Gaussians
figure_handle = figure( ...
    'Name', 'Mid-LPAG FOOOF decomposition examples', 'Color', 'w');
layout = tiledlayout(figure_handle, 'flow', ...
    'TileSpacing', 'compact', 'Padding', 'compact');

for example_n = 1:numel(examples)
    example = examples(example_n);
    axes_handle = nexttile(layout);
    hold(axes_handle, 'on');

    plot(axes_handle, example.frequency, example.log_power, ...
        'Color', [0.1 0.1 0.1], 'LineWidth', 1.4, ...
        'DisplayName', 'Original spectrum');
    plot(axes_handle, example.frequency, example.aperiodic_fit, '--', ...
        'Color', [0.45 0.45 0.45], 'LineWidth', 1.7, ...
        'DisplayName', 'Final aperiodic fit');

    gaussian_colors = lines(max(1, size(example.gaussians, 1)));
    for gaussian_n = 1:size(example.gaussians, 1)
        gaussian = example.gaussians(gaussian_n, :);
        component = gaussian_curve(example.frequency, gaussian);
        plot(axes_handle, example.frequency, ...
            example.aperiodic_fit + component, ...
            'Color', gaussian_colors(gaussian_n, :), 'LineWidth', 1.3, ...
            'DisplayName', sprintf('Gaussian %.2f Hz', gaussian(1)));
    end

    if show_full_model
        plot(axes_handle, example.frequency, example.full_fit, ':', ...
            'Color', [0 0.35 0.75], 'LineWidth', 2, ...
            'DisplayName', 'Full FOOOF model');
    end

    shade_frequency_band(axes_handle, delta_band);
    xlim(axes_handle, example.frequency([1 end]));
    xlabel(axes_handle, 'Frequency (Hz)');
    ylabel(axes_handle, 'log_{10} power');
    title(axes_handle, {example.animal, sprintf( ...
        '%s, session %d | R^2 = %.2f', example.recording, ...
        example.session_index, example.r_squared)}, ...
        'Interpreter', 'none');
    box(axes_handle, 'off');
    legend(axes_handle, 'Location', 'best', 'FontSize', 7);
end

title(layout, sprintf([ ...
    'Mid-LPAG %s FOOOF examples | shaded band: delta (%g-%g Hz)'], ...
    spectral_method, delta_band(1), delta_band(2)));

function animals = animals_with_delta_mixture(result)
animals = cell(0, 1);
if ~isfield(result, 'per_animal') || isempty(result.per_animal)
    return
end
for split_n = 1:numel(result.per_animal)
    split = result.per_animal(split_n);
    if ~isfield(split, 'fit') || ~isstruct(split.fit) || ...
            ~isfield(split.fit, 'status') || ...
            ~strcmp(split.fit.status, 'fitted') || ...
            ~isfield(split.fit, 'has_delta_component') || ...
            ~logical(split.fit.has_delta_component)
        continue
    end
    animals{end + 1, 1} = char(string(split.name)); %#ok<AGROW>
end
end

function examples = collect_delta_examples( ...
        spectra, animals, method_field, delta_band)
empty_example = struct( ...
    'animal', '', 'recording', '', 'recording_index', NaN, ...
    'session_index', NaN, 'frequency', zeros(0, 1), ...
    'log_power', zeros(0, 1), 'aperiodic_fit', zeros(0, 1), ...
    'full_fit', zeros(0, 1), 'gaussians', zeros(0, 3), ...
    'r_squared', NaN, 'delta_center', NaN, 'delta_height', NaN);
examples = repmat(empty_example, 0, 1);

for animal_n = 1:numel(animals)
    animal = animals{animal_n};
    best = empty_example;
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
        examples(end + 1, 1) = best; %#ok<AGROW>
    else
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

function curve = gaussian_curve(frequency, parameters)
curve = parameters(2) .* exp( ...
    -(frequency - parameters(1)).^2 ./ (2 .* parameters(3).^2));
end

function shade_frequency_band(axes_handle, band)
y_limits = ylim(axes_handle);
band_patch = patch(axes_handle, [band(1) band(2) band(2) band(1)], ...
    [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
    [0.75 0.85 0.95], 'EdgeColor', 'none', 'FaceAlpha', 0.35, ...
    'HandleVisibility', 'off');
uistack(band_patch, 'bottom');
end
