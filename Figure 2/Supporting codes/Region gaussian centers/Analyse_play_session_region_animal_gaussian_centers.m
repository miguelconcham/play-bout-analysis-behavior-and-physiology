%% Analyse_play_session_region_animal_gaussian_centers
% Draws the per-animal regional mixtures saved by
% Estimate_play_session_region_animal_gaussian_centers.m.
%
% One figure per animal. Each row is a region. animals_to_plot empty
% draws every saved animal. A region that was too short to fit is named
% in the command window and left out of that animal's figure.
%
% play_session_region_gaussian_center_mixtures.mat is the figure already
% drawn with every animal in one mixture per region. It is not read here.
% The per-animal fits are a second file, written by the estimate script
% from the peak table in that first file.

%% Animals and regions to draw
this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end

saving_folder = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology\Data\' ...
    'Analysis results\psth power by frequency and behavior'];

% Example that draws one animal while the others are still fitting:
%   animals_to_plot = {'Batch1Dual1'};
animals_to_plot = {};

regions_to_plot = {'DR', 'VLPAG', 'LPAG', 'DLPAG', 'SupCol'};

spectral_method = 'Fourier';

% '' draws the criterion saved by Estimate, usually BIC.
selection_criterion = '';

elbow_fraction = 0.05;
ashman_d_minimum = 2;
bhattacharyya_maximum = 0.5;
gof_relative_tolerance = 0.1;
nec_one_component_threshold = 1;

low_frequency_threshold_hz = NaN;
histogram_bin_hz = NaN;
amplitude_confidence_level = 0.95;
minimum_assignment_posterior = 0.5;

%% Load the saved per-animal mixtures
output_file = fullfile(saving_folder, ...
    'play_session_region_animal_gaussian_center_mixtures.mat');
pooled_file = fullfile(saving_folder, ...
    'play_session_region_gaussian_center_mixtures.mat');
if exist(output_file, 'file') ~= 2
    if exist(pooled_file, 'file') == 2
        error(['The per-animal mixtures have not been fit yet. %s is ' ...
            'the mixture with every animal together, one fit per ' ...
            'region. Run Estimate_play_session_region_animal_gaussian_centers.m. ' ...
            'It reads the peak table in that file and writes %s.'], ...
            pooled_file, output_file);
    end
    error(['No saved per-animal region mixtures at %s. Run ' ...
        'Estimate_play_session_region_animal_gaussian_centers.m first.'], ...
        output_file);
end
loaded = load(output_file, 'region_animal_gaussian_centers');
if ~isfield(loaded, 'region_animal_gaussian_centers')
    error('regionAnimalGaussianCenters:savedFile', ...
        '%s has no region_animal_gaussian_centers.', output_file);
end
result = loaded.region_animal_gaussian_centers;
if ~isfield(result, 'per_animal') || isempty(result.per_animal)
    error('regionAnimalGaussianCenters:savedFile', ...
        '%s has no per-animal fits.', output_file);
end

if ischar(spectral_method) || isstring(spectral_method)
    method_names = cellstr(spectral_method);
else
    method_names = cellstr(string(spectral_method));
end
frequency = [];
if isfield(result, 'frequency')
    frequency = result.frequency;
end
if isempty(frequency)
    frequency_limits = [0.1 45];
else
    frequency_limits = frequency([1 end]);
end
if isempty(selection_criterion)
    if isfield(result, 'selection_criterion') && ...
            ~isempty(result.selection_criterion)
        selection_criterion = result.selection_criterion;
    else
        selection_criterion = 'BIC';
    end
end
selection_options = struct( ...
    'elbow_fraction', elbow_fraction, ...
    'ashman_d_minimum', ashman_d_minimum, ...
    'bhattacharyya_maximum', bhattacharyya_maximum, ...
    'gof_relative_tolerance', gof_relative_tolerance, ...
    'nec_one_component_threshold', nec_one_component_threshold);
threshold_hz = resolve_animal_threshold( ...
    low_frequency_threshold_hz, result);
bin_hz = resolve_animal_histogram_bin(histogram_bin_hz, result);
animals = animals_to_draw(result.per_animal, animals_to_plot);

if isfield(result, 'summary') && istable(result.summary) && ...
        ~isempty(result.summary)
    fprintf('Saved per-animal mixtures:\n');
    disp(result.summary)
end

%% One figure per animal
for animal_n = 1:numel(animals)
    this_animal = animals(animal_n);
    fprintf('\n%s (%s)\n', this_animal.animal_id, ...
        strjoin(this_animal.recordings, ', '));
    for method_n = 1:numel(method_names)
        method_name = method_names{method_n};
        % Assign the fields. struct() would treat the region-name cell
        % as one structure per region, and isstruct would then see every
        % copy of methods at once.
        view = struct();
        view.regions = result.regions;
        view.methods = this_animal.methods;
        [selected, missing] = select_saved_region_gaussian_centers( ...
            view, regions_to_plot, method_name);
        report_animal_missing(this_animal.animal_id, method_name, missing);
        if isempty(selected)
            fprintf('%s %s: no saved region to plot.\n', ...
                this_animal.animal_id, method_name);
            continue
        end
        plotted = selected([]);
        for region_n = 1:numel(selected)
            if isfield(selected(region_n).fit, 'status') && ...
                    ~strcmp(char(string(selected(region_n).fit.status)), ...
                    'fitted')
                fprintf('  %s left out: %s.\n', selected(region_n).name, ...
                    char(string(selected(region_n).fit.status)));
                continue
            end
            [updated, outcome] = region_mixture_for_criterion( ...
                selected(region_n), selection_criterion, frequency_limits, ...
                selection_options);
            if ~outcome.applied
                fprintf('  %s left out: %s.\n', selected(region_n).name, ...
                    outcome.note);
                continue
            end
            fprintf('  %s: %s selects %g.\n', updated.name, ...
                outcome.criterion, outcome.selected_n);
            if isempty(plotted)
                plotted = updated;
            else
                plotted(end + 1, 1) = updated; %#ok<AGROW>
            end
        end
        if isempty(plotted)
            fprintf('%s %s: no region can be drawn with %s.\n', ...
                this_animal.animal_id, method_name, ...
                char(string(selection_criterion)));
            continue
        end
        figure_handle = plot_region_gaussian_centers(plotted, ...
            frequency_limits, selection_criterion, threshold_hz, bin_hz, ...
            method_name, minimum_assignment_posterior, ...
            amplitude_confidence_level);
        set(figure_handle, 'Name', sprintf('%s | %s Gaussian centers', ...
            this_animal.animal_id, method_name));
        sgtitle(sprintf(['%s | %s Gaussian bump centers by region | ' ...
            '%s selects the mixture'], this_animal.animal_id, ...
            method_name, char(string(selection_criterion))));
        drawnow;
    end
end

function animals = animals_to_draw(saved_animals, animals_to_plot)
if isempty(animals_to_plot)
    animals = saved_animals;
    return
end
requested = cellstr(string(animals_to_plot));
requested = requested(:);
animals = saved_animals([]);
for request_n = 1:numel(requested)
    found = false;
    for animal_n = 1:numel(saved_animals)
        if strcmp(saved_animals(animal_n).animal_id, requested{request_n})
            animals(end + 1, 1) = saved_animals(animal_n); %#ok<AGROW>
            found = true;
            break
        end
    end
    if ~found
        fprintf('No saved fits for %s.\n', requested{request_n});
    end
end
end

function threshold_hz = resolve_animal_threshold(setting, result)
if isnumeric(setting) && isempty(setting)
    threshold_hz = [];
    return
end
if isnumeric(setting) && all(isnan(setting(:)))
    if isfield(result, 'low_frequency_threshold_hz')
        threshold_hz = result.low_frequency_threshold_hz;
    else
        threshold_hz = [];
    end
    return
end
threshold_hz = setting;
end

function bin_hz = resolve_animal_histogram_bin(setting, result)
if isempty(setting) || (isnumeric(setting) && all(isnan(setting(:))))
    if isfield(result, 'histogram_bin_hz') && ~isempty(result.histogram_bin_hz)
        bin_hz = result.histogram_bin_hz;
    else
        bin_hz = 1;
    end
    return
end
bin_hz = setting;
end

function report_animal_missing(animal_id, method_name, missing)
if isempty(missing)
    fprintf('%s %s: every requested region has a saved fit.\n', ...
        animal_id, method_name);
    return
end
fprintf('%s %s regions left out of the figure:\n', animal_id, method_name);
for region_n = 1:numel(missing)
    fprintf('  %s: %s.\n', missing(region_n).name, missing(region_n).reason);
end
end
