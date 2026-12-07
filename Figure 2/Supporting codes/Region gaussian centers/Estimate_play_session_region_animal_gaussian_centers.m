%% Estimate_play_session_region_animal_gaussian_centers
% The regional FOOOF-center mixture, fit one animal at a time.
%
% Estimate_play_session_region_gaussian_centers.m pools every recording
% before fitting each region. This script uses those same bumps and fits
% each region again inside one animal. Days and shanks of that animal
% stay together: "B1D1 1007 Dual" and "B1D1 1012 Dual" are one animal.
% SupCol and SC remain one region, and VLPAG is not treated as LPAG.
%
% The saved peak table in
% play_session_region_gaussian_center_mixtures.mat is reused when
% recording_index and session_index are empty. Otherwise the channel-wise
% spectra are loaded. Each finished animal and region is written to
% play_session_region_animal_gaussian_center_mixtures.mat, and a later
% run keeps a fit whose centers still match.
%
% Run Analyse_play_session_region_animal_gaussian_centers.m to draw the
% saved fits. Run add_repo_paths once in this MATLAB session.

%% Regions, spectrum, and model selection
this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
    addpath(fullfile(this_dir, '..', 'LFP spectra'));
end

saving_folder = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology\Data\' ...
    'Analysis results\psth power by frequency and behavior'];

% Same region order as the pooled mixture.
regions_to_analyze = {'DR', 'VLPAG', 'LPAG', 'DLPAG', 'SupCol'};

% Fourier is the spectrum used for the pooled regional mixture.
%   spectral_method = 'Welch';
%   spectral_method = {'Welch', 'Fourier'};
spectral_method = 'Fourier';

selection_criterion = 'BIC';

% Same search as the pooled regional mixture. A short animal sample
% stops below the cap of 20 when it does not have enough centers.
mixture_options = struct( ...
    'max_components', 20, ...
    'replicates', 50, ...
    'large_sample_centers', 500, ...
    'large_sample_replicates', 50, ...
    'max_iter', 2000, ...
    'regularization', 1e-4, ...
    'minimum_observations_per_component', 5, ...
    'minimum_effective_membership', 3, ...
    'random_seed', 1, ...
    'slow_run_seconds', 10 * 3600);

low_frequency_threshold_hz = 8;
histogram_bin_hz = 1;

% Empty uses every recording and partner session in the saved peak
% table. A non-empty index reloads the channel-wise spectra.
recording_index = [];
session_index = [];

% true reads play_session_region_gaussian_center_mixtures.mat instead of
% loading every spectrum again. Set it false to rebuild the peak table.
use_saved_peak_table = true;

% true keeps a finished animal-region whose centers are unchanged.
resume_partial_fit = true;

mixture_options.selection_criterion = selection_criterion;
mixture_options = gaussian_mixture_options(mixture_options);
[~, regions] = region_gaussian_center_table( ...
    empty_probe_spectra(), regions_to_analyze, spectral_method);
method_names = method_names_from(spectral_method);

pooled_file = fullfile(saving_folder, ...
    'play_session_region_gaussian_center_mixtures.mat');
output_file = fullfile(saving_folder, ...
    'play_session_region_animal_gaussian_center_mixtures.mat');

%% Bumps, grouped by animal
[peak_table, frequency] = load_animal_peak_table( ...
    saving_folder, pooled_file, regions, method_names, ...
    recording_index, session_index, use_saved_peak_table, spectral_method);
if isempty(frequency)
    frequency_limits = [0.1 45];
else
    frequency_limits = frequency([1 end]);
end
animals = region_animal_center_splits(peak_table, regions, method_names);
clear peak_table
if isempty(animals)
    error(['No regional bumps were found. Run ' ...
        'Estimate_play_session_region_gaussian_centers.m first, or set ' ...
        'use_saved_peak_table false to load the channel-wise spectra.']);
end
fprintf('Animals: %s.\n', strjoin({animals.animal_id}, ', '));
for animal_n = 1:numel(animals)
    fprintf('  %s: %s\n', animals(animal_n).animal_id, ...
        strjoin(animals(animal_n).recordings, ', '));
end
drawnow;

saved = [];
if resume_partial_fit && exist(output_file, 'file') == 2
    fprintf('Checking %s for finished animal fits.\n', output_file);
    drawnow;
    loaded = load(output_file, 'region_animal_gaussian_centers');
    if isfield(loaded, 'region_animal_gaussian_centers') && ...
            saved_animal_settings_match( ...
            loaded.region_animal_gaussian_centers, mixture_options, ...
            method_names, frequency)
        saved = loaded.region_animal_gaussian_centers;
        animals = restore_animal_fits(animals, saved);
        fprintf(['Resuming. An animal-region is kept only when its ' ...
            'saved centers match the bumps loaded now.\n']);
    else
        fprintf(['Saved settings differ, or the file has no animal ' ...
            'mixtures. Every animal will be fit.\n']);
    end
    clear loaded
    drawnow;
end

result = struct();
result.regions = regions;
result.frequency = frequency;
result.selection_criterion = mixture_options.selection_criterion;
result.low_frequency_threshold_hz = low_frequency_threshold_hz;
result.histogram_bin_hz = histogram_bin_hz;
result.mixture_options = mixture_options;
result.methods = method_names;
result.animals = {animals.animal_id};
result.per_animal = animals;
result.summary = table();
save_animal_result(output_file, result);

%% Fit each animal, and each region inside that animal
for method_n = 1:numel(method_names)
    result.per_animal = fit_animal_method(result.per_animal, ...
        method_names{method_n}, frequency_limits, mixture_options, ...
        output_file, result);
end
result.summary = animal_summary_table(result.per_animal, method_names);
save_animal_result(output_file, result);
fprintf('\nPer-animal Gaussian-center mixtures:\n');
disp(result.summary)
disp(['Saved ', output_file])

function animals = fit_animal_method(animals, method_name, ...
        frequency_limits, mixture_options, output_file, result)
n_animals = numel(animals);
n_regions = numel(animals(1).methods.(method_name).by_region);
plans = cell(n_animals, n_regions);
kept = false(n_animals, n_regions);
for animal_n = 1:n_animals
    by_region = animals(animal_n).methods.(method_name).by_region;
    for region_n = 1:n_regions
        kept(animal_n, region_n) = region_fit_is_ready(by_region(region_n));
        if kept(animal_n, region_n)
            plans{animal_n, region_n} = struct('work_units', 0);
        else
            centers = by_region(region_n).centers(:);
            plans{animal_n, region_n} = gaussian_mixture_search_plan( ...
                numel(centers), numel(unique(centers)), mixture_options);
        end
    end
end
print_animal_plan(animals, method_name, plans, kept, mixture_options);

for animal_n = 1:n_animals
    by_region = animals(animal_n).methods.(method_name).by_region;
    for region_n = 1:n_regions
        if kept(animal_n, region_n)
            fprintf('%s %s %s: saved fit kept.\n', ...
                animals(animal_n).animal_id, method_name, ...
                by_region(region_n).name);
            drawnow;
            continue
        end
        fit_options = mixture_options;
        fit_options.progress_label = sprintf( ...
            '%s %s %s (animal %d/%d, region %d/%d)', ...
            animals(animal_n).animal_id, method_name, ...
            by_region(region_n).name, animal_n, n_animals, ...
            region_n, n_regions);
        fit_options.other_regions_work_units = remaining_work( ...
            plans, animal_n, region_n);
        by_region(region_n).fit = fit_gaussian_center_mixture( ...
            by_region(region_n).centers(:), frequency_limits, fit_options);
        animals(animal_n).methods.(method_name).by_region = by_region;
        animals(animal_n).methods.(method_name).complete = false;
        result.per_animal = animals;
        save_animal_result(output_file, result);
        fprintf('Saved %s through %s %s %s.\n', output_file, ...
            animals(animal_n).animal_id, method_name, ...
            by_region(region_n).name);
        drawnow;
    end
    animals(animal_n).methods.(method_name).summary = ...
        animal_region_summary(by_region);
    animals(animal_n).methods.(method_name).complete = true;
    result.per_animal = animals;
    save_animal_result(output_file, result);
    fprintf('\n%s %s mixtures:\n', animals(animal_n).animal_id, method_name);
    disp(animals(animal_n).methods.(method_name).summary)
end
end

function work = remaining_work(plans, animal_n, region_n)
work = 0;
[n_animals, n_regions] = size(plans);
for later_region = (region_n + 1):n_regions
    work = work + plans{animal_n, later_region}.work_units;
end
for later_animal = (animal_n + 1):n_animals
    for later_region = 1:n_regions
        work = work + plans{later_animal, later_region}.work_units;
    end
end
end

function print_animal_plan(animals, method_name, plans, kept, options)
fprintf(['\n%s per-animal mixture plan. At most %d Gaussians are ' ...
    'tested for each animal and region.\n'], ...
    method_name, options.max_components);
total_work = 0;
for animal_n = 1:numel(animals)
    fprintf('  %s\n', animals(animal_n).animal_id);
    by_region = animals(animal_n).methods.(method_name).by_region;
    for region_n = 1:numel(by_region)
        plan = plans{animal_n, region_n};
        total_work = total_work + plan.work_units;
        if kept(animal_n, region_n)
            fprintf('    %s: saved fit kept.\n', by_region(region_n).name);
        elseif ~isfield(plan, 'max_components_tested') || ...
                plan.max_components_tested < 1
            fprintf('    %s: %d centers, no fit.\n', ...
                by_region(region_n).name, by_region(region_n).n_peaks);
        else
            fprintf('    %s: %d centers, components 1:%d, %d restarts.\n', ...
                by_region(region_n).name, plan.n_centers, ...
                plan.max_components_tested, plan.replicates);
        end
    end
end
reference = gaussian_mixture_search_plan(300, 300, options);
if reference.work_units > 0
    fprintf(['Combined work is %.1f times one mid-LPAG-sized search ' ...
        '(300 centers, %d restarts, up to %d Gaussians).\n'], ...
        total_work / reference.work_units, options.replicates, ...
        options.max_components);
end
drawnow;
end

function ready = region_fit_is_ready(region)
ready = false;
if ~isstruct(region.fit) || ~isfield(region.fit, 'status') || ...
        ~isfield(region.fit, 'center_frequencies')
    return
end
status = char(string(region.fit.status));
ready = ~isempty(strtrim(status)) && ~strcmp(status, 'not fitted') && ...
    numel(region.fit.center_frequencies) == numel(region.centers);
if ~ready || isempty(region.centers)
    return
end
ready = max(abs(double(region.fit.center_frequencies(:)) - ...
    double(region.centers(:)))) <= 1e-9;
end

function animals = restore_animal_fits(animals, saved)
if ~isstruct(saved) || ~isfield(saved, 'per_animal') || ...
        isempty(saved.per_animal)
    return
end
saved_animals = saved.per_animal;
for animal_n = 1:numel(animals)
    prior = [];
    for saved_n = 1:numel(saved_animals)
        if isfield(saved_animals(saved_n), 'animal_id') && ...
                strcmp(saved_animals(saved_n).animal_id, ...
                animals(animal_n).animal_id)
            prior = saved_animals(saved_n);
            break
        end
    end
    if isempty(prior) || ~isfield(prior, 'methods') || ...
            ~isstruct(prior.methods)
        continue
    end
    method_names = fieldnames(animals(animal_n).methods);
    for method_n = 1:numel(method_names)
        method_name = method_names{method_n};
        if ~isfield(prior.methods, method_name) || ...
                ~isfield(prior.methods.(method_name), 'by_region')
            continue
        end
        saved_regions = prior.methods.(method_name).by_region;
        by_region = animals(animal_n).methods.(method_name).by_region;
        for region_n = 1:numel(by_region)
            saved_region = saved_region_by_name( ...
                saved_regions, by_region(region_n).name);
            if isempty(saved_region) || ~isfield(saved_region, 'fit')
                continue
            end
            by_region(region_n).fit = saved_region.fit;
            if ~region_fit_is_ready(by_region(region_n))
                by_region(region_n).fit = [];
            end
        end
        animals(animal_n).methods.(method_name).by_region = by_region;
    end
end
end

function saved_region = saved_region_by_name(saved_regions, region_name)
saved_region = [];
if isempty(saved_regions)
    return
end
for region_n = 1:numel(saved_regions)
    if isfield(saved_regions(region_n), 'name') && ...
            strcmp(saved_regions(region_n).name, region_name)
        saved_region = saved_regions(region_n);
        return
    end
end
end

function match = saved_animal_settings_match( ...
        saved, mixture_options, method_names, frequency)
match = isstruct(saved) && isfield(saved, 'mixture_options') && ...
    isfield(saved, 'methods') && isfield(saved, 'per_animal');
if ~match
    return
end
option_names = {'selection_criterion', 'max_components', 'replicates', ...
    'large_sample_centers', 'large_sample_replicates', 'max_iter', ...
    'regularization', 'minimum_observations_per_component', ...
    'minimum_effective_membership', 'random_seed'};
for option_n = 1:numel(option_names)
    name = option_names{option_n};
    if ~isfield(saved.mixture_options, name) || ...
            ~isequaln(saved.mixture_options.(name), mixture_options.(name))
        match = false;
        return
    end
end
saved_methods = cellstr(string(saved.methods));
if numel(saved_methods) ~= numel(method_names) || ...
        any(~strcmp(saved_methods(:).', method_names(:).'))
    match = false;
    return
end
if ~isfield(saved, 'frequency') || isempty(saved.frequency) || ...
        isempty(frequency)
    return
end
saved_frequency = saved.frequency(:).';
if numel(saved_frequency) ~= numel(frequency) || ...
        max(abs(saved_frequency - frequency(:).')) > 1e-9
    match = false;
end
end

function [peak_table, frequency] = load_animal_peak_table( ...
        saving_folder, pooled_file, regions, method_names, ...
        recording_index, session_index, use_saved_peak_table, ...
        spectral_method)
peak_table = table();
frequency = [];
if use_saved_peak_table && isempty(recording_index) && isempty(session_index)
    [peak_table, frequency] = peak_table_from_pooled_file( ...
        pooled_file, regions, method_names);
    if ~isempty(frequency) && istable(peak_table)
        fprintf(['Using the peak table in %s (%d bumps). The ' ...
            'channel-wise spectra are not loaded again.\n'], ...
            pooled_file, height(peak_table));
        drawnow;
        return
    end
end
[peak_table, frequency] = peak_table_from_spectra( ...
    saving_folder, regions, spectral_method, recording_index, session_index);
end

function [peak_table, frequency] = peak_table_from_pooled_file( ...
        pooled_file, regions, method_names)
peak_table = table();
frequency = [];
if exist(pooled_file, 'file') ~= 2
    fprintf(['No pooled region file at %s. The channel-wise spectra ' ...
        'will be loaded.\n'], pooled_file);
    return
end
loaded = load(pooled_file, 'region_gaussian_centers');
if ~isfield(loaded, 'region_gaussian_centers')
    return
end
saved = loaded.region_gaussian_centers;
if ~isfield(saved, 'peak_table') || ~istable(saved.peak_table) || ...
        ~isfield(saved, 'regions') || ~isfield(saved, 'frequency') || ...
        isempty(saved.frequency)
    fprintf(['The pooled file has no peak table. The channel-wise ' ...
        'spectra will be loaded.\n']);
    return
end
saved_regions = cellstr(string(saved.regions));
missing = regions(~ismember(regions, saved_regions));
if ~isempty(missing)
    fprintf(['The pooled peak table does not include %s. The ' ...
        'channel-wise spectra will be loaded.\n'], strjoin(missing, ', '));
    return
end
table_methods = cellstr(string(saved.peak_table.Method));
if any(~ismember(method_names, unique(table_methods, 'stable')))
    fprintf(['The pooled peak table does not include every requested ' ...
        'spectrum. The channel-wise spectra will be loaded.\n']);
    return
end
keep = ismember(cellstr(string(saved.peak_table.Region)), regions) & ...
    ismember(table_methods, method_names);
peak_table = saved.peak_table(keep, :);
frequency = saved.frequency(:).';
end

function [peak_table, frequency] = peak_table_from_spectra( ...
        saving_folder, regions, spectral_method, recording_index, ...
        session_index)
file_patterns = probe_periodic_spectra_filename();
file_list = dir(fullfile(saving_folder, file_patterns{1}));
if ~isempty(file_list)
    keep = false(numel(file_list), 1);
    for file_n = 1:numel(file_list)
        [~, ~, extension] = fileparts(file_list(file_n).name);
        keep(file_n) = ~file_list(file_n).isdir && ...
            (isempty(extension) || strcmpi(extension, '.mat'));
    end
    file_list = file_list(keep);
end
if isempty(file_list)
    error(['No channel-wise spectra found in %s. Expected names such as ' ...
        'play_session_probe_periodic_spectra_B1D1_1007_Dual.mat.'], ...
        saving_folder);
end
[~, order] = sort({file_list.name});
file_list = file_list(order);
if isempty(recording_index)
    recording_index = 1:numel(file_list);
end
if any(recording_index < 1) || any(recording_index > numel(file_list))
    error('recording_index must be between 1 and %d.', numel(file_list));
end
fprintf('Saved recordings:\n');
for file_n = 1:numel(file_list)
    fprintf('  %d  %s\n', file_n, file_list(file_n).name);
end
frequency = [];
pieces = cell(numel(recording_index), 1);
piece_n = 0;
for file_n = recording_index(:).'
    input_file = fullfile(saving_folder, file_list(file_n).name);
    fprintf('Loading spectra %s\n', file_list(file_n).name);
    drawnow;
    loaded = load(input_file, 'probe_spectra');
    probe_spectra = loaded.probe_spectra;
    this_frequency = probe_spectra.frequency(:).';
    if isempty(frequency)
        frequency = this_frequency;
    elseif numel(frequency) ~= numel(this_frequency) || ...
            max(abs(frequency - this_frequency)) > 1e-9
        error('Frequency grids differ between saved recordings.');
    end
    piece_n = piece_n + 1;
    pieces{piece_n} = region_gaussian_center_table( ...
        probe_spectra, regions, spectral_method, session_index, file_n);
    clear loaded probe_spectra
end
pieces = pieces(1:piece_n);
pieces = pieces(~cellfun(@isempty, pieces));
if isempty(pieces)
    peak_table = region_gaussian_center_table( ...
        empty_probe_spectra(), regions, spectral_method);
else
    peak_table = vertcat(pieces{:});
end
end

function spectra = empty_probe_spectra()
spectra = struct( ...
    'animal_name', '', ...
    'n_sessions', 0, ...
    'channel_table', table(cell(0, 1), 'VariableNames', {'Area'}));
end

function names = method_names_from(spectral_method)
if ischar(spectral_method) || isstring(spectral_method)
    requested = cellstr(spectral_method);
else
    requested = cellstr(string(spectral_method));
end
requested = requested(:).';
names = cell(1, numel(requested));
for method_n = 1:numel(requested)
    token = strtrim(requested{method_n});
    if strcmpi(token, 'Fourier')
        names{method_n} = 'Fourier';
    elseif strcmpi(token, 'Welch')
        names{method_n} = 'Welch';
    else
        error('spectral_method must be Fourier, Welch, or both.');
    end
end
end

function summary = animal_region_summary(region_results)
n_regions = numel(region_results);
names = cell(n_regions, 1);
n_peaks = zeros(n_regions, 1);
n_channels = zeros(n_regions, 1);
n_sessions = zeros(n_regions, 1);
best_n = nan(n_regions, 1);
status = cell(n_regions, 1);
for region_n = 1:n_regions
    this_region = region_results(region_n);
    names{region_n} = this_region.name;
    n_peaks(region_n) = this_region.n_peaks;
    n_channels(region_n) = this_region.n_channels;
    n_sessions(region_n) = this_region.n_sessions;
    status{region_n} = 'not fitted';
    if isstruct(this_region.fit) && isfield(this_region.fit, 'status')
        status{region_n} = char(string(this_region.fit.status));
    end
    if isstruct(this_region.fit) && ...
            isfield(this_region.fit, 'best_n_components')
        best_n(region_n) = this_region.fit.best_n_components;
    end
end
summary = table(names, n_peaks, n_channels, n_sessions, best_n, status, ...
    'VariableNames', {'Region', 'NCenters', 'NChannels', 'NSessions', ...
    'BestNComponents', 'Status'});
end

function summary = animal_summary_table(animals, method_names)
animal_column = {};
method_column = {};
region_column = {};
n_peaks = [];
best_n = [];
status = {};
for animal_n = 1:numel(animals)
    for method_n = 1:numel(method_names)
        method_name = method_names{method_n};
        if ~isfield(animals(animal_n).methods, method_name)
            continue
        end
        by_region = animals(animal_n).methods.(method_name).by_region;
        for region_n = 1:numel(by_region)
            animal_column{end + 1, 1} = animals(animal_n).animal_id; %#ok<AGROW>
            method_column{end + 1, 1} = method_name; %#ok<AGROW>
            region_column{end + 1, 1} = by_region(region_n).name; %#ok<AGROW>
            n_peaks(end + 1, 1) = by_region(region_n).n_peaks; %#ok<AGROW>
            this_best = NaN;
            this_status = 'not fitted';
            if isstruct(by_region(region_n).fit) && ...
                    isfield(by_region(region_n).fit, 'status')
                this_status = char(string(by_region(region_n).fit.status));
            end
            if isstruct(by_region(region_n).fit) && ...
                    isfield(by_region(region_n).fit, 'best_n_components')
                this_best = by_region(region_n).fit.best_n_components;
            end
            best_n(end + 1, 1) = this_best; %#ok<AGROW>
            status{end + 1, 1} = this_status; %#ok<AGROW>
        end
    end
end
summary = table(animal_column, method_column, region_column, n_peaks, ...
    best_n, status, 'VariableNames', {'Animal', 'Method', 'Region', ...
    'NCenters', 'BestNComponents', 'Status'});
end

function save_animal_result(output_file, result)
region_animal_gaussian_centers = result; %#ok<NASGU>
save(output_file, 'region_animal_gaussian_centers', '-v7.3');
end
