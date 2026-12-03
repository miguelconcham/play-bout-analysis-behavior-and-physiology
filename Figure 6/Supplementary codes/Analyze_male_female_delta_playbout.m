function results = Analyze_male_female_delta_playbout(mi_source, output_folder, options)
%ANALYZE_MALE_FEMALE_DELTA_PLAYBOUT Compare play-onset delta power by sex.
%
% results = Analyze_male_female_delta_playbout()
%
% Loads mi_structure_20bins_delta.mat produced by
% GENERATE_STRUCUTRE_animal_synch. For each session and each of its two
% animals, play-bout delta-power PSTHs use the Figure 2 processing:
% log power, per-bout z-score to -2 to 0 s, 20-bin moving mean, then
% exclusion of samples at/after bout end and samples with |z| > 4.
% Bouts are then averaged within session and animal. Those means remain
% separate observations. The scalar response is mean delta power from
% 0 to +1 s minus mean delta power from -1 to 0 s.
% Signal identity follows Estimate_playbout_behavior_variables exactly:
% delta slot 1 is the first animal code in the session-folder name and
% delta slot 2 is the second. The focal map only assigns tracking arrays
% (animal_pos/partner_pos); it is not used to relabel either delta signal.
% The seven Figure 2 single-recorded male sessions are included by default.
% Their unique animal ID is the first session-name token (for example
% B1S3), so repeated recording days remain linked to the same animal.
%
% Primary model:
%   PostMinusBaseline ~ Sex + (1|Animal) + (1|Session)
%
% This is a crossed mixed model: Animal accounts for repeated sessions of
% one rat, while Session accounts for the two rats measured together.
% Models use REML. The text report records the exact fitted formula,
% estimation method, coefficient degrees of freedom, model-row count,
% session-by-animal observation count, session count, and animal count.
% A second model uses the baseline and post values directly:
%   MeanDelta ~ Sex*Window + (1|Animal) + (1|Session) + (1|Observation)
%
% The PSTH gives every animal equal weight: sessions are averaged within
% animal before the sex mean and pointwise 95% t confidence interval are
% calculated. Thin background traces retain every session-by-animal mean.
%
% Sex assignment:
%   female: C1, C2, PD1, PD2
%   male:   every other animal code
%
% Optional inputs:
%   mi_source     - mi_structure MAT path, a loaded struct with field
%                   mi_structure, or the mi_structure array itself.
%   output_folder - output directory.
%   options.animal_names_file - companion MAT file used by older structs.
%   options.saving_folder     - statistics/results and, by default, figures.
%   options.figure_folder     - optional separate figure destination.
%   options.include_figure2_males - add the implanted males used in Fig. 2.
%   options.figure2_results_folder - folder containing delta PSTH MAT files.
%   options.make_figure        - true by default.
%   options.write_outputs      - true by default.
%   options.fit_models         - true by default.

data_root = ['\\experimentfs.home.bccn-berlin.de\experiment' ...
    '\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis' ...
    '\play bout analysis behavior and physiology\Data'];
default_mi_file = fullfile(data_root, 'Analysis results', 'Theta psth', ...
    'mi_structure_20bins_delta.mat');
default_names_file = fullfile(data_root, 'Analysis results', 'Theta psth', ...
    'animal_names_mi_structure_20bins_delta.mat');
default_two_animals_folder = fullfile(data_root, 'TWO ANIMALS');
datasets_two_animals_folder = ['\\experimentfs.home.bccn-berlin.de\experiment' ...
    '\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis' ...
    '\DataSets\TWO ANIMALS'];
default_figure2_results_folder = fullfile(data_root, 'Analysis results', ...
    'psth power by frequency and behavior');
if nargin < 1 || isempty(mi_source)
    mi_source = default_mi_file;
end
if nargin < 2 || isempty(output_folder)
    output_folder = fullfile(data_root, 'Analysis results', ...
        'male female delta playbout comparison');
end
if nargin < 3
    options = struct();
end
options = local_options(options, mi_source, default_names_file, ...
    default_two_animals_folder, datasets_two_animals_folder, ...
    default_figure2_results_folder);
if ~isempty(options.saving_folder)
    output_folder = char(options.saving_folder);
end
if isempty(options.figure_folder)
    figure_folder = output_folder;
else
    figure_folder = char(options.figure_folder);
end

[mi_structure, companion_names, source_description] = ...
    local_load_source(mi_source, options.animal_names_file, ...
    options.two_animals_folder);
if isempty(mi_structure)
    error('DeltaSex:EmptyStructure', 'The MI structure is empty.');
end

female_animals = {'C1', 'C2', 'PD1', 'PD2'};
analysis_window = [-1 1];
baseline_window = [-1 0];
post_window = [0 1];
figure2_baseline_window = [-2 0];

reference_time = double(mi_structure(1).psth_time(:)');
keep_time = reference_time >= analysis_window(1) & ...
    reference_time <= analysis_window(2);
plot_time = reference_time(keep_time);
if isempty(plot_time) || ~any(plot_time < 0) || ~any(plot_time >= 0)
    error('DeltaSex:TimeRange', ...
        'The stored PSTH does not cover both -1..0 s and 0..1 s.');
end

response_table = local_empty_response_table();
session_curves = zeros(0, numel(plot_time));

for session_n = 1:numel(mi_structure)
    recording = mi_structure(session_n);
    [session_name, animal_names] = local_recording_names( ...
        recording, companion_names, session_n);
    if numel(animal_names) < 2
        error('DeltaSex:AnimalNames', ...
            ['Could not identify two animals for MI structure element %d. ' ...
             'Older MI files require animal_names_mi_structure_20bins_delta.mat. ' ...
             'Pass its path as options.animal_names_file, or pass a loaded ' ...
             'struct containing both mi_structure and animal_names. You can ' ...
             'also set options.two_animals_folder to the raw TWO ANIMALS ' ...
             'folder.'], session_n);
    end
    if ~isfield(recording, 'psth_onset') || ...
            ~isfield(recording, 'psth_time')
        error('DeltaSex:MissingPSTH', ...
            ['MI structure element %d lacks psth_onset or psth_time. ' ...
             'Raw bout power is required for Figure 2 processing.'], ...
            session_n);
    end

    psth = double(recording.psth_onset);
    stored_time = double(recording.psth_time(:)');
    if size(psth, 1) < 2 || size(psth, 3) ~= numel(stored_time)
        error('DeltaSex:PSTHShape', ...
            'Unexpected psth_onset dimensions in element %d.', session_n);
    end
    bout_lengths = local_bout_lengths(recording, size(psth, 2));

    for animal_slot = 1:2
        bout_curves = reshape(psth(animal_slot, :, :), ...
            size(psth, 2), size(psth, 3));
        bout_curves = local_figure2_bout_processing(bout_curves, stored_time, ...
            bout_lengths, figure2_baseline_window, true);
        session_mean = mean(bout_curves, 1, 'omitnan');
        if isequal(stored_time, reference_time)
            session_mean = session_mean(keep_time);
        else
            session_mean = interp1(stored_time, session_mean, plot_time, ...
                'linear', NaN);
        end
        animal = string(strtrim(animal_names{animal_slot}));
        sex = local_sex(animal, female_animals);
        baseline_mean = mean(session_mean( ...
            plot_time >= baseline_window(1) & ...
            plot_time < baseline_window(2)), 'omitnan');
        if abs(baseline_mean) < 1e-12
            baseline_mean = 0;
        end
        post_mean = mean(session_mean( ...
            plot_time >= post_window(1) & ...
            plot_time <= post_window(2)), 'omitnan');
        response = post_mean - baseline_mean;
        observation = string(session_name) + "__" + animal;

        response_row = table(string(session_name), animal, sex, ...
            animal_slot, size(bout_curves, 1), baseline_mean, post_mean, ...
            response, observation, "two-animal", ...
            'VariableNames', response_table.Properties.VariableNames);
        response_table = [response_table; response_row]; %#ok<AGROW>
        session_curves(end + 1, :) = session_mean; %#ok<AGROW>
    end
end

if options.include_figure2_males
    [single_table, single_curves] = local_figure2_males( ...
        options.figure2_results_folder, options.figure2_sessions, ...
        plot_time, baseline_window, post_window, figure2_baseline_window, ...
        response_table.Properties.VariableNames);
    response_table = [response_table; single_table];
    session_curves = [session_curves; single_curves];
end

valid_response = isfinite(response_table.PostMinusBaseline);
if ~any(valid_response)
    error('DeltaSex:NoFiniteResponse', ...
        'No session-by-animal observation has a finite delta response.');
end

baseline_samples = plot_time >= baseline_window(1) & ...
    plot_time < baseline_window(2);
session_baseline_means = ...
    mean(session_curves(:, baseline_samples), 2, 'omitnan');

[animal_table, animal_curves, animal_baseline_means] = local_pool_by_animal( ...
    response_table, session_curves, plot_time, baseline_window);
[group_summary, group_curves] = local_group_summary( ...
    animal_table, animal_curves, plot_time, baseline_window);

[response_model, response_coefficients, response_model_type, ...
    response_model_metadata] = ...
    local_response_model(response_table, options.fit_models);
[window_model, window_coefficients, window_model_type, window_table, ...
    window_model_metadata] = ...
    local_window_model(response_table, options.fit_models);
primary_inference = local_primary_sex_inference(response_coefficients);

two_animal_use = response_table.Source == "two-animal";
two_animal_response_table = response_table(two_animal_use, :);
two_animal_session_curves = session_curves(two_animal_use, :);
[two_animal_table, two_animal_curves, ~] = local_pool_by_animal( ...
    two_animal_response_table, two_animal_session_curves, ...
    plot_time, baseline_window);
[two_animal_group_summary, ~] = local_group_summary( ...
    two_animal_table, two_animal_curves, plot_time, baseline_window);
[two_animal_response_model, two_animal_response_coefficients, ...
    two_animal_response_model_type, two_animal_response_model_metadata] = ...
    local_two_animal_response_model(two_animal_response_table, ...
    options.fit_models);
two_animal_primary_inference = local_primary_sex_inference( ...
    two_animal_response_coefficients);

curve_table = local_curve_table(response_table, session_curves, plot_time);

results = struct();
results.source = source_description;
results.time = plot_time;
results.analysis_window = analysis_window;
results.baseline_window = baseline_window;
results.post_window = post_window;
results.normalization = ...
    "Figure 2 processing: per-bout log power z-scored to -2 to 0 s, " + ...
    "20-bin moving mean, samples at/after bout end and |z|>4 excluded";
results.processing_note = ...
    "Figure 2 files already contain mean log10 power. The legacy " + ...
    "two-animal MI file retains frequency-averaged raw power, so log10 " + ...
    "is necessarily applied after that stored frequency average.";
results.figure2_sessions = string(options.figure2_sessions(:));
results.session_animal_responses = response_table;
results.session_animal_curves = session_curves;
results.session_baseline_means = session_baseline_means;
results.session_animal_curve_table = curve_table;
results.animal_responses = animal_table;
results.animal_curves = animal_curves;
results.animal_baseline_means = animal_baseline_means;
results.group_summary = group_summary;
results.group_curves = group_curves;
results.response_model_type = response_model_type;
results.response_model = response_model;
results.response_model_coefficients = response_coefficients;
results.response_model_metadata = response_model_metadata;
results.primary_sex_inference = primary_inference;
results.window_model_type = window_model_type;
results.window_model = window_model;
results.window_model_coefficients = window_coefficients;
results.window_table = window_table;
results.window_model_metadata = window_model_metadata;
results.two_animal_session_responses = two_animal_response_table;
results.two_animal_responses = two_animal_table;
results.two_animal_group_summary = two_animal_group_summary;
results.two_animal_response_model_type = two_animal_response_model_type;
results.two_animal_response_model = two_animal_response_model;
results.two_animal_response_model_coefficients = ...
    two_animal_response_coefficients;
results.two_animal_response_model_metadata = ...
    two_animal_response_model_metadata;
results.two_animal_primary_sex_inference = two_animal_primary_inference;
results.female_animals = female_animals;
results.colors = struct('female_teal', [0.00 0.62 0.45], ...
    'male_orange', [0.90 0.62 0.00], ...
    'female_by_animal', [ ...
        0.00 0.45 0.70; ...
        0.00 0.62 0.45; ...
        0.80 0.47 0.65; ...
        0.34 0.71 0.91]);
results.saving_folder = string(output_folder);
results.figure_folder = string(figure_folder);

if options.write_outputs
    if exist(output_folder, 'dir') ~= 7
        mkdir(output_folder);
    end
    if options.make_figure && exist(figure_folder, 'dir') ~= 7
        mkdir(figure_folder);
    end
    writetable(response_table, fullfile(output_folder, ...
        'delta_response_by_session_animal.csv'));
    writetable(animal_table, fullfile(output_folder, ...
        'delta_response_by_animal.csv'));
    writetable(group_summary, fullfile(output_folder, ...
        'delta_response_sex_summary.csv'));
    writetable(two_animal_response_table, fullfile(output_folder, ...
        'delta_response_two_animals_by_session_animal.csv'));
    writetable(two_animal_table, fullfile(output_folder, ...
        'delta_response_two_animals_by_animal.csv'));
    writetable(two_animal_group_summary, fullfile(output_folder, ...
        'delta_response_two_animals_sex_summary.csv'));
    writetable(curve_table, fullfile(output_folder, ...
        'delta_psth_by_session_animal_long.csv'));
    local_write_coefficients(response_coefficients, response_model_type, ...
        fullfile(output_folder, ...
        'delta_response_mixed_model_coefficients.csv'));
    local_write_coefficients(window_coefficients, window_model_type, ...
        fullfile(output_folder, ...
        'delta_window_mixed_model_coefficients.csv'));
    local_write_coefficients(two_animal_response_coefficients, ...
        two_animal_response_model_type, fullfile(output_folder, ...
        'delta_response_two_animals_mixed_model_coefficients.csv'));
    save(fullfile(output_folder, 'male_female_delta_playbout_results.mat'), ...
        'results');
    local_write_summary(fullfile(output_folder, 'result_summary.txt'), ...
        results);
end

if options.make_figure
    figure_handle = local_plot(results);
    set(figure_handle, 'Visible', 'on');
    figure(figure_handle);
    drawnow;
    if options.write_outputs
        savefig(figure_handle, fullfile(figure_folder, ...
            'male_female_delta_playbout_psth.fig'));
        if exist('exportgraphics', 'file') == 2
            exportgraphics(figure_handle, fullfile(figure_folder, ...
                'male_female_delta_playbout_psth.png'), 'Resolution', 300);
        else
            print(figure_handle, fullfile(figure_folder, ...
                'male_female_delta_playbout_psth.png'), '-dpng', '-r300');
        end
        print(figure_handle, '-vector', '-dsvg', fullfile(figure_folder, ...
            'male_female_delta_playbout_psth.svg'));
        print(figure_handle, fullfile(figure_folder, ...
            'male_female_delta_playbout_psth.jpg'), '-djpeg', '-r300');
    end
    results.figure = figure_handle;
end

fprintf(['Analyzed %d session-by-animal observations from %d sessions and ' ...
    '%d animals.\n'], height(response_table), ...
    numel(unique(response_table.Session)), height(animal_table));
disp(group_summary);
fprintf('Plotted baseline-window means: female %.3g, male %.3g\n', ...
    results.group_curves.female.baseline_mean, ...
    results.group_curves.male.baseline_mean);
fprintf('Primary model: %s\n', response_model_type);
local_write_model_metadata(1, response_model_metadata);
local_print_primary_inference(primary_inference);
fprintf('Two-animal-only model: %s\n', two_animal_response_model_type);
local_write_model_metadata(1, two_animal_response_model_metadata);
local_print_primary_inference(two_animal_primary_inference);
if options.write_outputs
    fprintf('Statistics and results: %s\n', output_folder);
    if options.make_figure
        fprintf('Figures (FIG, SVG, JPG, PNG): %s\n', figure_folder);
    end
end
end

function bout_lengths = local_bout_lengths(recording, n_bouts)
if ~isfield(recording, 'play_bouts_table')
    error('DeltaSex:MissingBouts', ...
        'play_bouts_table is required to exclude samples after bout end.');
end
play_bouts = local_bout_times(recording.play_bouts_table);
if size(play_bouts, 1) ~= n_bouts
    error('DeltaSex:BoutCount', ...
        'play_bouts_table has %d rows but the PSTH has %d bouts.', ...
        size(play_bouts, 1), n_bouts);
end
bout_lengths = play_bouts(:, 2) - play_bouts(:, 1);
end

function play_bouts = local_bout_times(play_bouts)
if istable(play_bouts)
    play_bouts = play_bouts{:, 1:min(2, size(play_bouts, 2))};
end
play_bouts = double(play_bouts);
if size(play_bouts, 2) < 2
    error('DeltaSex:BoutShape', ...
        'play_bouts_table must contain start and end columns.');
end
play_bouts = play_bouts(:, 1:2);
end

function z = local_figure2_bout_processing(onset, time, bout_lengths, ...
    baseline_window, convert_raw_power_to_log)
% Match the Figure 2 delta PSTH: log power, per-bout -2..0 s z-score,
% 20-bin moving mean, exclusion after bout end, and |z| <= 4.
onset = double(onset);
if convert_raw_power_to_log
    onset(onset <= 0) = NaN;
    onset = log10(onset);
end
baseline = time > baseline_window(1) & time < baseline_window(2);
if ~any(baseline)
    error('DeltaSex:Figure2Baseline', ...
        'The PSTH does not cover the Figure 2 baseline (%.1f, %.1f) s.', ...
        baseline_window(1), baseline_window(2));
end
mu = mean(onset(:, baseline), 2, 'omitnan');
sd = std(onset(:, baseline), 0, 2, 'omitnan');
sd(~isfinite(sd) | sd == 0) = NaN;
z = bsxfun(@rdivide, bsxfun(@minus, onset, mu), sd);
z = movmean(z, 20, 2);
for bout_n = 1:size(z, 1)
    z(bout_n, time >= bout_lengths(bout_n)) = NaN;
end
z(abs(z) > 4) = NaN;
end

function [response_table, session_curves] = local_figure2_males( ...
    results_folder, requested_sessions, plot_time, baseline_window, ...
    post_window, figure2_baseline_window, variable_names)
response_table = local_empty_response_table();
session_curves = zeros(0, numel(plot_time));
psth_file = fullfile(results_folder, 'psth_structure_delta_updated.mat');
names_file = fullfile(results_folder, 'animal_names_delta_updated.mat');
if exist(psth_file, 'file') ~= 2 || exist(names_file, 'file') ~= 2
    warning('DeltaSex:MissingFigure2Inputs', ...
        ['Figure 2 males were not added because the required files were not ' ...
         'found in %s.'], results_folder);
    return
end
loaded_psth = load(psth_file, 'psth_structure');
loaded_names = load(names_file, 'animal_names');
if ~isfield(loaded_psth, 'psth_structure') || ...
        ~isfield(loaded_names, 'animal_names')
    error('DeltaSex:Figure2Variables', ...
        'Figure 2 MAT files must contain psth_structure and animal_names.');
end
psth_structure = loaded_psth.psth_structure;
animal_names = loaded_names.animal_names;
if numel(psth_structure) ~= size(animal_names, 1)
    error('DeltaSex:Figure2Names', ...
        'Figure 2 animal_names and psth_structure sizes differ.');
end
requested_sessions = cellstr(string(requested_sessions(:)));
found_sessions = cell(0, 1);

for item_n = 1:numel(psth_structure)
    session_name = strtrim(char(string(animal_names{item_n, 1})));
    electrode = animal_names{item_n, 2};
    if iscell(electrode)
        electrode = electrode{1};
    end
    if ischar(electrode) || (isstring(electrode) && isscalar(electrode))
        electrode = str2double(char(electrode));
    end
    if ~any(strcmp(session_name, requested_sessions)) || ...
            ~isequal(double(electrode), 1)
        continue
    end
    found_sessions{end + 1, 1} = session_name; %#ok<AGROW>
    recording = psth_structure(item_n);
    onset = double(recording.play_bout_onset);
    if isempty(onset)
        continue
    end
    bin_size = double(recording.wind_length - recording.wind_overlap);
    stored_time = double(recording.hist_range(1)) + ...
        (0:size(onset, 2) - 1) * bin_size;
    play_bouts = local_bout_times(recording.play_bouts_table);
    bout_lengths = local_bout_lengths(recording, size(onset, 1));
    partner = local_figure2_partner_indices(recording, play_bouts);
    keep_bouts = partner == 1 | partner == 2;
    onset = onset(keep_bouts, :);
    bout_lengths = bout_lengths(keep_bouts);
    partner = partner(keep_bouts);
    if isempty(onset)
        continue
    end
    bout_curves = local_figure2_bout_processing(onset, stored_time, ...
        bout_lengths, figure2_baseline_window, false);
    partner_means = nan(2, size(bout_curves, 2));
    for partner_n = 1:2
        if any(partner == partner_n)
            partner_means(partner_n, :) = ...
                mean(bout_curves(partner == partner_n, :), 1, 'omitnan');
        end
    end
    session_mean = mean(partner_means, 1, 'omitnan');
    session_mean = interp1(stored_time, session_mean, plot_time, ...
        'linear', NaN);

    tokens = regexp(session_name, '\s+', 'split');
    animal = string(tokens{1});
    baseline_mean = mean(session_mean(plot_time >= baseline_window(1) & ...
        plot_time < baseline_window(2)), 'omitnan');
    if abs(baseline_mean) < 1e-12
        baseline_mean = 0;
    end
    post_mean = mean(session_mean(plot_time >= post_window(1) & ...
        plot_time <= post_window(2)), 'omitnan');
    response = post_mean - baseline_mean;
    observation = string(session_name) + "__" + animal;
    row = table(string(session_name), animal, "male", 1, ...
        sum(keep_bouts), baseline_mean, post_mean, response, ...
        observation, "figure2-single-recorded", ...
        'VariableNames', variable_names);
    response_table = [response_table; row]; %#ok<AGROW>
    session_curves(end + 1, :) = session_mean; %#ok<AGROW>
end
missing_sessions = setdiff(requested_sessions, found_sessions, 'stable');
if ~isempty(missing_sessions)
    warning('DeltaSex:MissingFigure2Sessions', ...
        'Figure 2 delta PSTHs were not found for: %s', ...
        strjoin(missing_sessions, ', '));
end
end

function partner = local_figure2_partner_indices(recording, play_bouts)
if ~isfield(recording, 'Behavior') || ~istable(recording.Behavior)
    error('DeltaSex:Figure2Behavior', ...
        'Each Figure 2 PSTH needs its stored Behavior table.');
end
behavior = recording.Behavior;
session_rows = strcmpi(behavior.Animal, 'Session_structure');
session_rows = session_rows & ~strcmpi(behavior.Type, 'Tickling');
windows = [double(behavior.Start(session_rows)), ...
    double(behavior.End(session_rows))];
if isempty(windows)
    error('DeltaSex:Figure2PartnerWindows', ...
        'Figure 2 Behavior has no non-Tickling session windows.');
end
inside = play_bouts(:, 1).' >= windows(:, 1) & ...
    play_bouts(:, 2).' < windows(:, 2);
[~, partner] = max(inside, [], 1);
partner = double(partner(:));
end

function options = local_options(options, mi_source, default_names_file, ...
    default_two_animals_folder, datasets_two_animals_folder, ...
    default_figure2_results_folder)
defaults = struct('animal_names_file', '', 'two_animals_folder', '', ...
    'saving_folder', '', 'figure_folder', '', 'make_figure', true, ...
    'write_outputs', true, 'fit_models', true, ...
    'include_figure2_males', true, ...
    'figure2_results_folder', default_figure2_results_folder);
defaults.figure2_sessions = { ...
    'B1D1 1013 Dual'; ...
    'B1S3 1008 Single'; ...
    'B1S3 1009 Single'; ...
    'B2S2 1110 Single2'; ...
    'B2S2 1111 Single2'; ...
    'B3D2 1130 Dual'; ...
    'B4S2 0825 Single'};
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(options, names{k}) || isempty(options.(names{k}))
        options.(names{k}) = defaults.(names{k});
    end
end
options.make_figure = logical(options.make_figure);
options.write_outputs = logical(options.write_outputs);
options.fit_models = logical(options.fit_models);
options.include_figure2_males = logical(options.include_figure2_males);

source_has_names = isstruct(mi_source) && ...
    ((isscalar(mi_source) && isfield(mi_source, 'animal_names')) || ...
     (isfield(mi_source, 'animal_names') && ...
      all(arrayfun(@(item) ~isempty(item.animal_names), mi_source))));
if isempty(options.animal_names_file) && ~source_has_names
    if ischar(mi_source) || (isstring(mi_source) && isscalar(mi_source))
        [folder, name] = fileparts(char(mi_source));
        candidate_name = strrep(name, 'mi_structure_', ...
            'animal_names_mi_structure_');
        candidate = fullfile(folder, [candidate_name '.mat']);
        if exist(candidate, 'file') == 2
            options.animal_names_file = candidate;
        end
    end
    % A caller may pass mi_structure directly after loading it in the
    % workspace. Older arrays then contain no identity fields, but their
    % canonical companion file still provides the folder-order mapping.
    if isempty(options.animal_names_file) && ...
            exist(default_names_file, 'file') == 2
        options.animal_names_file = default_names_file;
    end
end
if isempty(options.two_animals_folder)
    if exist(default_two_animals_folder, 'dir') == 7
        options.two_animals_folder = default_two_animals_folder;
    elseif exist(datasets_two_animals_folder, 'dir') == 7
        options.two_animals_folder = datasets_two_animals_folder;
    end
end
end

function [mi_structure, companion_names, description] = ...
    local_load_source(mi_source, animal_names_file, two_animals_folder)
companion_names = [];
behavior_source = [];
if ischar(mi_source) || (isstring(mi_source) && isscalar(mi_source))
    file_name = char(mi_source);
    if exist(file_name, 'file') ~= 2
        error('DeltaSex:MissingMIFile', 'MI file not found: %s', file_name);
    end
    loaded = load(file_name);
    if ~isfield(loaded, 'mi_structure')
        error('DeltaSex:MissingVariable', ...
            '%s does not contain mi_structure.', file_name);
    end
    mi_structure = loaded.mi_structure;
    behavior_file = fullfile(fileparts(file_name), ...
        'behavior_structure_20bins_delta.mat');
    if exist(behavior_file, 'file') == 2
        loaded_behavior = load(behavior_file);
        if isfield(loaded_behavior, 'behavior_structure')
            behavior_source = loaded_behavior.behavior_structure;
        end
    end
    description = string(file_name);
elseif isstruct(mi_source) && isfield(mi_source, 'mi_structure') && ...
        ~isfield(mi_source, 'psth_time') && ...
        (isscalar(mi_source) || isfield(mi_source, 'animal_names'))
    % A safe wrapper is scalar:
    %   source = struct(); source.mi_structure = M; source.animal_names = N;
    % MATLAB's one-line struct('mi_structure', M, 'animal_names', N)
    % expands to a struct array when N is a cell array. Recover that common
    % accidental form as well, instead of treating its elements as MI
    % recordings.
    mi_structure = mi_source(1).mi_structure;
    if isfield(mi_source, 'animal_names')
        if isscalar(mi_source)
            companion_names = mi_source.animal_names;
        else
            companion_names = reshape({mi_source.animal_names}, ...
                size(mi_source));
        end
    end
    if isfield(mi_source, 'behavior_structure')
        behavior_source = mi_source(1).behavior_structure;
    end
    description = "in-memory loaded structure";
elseif isstruct(mi_source)
    mi_structure = mi_source;
    description = "in-memory mi_structure";
else
    error('DeltaSex:SourceType', ...
        'mi_source must be a MAT path or a structure.');
end

if ~isempty(animal_names_file)
    if exist(animal_names_file, 'file') ~= 2
        error('DeltaSex:MissingNamesFile', ...
            'Animal-names file not found: %s', animal_names_file);
    end
    names_loaded = load(animal_names_file);
    if isfield(names_loaded, 'animal_names')
        companion_names = names_loaded.animal_names;
    else
        fields = fieldnames(names_loaded);
        companion_names = names_loaded.(fields{1});
    end
end
companion_names = local_unwrap_animal_names(companion_names);
if isempty(companion_names)
    companion_names = local_names_from_caller_workspace();
end
[mi_structure, companion_names, was_nested] = ...
    local_flatten_legacy_mi(mi_structure, companion_names);
mi_structure = local_attach_legacy_behavior(mi_structure, behavior_source);
if was_nested
    description = description + " (legacy nested mi_structure)";
end
if ~isempty(two_animals_folder)
    folder_names = local_names_from_session_folders( ...
        two_animals_folder, numel(mi_structure));
    % Legacy animal_names can be a shorter list of outer-group labels
    % such as Dual/Single. They are not session identities. When the raw
    % folder count matches the flattened MI count, reconstruct every pair
    % from those folders exactly as the Estimate script did.
    if ~isempty(folder_names) && ...
            (isempty(companion_names) || ...
             ~local_names_contain_animal_pairs(companion_names))
        companion_names = folder_names;
    end
end
end

function tf = local_names_contain_animal_pairs(names)
tf = false;
if isempty(names)
    return
end
if iscell(names)
    first_column = names(:, 1);
elseif isstring(names)
    first_column = cellstr(names(:, 1));
elseif ischar(names)
    first_column = cellstr(names);
else
    return
end
tf = true;
for row = 1:numel(first_column)
    tokens = regexp(strtrim(char(string(first_column{row}))), ...
        '\s+', 'split');
    if numel(tokens) < 2
        tf = false;
        return
    end
end
end

function recordings = local_attach_legacy_behavior(recordings, source)
if isempty(source) || all(arrayfun(@(item) ...
        isfield(item, 'Behavior') && ~isempty(item.Behavior), recordings))
    return
end
tables = local_collect_behavior_tables(source);
if numel(tables) ~= numel(recordings)
    warning('DeltaSex:BehaviorStructureCount', ...
        ['The separate behavior_structure contains %d behavior tables for ' ...
         '%d MI recordings, so it cannot be used for identity recovery.'], ...
        numel(tables), numel(recordings));
    return
end
for recording_n = 1:numel(recordings)
    if ~isfield(recordings, 'Behavior') || ...
            isempty(recordings(recording_n).Behavior)
        recordings(recording_n).Behavior = tables{recording_n};
    end
end
end

function tables = local_collect_behavior_tables(value)
tables = {};
if isempty(value)
    return
end
if istable(value)
    tables = {value};
    return
end
if ~isstruct(value)
    return
end
for item_n = 1:numel(value)
    item = value(item_n);
    if isfield(item, 'Behavior') && ~isempty(item.Behavior)
        tables{end + 1, 1} = item.Behavior; %#ok<AGROW>
    elseif isfield(item, 'behavior_structure')
        nested = local_collect_behavior_tables(item.behavior_structure);
        tables = [tables; nested(:)]; %#ok<AGROW>
    elseif isfield(item, 'behavior')
        nested = local_collect_behavior_tables(item.behavior);
        tables = [tables; nested(:)]; %#ok<AGROW>
    end
end
end

function companion_names = local_names_from_caller_workspace()
companion_names = [];
try
    has_names = evalin('base', 'exist(''animal_names'', ''var'') == 1');
    if has_names
        candidate = evalin('base', 'animal_names');
        companion_names = local_unwrap_animal_names(candidate);
    end
catch
    companion_names = [];
end
end

function names = local_unwrap_animal_names(names)
% LOAD can itself be assigned to a variable, producing
% names.animal_names instead of the underlying cell array.
while isstruct(names) && isscalar(names) && ...
        isfield(names, 'animal_names')
    names = names.animal_names;
end
if ~(isempty(names) || iscell(names) || isstring(names) || ischar(names))
    names = [];
end
end

function [flat, names, was_nested] = local_flatten_legacy_mi(outer, names)
% Older result files wrap the actual recording structs one level deeper:
% outer(k).mi_structure(j).psth_time. Flatten once so every downstream
% access uses recording.psth_time and recording.psth_zscored.
flat = outer;
was_nested = false;
if isempty(outer) || ~isstruct(outer) || ...
        ~all(arrayfun(@(item) isfield(item, 'mi_structure'), outer)) || ...
        any(arrayfun(@(item) isfield(item, 'psth_time'), outer))
    return
end

counts = zeros(numel(outer), 1);
flat = struct([]);
for outer_n = 1:numel(outer)
    inner = outer(outer_n).mi_structure;
    if iscell(inner)
        inner = [inner{:}];
    end
    if ~isstruct(inner) || isempty(inner)
        error('DeltaSex:NestedStructure', ...
            'Outer MI element %d has no usable inner mi_structure.', outer_n);
    end
    counts(outer_n) = numel(inner);
    if isempty(flat)
        flat = inner(:);
    else
        flat = [flat; inner(:)]; %#ok<AGROW>
    end
end
was_nested = true;

% A companion row can describe each already-flat recording or each outer
% wrapper. Replicate outer rows only in the latter case.
name_rows = local_name_row_count(names);
if name_rows == numel(outer) && numel(flat) ~= numel(outer)
    names = local_expand_name_rows(names, counts);
elseif name_rows ~= 0 && name_rows ~= numel(flat)
    warning('DeltaSex:NestedNameCount', ...
        ['The animal_names data have %d rows, but the nested MI data ' ...
         'contain %d recordings. Names will be recovered from session ' ...
         'folders if available.'], name_rows, numel(flat));
    names = [];
end

% Handle an additional wrapper level without changing already-flat files.
if all(arrayfun(@(item) isfield(item, 'mi_structure'), flat)) && ...
        ~any(arrayfun(@(item) isfield(item, 'psth_time'), flat))
    [flat, names] = local_flatten_legacy_mi(flat, names);
end
end

function n = local_name_row_count(names)
if isempty(names)
    n = 0;
elseif ischar(names)
    n = size(names, 1);
else
    n = size(names, 1);
end
end

function expanded = local_expand_name_rows(names, counts)
if iscell(names)
    expanded = cell(sum(counts), size(names, 2));
elseif isstring(names)
    expanded = strings(sum(counts), size(names, 2));
elseif ischar(names)
    expanded = strings(sum(counts), 1);
else
    expanded = [];
    return
end
next_row = 1;
for row = 1:numel(counts)
    target = next_row:(next_row + counts(row) - 1);
    if iscell(names)
        expanded(target, :) = repmat(names(row, :), counts(row), 1);
    elseif isstring(names)
        expanded(target, :) = repmat(names(row, :), counts(row), 1);
    else
        expanded(target, 1) = repmat(string(strtrim(names(row, :))), ...
            counts(row), 1);
    end
    next_row = target(end) + 1;
end
end

function companion_names = local_names_from_session_folders( ...
    two_animals_folder, expected_sessions)
companion_names = [];
if exist(two_animals_folder, 'dir') ~= 7
    return
end
entries = dir(two_animals_folder);
entries = entries([entries.isdir] & ...
    ~ismember({entries.name}, {'.', '..'}));
if numel(entries) ~= expected_sessions
    warning('DeltaSex:SessionFolderCount', ...
        ['Found %d session folders in %s but %d MI structure elements. ' ...
         'Folder order will not be used for signal identity.'], ...
        numel(entries), two_animals_folder, expected_sessions);
    return
end
companion_names = cell(expected_sessions, 2);
for session_n = 1:expected_sessions
    companion_names{session_n, 1} = entries(session_n).name;
    companion_names{session_n, 2} = 1;
end
end

function [session_name, animal_names] = local_recording_names( ...
    recording, companion_names, session_n)
session_name = "";
animal_names = {};
if isfield(recording, 'session_name') && ~isempty(recording.session_name)
    session_name = string(recording.session_name);
end
if isfield(recording, 'animal_names') && ...
        numel(recording.animal_names) >= 2
    animal_names = cellstr(string(recording.animal_names(:)'));
end

if isempty(animal_names) && ~isempty(companion_names)
    if iscell(companion_names)
        if size(companion_names, 1) >= session_n
            source_name = companion_names{session_n, 1};
        else
            source_name = '';
        end
    elseif isstring(companion_names)
        source_name = companion_names(session_n, 1);
    elseif ischar(companion_names) && size(companion_names, 1) >= session_n
        source_name = strtrim(companion_names(session_n, :));
    else
        source_name = '';
    end
    tokens = regexp(strtrim(char(string(source_name))), '\s+', 'split');
    if numel(tokens) >= 2
        animal_names = tokens(1:2);
        if strlength(session_name) == 0
            session_name = string(strtrim(char(string(source_name))));
        end
    elseif numel(tokens) == 1 && ~isempty(tokens{1}) && ...
            isfield(recording, 'Behavior') && ~isempty(recording.Behavior)
        % Legacy animal_names files contain one repeated-animal code per
        % outer group (for example Dual, Dual, ..., Single), not a session
        % folder name. The MI generator used that repeated animal as delta
        % slot 1. Recover slot 2 as the other actor in this recording.
        repeated_animal = string(tokens{1});
        behavior_animals = local_behavior_animals(recording.Behavior);
        repeated_match = strcmpi(behavior_animals, repeated_animal);
        other_animals = behavior_animals(~repeated_match);
        if any(repeated_match) && numel(other_animals) == 1
            animal_names = {char(repeated_animal), char(other_animals)};
            if strlength(session_name) == 0
                session_name = sprintf('%s %s session_%d', ...
                    animal_names{1}, animal_names{2}, session_n);
            end
        end
    end
end

if isempty(animal_names) && strlength(session_name) > 0
    tokens = regexp(strtrim(char(session_name)), '\s+', 'split');
    if numel(tokens) >= 2
        animal_names = tokens(1:2);
    end
end
if strlength(session_name) == 0
    session_name = "session_" + session_n;
end

% The MI generator loads LFP_<first folder token> into psth_zscored(1,:,:)
% and LFP_<second folder token> into psth_zscored(2,:,:). This is also the
% animal_A/animal_B convention in Estimate_playbout_behavior_variables.
% Validate saved metadata against that folder order rather than involving
% the focal tracking map, which controls animal_pos/partner_pos only.
folder_tokens = regexp(strtrim(char(session_name)), '\s+', 'split');
if numel(folder_tokens) >= 2 && ~isempty(animal_names)
    folder_animals = folder_tokens(1:2);
    if ~all(strcmpi(folder_animals, animal_names(1:2)))
        error('DeltaSex:SignalIdentityMismatch', ...
            ['Delta-signal metadata {%s, %s} disagrees with session-folder ' ...
             'order {%s, %s} for "%s". Refusing to swap identities.'], ...
            animal_names{1}, animal_names{2}, folder_animals{1}, ...
            folder_animals{2}, session_name);
    end
    animal_names = folder_animals;
end
if isfield(recording, 'Behavior') && ~isempty(recording.Behavior) && ...
        ~isempty(animal_names)
    behavior_animals = local_behavior_animals(recording.Behavior);
    if ~all(ismember(lower(string(animal_names(1:2))), ...
            lower(string(behavior_animals))))
        error('DeltaSex:FolderBehaviorMismatch', ...
            ['Folder-order animals {%s, %s} are not both present in the ' ...
             'behavior actors for MI structure element %d. Refusing this ' ...
             'identity mapping.'], animal_names{1}, animal_names{2}, session_n);
    end
end
end

function animals = local_behavior_animals(behavior)
animals = strings(0, 1);
if istable(behavior) && ismember('Animal', ...
        behavior.Properties.VariableNames)
    animals = string(behavior.Animal);
elseif isstruct(behavior) && isfield(behavior, 'Animal')
    animals = string({behavior.Animal});
end
animals = strtrim(animals(:));
animals = animals(animals ~= "" & ...
    ~strcmpi(animals, "Session_structure") & ...
    ~strcmpi(animals, "Reversal"));
animals = unique(animals, 'stable');
end

function sex = local_sex(animal, female_animals)
if any(strcmpi(char(animal), female_animals))
    sex = "female";
else
    sex = "male";
end
end

function response_table = local_empty_response_table()
response_table = table('Size', [0 10], ...
    'VariableTypes', {'string', 'string', 'string', 'double', 'double', ...
    'double', 'double', 'double', 'string', 'string'}, ...
    'VariableNames', {'Session', 'Animal', 'Sex', 'DeltaSignalSlot', 'NBouts', ...
    'BaselineMean', 'PostMean', 'PostMinusBaseline', 'Observation', 'Source'});
end

function [animal_table, animal_curves, baseline_means] = local_pool_by_animal( ...
    response_table, session_curves, time, baseline_window)
animals = unique(response_table.Animal, 'stable');
animal_table = table('Size', [numel(animals) 7], ...
    'VariableTypes', {'string', 'string', 'double', 'double', 'double', ...
    'double', 'double'}, ...
    'VariableNames', {'Animal', 'Sex', 'NSessions', 'NBouts', ...
    'BaselineMean', 'PostMean', 'PostMinusBaseline'});
animal_curves = nan(numel(animals), size(session_curves, 2));
for animal_n = 1:numel(animals)
    use = response_table.Animal == animals(animal_n);
    animal_table.Animal(animal_n) = animals(animal_n);
    animal_table.Sex(animal_n) = response_table.Sex(find(use, 1));
    animal_table.NSessions(animal_n) = sum(use);
    animal_table.NBouts(animal_n) = sum(response_table.NBouts(use));
    animal_table.BaselineMean(animal_n) = ...
        mean(response_table.BaselineMean(use), 'omitnan');
    animal_table.PostMean(animal_n) = ...
        mean(response_table.PostMean(use), 'omitnan');
    animal_table.PostMinusBaseline(animal_n) = ...
        mean(response_table.PostMinusBaseline(use), 'omitnan');
    animal_curves(animal_n, :) = mean(session_curves(use, :), 1, 'omitnan');
end
baseline = time >= baseline_window(1) & time < baseline_window(2);
baseline_means = mean(animal_curves(:, baseline), 2, 'omitnan');
end

function [summary, curves] = local_group_summary( ...
    animal_table, animal_curves, time, baseline_window)
sex_names = ["female"; "male"];
summary = table('Size', [2 8], ...
    'VariableTypes', {'string', 'double', 'double', 'double', ...
    'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'Sex', 'NAnimals', 'MeanResponse', 'CILower', ...
    'CIUpper', 'MeanBaseline', 'MeanPost', 'PostMinusBaseline'});
curves = struct();
for sex_n = 1:2
    use = animal_table.Sex == sex_names(sex_n);
    values = animal_table.PostMinusBaseline(use);
    [mean_value, lower, upper] = local_mean_ci(values);
    summary.Sex(sex_n) = sex_names(sex_n);
    summary.NAnimals(sex_n) = sum(use);
    summary.MeanResponse(sex_n) = mean_value;
    summary.CILower(sex_n) = lower;
    summary.CIUpper(sex_n) = upper;
    summary.MeanBaseline(sex_n) = ...
        mean(animal_table.BaselineMean(use), 'omitnan');
    summary.MeanPost(sex_n) = mean(animal_table.PostMean(use), 'omitnan');
    summary.PostMinusBaseline(sex_n) = mean_value;

    [curve_mean, curve_lower, curve_upper] = ...
        local_pointwise_ci(animal_curves(use, :));
    baseline = time >= baseline_window(1) & time < baseline_window(2);
    group_baseline_mean = mean(curve_mean(baseline), 'omitnan');
    field = char(sex_names(sex_n));
    curves.(field) = struct('time', time, 'mean', curve_mean, ...
        'lower', curve_lower, 'upper', curve_upper, ...
        'n_animals', sum(use), ...
        'baseline_mean', group_baseline_mean);
end

female = animal_table.PostMinusBaseline(animal_table.Sex == "female");
male = animal_table.PostMinusBaseline(animal_table.Sex == "male");
[difference, lower, upper] = local_difference_ci(male, female);
summary.MaleMinusFemale = repmat(difference, height(summary), 1);
summary.MaleMinusFemaleCILower = repmat(lower, height(summary), 1);
summary.MaleMinusFemaleCIUpper = repmat(upper, height(summary), 1);
end

function [model, coefficients, model_type, metadata] = ...
    local_two_animal_response_model(response_table, fit_models)
if isempty(response_table) || ...
        any(response_table.Source ~= "two-animal")
    error('DeltaSex:TwoAnimalModelSource', ...
        'The two-animal-only model received non-two-animal observations.');
end
[model, coefficients, base_model_type, metadata] = ...
    local_response_model(response_table, fit_models);
model_type = "two-animal-only " + base_model_type;
end

function [model, coefficients, model_type, metadata] = ...
    local_response_model(response_table, fit_models)
model = [];
coefficients = table();
model_type = "not fit";
data = response_table(isfinite(response_table.PostMinusBaseline), :);
metadata = local_model_metadata(data);
if ~fit_models
    return
end
if numel(unique(data.Sex)) < 2
    model_type = "not fit: only one sex";
    return
end
data.Sex = categorical(data.Sex, {'female', 'male'});
data.Animal = categorical(data.Animal);
data.Session = categorical(data.Session);

if exist('fitlme', 'file') == 2 && ...
        numel(unique(data.Animal)) >= 3 && ...
        numel(unique(data.Session)) >= 2
    try
        model = fitlme(data, ...
            'PostMinusBaseline ~ Sex + (1|Animal) + (1|Session)', ...
            'FitMethod', 'REML');
        model_type = "crossed LME: animal and session random intercepts";
        metadata.Formula = ...
            "PostMinusBaseline ~ Sex + (1|Animal) + (1|Session)";
        metadata.EstimationMethod = "REML";
        coefficients = model.Coefficients;
        return
    catch exception
        warning('DeltaSex:ResponseLME', ...
            'Crossed response LME failed: %s', exception.message);
    end
end
if exist('fitlme', 'file') == 2 && numel(unique(data.Animal)) >= 2
    try
        model = fitlme(data, ...
            'PostMinusBaseline ~ Sex + (1|Animal)', 'FitMethod', 'REML');
        model_type = "LME fallback: animal random intercept";
        metadata.Formula = "PostMinusBaseline ~ Sex + (1|Animal)";
        metadata.EstimationMethod = "REML";
        coefficients = model.Coefficients;
        return
    catch exception
        warning('DeltaSex:ResponseAnimalLME', ...
            'Animal-intercept response LME failed: %s', exception.message);
    end
end
if exist('fitlm', 'file') == 2
    model = fitlm(data, 'PostMinusBaseline ~ Sex');
    model_type = "linear-model fallback: repeated measures not modeled";
    metadata.Formula = "PostMinusBaseline ~ Sex";
    metadata.EstimationMethod = "ordinary least squares";
    coefficients = model.Coefficients;
else
    model_type = "not fit: Statistics and Machine Learning Toolbox unavailable";
end
end

function [model, coefficients, model_type, window_table, metadata] = ...
    local_window_model(response_table, fit_models)
n = height(response_table);
window_table = table( ...
    [response_table.Session; response_table.Session], ...
    [response_table.Animal; response_table.Animal], ...
    [response_table.Sex; response_table.Sex], ...
    [response_table.Observation; response_table.Observation], ...
    [repmat("baseline", n, 1); repmat("post", n, 1)], ...
    [response_table.BaselineMean; response_table.PostMean], ...
    'VariableNames', {'Session', 'Animal', 'Sex', 'Observation', ...
    'Window', 'MeanDelta'});
window_table = window_table(isfinite(window_table.MeanDelta), :);
model = [];
coefficients = table();
model_type = "not fit";
metadata = local_model_metadata(window_table);
if ~fit_models || numel(unique(window_table.Sex)) < 2
    return
end
window_table.Sex = categorical(window_table.Sex, {'female', 'male'});
window_table.Window = categorical(window_table.Window, {'baseline', 'post'});
window_table.Animal = categorical(window_table.Animal);
window_table.Session = categorical(window_table.Session);
window_table.Observation = categorical(window_table.Observation);

if exist('fitlme', 'file') == 2 && ...
        numel(unique(window_table.Animal)) >= 3 && ...
        numel(unique(window_table.Session)) >= 2
    try
        model = fitlme(window_table, ['MeanDelta ~ Sex*Window + ' ...
            '(1|Animal) + (1|Session) + (1|Observation)'], ...
            'FitMethod', 'REML');
        model_type = ['window-interaction LME: animal, session, and ' ...
            'observation random intercepts'];
        metadata.Formula = "MeanDelta ~ Sex*Window + (1|Animal) + " + ...
            "(1|Session) + (1|Observation)";
        metadata.EstimationMethod = "REML";
        coefficients = model.Coefficients;
        return
    catch exception
        warning('DeltaSex:WindowLME', ...
            'Window-interaction LME failed: %s', exception.message);
    end
end
if exist('fitlme', 'file') == 2 && ...
        numel(unique(window_table.Animal)) >= 2
    try
        model = fitlme(window_table, ['MeanDelta ~ Sex*Window + ' ...
            '(1|Animal) + (1|Observation)'], 'FitMethod', 'REML');
        model_type = ['window-interaction LME fallback: animal and ' ...
            'observation random intercepts'];
        metadata.Formula = "MeanDelta ~ Sex*Window + (1|Animal) + " + ...
            "(1|Observation)";
        metadata.EstimationMethod = "REML";
        coefficients = model.Coefficients;
        return
    catch exception
        warning('DeltaSex:WindowAnimalLME', ...
            'Animal/observation window LME failed: %s', exception.message);
    end
end
if exist('fitlme', 'file') == 2
    try
        model = fitlme(window_table, ...
            'MeanDelta ~ Sex*Window + (1|Observation)', ...
            'FitMethod', 'REML');
        model_type = ['window-interaction LME fallback: paired ' ...
            'observation random intercept'];
        metadata.Formula = ...
            "MeanDelta ~ Sex*Window + (1|Observation)";
        metadata.EstimationMethod = "REML";
        coefficients = model.Coefficients;
        return
    catch exception
        warning('DeltaSex:WindowObservationLME', ...
            'Paired-observation window LME failed: %s', exception.message);
    end
end
model_type = "not fit: mixed model unavailable or all fits failed";
end

function metadata = local_model_metadata(data)
metadata = struct( ...
    'Formula', "", ...
    'EstimationMethod', "", ...
    'NModelRows', height(data), ...
    'NSessions', numel(unique(data.Session)), ...
    'NAnimals', numel(unique(data.Animal)), ...
    'NSessionAnimalObservations', NaN);
if ismember('Observation', data.Properties.VariableNames)
    metadata.NSessionAnimalObservations = ...
        numel(unique(data.Observation));
else
    metadata.NSessionAnimalObservations = height(data);
end
end

function curve_table = local_curve_table(response_table, curves, time)
n_observations = height(response_table);
n_time = numel(time);
curve_table = table( ...
    repelem(response_table.Session, n_time), ...
    repelem(response_table.Animal, n_time), ...
    repelem(response_table.Sex, n_time), ...
    repelem(response_table.Source, n_time), ...
    repmat(time(:), n_observations, 1), ...
    reshape(curves', [], 1), ...
    'VariableNames', {'Session', 'Animal', 'Sex', 'Source', 'Time', 'MeanDelta'});
end

function [mean_value, lower, upper] = local_mean_ci(values)
values = values(isfinite(values));
mean_value = mean(values, 'omitnan');
n = numel(values);
if n < 2
    lower = NaN;
    upper = NaN;
    return
end
critical = local_t_critical(n - 1);
half_width = critical * std(values, 0) / sqrt(n);
lower = mean_value - half_width;
upper = mean_value + half_width;
end

function [mean_curve, lower, upper] = local_pointwise_ci(curves)
mean_curve = mean(curves, 1, 'omitnan');
n = sum(isfinite(curves), 1);
sd = std(curves, 0, 1, 'omitnan');
critical = arrayfun(@(df) local_t_critical(df), max(n - 1, 0));
half_width = critical .* sd ./ sqrt(n);
half_width(n < 2) = NaN;
lower = mean_curve - half_width;
upper = mean_curve + half_width;
end

function [difference, lower, upper] = local_difference_ci(first, second)
first = first(isfinite(first));
second = second(isfinite(second));
difference = mean(first, 'omitnan') - mean(second, 'omitnan');
if numel(first) < 2 || numel(second) < 2
    lower = NaN;
    upper = NaN;
    return
end
v1 = var(first, 0) / numel(first);
v2 = var(second, 0) / numel(second);
se = sqrt(v1 + v2);
if se == 0
    lower = difference;
    upper = difference;
    return
end
df = (v1 + v2)^2 / ...
    (v1^2 / (numel(first) - 1) + v2^2 / (numel(second) - 1));
half_width = local_t_critical(df) * se;
lower = difference - half_width;
upper = difference + half_width;
end

function critical = local_t_critical(df)
if df <= 0 || ~isfinite(df)
    critical = NaN;
elseif exist('tinv', 'file') == 2
    critical = tinv(0.975, df);
else
    critical = 1.96;
end
end

function figure_handle = local_plot(results)
female_color = results.colors.female_teal;
male_color = results.colors.male_orange;
colors = [female_color; male_color];
sex_names = ["female", "male"];

figure_handle = figure('Color', 'w', ...
    'Name', 'Male-female delta power at play onset', ...
    'Units', 'normalized', 'OuterPosition', [0.03 0.15 0.94 0.65]);
layout = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(layout, 1);
hold(ax, 'on');
y_limits = local_curve_limits(results);
patch(ax, [-1 0 0 -1], [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
    [0.5 0.5 0.5], 'FaceAlpha', 0.035, 'EdgeColor', 'none');
patch(ax, [0 1 1 0], [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
    [0.5 0.5 0.5], 'FaceAlpha', 0.015, 'EdgeColor', 'none');

for sex_n = 1:2
    sex = sex_names(sex_n);
    color = colors(sex_n, :);
    light_color = color + (1 - color) * 0.78;
    use = results.session_animal_responses.Sex == sex;
    for row = find(use)'
        plot(ax, results.time, results.session_animal_curves(row, :), ...
            '-', 'Color', light_color, 'LineWidth', 0.35, ...
            'HandleVisibility', 'off');
    end
    group = results.group_curves.(char(sex));
    finite_ci = isfinite(group.lower) & isfinite(group.upper);
    if any(finite_ci)
        fill(ax, [results.time(finite_ci), fliplr(results.time(finite_ci))], ...
            [group.upper(finite_ci), fliplr(group.lower(finite_ci))], ...
            color, 'FaceAlpha', 0.18, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
    end
    plot(ax, results.time, group.mean, '-', 'Color', color, ...
        'LineWidth', 2.5, ...
        'DisplayName', sprintf('%s (n = %d animals)', ...
        local_title_case(char(sex)), group.n_animals));
end
xline(ax, 0, '--', 'Play onset', 'LabelVerticalAlignment', 'bottom', ...
    'Color', [0.25 0.25 0.25], 'HandleVisibility', 'off');
yline(ax, 0, ':', 'Color', [0.35 0.35 0.35], ...
    'HandleVisibility', 'off');
xlim(ax, [-1 1]);
ylim(ax, y_limits);
xlabel(ax, 'Time from play-bout onset (s)');
ylabel(ax, 'Delta power (per-bout z-score)');
title(ax, 'Play-onset delta-power PSTH');
text(ax, -0.5, y_limits(2), 'Pre-onset', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', 'Color', [0.35 0.35 0.35]);
text(ax, 0.5, y_limits(2), 'Post-onset', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', 'Color', [0.35 0.35 0.35]);
legend(ax, 'Location', 'best', 'Box', 'off');
box(ax, 'off');

ax = nexttile(layout, 2);
local_plot_response_scatter(ax, results.session_animal_responses, ...
    results.animal_responses, results.group_summary, ...
    results.primary_sex_inference, 'All recordings', false, results);

ax = nexttile(layout, 3);
local_plot_response_scatter(ax, results.two_animal_session_responses, ...
    results.two_animal_responses, results.two_animal_group_summary, ...
    results.two_animal_primary_sex_inference, ...
    'Two-animal recordings only (paired sessions)', true, results);

title(layout, ['Delta response around play-bout onset; thin curves are ' ...
    'session-by-animal means']);
end

function local_plot_response_scatter(ax, session_table, animal_table, ...
    group_summary, inference, panel_title, connect_sessions, results)
hold(ax, 'on');
sex_names = ["female", "male"];
sex_colors = [results.colors.female_teal; results.colors.male_orange];
female_palette = results.colors.female_by_animal;

if connect_sessions
    sessions = unique(session_table.Session, 'stable');
    for session_n = 1:numel(sessions)
        use = session_table.Session == sessions(session_n);
        female_row = find(use & session_table.Sex == "female", 1);
        male_row = find(use & session_table.Sex == "male", 1);
        if ~isempty(female_row) && ~isempty(male_row)
            plot(ax, [1 2], session_table.PostMinusBaseline( ...
                [female_row male_row]), '-', 'Color', [0.82 0.82 0.82], ...
                'LineWidth', 0.6, 'HandleVisibility', 'off');
        end
    end
end

for sex_n = 1:2
    sex = sex_names(sex_n);
    base_color = sex_colors(sex_n, :);
    session_use = find(session_table.Sex == sex);
    n_session = numel(session_use);
    if n_session == 1
        jitter = 0;
    else
        jitter = linspace(-0.10, 0.10, n_session)';
    end
    for point_n = 1:n_session
        row = session_use(point_n);
        color = local_scatter_animal_color( ...
            session_table.Animal(row), sex, results.female_animals, ...
            female_palette, base_color);
        light_color = color + (1 - color) * 0.45;
        scatter(ax, sex_n + jitter(point_n), ...
            session_table.PostMinusBaseline(row), 22, light_color, ...
            'filled', 'MarkerFaceAlpha', 0.7, ...
            'HandleVisibility', 'off');
    end

    animal_use = find(animal_table.Sex == sex);
    for point_n = 1:numel(animal_use)
        row = animal_use(point_n);
        color = local_scatter_animal_color( ...
            animal_table.Animal(row), sex, results.female_animals, ...
            female_palette, base_color);
        scatter(ax, sex_n, animal_table.PostMinusBaseline(row), 48, ...
            color, 'filled', 'MarkerEdgeColor', 'w', ...
            'HandleVisibility', 'off');
    end

    summary_row = group_summary.Sex == sex;
    group_mean = group_summary.MeanResponse(summary_row);
    lower = group_summary.CILower(summary_row);
    upper = group_summary.CIUpper(summary_row);
    if isfinite(lower) && isfinite(upper)
        plot(ax, [sex_n sex_n], [lower upper], '-', 'Color', base_color, ...
            'LineWidth', 2, 'HandleVisibility', 'off');
    end
    plot(ax, [sex_n - 0.18 sex_n + 0.18], [group_mean group_mean], ...
        '-', 'Color', base_color * 0.70, 'LineWidth', 3, ...
        'HandleVisibility', 'off');
end

female_present = unique(animal_table.Animal( ...
    animal_table.Sex == "female"), 'stable');
for animal_n = 1:numel(female_present)
    color = local_scatter_animal_color(female_present(animal_n), "female", ...
        results.female_animals, female_palette, results.colors.female_teal);
    scatter(ax, NaN, NaN, 36, color, 'filled', ...
        'DisplayName', char(female_present(animal_n)));
end
if any(animal_table.Sex == "male")
    scatter(ax, NaN, NaN, 36, results.colors.male_orange, 'filled', ...
        'DisplayName', 'Male rats');
end

yline(ax, 0, ':', 'Color', [0.35 0.35 0.35], ...
    'HandleVisibility', 'off');
xlim(ax, [0.5 2.5]);
xticks(ax, [1 2]);
xticklabels(ax, {'Female', 'Male'});
ylabel(ax, 'Post minus baseline delta power');
title(ax, panel_title);
local_annotate_primary_inference(ax, inference);
legend(ax, 'Location', 'best', 'Box', 'off');
box(ax, 'off');
end

function color = local_scatter_animal_color( ...
    animal, sex, female_animals, female_palette, default_color)
color = default_color;
if sex ~= "female"
    return
end
index = find(strcmpi(char(animal), female_animals), 1);
if ~isempty(index) && index <= size(female_palette, 1)
    color = female_palette(index, :);
end
end

function limits = local_curve_limits(results)
values = results.session_animal_curves(:);
values = values(isfinite(values));
if isempty(values)
    limits = [-1 1];
    return
end
limits = [min(values), max(values)];
padding = max(0.1, 0.08 * diff(limits));
if diff(limits) == 0
    padding = max(0.1, abs(limits(1)) * 0.1);
end
limits = limits + [-padding padding];
end

function text = local_title_case(text)
if ~isempty(text)
    text(1) = upper(text(1));
end
end

function local_write_summary(file_name, results)
file_id = fopen(file_name, 'w');
if file_id < 0
    error('DeltaSex:SummaryFile', 'Cannot write %s.', file_name);
end
cleanup = onCleanup(@() fclose(file_id)); %#ok<NASGU>
fprintf(file_id, 'Male-female delta response around play-bout onset\n');
fprintf(file_id, 'Source: %s\n', results.source);
fprintf(file_id, ['Processing: Figure 2 per-bout log-power z-score using ' ...
    '-2 to 0 s, 20-bin moving mean, samples at/after bout end and |z|>4 ' ...
    'excluded. Session means are not normalized again.\n']);
fprintf(file_id, '%s\n', char(results.processing_note));
fprintf(file_id, ...
    'Response: mean 0 to +1 s minus mean -1 to 0 s.\n');
fprintf(file_id, ['Each model row is one session-by-animal mean; sessions ' ...
    'are not pooled before modeling.\n\n']);
for row = 1:height(results.group_summary)
    item = results.group_summary(row, :);
    curve = results.group_curves.(char(item.Sex));
    fprintf(file_id, ...
        ['%s: %.4g, 95%% CI [%.4g, %.4g], n=%d animals; ' ...
         'plotted baseline-window mean %.4g\n'], ...
        item.Sex, item.MeanResponse, item.CILower, item.CIUpper, ...
        item.NAnimals, curve.baseline_mean);
end
fprintf(file_id, '\nMale - female: %.4g, descriptive 95%% CI [%.4g, %.4g]\n', ...
    results.group_summary.MaleMinusFemale(1), ...
    results.group_summary.MaleMinusFemaleCILower(1), ...
    results.group_summary.MaleMinusFemaleCIUpper(1));
fprintf(file_id, '\nPrimary model: %s\n', results.response_model_type);
local_write_model_metadata(file_id, results.response_model_metadata);
local_write_primary_inference(file_id, results.primary_sex_inference);
local_print_coefficients(file_id, results.response_model_coefficients);
fprintf(file_id, '\nTwo-animal-recordings-only model: %s\n', ...
    results.two_animal_response_model_type);
local_write_model_metadata(file_id, ...
    results.two_animal_response_model_metadata);
local_write_primary_inference(file_id, ...
    results.two_animal_primary_sex_inference);
local_print_coefficients(file_id, ...
    results.two_animal_response_model_coefficients);
fprintf(file_id, '\nBaseline/post interaction model: %s\n', ...
    results.window_model_type);
local_write_model_metadata(file_id, results.window_model_metadata);
local_print_coefficients(file_id, results.window_model_coefficients);
end

function local_write_model_metadata(file_id, metadata)
fprintf(file_id, '  Formula: %s\n', char(metadata.Formula));
fprintf(file_id, '  Estimation method: %s\n', ...
    char(metadata.EstimationMethod));
fprintf(file_id, ['  Model rows: %d; session-by-animal observations: %d; ' ...
    'sessions: %d; animals: %d\n'], metadata.NModelRows, ...
    metadata.NSessionAnimalObservations, metadata.NSessions, ...
    metadata.NAnimals);
end

function inference = local_primary_sex_inference(coefficients)
inference = table("", NaN, NaN, NaN, NaN, NaN, false, ...
    'VariableNames', {'Term', 'MaleMinusFemale', 'CILower', 'CIUpper', ...
    'DegreesOfFreedom', 'PValue', 'Significant'});
if isempty(coefficients)
    return
end
[names, variable_names] = local_coefficient_metadata(coefficients);
lower_names = lower(string(names));
is_sex = contains(lower_names, "sex") & contains(lower_names, "male");
is_interaction = contains(lower_names, ":");
row = find(is_sex & ~is_interaction, 1);
if isempty(row)
    row = find(is_sex, 1);
end
% Older Statistics Toolbox dataset outputs can omit observation names.
% The primary formula is fixed as Intercept + Sex, with female as the
% reference category, so its two-row coefficient array is unambiguously
% [(Intercept); Sex_male].
if isempty(row) && size(coefficients, 1) == 2
    row = 2;
    names{row} = 'Sex_male';
end
if isempty(row)
    return
end
inference.Term = string(names{row});
inference.MaleMinusFemale = coefficients.Estimate(row);
if all(ismember({'Lower', 'Upper'}, variable_names))
    inference.CILower = coefficients.Lower(row);
    inference.CIUpper = coefficients.Upper(row);
end
if ismember('DF', variable_names)
    inference.DegreesOfFreedom = coefficients.DF(row);
end
if ismember('pValue', variable_names)
    inference.PValue = coefficients.pValue(row);
end
inference.Significant = isfinite(inference.PValue) && ...
    inference.PValue < 0.05;
end

function local_annotate_primary_inference(ax, inference)
if ~isfinite(inference.PValue)
    message = 'Mixed-model sex contrast unavailable';
elseif isfinite(inference.CILower) && isfinite(inference.CIUpper) && ...
        isfinite(inference.DegreesOfFreedom)
    message = sprintf([ ...
        ['LME male - female = %.3g\n95%% CI [%.3g, %.3g]\n' ...
         'df = %.3g; p = %.3g (%s)']], ...
        inference.MaleMinusFemale, inference.CILower, inference.CIUpper, ...
        inference.DegreesOfFreedom, inference.PValue, ...
        local_significance_word(inference.Significant));
elseif isfinite(inference.CILower) && isfinite(inference.CIUpper)
    message = sprintf([ ...
        'LME male - female = %.3g\n95%% CI [%.3g, %.3g]\np = %.3g (%s)'], ...
        inference.MaleMinusFemale, inference.CILower, inference.CIUpper, ...
        inference.PValue, local_significance_word(inference.Significant));
else
    message = sprintf('LME male - female = %.3g\np = %.3g (%s)', ...
        inference.MaleMinusFemale, inference.PValue, ...
        local_significance_word(inference.Significant));
end
text(ax, 0.03, 0.97, message, 'Units', 'normalized', ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
    'Color', [0.15 0.15 0.15], 'BackgroundColor', 'w');
end

function local_print_primary_inference(inference)
if ~isfinite(inference.PValue)
    fprintf('Primary male-female significance: unavailable.\n');
    return
end
if isfinite(inference.CILower) && isfinite(inference.CIUpper) && ...
        isfinite(inference.DegreesOfFreedom)
    fprintf(['Primary male-female contrast: estimate %.4g, 95%% CI ' ...
        '[%.4g, %.4g], df=%.4g, p=%.4g (%s at alpha=0.05).\n'], ...
        inference.MaleMinusFemale, inference.CILower, inference.CIUpper, ...
        inference.DegreesOfFreedom, inference.PValue, ...
        local_significance_word(inference.Significant));
elseif isfinite(inference.CILower) && isfinite(inference.CIUpper)
    fprintf(['Primary male-female contrast: estimate %.4g, 95%% CI ' ...
        '[%.4g, %.4g], df unavailable, p=%.4g (%s at alpha=0.05).\n'], ...
        inference.MaleMinusFemale, inference.CILower, inference.CIUpper, ...
        inference.PValue, local_significance_word(inference.Significant));
else
    fprintf(['Primary male-female contrast: estimate %.4g, p=%.4g ' ...
        '(%s at alpha=0.05).\n'], inference.MaleMinusFemale, ...
        inference.PValue, local_significance_word(inference.Significant));
end
end

function local_write_primary_inference(file_id, inference)
if ~isfinite(inference.PValue)
    fprintf(file_id, 'Primary male-female significance unavailable.\n');
    return
end
if isfinite(inference.CILower) && isfinite(inference.CIUpper) && ...
        isfinite(inference.DegreesOfFreedom)
    fprintf(file_id, ['Primary male-female contrast: estimate %.4g, ' ...
        '95%% CI [%.4g, %.4g], df=%.4g, p=%.4g (%s at alpha=0.05).\n'], ...
        inference.MaleMinusFemale, inference.CILower, inference.CIUpper, ...
        inference.DegreesOfFreedom, inference.PValue, ...
        local_significance_word(inference.Significant));
elseif isfinite(inference.CILower) && isfinite(inference.CIUpper)
    fprintf(file_id, ['Primary male-female contrast: estimate %.4g, ' ...
        ['95%% CI [%.4g, %.4g], df unavailable, p=%.4g ' ...
         '(%s at alpha=0.05).\n']], ...
        inference.MaleMinusFemale, inference.CILower, inference.CIUpper, ...
        inference.PValue, local_significance_word(inference.Significant));
else
    fprintf(file_id, ['Primary male-female contrast: estimate %.4g, ' ...
        'p=%.4g (%s at alpha=0.05).\n'], inference.MaleMinusFemale, ...
        inference.PValue, local_significance_word(inference.Significant));
end
end

function word = local_significance_word(significant)
if significant
    word = 'significant';
else
    word = 'not significant';
end
end

function local_print_coefficients(file_id, coefficients)
if isempty(coefficients)
    fprintf(file_id, 'No model coefficients available.\n');
    return
end
[names, variable_names] = local_coefficient_metadata(coefficients);
for row = 1:size(coefficients, 1)
    fprintf(file_id, '  %s: estimate %.4g', names{row}, ...
        coefficients.Estimate(row));
    if ismember('SE', variable_names)
        fprintf(file_id, ', SE %.4g', coefficients.SE(row));
    end
    if ismember('DF', variable_names)
        fprintf(file_id, ', df %.4g', coefficients.DF(row));
    else
        fprintf(file_id, ', df unavailable');
    end
    if ismember('pValue', variable_names)
        fprintf(file_id, ', p %.4g', coefficients.pValue(row));
    end
    if all(ismember({'Lower', 'Upper'}, variable_names))
        fprintf(file_id, ', 95%% CI [%.4g, %.4g]', ...
            coefficients.Lower(row), coefficients.Upper(row));
    end
    fprintf(file_id, '\n');
end
end

function local_write_coefficients(coefficients, model_type, file_name)
if isempty(coefficients)
    status = table(string(model_type), ...
        'VariableNames', {'ModelStatus'});
    writetable(status, file_name);
    return
end
[names, variable_names] = local_coefficient_metadata(coefficients);
output = table(string(names(:)), 'VariableNames', {'Term'});
for variable_n = 1:numel(variable_names)
    variable = variable_names{variable_n};
    output.(variable) = coefficients.(variable);
end
writetable(output, file_name);
end

function [names, variable_names] = local_coefficient_metadata(coefficients)
% LinearMixedModel.Coefficients is a table in newer MATLAB releases and a
% Statistics Toolbox dataset in older ones.
if istable(coefficients)
    names = coefficients.Properties.RowNames;
    variable_names = coefficients.Properties.VariableNames;
elseif isa(coefficients, 'dataset')
    names = coefficients.Properties.ObsNames;
    variable_names = coefficients.Properties.VarNames;
else
    names = {};
    variable_names = fieldnames(coefficients);
end
if isempty(names)
    names = cellstr("coefficient_" + (1:size(coefficients, 1))');
end
names = cellstr(string(names(:)));
variable_names = cellstr(string(variable_names(:)));
end
