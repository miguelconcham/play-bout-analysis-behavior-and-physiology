function results = Compare_male_female_play_behaviors(datasets_two, output_folder, options)
%COMPARE_MALE_FEMALE_PLAY_BEHAVIORS Compare play behavior rates by sex.
%
% results = Compare_male_female_play_behaviors()
%
% Reads every session folder in DataSets/TWO ANIMALS. Only annotations
% fully contained in a "Partners session" interval from that session's
% ELAN file are counted. Frequencies are events per minute of Partners
% session, so recordings of different duration are comparable.
%
% Sex assignment requested for this data set:
%   female: C1, C2, PD1, PD2 (the repeated C1 in the source list is ignored)
%   male:   every other animal code
%
% The comparisons correspond to annotation-level versions of:
%   Overall rough-and-tumble play: Pounce, CC, Boxing, Evasion, Pin,
%                                  Escape, CB, CD
%   Play initiation:              Pounce (Pounce_A/B are merged)
%   Pinning:                      Pin
%   Boxing/counterattacking:      Boxing plus derived Counterattack events
%   Defensive evasion:            Evasion, Escape
%
% A Counterattack is an active event (Chasing, Pounce_A/Pounce_B,
% CB/darting, or CD/approaching) whose actor differs from the actor of the
% immediately preceding active event in the same Partners session. Evasion
% and Escape are not active events and are ignored when finding that
% preceding event.
%
% Each animal is the independent unit. Counts and exposure are first
% pooled across that animal's sessions, and sex labels are then compared
% with a two-sided exact permutation test of the mean animal rates.
% Holm-Bonferroni adjusted p-values control family-wise error across the
% five predefined behavioral comparisons.
%
% The behavior files cannot identify which rat emitted a 50-kHz USV.
% Consequently this function does not make an individual-level USV sex
% comparison. It also cannot infer the recipient of a Pin or partner
% preference; Pin is counted for the actor named in the ELAN row.
%
% Optional inputs:
%   datasets_two - TWO ANIMALS data folder.
%   output_folder - destination for CSV, MAT, TXT, PNG, and FIG outputs.
%   options.make_figure   - true by default.
%   options.write_outputs - true by default.
%   options.include_figure2_males - include the seven single-recorded
%       male sessions used for Figure 2 (true by default).
%   options.behavior_backups_folder - folder containing those session TXT
%       files.

experiment_root = '\\experimentfs.home.bccn-berlin.de\experiment';
repo_data = ['\\experimentfs.home.bccn-berlin.de\experiment' ...
    '\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis' ...
    '\play bout analysis behavior and physiology\Data'];
if nargin < 1 || isempty(datasets_two)
    datasets_two = fullfile(experiment_root, 'PlayNeuralData', ...
        'NPX-OPTO PLAY NMM', 'PlayBout Analysis', 'DataSets', 'TWO ANIMALS');
end
if nargin < 2 || isempty(output_folder)
    output_folder = fullfile(repo_data, 'Analysis results', ...
        'male female play behavior comparison');
end
if nargin < 3
    options = struct();
end
options = local_options(options, fullfile(repo_data, 'Behavior backups'));

if exist(datasets_two, 'dir') ~= 7
    error('ComparePlaySex:MissingDataFolder', ...
        'TWO ANIMALS folder not found: %s', datasets_two);
end

female_animals = {'C1', 'C2', 'PD1', 'PD2'};
descriptor_names = { ...
    'Overall rough-and-tumble play'; ...
    'Play initiation (Pounce)'; ...
    'Pinning'; ...
    'Boxing and counterattacking'; ...
    'Defensive tactics (Evasion/Escape)'};
descriptor_types = { ...
    {'Pounce', 'CC', 'Boxing', 'Evasion', 'Pin', 'Escape', 'CB', 'CD'}; ...
    {'Pounce'}; ...
    {'Pin'}; ...
    {'Boxing', 'Counterattack'}; ...
    {'Evasion', 'Escape'}};
expected_direction = { ...
    'male higher'; 'male higher'; 'male higher'; 'male higher'; 'female higher'};
component_types = {'Pounce', 'CC', 'Boxing', 'Evasion', 'Pin', ...
    'Escape', 'CB', 'CD', 'Counterattack'};

session_table = local_empty_frequency_table();
component_table = local_empty_frequency_table();
skipped_sessions = strings(0, 1);

entries = dir(datasets_two);
entries = entries([entries.isdir] & ~ismember({entries.name}, {'.', '..'}));
for session_n = 1:numel(entries)
    session_name = entries(session_n).name;
    session_path = fullfile(datasets_two, session_name);
    animals = regexp(strtrim(session_name), '\s+', 'split');
    if numel(animals) < 2
        skipped_sessions(end + 1, 1) = string(session_name) + ...
            " (folder name has fewer than two animal codes)"; %#ok<AGROW>
        continue
    end
    animals = animals(1:2);

    elan = dir(fullfile(session_path, 'ELAN*'));
    if isempty(elan)
        skipped_sessions(end + 1, 1) = string(session_name) + ...
            " (no ELAN file)"; %#ok<AGROW>
        continue
    end
    behavior = local_read_behavior(fullfile(session_path, elan(1).name));
    partner_windows = local_partner_windows(behavior);
    if isempty(partner_windows)
        skipped_sessions(end + 1, 1) = string(session_name) + ...
            " (no Partners session interval)"; %#ok<AGROW>
        continue
    end
    counterattack_rows = local_counterattack_rows( ...
        behavior, in_play_session_from_windows(behavior, partner_windows), ...
        partner_windows);
    partner_windows = local_merge_windows(partner_windows);
    exposure_minutes = sum(partner_windows(:, 2) - partner_windows(:, 1)) / 60;
    if ~isfinite(exposure_minutes) || exposure_minutes <= 0
        skipped_sessions(end + 1, 1) = string(session_name) + ...
            " (non-positive Partners session duration)"; %#ok<AGROW>
        continue
    end

    in_play_session = in_play_session_from_windows(behavior, partner_windows);

    for animal_n = 1:2
        animal = animals{animal_n};
        sex = local_sex(animal, female_animals);
        actor_rows = in_play_session & strcmpi(behavior.Animal, animal);

        for descriptor_n = 1:numel(descriptor_names)
            if any(strcmp(descriptor_types{descriptor_n}, 'Counterattack'))
                count = sum(actor_rows & strcmp(behavior.Type2, 'Boxing')) + ...
                    sum(actor_rows & counterattack_rows);
            else
                count = sum(actor_rows & ismember(behavior.Type2, ...
                    descriptor_types{descriptor_n}));
            end
            row = local_frequency_row(session_name, animal, sex, ...
                descriptor_names{descriptor_n}, count, exposure_minutes);
            session_table = [session_table; row]; %#ok<AGROW>
        end

        for component_n = 1:numel(component_types)
            if strcmp(component_types{component_n}, 'Counterattack')
                count = sum(actor_rows & counterattack_rows);
            else
                count = sum(actor_rows & strcmp(behavior.Type2, ...
                    component_types{component_n}));
            end
            row = local_frequency_row(session_name, animal, sex, ...
                component_types{component_n}, count, exposure_minutes);
            component_table = [component_table; row]; %#ok<AGROW>
        end
    end
end

if options.include_figure2_males
    for session_n = 1:numel(options.figure2_sessions)
        session_name = char(options.figure2_sessions{session_n});
        tokens = regexp(strtrim(session_name), '\s+', 'split');
        if numel(tokens) < 3
            skipped_sessions(end + 1, 1) = string(session_name) + ...
                " (Figure 2 session name has fewer than three tokens)"; %#ok<AGROW>
            continue
        end
        animal = tokens{1};
        actor = tokens{3};
        behavior_file = fullfile(options.behavior_backups_folder, ...
            [session_name '.txt']);
        if exist(behavior_file, 'file') ~= 2
            skipped_sessions(end + 1, 1) = string(session_name) + ...
                " (Figure 2 behavior backup not found)"; %#ok<AGROW>
            continue
        end
        behavior = local_read_behavior(behavior_file);
        partner_windows = local_partner_windows(behavior);
        if isempty(partner_windows)
            skipped_sessions(end + 1, 1) = string(session_name) + ...
                " (no Partners session interval)"; %#ok<AGROW>
            continue
        end
        counterattack_rows = local_counterattack_rows( ...
            behavior, in_play_session_from_windows(behavior, partner_windows), ...
            partner_windows);
        partner_windows = local_merge_windows(partner_windows);
        exposure_minutes = ...
            sum(partner_windows(:, 2) - partner_windows(:, 1)) / 60;
        if ~isfinite(exposure_minutes) || exposure_minutes <= 0
            skipped_sessions(end + 1, 1) = string(session_name) + ...
                " (non-positive Partners session duration)"; %#ok<AGROW>
            continue
        end
        in_play_session = in_play_session_from_windows(behavior, partner_windows);
        actor_rows = in_play_session & strcmpi(behavior.Animal, actor);
        for descriptor_n = 1:numel(descriptor_names)
            if any(strcmp(descriptor_types{descriptor_n}, 'Counterattack'))
                count = sum(actor_rows & strcmp(behavior.Type2, 'Boxing')) + ...
                    sum(actor_rows & counterattack_rows);
            else
                count = sum(actor_rows & ismember(behavior.Type2, ...
                    descriptor_types{descriptor_n}));
            end
            session_table = [session_table; local_frequency_row( ...
                session_name, animal, 'male', descriptor_names{descriptor_n}, ...
                count, exposure_minutes)]; %#ok<AGROW>
        end
        for component_n = 1:numel(component_types)
            if strcmp(component_types{component_n}, 'Counterattack')
                count = sum(actor_rows & counterattack_rows);
            else
                count = sum(actor_rows & strcmp(behavior.Type2, ...
                    component_types{component_n}));
            end
            component_table = [component_table; local_frequency_row( ...
                session_name, animal, 'male', component_types{component_n}, ...
                count, exposure_minutes)]; %#ok<AGROW>
        end
    end
end

if isempty(session_table)
    error('ComparePlaySex:NoUsableSessions', ...
        'No session had an ELAN file and a valid Partners session interval.');
end

animal_table = local_pool_animals(session_table, descriptor_names);
component_animal_table = local_pool_animals(component_table, component_types);
statistics = local_compare_sexes(animal_table, descriptor_names, ...
    expected_direction);

results = struct();
results.session_rates = session_table;
results.animal_rates = animal_table;
results.component_session_rates = component_table;
results.component_animal_rates = component_animal_table;
results.statistics = statistics;
results.female_animals = female_animals;
results.figure2_sessions = string(options.figure2_sessions(:));
results.skipped_sessions = skipped_sessions;
results.usv_note = ['Individual 50-kHz USV emitters are not identified by ' ...
    'the ELAN behavior file, so no male-female USV comparison was made.'];
results.counterattack_definition = [ ...
    'Counterattack: Chasing/CC, Pounce_A/Pounce_B, CB/darting, or ' ...
    'CD/approaching by an actor after the immediately preceding active ' ...
    'event in the same Partners session was performed by the other actor. ' ...
    'Evasion and Escape are excluded from the active-event sequence.'];

if options.write_outputs
    if exist(output_folder, 'dir') ~= 7
        mkdir(output_folder);
    end
    writetable(session_table, fullfile(output_folder, ...
        'play_behavior_rates_by_session.csv'));
    writetable(animal_table, fullfile(output_folder, ...
        'play_behavior_rates_by_animal.csv'));
    writetable(component_table, fullfile(output_folder, ...
        'play_behavior_component_rates_by_session.csv'));
    writetable(component_animal_table, fullfile(output_folder, ...
        'play_behavior_component_rates_by_animal.csv'));
    writetable(statistics, fullfile(output_folder, ...
        'male_female_play_behavior_statistics.csv'));
    save(fullfile(output_folder, 'male_female_play_behavior_results.mat'), ...
        'results');
    local_write_summary(fullfile(output_folder, 'result_summary.txt'), ...
        statistics, skipped_sessions, results.usv_note, ...
        results.counterattack_definition);
end

if options.make_figure
    figure_handle = local_plot(animal_table, descriptor_names, statistics);
    if options.write_outputs
        savefig(figure_handle, fullfile(output_folder, ...
            'male_female_play_behavior_rates.fig'));
        exportgraphics(figure_handle, fullfile(output_folder, ...
            'male_female_play_behavior_rates.png'), 'Resolution', 300);
    end
    results.figure = figure_handle;
end

fprintf('Analyzed %d sessions and %d animals.\n', ...
    numel(unique(session_table.Session)), numel(unique(animal_table.Animal)));
disp(statistics);
if options.write_outputs
    fprintf('Outputs: %s\n', output_folder);
end
fprintf('%s\n', results.usv_note);
end

function options = local_options(options, default_behavior_folder)
defaults = struct('make_figure', true, 'write_outputs', true, ...
    'include_figure2_males', true, ...
    'behavior_backups_folder', default_behavior_folder);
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
options.include_figure2_males = logical(options.include_figure2_males);
end

function behavior = local_read_behavior(file_name)
raw = readtable(file_name, 'FileType', 'text', 'Delimiter', '\t', ...
    'ReadVariableNames', false);
if width(raw) >= 6
    raw(:, 2) = [];
end
if width(raw) < 5
    error('ComparePlaySex:ELANFormat', ...
        'Expected at least five usable ELAN columns in %s.', file_name);
end
raw = raw(:, 1:5);

behavior = table();
behavior.Animal = local_text_column(raw{:, 1});
behavior.Start = local_numeric_column(raw{:, 2});
behavior.End = local_numeric_column(raw{:, 3});
behavior.Length = local_numeric_column(raw{:, 4});
behavior.Type = local_text_column(raw{:, 5});
behavior.Type2 = behavior.Type;
behavior.Type2(ismember(behavior.Type2, {'Pounce_A', 'Pounce_B'})) = {'Pounce'};
behavior.Type2(ismember(behavior.Type2, {'Pounce_Ai', 'Pounce_Bi'})) = {'PounceI'};
behavior.Type2(ismember(behavior.Type2, {'Evade'})) = {'Evasion'};
behavior.Type2(ismember(behavior.Type2, {'Box'})) = {'Boxing'};
behavior.Type2(ismember(behavior.Type2, {'Chase'})) = {'Chasing'};
end

function text = local_text_column(value)
if iscell(value)
    text = cell(size(value));
    for k = 1:numel(value)
        item = string(value{k});
        if ismissing(item) || strlength(item) == 0
            text{k} = '';
        else
            text{k} = strtrim(char(item));
        end
    end
else
    text = cellstr(strtrim(string(value)));
end
text = text(:);
end

function number = local_numeric_column(value)
if isnumeric(value)
    number = double(value(:));
else
    number = str2double(string(value(:)));
end
end

function windows = local_partner_windows(behavior)
is_session_row = strcmpi(behavior.Animal, 'Session_structure');
is_partner = is_session_row & strcmpi(behavior.Type, 'Partners session');
windows = [behavior.Start(is_partner), behavior.End(is_partner)];
windows = windows(all(isfinite(windows), 2) & windows(:, 2) > windows(:, 1), :);
windows = sortrows(windows, 1);
end

function merged = local_merge_windows(windows)
merged = windows(1, :);
for k = 2:size(windows, 1)
    if windows(k, 1) <= merged(end, 2)
        merged(end, 2) = max(merged(end, 2), windows(k, 2));
    else
        merged(end + 1, :) = windows(k, :); %#ok<AGROW>
    end
end
end

function in_session = in_play_session_from_windows(behavior, windows)
in_session = false(height(behavior), 1);
for window_n = 1:size(windows, 1)
    in_session = in_session | ...
        (behavior.Start >= windows(window_n, 1) & ...
         behavior.End <= windows(window_n, 2));
end
end

function counterattack = local_counterattack_rows( ...
    behavior, in_play_session, partner_windows)
% A counterattack is an active event by the other actor than the immediately
% preceding active event in the same Partners session. Defensive and passive
% rows do not enter the active-event sequence.
active_types = {'Chasing', 'CC', 'Pounce', 'CB', 'CD', ...
    'Darting', 'Approaching', 'PlayfulApproach'};
active = in_play_session & ismember(behavior.Type2, active_types);
active = active & ~cellfun(@isempty, behavior.Animal);
counterattack = false(height(behavior), 1);

for window_n = 1:size(partner_windows, 1)
    in_window = active & ...
        behavior.Start >= partner_windows(window_n, 1) & ...
        behavior.End <= partner_windows(window_n, 2);
    rows = find(in_window);
    if numel(rows) < 2
        continue
    end
    ordering = [behavior.Start(rows), behavior.End(rows), double(rows)];
    [~, order] = sortrows(ordering, [1 2 3]);
    rows = rows(order);
    for event_n = 2:numel(rows)
        previous = rows(event_n - 1);
        current = rows(event_n);
        occurred_after = behavior.Start(current) > behavior.Start(previous);
        other_actor = ~strcmpi( ...
            behavior.Animal{current}, behavior.Animal{previous});
        if occurred_after && other_actor
            counterattack(current) = true;
        end
    end
end
end

function sex = local_sex(animal, female_animals)
if any(strcmpi(strtrim(animal), female_animals))
    sex = "female";
else
    sex = "male";
end
end

function frequency_table = local_empty_frequency_table()
frequency_table = table('Size', [0 7], ...
    'VariableTypes', {'string', 'string', 'string', 'string', ...
    'double', 'double', 'double'}, ...
    'VariableNames', {'Session', 'Animal', 'Sex', 'Descriptor', ...
    'Count', 'ExposureMinutes', 'RatePerMinute'});
end

function row = local_frequency_row(session, animal, sex, descriptor, ...
    count, exposure_minutes)
row = table(string(session), string(animal), string(sex), string(descriptor), ...
    count, exposure_minutes, count / exposure_minutes, ...
    'VariableNames', {'Session', 'Animal', 'Sex', 'Descriptor', ...
    'Count', 'ExposureMinutes', 'RatePerMinute'});
end

function animal_table = local_pool_animals(session_table, descriptors)
animal_table = table('Size', [0 6], ...
    'VariableTypes', {'string', 'string', 'string', 'double', ...
    'double', 'double'}, ...
    'VariableNames', {'Animal', 'Sex', 'Descriptor', 'Count', ...
    'ExposureMinutes', 'RatePerMinute'});
animals = unique(session_table.Animal, 'stable');
for animal_n = 1:numel(animals)
    animal = animals(animal_n);
    for descriptor_n = 1:numel(descriptors)
        use = session_table.Animal == animal & ...
            session_table.Descriptor == string(descriptors{descriptor_n});
        if ~any(use)
            continue
        end
        count = sum(session_table.Count(use));
        exposure = sum(session_table.ExposureMinutes(use));
        row = table(animal, session_table.Sex(find(use, 1)), ...
            string(descriptors{descriptor_n}), count, exposure, ...
            count / exposure, ...
            'VariableNames', animal_table.Properties.VariableNames);
        animal_table = [animal_table; row]; %#ok<AGROW>
    end
end
end

function statistics = local_compare_sexes(animal_table, descriptors, expected)
statistics = table('Size', [numel(descriptors) 11], ...
    'VariableTypes', {'string', 'double', 'double', 'double', 'double', ...
    'double', 'double', 'double', 'double', 'logical', 'string'}, ...
    'VariableNames', {'Descriptor', 'FemaleN', 'MaleN', ...
    'FemaleMeanRate', 'MaleMeanRate', 'MaleMinusFemale', ...
    'PermutationP', 'PermutationPHolm', 'Permutations', ...
    'SignificantHolm', 'LiteratureExpectation'});
for descriptor_n = 1:numel(descriptors)
    use = animal_table.Descriptor == string(descriptors{descriptor_n});
    female = animal_table.RatePerMinute(use & animal_table.Sex == "female");
    male = animal_table.RatePerMinute(use & animal_table.Sex == "male");
    [p_value, n_permutations] = local_permutation_test(female, male);
    statistics.Descriptor(descriptor_n) = string(descriptors{descriptor_n});
    statistics.FemaleN(descriptor_n) = numel(female);
    statistics.MaleN(descriptor_n) = numel(male);
    statistics.FemaleMeanRate(descriptor_n) = mean(female, 'omitnan');
    statistics.MaleMeanRate(descriptor_n) = mean(male, 'omitnan');
    statistics.MaleMinusFemale(descriptor_n) = ...
        statistics.MaleMeanRate(descriptor_n) - ...
        statistics.FemaleMeanRate(descriptor_n);
    statistics.PermutationP(descriptor_n) = p_value;
    statistics.Permutations(descriptor_n) = n_permutations;
    statistics.LiteratureExpectation(descriptor_n) = string(expected{descriptor_n});
end
statistics.PermutationPHolm = local_holm_adjust(statistics.PermutationP);
statistics.SignificantHolm = statistics.PermutationPHolm < 0.05;
end

function adjusted = local_holm_adjust(p_values)
% Holm-Bonferroni adjusted p-values over the predefined behavior family.
adjusted = nan(size(p_values));
valid = isfinite(p_values);
if ~any(valid)
    return
end
values = p_values(valid);
[ordered, order] = sort(values);
n_tests = numel(ordered);
ordered_adjusted = ordered .* (n_tests - (1:n_tests)' + 1);
for test_n = 2:n_tests
    ordered_adjusted(test_n) = max( ...
        ordered_adjusted(test_n), ordered_adjusted(test_n - 1));
end
ordered_adjusted = min(ordered_adjusted, 1);
restored = nan(n_tests, 1);
restored(order) = ordered_adjusted;
adjusted(valid) = restored;
end

function [p_value, n_permutations] = local_permutation_test(female, male)
female = female(isfinite(female));
male = male(isfinite(male));
all_rates = [female(:); male(:)];
n_female = numel(female);
n_total = numel(all_rates);
if n_female == 0 || isempty(male)
    p_value = NaN;
    n_permutations = 0;
    return
end
observed = mean(male) - mean(female);
n_combinations = nchoosek(n_total, n_female);
if n_combinations <= 100000
    female_indices = nchoosek(1:n_total, n_female);
else
    previous_rng = rng;
    cleanup = onCleanup(@() rng(previous_rng)); %#ok<NASGU>
    rng(20261130, 'twister');
    female_indices = zeros(100000, n_female);
    for k = 1:size(female_indices, 1)
        female_indices(k, :) = randperm(n_total, n_female);
    end
end
n_permutations = size(female_indices, 1);
null_difference = nan(n_permutations, 1);
all_index = (1:n_total)';
for k = 1:n_permutations
    is_female = ismember(all_index, female_indices(k, :));
    null_difference(k) = mean(all_rates(~is_female)) - ...
        mean(all_rates(is_female));
end
p_value = mean(abs(null_difference) >= abs(observed) - 10 * eps);
end

function figure_handle = local_plot(animal_table, descriptors, statistics)
figure_handle = figure('Color', 'w', ...
    'Name', 'Male-female play behavior comparison');
layout = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
colors = [0.78 0.30 0.55; 0.20 0.45 0.75];
for descriptor_n = 1:numel(descriptors)
    ax = nexttile(layout);
    use = animal_table.Descriptor == string(descriptors{descriptor_n});
    female = animal_table.RatePerMinute(use & animal_table.Sex == "female");
    male = animal_table.RatePerMinute(use & animal_table.Sex == "male");
    hold(ax, 'on');
    local_group_points(ax, 1, female, colors(1, :));
    local_group_points(ax, 2, male, colors(2, :));
    xlim(ax, [0.5 2.5]);
    xticks(ax, [1 2]);
    xticklabels(ax, {'Female', 'Male'});
    ylabel(ax, 'Events per minute');
    title(ax, descriptors{descriptor_n}, 'Interpreter', 'none');
    raw_p = statistics.PermutationP(descriptor_n);
    adjusted_p = statistics.PermutationPHolm(descriptor_n);
    text(ax, 0.03, 0.97, sprintf( ...
        'permutation p = %.3g; Holm p = %.3g', raw_p, adjusted_p), ...
        'Units', 'normalized', 'VerticalAlignment', 'top');
    box(ax, 'off');
end
nexttile(layout);
axis off
text(0, 1, { ...
    'Unit: animal'; ...
    'Rate: events / min of Partners session'; ...
    'Points: pooled rate for one animal'; ...
    'Line: group mean'; ...
    'Counterattack: alternating active-event actor'; ...
    'Multiple testing: Holm-Bonferroni across 5 behaviors'; ...
    'USV sex comparison unavailable:'; ...
    'behavior files do not identify emitter'}, ...
    'VerticalAlignment', 'top');
title(layout, 'Sex comparison of actor-coded play behaviors');
end

function local_group_points(ax, x, values, color)
values = values(isfinite(values));
if isempty(values)
    return
end
if numel(values) == 1
    offsets = 0;
else
    offsets = linspace(-0.08, 0.08, numel(values))';
end
scatter(ax, x + offsets, values, 42, color, 'filled', ...
    'MarkerFaceAlpha', 0.75);
plot(ax, [x - 0.16, x + 0.16], repmat(mean(values), 1, 2), ...
    '-', 'Color', color * 0.65, 'LineWidth', 2.5);
end

function local_write_summary( ...
    file_name, statistics, skipped, usv_note, counterattack_definition)
file_id = fopen(file_name, 'w');
if file_id < 0
    error('ComparePlaySex:SummaryFile', 'Cannot write %s.', file_name);
end
cleanup = onCleanup(@() fclose(file_id)); %#ok<NASGU>
fprintf(file_id, 'Male-female play behavior comparison\n');
fprintf(file_id, ['Rates count actor-coded behavior events fully contained ' ...
    'in ELAN Partners session intervals.\n']);
fprintf(file_id, ['Animal-level rates pool each animal''s counts and exposure ' ...
    'across sessions.\n']);
fprintf(file_id, ['Multiple testing: Holm-Bonferroni family-wise error ' ...
    'correction across the five predefined behavioral comparisons ' ...
    '(alpha=0.05).\n\n']);
fprintf(file_id, '%s\n\n', counterattack_definition);
for k = 1:height(statistics)
    fprintf(file_id, ['%s\n  female %.4g/min (n=%d), male %.4g/min (n=%d), ' ...
        ['male-female %.4g/min, exact permutation p=%.4g, Holm p=%.4g, ' ...
         'Holm significant=%d (%d assignments)\n']], ...
        statistics.Descriptor(k), statistics.FemaleMeanRate(k), ...
        statistics.FemaleN(k), statistics.MaleMeanRate(k), ...
        statistics.MaleN(k), statistics.MaleMinusFemale(k), ...
        statistics.PermutationP(k), statistics.PermutationPHolm(k), ...
        statistics.SignificantHolm(k), statistics.Permutations(k));
end
fprintf(file_id, '\nLimitation: %s\n', usv_note);
if ~isempty(skipped)
    fprintf(file_id, '\nSkipped sessions:\n');
    for k = 1:numel(skipped)
        fprintf(file_id, '  %s\n', skipped(k));
    end
end
end
