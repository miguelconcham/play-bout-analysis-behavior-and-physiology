%% Pooled-population activation index with leave-one-animal-out sensitivity
%
% For every exclusion, this script removes one biological animal's neurons
% before rebuilding the original pooled-population activation-index null.
% It does not calculate animal-local activation indices or treat LOAO
% estimates as independent replicates.
%
% Required checkpoints, produced by
% Estiamte_activation_index_and_other_variables.m:
%   activation_index_A1_A7.mat
%   activation_index_section6.mat

clearvars
close all
clc

%% USER SETTINGS
% Set an absolute folder here. Leave empty to use the default under
% Data/Analysis results/activation index/.
output_folder = '';

selected_area_names = ["SupCol", "LPAG", "VLPAG"];
cell_count_area_names = ["SupCol", "DLPAG", "LPAG", "VLPAG", "DR"];

% Behavior indices displayed in section 4 of
% Figure 3/Figure 3g-h Activation Index.m.
play_behavior_indices = [4 6 8 14 18 20 24 5 7 9 15 19 21 25];
nonplay_behavior_indices = [10 12 16 22 26 34 11 13 17 23 27 35];

settings = struct;
settings.n_permutations = 10000;
settings.response_window_seconds = [0 5];
settings.random_seed = 8613;
settings.resume_existing_calculation = true;
settings.figure_visible = 'on';
settings.jpeg_resolution = 300;
settings.activation_color_limits = [-4 4];
settings.effect_plot_y_limits = [-1.5 1.5];
settings.shared_y_padding_fraction = 0.05;
settings.run_pooled_reproduction_check = true;
settings.pooled_validation_mae_tolerance = 0.15;
settings.pooled_validation_sign_threshold = 0.10;

%% Paths and inputs
experiment_root = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology'];
activation_folder = fullfile(experiment_root, 'Data', ...
    'Analysis results', 'activation index');
animal_checkpoint_file = fullfile(activation_folder, ...
    'activation_index_A1_A7.mat');
pooled_checkpoint_file = fullfile(activation_folder, ...
    'activation_index_section6.mat');

if isempty(output_folder)
    output_folder = fullfile(activation_folder, ...
        'pooled population LOAO SupCol LPAG VLPAG');
end
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

if ~isfile(animal_checkpoint_file)
    error('Missing neuron-level checkpoint: %s',animal_checkpoint_file);
end
if ~isfile(pooled_checkpoint_file)
    error('Missing pooled checkpoint: %s',pooled_checkpoint_file);
end

animal_data = load(animal_checkpoint_file);
required_variables = {'all_activation_order','area_list','psth_list'};
missing_variables = required_variables( ...
    ~isfield(animal_data,required_variables));
if ~isempty(missing_variables)
    error('Neuron-level checkpoint is missing: %s', ...
        strjoin(missing_variables,', '));
end

all_activation_order = animal_data.all_activation_order;
source_area_names = string(animal_data.area_list(:));
n_source_behaviors = size(all_activation_order,1);
n_time = size(all_activation_order{1,1,4},2);
behavior_names = activation_behavior_names(animal_data, ...
    n_source_behaviors);
cell_type_names = ["Peak-locked";"Trough-locked";"Unlocked"];
n_types = numel(cell_type_names);

if isfield(animal_data,'warped_time') ...
        && numel(animal_data.warped_time) == n_time
    activation_time = animal_data.warped_time(:)';
elseif isfield(animal_data,'time2use') ...
        && numel(animal_data.time2use) == n_time
    activation_time = animal_data.time2use(:)';
else
    error('No checkpoint time vector matches the normalized PSTHs.');
end

behavior_indices = [play_behavior_indices,nonplay_behavior_indices];
if any(behavior_indices < 1 | behavior_indices > n_source_behaviors)
    error('A selected behavior index is outside the checkpoint.');
end
if numel(unique(behavior_indices)) ~= numel(behavior_indices)
    error('Play and non-play behavior definitions overlap.');
end
n_play_behaviors = numel(play_behavior_indices);
n_nonplay_behaviors = numel(nonplay_behavior_indices);
n_selected_behaviors = numel(behavior_indices);
selected_behavior_names = behavior_names(behavior_indices);
play_positions = 1:n_play_behaviors;
nonplay_positions = n_play_behaviors+(1:n_nonplay_behaviors);

selected_area_index = match_area_names( ...
    source_area_names,selected_area_names,'analysis');
n_areas = numel(selected_area_names);
cell_count_area_index = match_area_names( ...
    source_area_names,cell_count_area_names,'cell-count');
n_cell_count_areas = numel(cell_count_area_names);

response_index = activation_time >= ...
    settings.response_window_seconds(1) ...
    & activation_time <= settings.response_window_seconds(2);
if ~any(response_index)
    error('The requested response window has no samples.');
end

animal_file_info = dir(animal_checkpoint_file);
input_signature = struct;
input_signature.file_bytes = animal_file_info.bytes;
input_signature.file_datenum = animal_file_info.datenum;
input_signature.source_area_names = source_area_names;
input_signature.behavior_names = behavior_names;
input_signature.selected_area_names = selected_area_names;
input_signature.selected_behavior_names = selected_behavior_names;
input_signature.activation_time = activation_time;

%% Biological-animal map and classification counts
all_sessions = strings(0,1);
for area_number = 1:n_cell_count_areas
    source_area = cell_count_area_index(area_number);
    sessions = string(all_activation_order{1,source_area,3});
    all_sessions = [all_sessions;sessions(:)]; %#ok<AGROW>
end
all_sessions = unique(all_sessions(strlength(all_sessions) > 0),'stable');
session_to_animal = table;
session_to_animal.Session = all_sessions;
session_to_animal.AnimalID = biological_animal_id(all_sessions);
animal_ids = unique(session_to_animal.AnimalID,'stable');
n_animals = numel(animal_ids);
writetable(session_to_animal,fullfile(output_folder, ...
    'session_to_biological_animal.csv'));

fprintf('Pooled-population leave-one-animal-out activation index\n');
fprintf('Areas: %s\n',strjoin(selected_area_names,', '));
fprintf('Biological animals: %d\n',n_animals);
disp(session_to_animal)

classification_cell_count = zeros( ...
    n_cell_count_areas,n_types,n_animals);
for area_number = 1:n_cell_count_areas
    source_area = cell_count_area_index(area_number);
    [~,type_index,sessions] = activation_block( ...
        all_activation_order,1,source_area,n_time);
    animal_for_row = biological_animal_id(sessions);
    for type_number = 1:n_types
        for animal_number = 1:n_animals
            classification_cell_count(area_number,type_number, ...
                animal_number) = sum( ...
                animal_for_row == animal_ids(animal_number) ...
                & type_index == type_number);
        end
    end
end
cell_count_table = build_cell_count_table(classification_cell_count, ...
    cell_count_area_names,cell_type_names,animal_ids);
writetable(cell_count_table,fullfile(output_folder, ...
    'locking_type_cell_counts_by_animal_and_area.csv'));

%% Original pooled-population activation index
pooled_data = load(pooled_checkpoint_file,'all_psth_cell', ...
    'area_list','psth_list','warped_time');
if ~isfield(pooled_data,'all_psth_cell')
    error('Pooled checkpoint does not contain all_psth_cell.');
end
pooled_area_names = string(pooled_data.area_list(:));
pooled_behavior_names = activation_behavior_names(pooled_data, ...
    numel(pooled_data.psth_list));
if ~isfield(pooled_data,'warped_time') ...
        || numel(pooled_data.warped_time) ~= n_time ...
        || any(abs(pooled_data.warped_time(:)'-activation_time) > ...
        10*eps(max(1,max(abs(activation_time)))))
    error('Pooled and neuron-level checkpoint time vectors differ.');
end
[behavior_found,pooled_behavior_indices] = ismember( ...
    selected_behavior_names,pooled_behavior_names);
if ~all(behavior_found)
    error('Pooled checkpoint is missing behavior labels: %s', ...
        strjoin(selected_behavior_names(~behavior_found),', '));
end

pooled_condition_activation = nan(n_areas,n_types,2,n_time);
original_pooled_behavior_activation = nan(n_areas,n_types, ...
    n_selected_behaviors,n_time);
for area_number = 1:n_areas
    pooled_area = find(pooled_area_names == ...
        selected_area_names(area_number));
    if numel(pooled_area) ~= 1
        error('Pooled checkpoint area mismatch for %s.', ...
            selected_area_names(area_number));
    end
    for type_number = 1:n_types
        pooled_matrix = pooled_data.all_psth_cell{ ...
            type_number,pooled_area};
        if size(pooled_matrix,1) ~= numel(pooled_behavior_names) ...
                || size(pooled_matrix,2) ~= n_time
            error('Pooled checkpoint behavior/time dimensions mismatch.');
        end
        original_pooled_behavior_activation(area_number,type_number,:,:) = ...
            reshape(pooled_matrix(pooled_behavior_indices,:), ...
            1,1,n_selected_behaviors,n_time);
        pooled_condition_activation(area_number,type_number,1,:) = ...
            mean(pooled_matrix( ...
            pooled_behavior_indices(play_positions),:),1,'omitmissing');
        pooled_condition_activation(area_number,type_number,2,:) = ...
            mean(pooled_matrix( ...
            pooled_behavior_indices(nonplay_positions),:),1,'omitmissing');
    end
end

%% Direct pooled-estimator reproduction check
pooled_validation_file = fullfile(output_folder, ...
    'pooled_estimator_reproduction_check.mat');
pooled_file_info = dir(pooled_checkpoint_file);
pooled_validation_signature = struct;
pooled_validation_signature.neuron_input = input_signature;
pooled_validation_signature.pooled_file_bytes = pooled_file_info.bytes;
pooled_validation_signature.pooled_file_datenum = ...
    pooled_file_info.datenum;
pooled_validation_signature.behavior_indices = behavior_indices;
pooled_validation_signature.area_names = selected_area_names;
pooled_validation_signature.n_permutations = settings.n_permutations;
pooled_validation_signature.random_seed = settings.random_seed;
pooled_validation_signature.estimator_version = 2;

recomputed_pooled_activation = nan(n_areas,n_types, ...
    n_selected_behaviors,n_time);
pooled_validation_completed = false(n_areas,n_selected_behaviors);
if settings.run_pooled_reproduction_check ...
        && settings.resume_existing_calculation ...
        && isfile(pooled_validation_file)
    progress = load(pooled_validation_file);
    if isfield(progress,'recomputed_pooled_activation') ...
            && isequal(size(progress.recomputed_pooled_activation), ...
            size(recomputed_pooled_activation)) ...
            && isfield(progress,'pooled_validation_completed') ...
            && isequal(size(progress.pooled_validation_completed), ...
            size(pooled_validation_completed)) ...
            && isfield(progress,'saved_pooled_validation_signature') ...
            && isequaln(progress.saved_pooled_validation_signature, ...
            pooled_validation_signature)
        recomputed_pooled_activation = ...
            progress.recomputed_pooled_activation;
        pooled_validation_completed = ...
            progress.pooled_validation_completed;
        fprintf('Resuming pooled-estimator reproduction check.\n');
    end
end

if settings.run_pooled_reproduction_check
    for area_number = 1:n_areas
        source_area = selected_area_index(area_number);
        for behavior_number = 1:n_selected_behaviors
            if pooled_validation_completed(area_number,behavior_number)
                continue
            end
            source_behavior = behavior_indices(behavior_number);
            fprintf('Pooled reproduction: %s, %s\n', ...
                selected_area_names(area_number), ...
                selected_behavior_names(behavior_number));
            [responses,type_index,~] = activation_block( ...
                all_activation_order,source_behavior,source_area,n_time);
            for type_number = 1:n_types
                target_response = responses( ...
                    type_index == type_number,:);
                if isempty(target_response)
                    error(['Pooled validation needs at least one %s ' ...
                        'neuron for %s / %s; found %d.'], ...
                        cell_type_names(type_number), ...
                        selected_area_names(area_number), ...
                        selected_behavior_names(behavior_number), ...
                        size(target_response,1));
                end
                local_seed = settings.random_seed+7000000 ...
                    + 1000000*area_number+1000*source_behavior ...
                    + 100*type_number;
                rng(local_seed,'twister');
                recomputed_pooled_activation(area_number,type_number, ...
                    behavior_number,:) = paper_style_activation_index( ...
                    target_response,responses,settings.n_permutations);
            end
            pooled_validation_completed(area_number,behavior_number) = true;
            saved_pooled_validation_signature = ...
                pooled_validation_signature; %#ok<NASGU>
            save(pooled_validation_file, ...
                'recomputed_pooled_activation', ...
                'pooled_validation_completed', ...
                'saved_pooled_validation_signature','-v7.3');
        end
    end
end

pooled_validation_table = build_pooled_validation_table( ...
    original_pooled_behavior_activation,recomputed_pooled_activation, ...
    response_index,selected_area_names,cell_type_names, ...
    selected_behavior_names);
writetable(pooled_validation_table,fullfile(output_folder, ...
    'pooled_estimator_reproduction_validation.csv'));

validation_problem = ...
    ~isfinite(pooled_validation_table.MeanAbsoluteDifference0to5s) ...
    | pooled_validation_table.NComparedTimepoints0to5s < ...
    sum(response_index) ...
    | pooled_validation_table.MeanAbsoluteDifference0to5s > ...
    settings.pooled_validation_mae_tolerance ...
    | (~pooled_validation_table.SignAgreement0to5s ...
    & abs(pooled_validation_table.OriginalMean0to5s) >= ...
    settings.pooled_validation_sign_threshold);
if settings.run_pooled_reproduction_check && any(validation_problem)
    warning(['Pooled reproduction failed for %d/%d combinations. ' ...
        'Inspect pooled_estimator_reproduction_validation.csv.'], ...
        sum(validation_problem),height(pooled_validation_table));
elseif settings.run_pooled_reproduction_check
    fprintf('Pooled-estimator reproduction passed all %d combinations.\n', ...
        height(pooled_validation_table));
end

%% Remove one animal, then rebuild the pooled-population estimator
pooled_loao_file = fullfile(output_folder, ...
    'pooled_population_leave_one_animal_out_calculation.mat');
pooled_loao_signature = struct;
pooled_loao_signature.neuron_input = input_signature;
pooled_loao_signature.behavior_indices = behavior_indices;
pooled_loao_signature.area_names = selected_area_names;
pooled_loao_signature.animal_ids = animal_ids;
pooled_loao_signature.session_to_animal = session_to_animal;
pooled_loao_signature.n_permutations = settings.n_permutations;
pooled_loao_signature.random_seed = settings.random_seed;
pooled_loao_signature.pooled_file_bytes = pooled_file_info.bytes;
pooled_loao_signature.pooled_file_datenum = ...
    pooled_file_info.datenum;
pooled_loao_signature.estimator_version = 3;

pooled_leave_one_out_activation = nan(n_areas,n_types, ...
    n_selected_behaviors,n_animals,n_time);
pooled_loao_target_count = zeros(n_areas,n_types, ...
    n_selected_behaviors,n_animals);
pooled_loao_completed = false(n_areas,n_selected_behaviors,n_animals);
if settings.resume_existing_calculation && isfile(pooled_loao_file)
    progress = load(pooled_loao_file);
    if isfield(progress,'pooled_leave_one_out_activation') ...
            && isequal(size(progress.pooled_leave_one_out_activation), ...
            size(pooled_leave_one_out_activation)) ...
            && isfield(progress,'pooled_loao_target_count') ...
            && isequal(size(progress.pooled_loao_target_count), ...
            size(pooled_loao_target_count)) ...
            && isfield(progress,'pooled_loao_completed') ...
            && isequal(size(progress.pooled_loao_completed), ...
            size(pooled_loao_completed)) ...
            && isfield(progress,'saved_pooled_loao_signature') ...
            && isequaln(progress.saved_pooled_loao_signature, ...
            pooled_loao_signature)
        pooled_leave_one_out_activation = ...
            progress.pooled_leave_one_out_activation;
        pooled_loao_target_count = progress.pooled_loao_target_count;
        pooled_loao_completed = progress.pooled_loao_completed;
        fprintf('Resuming pooled-population LOAO calculation.\n');
    end
end

for area_number = 1:n_areas
    source_area = selected_area_index(area_number);
    for behavior_number = 1:n_selected_behaviors
        source_behavior = behavior_indices(behavior_number);
        [responses,type_index,sessions] = activation_block( ...
            all_activation_order,source_behavior,source_area,n_time);
        animal_for_row = biological_animal_id(sessions);
        for excluded_animal = 1:n_animals
            if pooled_loao_completed(area_number,behavior_number, ...
                    excluded_animal)
                continue
            end
            excluded_mask = animal_for_row == ...
                animal_ids(excluded_animal);
            retained_response = responses(~excluded_mask,:);
            retained_type = type_index(~excluded_mask);
            fprintf('Pooled LOAO: %s, %s, excluding %s\n', ...
                selected_area_names(area_number), ...
                selected_behavior_names(behavior_number), ...
                animal_ids(excluded_animal));
            for type_number = 1:n_types
                target_response = retained_response( ...
                    retained_type == type_number,:);
                n_target = size(target_response,1);
                pooled_loao_target_count(area_number,type_number, ...
                    behavior_number,excluded_animal) = n_target;
                if n_target == 0
                    continue
                end
                local_seed = settings.random_seed+9000000 ...
                    + 1000000*area_number+1000*source_behavior ...
                    + 100*type_number+excluded_animal;
                rng(local_seed,'twister');
                pooled_leave_one_out_activation( ...
                    area_number,type_number,behavior_number, ...
                    excluded_animal,:) = ...
                    paper_style_activation_index( ...
                    target_response,retained_response, ...
                    settings.n_permutations);
            end
            pooled_loao_completed(area_number,behavior_number, ...
                excluded_animal) = true;
            saved_pooled_loao_signature = ...
                pooled_loao_signature; %#ok<NASGU>
            save(pooled_loao_file, ...
                'pooled_leave_one_out_activation', ...
                'pooled_loao_target_count','pooled_loao_completed', ...
                'saved_pooled_loao_signature','-v7.3');
        end
    end
end

%% Play and non-play summaries
pooled_leave_one_out_condition_activation = ...
    nan(n_areas,n_types,2,n_animals,n_time);
for area_number = 1:n_areas
    for type_number = 1:n_types
        for excluded_animal = 1:n_animals
            play_matrix = reshape(pooled_leave_one_out_activation( ...
                area_number,type_number,play_positions, ...
                excluded_animal,:),n_play_behaviors,n_time);
            nonplay_matrix = reshape(pooled_leave_one_out_activation( ...
                area_number,type_number,nonplay_positions, ...
                excluded_animal,:),n_nonplay_behaviors,n_time);
            pooled_leave_one_out_condition_activation( ...
                area_number,type_number,1,excluded_animal,:) = ...
                mean(play_matrix,1,'omitmissing');
            pooled_leave_one_out_condition_activation( ...
                area_number,type_number,2,excluded_animal,:) = ...
                mean(nonplay_matrix,1,'omitmissing');
        end
    end
end

pooled_loao_effect = nan(n_areas,n_types,n_animals);
original_pooled_effect = nan(n_areas,n_types);
for area_number = 1:n_areas
    for type_number = 1:n_types
        for excluded_animal = 1:n_animals
            play_curve = reshape( ...
                pooled_leave_one_out_condition_activation( ...
                area_number,type_number,1,excluded_animal,:),1,n_time);
            nonplay_curve = reshape( ...
                pooled_leave_one_out_condition_activation( ...
                area_number,type_number,2,excluded_animal,:),1,n_time);
            pooled_loao_effect(area_number,type_number,excluded_animal) = ...
                mean(play_curve(response_index),'omitmissing') ...
                - mean(nonplay_curve(response_index),'omitmissing');
        end
        original_play = reshape(pooled_condition_activation( ...
            area_number,type_number,1,:),1,n_time);
        original_nonplay = reshape(pooled_condition_activation( ...
            area_number,type_number,2,:),1,n_time);
        original_pooled_effect(area_number,type_number) = ...
            mean(original_play(response_index),'omitmissing') ...
            - mean(original_nonplay(response_index),'omitmissing');
    end
end

%% Output tables
behavior_table = build_pooled_loao_behavior_table( ...
    pooled_leave_one_out_activation,pooled_loao_target_count, ...
    response_index,selected_area_names,cell_type_names, ...
    selected_behavior_names,animal_ids);
writetable(behavior_table,fullfile(output_folder, ...
    'pooled_population_LOAO_by_behavior.csv'));

condition_table = build_pooled_loao_condition_table( ...
    pooled_leave_one_out_activation, ...
    pooled_leave_one_out_condition_activation,response_index, ...
    selected_area_names,cell_type_names,animal_ids, ...
    play_positions,nonplay_positions);
writetable(condition_table,fullfile(output_folder, ...
    'pooled_population_LOAO_play_nonplay.csv'));

effect_table = build_pooled_loao_effect_table( ...
    pooled_loao_effect,original_pooled_effect,selected_area_names, ...
    cell_type_names,animal_ids);
writetable(effect_table,fullfile(output_folder, ...
    'pooled_population_LOAO_play_minus_nonplay.csv'));

%% Shared y limits
area_activation_y_limits = nan(n_areas,2);
for area_number = 1:n_areas
    values = [reshape(pooled_condition_activation( ...
        area_number,:,:,:),[],1); ...
        reshape(pooled_leave_one_out_condition_activation( ...
        area_number,:,:,:,:),[],1)];
    values = values(isfinite(values));
    lower_limit = min([values;0]);
    upper_limit = max([values;0]);
    value_range = upper_limit-lower_limit;
    if value_range <= eps
        value_range = max(1,abs(upper_limit));
    end
    padding = settings.shared_y_padding_fraction*value_range;
    area_activation_y_limits(area_number,:) = ...
        [lower_limit-padding,upper_limit+padding];
end

%% Figure 1: classification counts by animal and area
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
n_columns = 2;
n_rows = ceil(n_cell_count_areas/n_columns);
tiledlayout(n_rows,n_columns,'TileSpacing','compact','Padding','compact');
for area_number = 1:n_cell_count_areas
    nexttile
    count_matrix = reshape(classification_cell_count( ...
        area_number,:,:),n_types,n_animals)';
    count_matrix = [count_matrix,sum(count_matrix,2)];
    imagesc(count_matrix)
    colormap(parula)
    colorbar
    xticks(1:(n_types+1))
    xticklabels([cell_type_names;"Total"])
    xtickangle(25)
    yticks(1:n_animals)
    yticklabels(animal_ids)
    title(cell_count_area_names(area_number))
    for animal_number = 1:n_animals
        for column_number = 1:(n_types+1)
            text(column_number,animal_number, ...
                string(count_matrix(animal_number,column_number)), ...
                'HorizontalAlignment','center','Color','w', ...
                'FontWeight','bold');
        end
    end
end
sgtitle(['Numbers of peak-locked, trough-locked, and unlocked ' ...
    'neurons by biological animal'])
print_figure_both(figure_handle,output_folder, ...
    'locking_type_cell_count_table',settings);

%% Figure 2: pooled-estimator reproduction
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(n_areas,n_types,'TileSpacing','compact','Padding','compact');
condition_colors = [0.85 0.10 0.10;0.05 0.05 0.05];
for area_number = 1:n_areas
    for type_number = 1:n_types
        nexttile
        hold on
        legend_handles = gobjects(4,1);
        for condition_number = 1:2
            if condition_number == 1
                positions = play_positions;
            else
                positions = nonplay_positions;
            end
            original_matrix = reshape( ...
                original_pooled_behavior_activation( ...
                area_number,type_number,positions,:), ...
                numel(positions),n_time);
            recomputed_matrix = reshape(recomputed_pooled_activation( ...
                area_number,type_number,positions,:), ...
                numel(positions),n_time);
            legend_handles(2*condition_number-1) = plot( ...
                activation_time,mean(original_matrix,1,'omitmissing'), ...
                '-','Color',condition_colors(condition_number,:), ...
                'LineWidth',2.5);
            legend_handles(2*condition_number) = plot( ...
                activation_time,mean(recomputed_matrix,1,'omitmissing'), ...
                '--','Color',condition_colors(condition_number,:), ...
                'LineWidth',1.5);
        end
        xline(0,'k:');
        xline(5,'k:');
        yline(0,'k:');
        if type_number == 1
            ylabel({selected_area_names(area_number),'Activation index'})
        end
        if area_number == 1
            title(cell_type_names(type_number))
        end
        if area_number == n_areas
            xlabel('Warped time (s)')
        end
        if area_number == 1 && type_number == 1
            legend(legend_handles,{'Original play','Recomputed play', ...
                'Original non-play','Recomputed non-play'}, ...
                'Location','best')
        end
    end
end
sgtitle('Direct reproduction of the original pooled estimator')
print_figure_both(figure_handle,output_folder, ...
    'pooled_estimator_reproduction_check',settings);

%% Figure 3: pooled-population LOAO play and non-play curves
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(n_areas,n_types,'TileSpacing','compact','Padding','compact');
individual_colors = [1.00 0.68 0.68;0.60 0.60 0.60];
for area_number = 1:n_areas
    for type_number = 1:n_types
        nexttile
        hold on
        legend_handles = gobjects(4,1);
        for condition_number = 1:2
            for excluded_animal = 1:n_animals
                curve = reshape( ...
                    pooled_leave_one_out_condition_activation( ...
                    area_number,type_number,condition_number, ...
                    excluded_animal,:),1,n_time);
                plot(activation_time,curve,'-', ...
                    'Color',individual_colors(condition_number,:), ...
                    'LineWidth',0.8);
            end
            original_curve = reshape(pooled_condition_activation( ...
                area_number,type_number,condition_number,:),1,n_time);
            legend_handles(2*condition_number-1) = plot(nan,nan,'-', ...
                'Color',individual_colors(condition_number,:), ...
                'LineWidth',0.8);
            legend_handles(2*condition_number) = plot( ...
                activation_time,original_curve,'-', ...
                'Color',condition_colors(condition_number,:), ...
                'LineWidth',2.5);
        end
        xline(0,'k:');
        xline(5,'k:');
        yline(0,'k:');
        xlim([activation_time(1),activation_time(end)])
        ylim(area_activation_y_limits(area_number,:))
        if type_number == 1
            ylabel({selected_area_names(area_number),'Activation index'})
        end
        if area_number == 1
            title(cell_type_names(type_number))
        end
        if area_number == n_areas
            xlabel('Warped time (s)')
        end
        if area_number == 1 && type_number == 1
            legend(legend_handles, ...
                {'Pooled LOAO play','Original pooled play', ...
                'Pooled LOAO non-play','Original pooled non-play'}, ...
                'Location','best')
        end
    end
end
sgtitle(['Pooled-population estimator after removing one animal''s ' ...
    'neurons before estimation'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_population_LOAO_play_nonplay_time_courses',settings);

%% Figure 4: behavior-resolved mean pooled-population LOAO estimates
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(n_areas,n_types,'TileSpacing','compact','Padding','compact');
for area_number = 1:n_areas
    for type_number = 1:n_types
        nexttile
        behavior_matrix = reshape(mean( ...
            pooled_leave_one_out_activation(area_number,type_number,:,:,:), ...
            4,'omitmissing'),n_selected_behaviors,n_time);
        imagesc(activation_time,1:n_selected_behaviors,behavior_matrix)
        axis xy
        caxis(settings.activation_color_limits)
        xline(0,'w:');
        xline(5,'w:');
        yline(n_play_behaviors+0.5,'w','LineWidth',2);
        if type_number == 1
            yticks(1:n_selected_behaviors)
            yticklabels(selected_behavior_names)
            ylabel(selected_area_names(area_number))
        else
            yticks([])
        end
        if area_number == 1
            title(cell_type_names(type_number))
        end
        if area_number == n_areas
            xlabel('Warped time (s)')
        end
    end
end
colormap(parula)
colorbar
sgtitle(['Mean pooled-population LOAO activation index by behavior; ' ...
    'play above white line'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_population_LOAO_by_behavior',settings);

%% Figure 5: 0-5 s play-minus-non-play LOAO effects
effect_values = [pooled_loao_effect(:);original_pooled_effect(:)];
effect_values = effect_values(isfinite(effect_values));
if any(effect_values < settings.effect_plot_y_limits(1) ...
        | effect_values > settings.effect_plot_y_limits(2))
    warning(['Some effect values exceed the configured limits [%.3g, ' ...
        '%.3g] and will be clipped.'], ...
        settings.effect_plot_y_limits(1), ...
        settings.effect_plot_y_limits(2));
end
area_colors = lines(n_areas);
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(1,n_types,'TileSpacing','compact','Padding','compact');
for type_number = 1:n_types
    nexttile
    hold on
    effect_matrix = reshape(pooled_loao_effect( ...
        :,type_number,:),n_areas,n_animals);
    effect_mean = mean(effect_matrix,2,'omitmissing');
    bar_handle = bar(1:n_areas,effect_mean,0.65, ...
        'FaceColor','flat','EdgeColor','none');
    bar_handle.CData = area_colors;
    for area_number = 1:n_areas
        values = effect_matrix(area_number,:);
        values = values(isfinite(values));
        if ~isempty(values)
            offsets = linspace(-0.13,0.13,numel(values));
            scatter(area_number+offsets,values,42, ...
                repmat(area_colors(area_number,:),numel(values),1), ...
                'filled','MarkerEdgeColor','k','LineWidth',0.5);
        end
        plot(area_number,original_pooled_effect( ...
            area_number,type_number),'kd','MarkerFaceColor','w', ...
            'MarkerSize',8,'LineWidth',1.25);
    end
    yline(0,'k:');
    xlim([0.4,n_areas+0.6])
    ylim(settings.effect_plot_y_limits)
    xticks(1:n_areas)
    xticklabels(selected_area_names)
    xtickangle(25)
    title(cell_type_names(type_number))
    if type_number == 1
        ylabel({'Play - non-play activation-index difference', ...
            'LOAO sensitivity estimates, 0-5 s'})
    end
end
sgtitle(['Bars: mean pooled-population LOAO; points: excluded animals; ' ...
    'diamonds: original pooled reference; no inferential test'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_population_LOAO_play_minus_nonplay_effect',settings);

%% Save analysis bundle
save(fullfile(output_folder, ...
    'pooled_population_LOAO_activation_index_results.mat'), ...
    'settings','selected_area_names','cell_count_area_names', ...
    'cell_type_names','animal_ids','session_to_animal', ...
    'behavior_indices','selected_behavior_names', ...
    'play_behavior_indices','nonplay_behavior_indices', ...
    'activation_time','classification_cell_count','cell_count_table', ...
    'original_pooled_behavior_activation','pooled_condition_activation', ...
    'recomputed_pooled_activation','pooled_validation_table', ...
    'pooled_leave_one_out_activation','pooled_loao_target_count', ...
    'pooled_leave_one_out_condition_activation','pooled_loao_effect', ...
    'original_pooled_effect','behavior_table','condition_table', ...
    'effect_table','area_activation_y_limits','-v7.3');

write_analysis_readme(output_folder,settings,selected_area_names, ...
    cell_count_area_names,animal_ids,play_behavior_indices, ...
    nonplay_behavior_indices);

%% Local functions
function indices = match_area_names(source_names,requested_names,label)
indices = nan(numel(requested_names),1);
for ii = 1:numel(requested_names)
    match = find(source_names == requested_names(ii));
    if numel(match) ~= 1
        error('%s area %s was not found exactly once.', ...
            label,requested_names(ii));
    end
    indices(ii) = match;
end
end

function names = activation_behavior_names(checkpoint,n_behaviors)
if isfield(checkpoint,'psth_names') ...
        && numel(checkpoint.psth_names) == n_behaviors
    names = string(checkpoint.psth_names(:));
elseif isfield(checkpoint,'psth_list') ...
        && numel(checkpoint.psth_list) == n_behaviors
    names = string(checkpoint.psth_list(:));
else
    names = "Behavior "+string((1:n_behaviors)');
end
end

function animal_id = biological_animal_id(session_names)
session_names = string(session_names(:));
animal_id = strings(size(session_names));
for ii = 1:numel(session_names)
    token = regexp(char(session_names(ii)), ...
        '(?i)(?:^|[_-])([A-Z]\d+)(?:[_-]|$)','tokens','once');
    if isempty(token)
        token = regexp(char(session_names(ii)), ...
            '(?i)([A-Z]\d+)','tokens','once');
    end
    if isempty(token)
        error('Could not extract biological animal from session "%s".', ...
            session_names(ii));
    end
    animal_id(ii) = upper(string(token{1}));
end
end

function [responses,type_index,sessions] = activation_block( ...
        all_activation_order,behavior_number,area_number,n_time)
responses = all_activation_order{behavior_number,area_number,4};
type_index = all_activation_order{behavior_number,area_number,1};
sessions = all_activation_order{behavior_number,area_number,3};
if iscell(responses)
    responses = cell2mat(responses);
end
responses = double(responses);
type_index = double(type_index(:));
sessions = string(sessions(:));
if size(responses,2) ~= n_time ...
        || size(responses,1) ~= numel(type_index) ...
        || size(responses,1) ~= numel(sessions)
    error('PSTH, type, session, or time dimensions are not aligned.');
end
end

function activation_index = paper_style_activation_index( ...
        target_response,area_response,n_permutations)
% Exact estimator from the original pooled analysis, including MATLAB's
% default median dimension when only one target neuron remains.
n_target = size(target_response,1);
n_area = size(area_response,1);
n_time = size(area_response,2);
null_median = nan(n_permutations,n_time);
for permutation_number = 1:n_permutations
    selected_rows = randperm(n_area,n_target);
    null_median(permutation_number,:) = median( ...
        area_response(selected_rows,:),'omitmissing');
end
observed_median = median(target_response,'omitmissing');
probability = mean(null_median < observed_median,1);
probability(probability == 0) = 1/n_permutations;
probability(probability == 1) = ...
    (n_permutations-1)/n_permutations;
activation_index = log10(probability./(1-probability));
end

function table_out = build_pooled_validation_table(original,recomputed, ...
        response_index,area_names,type_names,behavior_names)
out_area = strings(0,1);
out_type = strings(0,1);
out_behavior = strings(0,1);
out_mae = zeros(0,1);
out_n = zeros(0,1);
out_original = zeros(0,1);
out_recomputed = zeros(0,1);
out_sign_agreement = false(0,1);
for aa = 1:numel(area_names)
    for tt = 1:numel(type_names)
        for bb = 1:numel(behavior_names)
            original_curve = reshape(original(aa,tt,bb,:),1,[]);
            recomputed_curve = reshape(recomputed(aa,tt,bb,:),1,[]);
            valid = response_index & isfinite(original_curve) ...
                & isfinite(recomputed_curve);
            original_mean = mean(original_curve(response_index), ...
                'omitmissing');
            recomputed_mean = mean(recomputed_curve(response_index), ...
                'omitmissing');
            out_area(end+1,1) = area_names(aa); %#ok<AGROW>
            out_type(end+1,1) = type_names(tt); %#ok<AGROW>
            out_behavior(end+1,1) = behavior_names(bb); %#ok<AGROW>
            out_mae(end+1,1) = mean(abs( ...
                original_curve(valid)-recomputed_curve(valid)), ...
                'omitmissing'); %#ok<AGROW>
            out_n(end+1,1) = sum(valid); %#ok<AGROW>
            out_original(end+1,1) = original_mean; %#ok<AGROW>
            out_recomputed(end+1,1) = recomputed_mean; %#ok<AGROW>
            out_sign_agreement(end+1,1) = ...
                sign(original_mean) == sign(recomputed_mean); %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_type,out_behavior,out_mae,out_n, ...
    out_original,out_recomputed,out_sign_agreement, ...
    'VariableNames',{'Area','CellType','Behavior', ...
    'MeanAbsoluteDifference0to5s','NComparedTimepoints0to5s', ...
    'OriginalMean0to5s','RecomputedMean0to5s', ...
    'SignAgreement0to5s'});
end

function table_out = build_cell_count_table(counts,area_names, ...
        type_names,animal_ids)
out_area = strings(0,1);
out_animal = strings(0,1);
out_count = zeros(0,numel(type_names));
for aa = 1:numel(area_names)
    for nn = 1:numel(animal_ids)
        out_area(end+1,1) = area_names(aa); %#ok<AGROW>
        out_animal(end+1,1) = animal_ids(nn); %#ok<AGROW>
        out_count(end+1,:) = reshape(counts(aa,:,nn),1,[]); %#ok<AGROW>
    end
end
table_out = table(out_area,out_animal, ...
    'VariableNames',{'Area','AnimalID'});
for tt = 1:numel(type_names)
    variable_name = matlab.lang.makeValidName(type_names(tt));
    table_out.(variable_name) = out_count(:,tt);
end
table_out.TotalClassified = sum(out_count,2);
end

function table_out = build_pooled_loao_behavior_table( ...
        activation,target_count,response_index,area_names,type_names, ...
        behavior_names,animal_ids)
out_area = strings(0,1);
out_type = strings(0,1);
out_behavior = strings(0,1);
out_excluded = strings(0,1);
out_n_target = zeros(0,1);
out_value = zeros(0,1);
for aa = 1:numel(area_names)
    for tt = 1:numel(type_names)
        for bb = 1:numel(behavior_names)
            for nn = 1:numel(animal_ids)
                curve = reshape(activation(aa,tt,bb,nn,:),1,[]);
                out_area(end+1,1) = area_names(aa); %#ok<AGROW>
                out_type(end+1,1) = type_names(tt); %#ok<AGROW>
                out_behavior(end+1,1) = behavior_names(bb); %#ok<AGROW>
                out_excluded(end+1,1) = animal_ids(nn); %#ok<AGROW>
                out_n_target(end+1,1) = ...
                    target_count(aa,tt,bb,nn); %#ok<AGROW>
                out_value(end+1,1) = ...
                    mean(curve(response_index),'omitmissing'); %#ok<AGROW>
            end
        end
    end
end
table_out = table(out_area,out_type,out_behavior,out_excluded, ...
    out_n_target,out_value,'VariableNames', ...
    {'Area','CellType','Behavior','ExcludedAnimal', ...
    'NTargetNeuronsAfterExclusion','MeanActivationIndex0to5s'});
end

function table_out = build_pooled_loao_condition_table( ...
        behavior_index,condition_index,response_index, ...
        area_names,type_names,animal_ids,play_positions,nonplay_positions)
condition_names = ["Play";"Non-play"];
n_time = size(condition_index,5);
out_area = strings(0,1);
out_type = strings(0,1);
out_excluded = strings(0,1);
out_condition = strings(0,1);
out_n_behaviors = zeros(0,1);
out_value = zeros(0,1);
for aa = 1:numel(area_names)
    for tt = 1:numel(type_names)
        for nn = 1:numel(animal_ids)
            for cc = 1:2
                if cc == 1
                    positions = play_positions;
                else
                    positions = nonplay_positions;
                end
                behavior_matrix = reshape(behavior_index( ...
                    aa,tt,positions,nn,:),numel(positions),n_time);
                curve = reshape(condition_index(aa,tt,cc,nn,:),1,n_time);
                out_area(end+1,1) = area_names(aa); %#ok<AGROW>
                out_type(end+1,1) = type_names(tt); %#ok<AGROW>
                out_excluded(end+1,1) = animal_ids(nn); %#ok<AGROW>
                out_condition(end+1,1) = condition_names(cc); %#ok<AGROW>
                out_n_behaviors(end+1,1) = ...
                    sum(any(isfinite(behavior_matrix),2)); %#ok<AGROW>
                out_value(end+1,1) = ...
                    mean(curve(response_index),'omitmissing'); %#ok<AGROW>
            end
        end
    end
end
table_out = table(out_area,out_type,out_excluded,out_condition, ...
    out_n_behaviors,out_value,'VariableNames', ...
    {'Area','CellType','ExcludedAnimal','Condition','NBehaviors', ...
    'MeanActivationIndex0to5s'});
end

function table_out = build_pooled_loao_effect_table( ...
        loao_effect,original_effect,area_names,type_names,animal_ids)
out_area = strings(0,1);
out_type = strings(0,1);
out_excluded = strings(0,1);
out_value = zeros(0,1);
out_original = zeros(0,1);
for aa = 1:numel(area_names)
    for tt = 1:numel(type_names)
        for nn = 1:numel(animal_ids)
            out_area(end+1,1) = area_names(aa); %#ok<AGROW>
            out_type(end+1,1) = type_names(tt); %#ok<AGROW>
            out_excluded(end+1,1) = animal_ids(nn); %#ok<AGROW>
            out_value(end+1,1) = loao_effect(aa,tt,nn); %#ok<AGROW>
            out_original(end+1,1) = original_effect(aa,tt); %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_type,out_excluded,out_value,out_original, ...
    'VariableNames',{'Area','CellType','ExcludedAnimal', ...
    'PooledLOAOPlayMinusNonPlay0to5s', ...
    'OriginalPooledPlayMinusNonPlay0to5s'});
end

function print_figure_both(figure_handle,output_folder,stem,settings)
drawnow
print(figure_handle,fullfile(output_folder,[stem,'.jpg']), ...
    '-djpeg',['-r',num2str(settings.jpeg_resolution)]);
print(figure_handle,fullfile(output_folder,[stem,'.svg']), ...
    '-dsvg','-vector');
end

function write_analysis_readme(output_folder,settings,area_names, ...
        count_area_names,animal_ids,play_indices,nonplay_indices)
file_name = fullfile(output_folder,'README_pooled_population_LOAO.txt');
file_id = fopen(file_name,'w');
if file_id < 0
    warning('Could not write %s.',file_name);
    return
end
cleanup = onCleanup(@() fclose(file_id));
fprintf(file_id,'POOLED-POPULATION LEAVE-ONE-ANIMAL-OUT ANALYSIS\n\n');
fprintf(file_id,['For each LOAO estimate, one biological animal''s ' ...
    'neurons are removed before the original pooled activation-index ' ...
    'null is rebuilt.\n']);
fprintf(file_id,['No animal-local activation indices, equal-animal ' ...
    'averages, animal-balanced LOAO estimates, or animal-level p-values ' ...
    'are calculated.\n']);
fprintf(file_id,['LOAO estimates overlap strongly and are sensitivity ' ...
    'estimates, not independent replicates.\n\n']);
fprintf(file_id,'Analysis areas: %s\n',strjoin(area_names,', '));
fprintf(file_id,'Cell-count areas: %s\n',strjoin(count_area_names,', '));
fprintf(file_id,'Animals (%d): %s\n',numel(animal_ids), ...
    strjoin(animal_ids,', '));
fprintf(file_id,'Permutations per estimate: %d\n', ...
    settings.n_permutations);
fprintf(file_id,'Response window: [%g, %g] s\n', ...
    settings.response_window_seconds);
fprintf(file_id,'Play indices: %s\n',mat2str(play_indices));
fprintf(file_id,'Non-play indices: %s\n',mat2str(nonplay_indices));
fprintf(file_id,'\nFigures are saved as JPG and vector SVG with print.\n');
end
