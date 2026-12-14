%% Pooled neural-response effect size with leave-one-animal-out sensitivity
%
% This analysis complements the percentile-based activation index with an
% effect size calculated directly from the normalized neural PSTHs:
%
%   trough-minus-peak effect(t) =
%       median(trough-neuron normalized activity(t)) -
%       median(peak-neuron normalized activity(t))
%
% Positive values mean that trough-locked neurons have higher normalized
% activity than peak-locked neurons. Negative values mean that trough-locked
% neurons have lower normalized activity. Thus the expected effects are
% positive during play and negative during non-play.
%
% The primary estimate pools neurons. For sensitivity, every estimate is
% recalculated after removing all neurons from one biological animal. LOAO
% estimates overlap and are not treated as independent replicates or used
% for inferential tests.
%
% A complementary paired Cohen's d compares play with non-play within each
% cell type. It does not replace the trough-minus-peak figures. For each
% neuron, the available play labels are averaged and the available non-play
% labels are averaged. Cohen's d_z is the mean within-neuron
% play-minus-non-play difference divided by the SD of those differences.
%
% The reporting bar plot uses means across neurons. Each neuron is averaged
% over the behavior window, and the effect is the trough-neuron mean minus
% the peak-neuron mean.
%
% Cohen's d between trough-locked and peak-locked neurons uses those same
% behavior-window means. It is calculated separately for play and non-play,
% and again for every behavior label. The same contrast is also calculated
% independently at each time bin.
%
% Required checkpoint, produced by
% Estiamte_activation_index_and_other_variables.m:
%   activation_index_A1_A7.mat

clearvars
close all
clc

%% USER SETTINGS
% Set an absolute folder here. Leave empty to use the default under
% Data/Analysis results/activation index/.
output_folder = '';

selected_area_names = ["SupCol", "DLPAG", "LPAG", "VLPAG", "DR"];

% Behavior indices displayed in section 4 of
% Figure 3/Figure 3g-h Activation Index.m.
play_behavior_indices = [4 6 8 14 18 20 24 5 7 9 15 19 21 25];
nonplay_behavior_indices = [10 12 16 22 26 34 11 13 17 23 27 35];

settings = struct;
settings.response_window_seconds = [0 5];
settings.figure_visible = 'on';
settings.jpeg_resolution = 300;
settings.shared_y_padding_fraction = 0.08;

%% Paths and inputs
experiment_root = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology'];
activation_folder = fullfile(experiment_root, 'Data', ...
    'Analysis results', 'activation index');
checkpoint_file = fullfile(activation_folder, ...
    'activation_index_A1_A7.mat');

if isempty(output_folder)
    output_folder = fullfile(activation_folder, ...
        'pooled neural response effect size SupCol DLPAG LPAG VLPAG DR');
end
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end
if ~isfile(checkpoint_file)
    error('Missing neuron-level checkpoint: %s',checkpoint_file);
end

checkpoint = load(checkpoint_file);
required_variables = {'all_activation_order','area_list','psth_list'};
missing_variables = required_variables( ...
    ~isfield(checkpoint,required_variables));
if ~isempty(missing_variables)
    error('Neuron-level checkpoint is missing: %s', ...
        strjoin(missing_variables,', '));
end

all_activation_order = checkpoint.all_activation_order;
source_area_names = string(checkpoint.area_list(:));
n_source_behaviors = size(all_activation_order,1);
n_time = size(all_activation_order{1,1,4},2);
behavior_names = activation_behavior_names(checkpoint, ...
    n_source_behaviors);

if isfield(checkpoint,'warped_time') ...
        && numel(checkpoint.warped_time) == n_time
    response_time = checkpoint.warped_time(:)';
elseif isfield(checkpoint,'time2use') ...
        && numel(checkpoint.time2use) == n_time
    response_time = checkpoint.time2use(:)';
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
play_positions = 1:n_play_behaviors;
nonplay_positions = n_play_behaviors+(1:n_nonplay_behaviors);
selected_behavior_names = behavior_names(behavior_indices);
condition_names = ["Play";"Non-play"];
n_conditions = numel(condition_names);

selected_area_index = match_area_names( ...
    source_area_names,selected_area_names);
n_areas = numel(selected_area_names);

response_index = response_time >= settings.response_window_seconds(1) ...
    & response_time <= settings.response_window_seconds(2);
if ~any(response_index)
    error('The requested response window has no samples.');
end

%% Biological-animal map
all_sessions = strings(0,1);
for area_number = 1:n_areas
    source_area = selected_area_index(area_number);
    for behavior_position = 1:n_selected_behaviors
        source_behavior = behavior_indices(behavior_position);
        sessions = string(all_activation_order{ ...
            source_behavior,source_area,3});
        all_sessions = [all_sessions;sessions(:)]; %#ok<AGROW>
    end
end
all_sessions = unique(all_sessions(strlength(all_sessions) > 0),'stable');

session_to_animal = table;
session_to_animal.Session = all_sessions;
session_to_animal.AnimalID = biological_animal_id(all_sessions);
animal_ids = unique(session_to_animal.AnimalID,'stable');
n_animals = numel(animal_ids);
writetable(session_to_animal,fullfile(output_folder, ...
    'session_to_biological_animal.csv'));

fprintf('Pooled normalized neural-response effect size\n');
fprintf('Areas: %s\n',strjoin(selected_area_names,', '));
fprintf('Biological animals: %d\n',n_animals);
disp(session_to_animal)

%% Pooled and leave-one-animal-out class medians
% Class dimension: 1 = peak-locked, 2 = trough-locked.
n_effect_types = 2;
effect_type_names = ["Peak-locked";"Trough-locked"];

pooled_class_response = nan(n_areas,n_effect_types, ...
    n_selected_behaviors,n_time);
pooled_class_count = zeros(n_areas,n_effect_types, ...
    n_selected_behaviors);
loao_class_response = nan(n_areas,n_effect_types, ...
    n_selected_behaviors,n_animals,n_time);
loao_class_count = zeros(n_areas,n_effect_types, ...
    n_selected_behaviors,n_animals);

for area_number = 1:n_areas
    source_area = selected_area_index(area_number);
    for behavior_position = 1:n_selected_behaviors
        source_behavior = behavior_indices(behavior_position);
        [responses,type_index,sessions] = activation_block( ...
            all_activation_order,source_behavior,source_area,n_time);
        animal_for_row = biological_animal_id(sessions);

        for type_number = 1:n_effect_types
            target_response = responses(type_index == type_number,:);
            pooled_class_count(area_number,type_number, ...
                behavior_position) = sum(any(isfinite( ...
                target_response(:,response_index)),2));
            pooled_class_response(area_number,type_number, ...
                behavior_position,:) = class_median( ...
                target_response,n_time);
        end

        for excluded_animal = 1:n_animals
            retained = animal_for_row ~= animal_ids(excluded_animal);
            retained_response = responses(retained,:);
            retained_type = type_index(retained);
            for type_number = 1:n_effect_types
                target_response = retained_response( ...
                    retained_type == type_number,:);
                loao_class_count(area_number,type_number, ...
                    behavior_position,excluded_animal) = ...
                    sum(any(isfinite( ...
                    target_response(:,response_index)),2));
                loao_class_response(area_number,type_number, ...
                    behavior_position,excluded_animal,:) = ...
                    class_median(target_response,n_time);
            end
        end
    end
end

pooled_behavior_effect = reshape( ...
    pooled_class_response(:,2,:,:)-pooled_class_response(:,1,:,:), ...
    n_areas,n_selected_behaviors,n_time);
loao_behavior_effect = reshape( ...
    loao_class_response(:,2,:,:,:)-loao_class_response(:,1,:,:,:), ...
    n_areas,n_selected_behaviors,n_animals,n_time);

%% Equal-behavior-weighted play and non-play summaries
pooled_condition_response = nan(n_areas,n_effect_types, ...
    n_conditions,n_time);
loao_condition_response = nan(n_areas,n_effect_types, ...
    n_conditions,n_animals,n_time);
pooled_condition_effect = nan(n_areas,n_conditions,n_time);
loao_condition_effect = nan(n_areas,n_conditions,n_animals,n_time);
pooled_condition_behavior_count = zeros(n_areas,n_conditions);
loao_condition_behavior_count = zeros( ...
    n_areas,n_conditions,n_animals);

for condition_number = 1:n_conditions
    if condition_number == 1
        positions = play_positions;
    else
        positions = nonplay_positions;
    end
    pooled_condition_response(:,:,condition_number,:) = ...
        mean(pooled_class_response(:,:,positions,:),3,'omitmissing');
    loao_condition_response(:,:,condition_number,:,:) = ...
        mean(loao_class_response(:,:,positions,:,:),3,'omitmissing');
    pooled_condition_effect(:,condition_number,:) = ...
        mean(pooled_behavior_effect(:,positions,:),2,'omitmissing');
    loao_condition_effect(:,condition_number,:,:) = ...
        mean(loao_behavior_effect(:,positions,:,:),2,'omitmissing');
    pooled_condition_behavior_count(:,condition_number) = ...
        sum(any(isfinite(pooled_behavior_effect( ...
        :,positions,response_index)),3),2);
    loao_condition_behavior_count(:,condition_number,:) = reshape( ...
        sum(any(isfinite(loao_behavior_effect( ...
        :,positions,:,response_index)),4),2), ...
        n_areas,1,n_animals);
end

pooled_condition_scalar = mean( ...
    pooled_condition_effect(:,:,response_index),3,'omitmissing');
loao_condition_scalar = mean( ...
    loao_condition_effect(:,:,:,response_index),4,'omitmissing');

% Positive direction-aligned values support the stated hypothesis:
% trough > peak in play and trough < peak in non-play.
direction_multiplier = [1 -1];
pooled_direction_aligned = pooled_condition_scalar ...
    .* direction_multiplier;
loao_direction_aligned = loao_condition_scalar ...
    .* reshape(direction_multiplier,1,n_conditions,1);

pooled_reversal_interaction = pooled_condition_scalar(:,1) ...
    - pooled_condition_scalar(:,2);
loao_reversal_interaction = reshape( ...
    loao_condition_scalar(:,1,:)-loao_condition_scalar(:,2,:), ...
    n_areas,n_animals);

%% Output tables
behavior_table = build_behavior_table( ...
    pooled_class_response,loao_class_response, ...
    pooled_class_count,loao_class_count,response_index, ...
    selected_area_names,selected_behavior_names, ...
    n_play_behaviors,animal_ids);
writetable(behavior_table,fullfile(output_folder, ...
    'normalized_response_effect_by_behavior.csv'));

condition_table = build_condition_table( ...
    pooled_condition_response,loao_condition_response, ...
    pooled_condition_effect,loao_condition_effect,response_index, ...
    pooled_condition_behavior_count,loao_condition_behavior_count, ...
    selected_area_names,condition_names,animal_ids);
writetable(condition_table,fullfile(output_folder, ...
    'normalized_response_effect_play_nonplay.csv'));

summary_table = build_summary_table( ...
    pooled_condition_scalar,loao_condition_scalar, ...
    pooled_direction_aligned,loao_direction_aligned, ...
    pooled_condition_behavior_count,loao_condition_behavior_count, ...
    selected_area_names,condition_names);
writetable(summary_table,fullfile(output_folder, ...
    'normalized_response_effect_LOAO_summary.csv'));

interaction_table = build_interaction_table( ...
    pooled_reversal_interaction,loao_reversal_interaction, ...
    selected_area_names,animal_ids);
writetable(interaction_table,fullfile(output_folder, ...
    'normalized_response_play_nonplay_interaction.csv'));

%% Figure 1: underlying pooled peak and trough responses
class_colors = [0.10 0.35 0.80;0.90 0.35 0.05];
class_response_limits = shared_area_limits( ...
    pooled_condition_response,settings.shared_y_padding_fraction);

figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(n_areas,n_conditions,'TileSpacing','compact', ...
    'Padding','compact');
for area_number = 1:n_areas
    for condition_number = 1:n_conditions
        nexttile
        hold on
        plot_handles = gobjects(n_effect_types,1);
        for type_number = 1:n_effect_types
            curve = reshape(pooled_condition_response( ...
                area_number,type_number,condition_number,:),1,n_time);
            plot_handles(type_number) = plot(response_time,curve, ...
                'Color',class_colors(type_number,:),'LineWidth',2.2);
        end
        xline(0,'k:');
        xline(5,'k:');
        yline(0,'k:');
        xlim([response_time(1),response_time(end)])
        ylim(class_response_limits(area_number,:))
        if area_number == 1
            title(condition_names(condition_number))
        end
        if condition_number == 1
            ylabel({selected_area_names(area_number), ...
                'Normalized activity (z units)'})
        end
        if area_number == n_areas
            xlabel('Warped time (s)')
        end
        if area_number == 1 && condition_number == 1
            legend(plot_handles,effect_type_names,'Location','best')
        end
    end
end
sgtitle(['Pooled neural responses underlying the ' ...
    'trough-minus-peak effect size'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_peak_trough_normalized_responses',settings);

%% Figure 2: pooled and LOAO effect-size time courses
effect_limits = shared_area_limits( ...
    pooled_condition_effect,settings.shared_y_padding_fraction, ...
    loao_condition_effect);
condition_colors = [0.85 0.10 0.10;0.05 0.05 0.05];

figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(n_areas,n_conditions,'TileSpacing','compact', ...
    'Padding','compact');
for area_number = 1:n_areas
    for condition_number = 1:n_conditions
        nexttile
        hold on
        for excluded_animal = 1:n_animals
            curve = reshape(loao_condition_effect( ...
                area_number,condition_number,excluded_animal,:), ...
                1,n_time);
            plot(response_time,curve,'-','Color',[0.72 0.72 0.72], ...
                'LineWidth',0.9);
        end
        pooled_curve = reshape(pooled_condition_effect( ...
            area_number,condition_number,:),1,n_time);
        plot(response_time,pooled_curve,'-', ...
            'Color',condition_colors(condition_number,:), ...
            'LineWidth',2.5);
        xline(0,'k:');
        xline(5,'k:');
        yline(0,'k:');
        xlim([response_time(1),response_time(end)])
        ylim(effect_limits(area_number,:))
        if area_number == 1
            title(condition_names(condition_number))
        end
        if condition_number == 1
            ylabel({selected_area_names(area_number), ...
                'Trough - peak (z units)'})
        end
        if area_number == n_areas
            xlabel('Warped time (s)')
        end
    end
end
sgtitle(['Gray: pooled estimates after excluding one animal; ' ...
    'colored: original pooled estimate'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_and_LOAO_trough_minus_peak_time_courses',settings);

%% Figure 3: scalar 0-5 s effects
scalar_values = [pooled_condition_scalar(:);loao_condition_scalar(:)];
scalar_values = scalar_values(isfinite(scalar_values));
if isempty(scalar_values)
    scalar_y_limits = [-1 1];
else
    scalar_y_limits = padded_limits(scalar_values, ...
        settings.shared_y_padding_fraction);
end

figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 0.55]);
tiledlayout(1,n_areas,'TileSpacing','compact','Padding','compact');
for area_number = 1:n_areas
    nexttile
    hold on
    for excluded_animal = 1:n_animals
        values = reshape(loao_condition_scalar( ...
            area_number,:,excluded_animal),1,n_conditions);
        plot(1:n_conditions,values,'-','Color',[0.78 0.78 0.78], ...
            'LineWidth',0.7);
        scatter(1:n_conditions,values,32,[0.65 0.65 0.65], ...
            'filled','MarkerEdgeColor','k','LineWidth',0.4);
    end
    pooled_values = pooled_condition_scalar(area_number,:);
    plot(1:n_conditions,pooled_values,'kd-', ...
        'MarkerFaceColor','w','MarkerSize',9,'LineWidth',1.8);
    yline(0,'k:');
    xlim([0.6,n_conditions+0.4])
    ylim(scalar_y_limits)
    xticks(1:n_conditions)
    xticklabels(condition_names)
    title(selected_area_names(area_number))
    if area_number == 1
        ylabel({'Median trough - peak normalized activity', ...
            '0-5 s (z units)'})
    end
end
sgtitle(['Diamonds: original pooled effect; gray: LOAO sensitivity ' ...
    'estimates; no inference across LOAO values'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_and_LOAO_trough_minus_peak_scalar_effects',settings);

%% Complementary paired Cohen's d: play versus non-play
% Neuron rows are aligned across behavior labels. Each neuron's play and
% non-play values average the labels available for that neuron.
fprintf(['Complementary paired Cohen''s d_z (play - non-play); ' ...
    'normalized-response figures are unchanged.\n']);
cohens = empty_cohens_result(n_areas,n_animals,n_time);
n_cohens_types = numel(cohens.type_codes);
mean_effect = empty_mean_effect(n_areas,n_animals);
class_contrast = empty_class_contrast( ...
    n_areas,n_animals,n_selected_behaviors,n_time);
for area_number = 1:n_areas
    source_area = selected_area_index(area_number);
    response_stack = [];
    reference_type = [];
    reference_sessions = strings(0,1);
    animal_for_row = strings(0,1);
    n_neurons = 0;
    area_initialized = false;
    for behavior_position = 1:n_selected_behaviors
        source_behavior = behavior_indices(behavior_position);
        [responses,type_index,sessions] = activation_block( ...
            all_activation_order,source_behavior,source_area,n_time);
        if ~area_initialized
            n_neurons = size(responses,1);
            response_stack = nan(n_neurons,n_selected_behaviors,n_time);
            reference_type = type_index;
            reference_sessions = sessions;
            animal_for_row = biological_animal_id(sessions);
            area_initialized = true;
        elseif size(responses,1) ~= n_neurons ...
                || ~isequal(type_index,reference_type) ...
                || ~isequal(sessions,reference_sessions)
            error(['Neuron rows are not aligned across behaviors ' ...
                'in %s.'],selected_area_names(area_number));
        end
        response_stack(:,behavior_position,:) = reshape( ...
            responses,n_neurons,1,n_time);
    end

    play_curve = reshape(mean(response_stack(:,play_positions,:), ...
        2,'omitmissing'),n_neurons,n_time);
    nonplay_curve = reshape(mean(response_stack(:,nonplay_positions,:), ...
        2,'omitmissing'),n_neurons,n_time);
    play_scalar = mean(play_curve(:,response_index),2,'omitmissing');
    nonplay_scalar = mean(nonplay_curve(:,response_index),2,'omitmissing');
    paired_neuron = isfinite(play_scalar) & isfinite(nonplay_scalar);
    play_behavior_count = sum(any(isfinite( ...
        response_stack(:,play_positions,response_index)),3),2);
    nonplay_behavior_count = sum(any(isfinite( ...
        response_stack(:,nonplay_positions,response_index)),3),2);
    mean_effect = assign_mean_effect_area(mean_effect,area_number, ...
        play_scalar,nonplay_scalar,reference_type,animal_for_row, ...
        animal_ids);
    behavior_scalar = mean( ...
        response_stack(:,:,response_index),3,'omitmissing');
    class_contrast = assign_class_contrast_area(class_contrast, ...
        area_number,play_scalar,nonplay_scalar,behavior_scalar, ...
        play_curve,nonplay_curve,reference_type,animal_for_row, ...
        animal_ids);

    for type_number = 1:n_cohens_types
        type_mask = reference_type == cohens.type_codes(type_number);
        stats = paired_contrast_stats( ...
            play_scalar(type_mask),nonplay_scalar(type_mask));
        cohens = assign_cohens_estimate(cohens,'pooled', ...
            area_number,type_number,0,stats, ...
            mean_or_nan(play_behavior_count(type_mask & paired_neuron)), ...
            mean_or_nan(nonplay_behavior_count( ...
            type_mask & paired_neuron)));
        [d_z_time,n_time_values] = paired_dz_time( ...
            play_curve(type_mask,:),nonplay_curve(type_mask,:));
        cohens.pooled_dz_time(area_number,type_number,:) = d_z_time;
        cohens.pooled_dz_time_n(area_number,type_number,:) = n_time_values;
        fprintf(['Paired Cohen''s d_z, %s, %s: %.3f ' ...
            '(N=%d neurons)\n'], ...
            selected_area_names(area_number), ...
            cohens.type_names(type_number),stats.d_z,stats.n);

        for excluded_animal = 1:n_animals
            retained = type_mask & animal_for_row ~= ...
                animal_ids(excluded_animal);
            stats = paired_contrast_stats( ...
                play_scalar(retained),nonplay_scalar(retained));
            cohens = assign_cohens_estimate(cohens,'loao', ...
                area_number,type_number,excluded_animal,stats, ...
                mean_or_nan(play_behavior_count( ...
                retained & paired_neuron)), ...
                mean_or_nan(nonplay_behavior_count( ...
                retained & paired_neuron)));
            [d_z_time,n_time_values] = paired_dz_time( ...
                play_curve(retained,:),nonplay_curve(retained,:));
            cohens.loao_dz_time(area_number,type_number, ...
                excluded_animal,:) = d_z_time;
            cohens.loao_dz_time_n(area_number,type_number, ...
                excluded_animal,:) = n_time_values;
        end
    end
end

cohens_table = build_cohens_detail_table( ...
    cohens,selected_area_names,animal_ids);
writetable(cohens_table,fullfile(output_folder, ...
    'play_nonplay_cohens_d_by_cell_type.csv'));
cohens_summary_table = build_cohens_summary_table( ...
    cohens,selected_area_names);
writetable(cohens_summary_table,fullfile(output_folder, ...
    'play_nonplay_cohens_d_LOAO_summary.csv'));
disp(cohens_summary_table)

%% Figure 4: time-resolved paired Cohen's d_z
cohens_time_limits = shared_area_limits( ...
    cohens.pooled_dz_time,settings.shared_y_padding_fraction, ...
    cohens.loao_dz_time);
cohens_colors = [0.10 0.35 0.80;0.90 0.35 0.05;0.15 0.55 0.35];
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(n_areas,n_cohens_types,'TileSpacing','compact', ...
    'Padding','compact');
for area_number = 1:n_areas
    for type_number = 1:n_cohens_types
        nexttile
        hold on
        for excluded_animal = 1:n_animals
            curve = reshape(cohens.loao_dz_time( ...
                area_number,type_number,excluded_animal,:),1,n_time);
            plot(response_time,curve,'-','Color',[0.75 0.75 0.75], ...
                'LineWidth',0.8);
        end
        pooled_curve = reshape(cohens.pooled_dz_time( ...
            area_number,type_number,:),1,n_time);
        plot(response_time,pooled_curve,'-', ...
            'Color',cohens_colors(type_number,:),'LineWidth',2.2);
        xline(0,'k:');
        xline(5,'k:');
        yline(0,'k:');
        xlim([response_time(1),response_time(end)])
        ylim(cohens_time_limits(area_number,:))
        if area_number == 1
            title(cohens.type_names(type_number))
        end
        if type_number == 1
            ylabel({selected_area_names(area_number), ...
                'Paired Cohen''s d_z','play - non-play'})
        end
        if area_number == n_areas
            xlabel('Warped time (s)')
        end
    end
end
sgtitle(['Complementary paired Cohen''s d_z. Gray: pooled neurons ' ...
    'after excluding one animal; color: original pooled estimate'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_and_LOAO_play_minus_nonplay_cohens_dz_time_courses',settings);

%% Figure 5: scalar 0-5 s paired Cohen's d_z
cohens_scalar_values = [cohens.pooled_dz(:);cohens.loao_dz(:)];
cohens_scalar_values = cohens_scalar_values(isfinite(cohens_scalar_values));
if isempty(cohens_scalar_values)
    cohens_scalar_limits = [-1 1];
else
    cohens_scalar_limits = padded_limits(cohens_scalar_values, ...
        settings.shared_y_padding_fraction);
end
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 0.62]);
tiledlayout(1,n_areas,'TileSpacing','compact','Padding','compact');
for area_number = 1:n_areas
    nexttile
    hold on
    for excluded_animal = 1:n_animals
        values = reshape(cohens.loao_dz(area_number,:,excluded_animal), ...
            1,n_cohens_types);
        plot(1:n_cohens_types,values,'-','Color',[0.78 0.78 0.78], ...
            'LineWidth',0.7);
        scatter(1:n_cohens_types,values,32,[0.65 0.65 0.65],'filled', ...
            'MarkerEdgeColor','k','LineWidth',0.4);
    end
    pooled_values = cohens.pooled_dz(area_number,:);
    plot(1:n_cohens_types,pooled_values,'kd','MarkerFaceColor','w', ...
        'MarkerSize',9,'LineWidth',1.8);
    yline(0,'k:');
    xlim([0.55,n_cohens_types+0.45])
    ylim(cohens_scalar_limits)
    xticks(1:n_cohens_types)
    tick_labels = strings(1,n_cohens_types);
    for type_number = 1:n_cohens_types
        tick_labels(type_number) = sprintf('%s\nN=%d', ...
            char(cohens.type_names(type_number)), ...
            cohens.pooled_n(area_number,type_number));
    end
    xticklabels(tick_labels)
    title(selected_area_names(area_number))
    if area_number == 1
        ylabel({'Paired Cohen''s d_z','play - non-play, 0-5 s'})
    end
end
sgtitle(['Diamonds: original pooled paired Cohen''s d_z; gray: LOAO ' ...
    'sensitivity estimates; normalized-response figures are unchanged'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_and_LOAO_play_minus_nonplay_cohens_dz_scalar',settings);

%% Mean effect during the behavior window
mean_effect_table = build_mean_effect_detail_table( ...
    mean_effect,selected_area_names,condition_names,animal_ids);
writetable(mean_effect_table,fullfile(output_folder, ...
    'mean_effect_during_behavior_LOAO.csv'));
mean_effect_report_table = build_mean_effect_report_table( ...
    mean_effect,pooled_condition_scalar,selected_area_names, ...
    condition_names);
writetable(mean_effect_report_table,fullfile(output_folder, ...
    'mean_effect_during_behavior_for_reporting.csv'));
disp(mean_effect_report_table)

mean_effect_values = [mean_effect.pooled_effect(:); ...
    mean_effect.loao_effect(:)];
mean_effect_values = mean_effect_values(isfinite(mean_effect_values));
if isempty(mean_effect_values)
    mean_effect_limits = [-1 1];
else
    mean_effect_limits = padded_limits(mean_effect_values, ...
        settings.shared_y_padding_fraction);
end
condition_colors = [0.85 0.10 0.10;0.20 0.20 0.20];
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 0.62]);
bar_handles = bar(mean_effect.pooled_effect,'grouped');
hold on
for condition_number = 1:n_conditions
    bar_handles(condition_number).FaceColor = ...
        condition_colors(condition_number,:);
    bar_handles(condition_number).EdgeColor = 'none';
end
group_width = 0.8;
bar_offsets = ((1:n_conditions)-(n_conditions+1)/2) ...
    *(group_width/n_conditions);
for condition_number = 1:n_conditions
    for excluded_animal = 1:n_animals
        if n_animals == 1
            jitter = 0;
        else
            jitter = (excluded_animal-(n_animals+1)/2)*0.035;
        end
        scatter((1:n_areas)+bar_offsets(condition_number)+jitter, ...
            reshape(mean_effect.loao_effect( ...
            :,condition_number,excluded_animal),1,n_areas), ...
            28,[0.35 0.35 0.35],'filled','MarkerEdgeColor','w', ...
            'LineWidth',0.4);
    end
end
yline(0,'k:');
xlim([0.45,n_areas+0.55])
ylim(mean_effect_limits)
xticks(1:n_areas)
xticklabels(selected_area_names)
ylabel({'Mean trough - mean peak','normalized activity, 0-5 s (z units)'})
legend(bar_handles,cellstr(condition_names),'Location','best')
title(['Bars: pooled mean effect during behavior; points: ' ...
    'leave-one-animal-out'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_mean_effect_during_behavior_bars',settings);

%% Cohen's d between trough-locked and peak-locked neurons
class_contrast_table = build_class_contrast_table( ...
    class_contrast,selected_area_names,condition_names);
writetable(class_contrast_table,fullfile(output_folder, ...
    'trough_peak_cohens_d_by_behavior_type.csv'));
class_contrast_behavior_table = build_class_contrast_behavior_table( ...
    class_contrast,selected_area_names,selected_behavior_names, ...
    n_play_behaviors,animal_ids);
writetable(class_contrast_behavior_table,fullfile(output_folder, ...
    'trough_peak_cohens_d_by_behavior.csv'));
disp(class_contrast_table)

class_contrast_values = [class_contrast.pooled_d(:); ...
    class_contrast.loao_d(:)];
class_contrast_values = class_contrast_values( ...
    isfinite(class_contrast_values));
if isempty(class_contrast_values)
    class_contrast_limits = [-1 1];
else
    class_contrast_limits = padded_limits(class_contrast_values, ...
        settings.shared_y_padding_fraction);
end
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 0.62]);
bar_handles = bar(class_contrast.pooled_d,'grouped');
hold on
for condition_number = 1:n_conditions
    bar_handles(condition_number).FaceColor = ...
        condition_colors(condition_number,:);
    bar_handles(condition_number).EdgeColor = 'none';
end
for condition_number = 1:n_conditions
    for excluded_animal = 1:n_animals
        if n_animals == 1
            jitter = 0;
        else
            jitter = (excluded_animal-(n_animals+1)/2)*0.035;
        end
        scatter((1:n_areas)+bar_offsets(condition_number)+jitter, ...
            reshape(class_contrast.loao_d( ...
            :,condition_number,excluded_animal),1,n_areas), ...
            28,[0.35 0.35 0.35],'filled','MarkerEdgeColor','w', ...
            'LineWidth',0.4);
    end
end
yline(0,'k:');
xlim([0.45,n_areas+0.55])
ylim(class_contrast_limits)
xticks(1:n_areas)
xticklabels(selected_area_names)
ylabel({'Cohen''s d','trough - peak, 0-5 s'})
legend(bar_handles,cellstr(condition_names),'Location','best')
title(['Bars: pooled Cohen''s d between trough and peak neurons; ' ...
    'points: leave-one-animal-out'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_trough_vs_peak_cohens_d_by_behavior_type_bars',settings);

behavior_d_values = class_contrast.behavior_d(isfinite( ...
    class_contrast.behavior_d));
if isempty(behavior_d_values)
    behavior_d_limits = [-1 1];
else
    behavior_d_limits = padded_limits(behavior_d_values, ...
        settings.shared_y_padding_fraction);
end
behavior_colors = repmat(condition_colors(2,:),n_selected_behaviors,1);
behavior_colors(play_positions,:) = repmat( ...
    condition_colors(1,:),n_play_behaviors,1);
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(n_areas,1,'TileSpacing','compact','Padding','compact');
for area_number = 1:n_areas
    nexttile
    behavior_bars = bar(class_contrast.behavior_d(area_number,:));
    behavior_bars.FaceColor = 'flat';
    behavior_bars.CData = behavior_colors;
    behavior_bars.EdgeColor = 'none';
    hold on
    xline(n_play_behaviors+0.5,'k-','LineWidth',1);
    yline(0,'k:');
    ylim(behavior_d_limits)
    xlim([0.5,n_selected_behaviors+0.5])
    xticks(1:n_selected_behaviors)
    xticklabels(selected_behavior_names)
    xtickangle(70)
    ylabel(selected_area_names(area_number))
end
sgtitle(['Cohen''s d between trough-locked and peak-locked neurons ' ...
    'for each behavior; play left of the line, non-play right'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_trough_vs_peak_cohens_d_by_behavior',settings);

class_d_time_limits = shared_area_limits( ...
    class_contrast.pooled_d_time,settings.shared_y_padding_fraction, ...
    class_contrast.loao_d_time);
figure_handle = figure('Visible',settings.figure_visible, ...
    'Color','w','Units','normalized','OuterPosition',[0 0 1 1]);
tiledlayout(n_areas,n_conditions,'TileSpacing','compact', ...
    'Padding','compact');
for area_number = 1:n_areas
    for condition_number = 1:n_conditions
        nexttile
        hold on
        for excluded_animal = 1:n_animals
            curve = reshape(class_contrast.loao_d_time( ...
                area_number,condition_number,excluded_animal,:),1,n_time);
            plot(response_time,curve,'-','Color',[0.75 0.75 0.75], ...
                'LineWidth',0.8);
        end
        pooled_curve = reshape(class_contrast.pooled_d_time( ...
            area_number,condition_number,:),1,n_time);
        plot(response_time,pooled_curve,'-', ...
            'Color',condition_colors(condition_number,:),'LineWidth',2.2);
        xline(0,'k:');
        xline(5,'k:');
        yline(0,'k:');
        xlim([response_time(1),response_time(end)])
        ylim(class_d_time_limits(area_number,:))
        if area_number == 1
            title(condition_names(condition_number))
        end
        if condition_number == 1
            ylabel({selected_area_names(area_number), ...
                'Cohen''s d','trough - peak'})
        end
        if area_number == n_areas
            xlabel('Warped time (s)')
        end
    end
end
sgtitle(['Cohen''s d between trough and peak neurons at each time; ' ...
    'gray: leave-one-animal-out; color: pooled estimate'])
print_figure_both(figure_handle,output_folder, ...
    'pooled_trough_vs_peak_cohens_d_time_courses',settings);

%% Save analysis bundle and documentation
save(fullfile(output_folder, ...
    'pooled_normalized_response_effect_size_results.mat'), ...
    'settings','selected_area_names','effect_type_names', ...
    'animal_ids','session_to_animal','behavior_indices', ...
    'selected_behavior_names','play_behavior_indices', ...
    'nonplay_behavior_indices','response_time','response_index', ...
    'pooled_class_response','pooled_class_count', ...
    'loao_class_response','loao_class_count', ...
    'pooled_behavior_effect','loao_behavior_effect', ...
    'pooled_condition_response','loao_condition_response', ...
    'pooled_condition_effect','loao_condition_effect', ...
    'pooled_condition_behavior_count', ...
    'loao_condition_behavior_count', ...
    'pooled_condition_scalar','loao_condition_scalar', ...
    'pooled_direction_aligned','loao_direction_aligned', ...
    'pooled_reversal_interaction','loao_reversal_interaction', ...
    'behavior_table','condition_table','summary_table', ...
    'interaction_table','cohens','cohens_table', ...
    'cohens_summary_table','mean_effect','mean_effect_table', ...
    'mean_effect_report_table','class_contrast','class_contrast_table', ...
    'class_contrast_behavior_table','-v7.3');

write_analysis_readme(output_folder,settings,selected_area_names, ...
    animal_ids,play_behavior_indices,nonplay_behavior_indices);

%% Local functions
function indices = match_area_names(source_names,requested_names)
indices = nan(numel(requested_names),1);
for ii = 1:numel(requested_names)
    match = find(source_names == requested_names(ii));
    if numel(match) ~= 1
        error('Area %s was not found exactly once.',requested_names(ii));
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
% Sessions of one focal animal share the Batch/recording-animal ID.
session_names = string(session_names(:));
animal_id = strings(size(session_names));
for ii = 1:numel(session_names)
    session_name = strtrim(session_names(ii));
    parts = strsplit(char(session_name));
    if numel(parts) < 3
        error('Session name does not contain a biological-animal ID: %s', ...
            session_name);
    end
    animal_batch = parts{1};
    repeated_animal = parts{3};
    if numel(animal_batch) < 2
        error('Session name does not contain a batch ID: %s',session_name);
    elseif strcmp(repeated_animal,'Single2')
        animal_id(ii) = string( ...
            ['Batch',animal_batch(2),repeated_animal]);
    elseif numel(animal_batch) >= 4
        animal_id(ii) = string( ...
            ['Batch',animal_batch(2),repeated_animal,animal_batch(4)]);
    else
        error('Session name does not identify the focal animal: %s', ...
            session_name);
    end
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

function curve = class_median(responses,n_time)
if isempty(responses)
    curve = nan(1,n_time);
else
    curve = median(responses,1,'omitmissing');
end
end

function table_out = build_behavior_table( ...
        pooled_response,loao_response,pooled_count,loao_count, ...
        response_index,area_names,behavior_names,n_play,animal_ids)
out_area = strings(0,1);
out_condition = strings(0,1);
out_behavior = strings(0,1);
out_estimator = strings(0,1);
out_excluded = strings(0,1);
out_n_peak = zeros(0,1);
out_n_trough = zeros(0,1);
out_peak = zeros(0,1);
out_trough = zeros(0,1);
out_effect = zeros(0,1);

for aa = 1:numel(area_names)
    for bb = 1:numel(behavior_names)
        if bb <= n_play
            condition = "Play";
        else
            condition = "Non-play";
        end
        for estimate_number = 0:numel(animal_ids)
            if estimate_number == 0
                estimator = "Original pooled";
                excluded = "";
                n_peak = pooled_count(aa,1,bb);
                n_trough = pooled_count(aa,2,bb);
                peak_curve = reshape(pooled_response(aa,1,bb,:),1,[]);
                trough_curve = reshape(pooled_response(aa,2,bb,:),1,[]);
            else
                estimator = "Pooled LOAO";
                excluded = animal_ids(estimate_number);
                n_peak = loao_count(aa,1,bb,estimate_number);
                n_trough = loao_count(aa,2,bb,estimate_number);
                peak_curve = reshape(loao_response( ...
                    aa,1,bb,estimate_number,:),1,[]);
                trough_curve = reshape(loao_response( ...
                    aa,2,bb,estimate_number,:),1,[]);
            end
            peak_value = mean(peak_curve(response_index),'omitmissing');
            trough_value = mean( ...
                trough_curve(response_index),'omitmissing');

            out_area(end+1,1) = area_names(aa); %#ok<AGROW>
            out_condition(end+1,1) = condition; %#ok<AGROW>
            out_behavior(end+1,1) = behavior_names(bb); %#ok<AGROW>
            out_estimator(end+1,1) = estimator; %#ok<AGROW>
            out_excluded(end+1,1) = excluded; %#ok<AGROW>
            out_n_peak(end+1,1) = n_peak; %#ok<AGROW>
            out_n_trough(end+1,1) = n_trough; %#ok<AGROW>
            out_peak(end+1,1) = peak_value; %#ok<AGROW>
            out_trough(end+1,1) = trough_value; %#ok<AGROW>
            out_effect(end+1,1) = trough_value-peak_value; %#ok<AGROW>
        end
    end
end

table_out = table(out_area,out_condition,out_behavior,out_estimator, ...
    out_excluded,out_n_peak,out_n_trough,out_peak,out_trough,out_effect, ...
    'VariableNames',{'Area','Condition','Behavior','Estimator', ...
    'ExcludedAnimal','NPeakNeuronsWithFinite0to5s', ...
    'NTroughNeuronsWithFinite0to5s', ...
    'PeakMedianNormalizedResponse0to5s', ...
    'TroughMedianNormalizedResponse0to5s', ...
    'TroughMinusPeakNormalizedResponse0to5s'});
end

function table_out = build_condition_table( ...
        pooled_response,loao_response,pooled_effect,loao_effect, ...
        response_index,pooled_behavior_count,loao_behavior_count, ...
        area_names,condition_names,animal_ids)
out_area = strings(0,1);
out_condition = strings(0,1);
out_estimator = strings(0,1);
out_excluded = strings(0,1);
out_n_behaviors = zeros(0,1);
out_peak = zeros(0,1);
out_trough = zeros(0,1);
out_effect = zeros(0,1);
out_direction_aligned = zeros(0,1);

for aa = 1:numel(area_names)
    for cc = 1:numel(condition_names)
        for estimate_number = 0:numel(animal_ids)
            if estimate_number == 0
                estimator = "Original pooled";
                excluded = "";
                peak_curve = reshape(pooled_response(aa,1,cc,:),1,[]);
                trough_curve = reshape(pooled_response(aa,2,cc,:),1,[]);
                effect_curve = reshape(pooled_effect(aa,cc,:),1,[]);
                n_behaviors = pooled_behavior_count(aa,cc);
            else
                estimator = "Pooled LOAO";
                excluded = animal_ids(estimate_number);
                peak_curve = reshape(loao_response( ...
                    aa,1,cc,estimate_number,:),1,[]);
                trough_curve = reshape(loao_response( ...
                    aa,2,cc,estimate_number,:),1,[]);
                effect_curve = reshape(loao_effect( ...
                    aa,cc,estimate_number,:),1,[]);
                n_behaviors = loao_behavior_count( ...
                    aa,cc,estimate_number);
            end
            effect_value = mean( ...
                effect_curve(response_index),'omitmissing');
            direction = 1;
            if cc == 2
                direction = -1;
            end

            out_area(end+1,1) = area_names(aa); %#ok<AGROW>
            out_condition(end+1,1) = condition_names(cc); %#ok<AGROW>
            out_estimator(end+1,1) = estimator; %#ok<AGROW>
            out_excluded(end+1,1) = excluded; %#ok<AGROW>
            out_n_behaviors(end+1,1) = n_behaviors; %#ok<AGROW>
            out_peak(end+1,1) = mean( ...
                peak_curve(response_index),'omitmissing'); %#ok<AGROW>
            out_trough(end+1,1) = mean( ...
                trough_curve(response_index),'omitmissing'); %#ok<AGROW>
            out_effect(end+1,1) = effect_value; %#ok<AGROW>
            out_direction_aligned(end+1,1) = ...
                direction*effect_value; %#ok<AGROW>
        end
    end
end

table_out = table(out_area,out_condition,out_estimator,out_excluded, ...
    out_n_behaviors,out_peak,out_trough,out_effect, ...
    out_direction_aligned, ...
    'VariableNames',{'Area','Condition','Estimator','ExcludedAnimal', ...
    'NAvailableBehaviorLabels', ...
    'PeakMedianNormalizedResponse0to5s', ...
    'TroughMedianNormalizedResponse0to5s', ...
    'TroughMinusPeakNormalizedResponse0to5s', ...
    'DirectionAlignedEffect0to5s'});
end

function table_out = build_summary_table( ...
        pooled_effect,loao_effect,pooled_aligned,loao_aligned, ...
        pooled_behavior_count,loao_behavior_count, ...
        area_names,condition_names)
out_area = strings(0,1);
out_condition = strings(0,1);
out_pooled = zeros(0,1);
out_loao_min = zeros(0,1);
out_loao_max = zeros(0,1);
out_max_deviation = zeros(0,1);
out_same_sign = false(0,1);
out_aligned = zeros(0,1);
out_aligned_min = zeros(0,1);
out_aligned_max = zeros(0,1);
out_n_finite = zeros(0,1);
out_pooled_n_behaviors = zeros(0,1);
out_loao_min_n_behaviors = zeros(0,1);
out_loao_max_n_behaviors = zeros(0,1);

for aa = 1:numel(area_names)
    for cc = 1:numel(condition_names)
        pooled_value = pooled_effect(aa,cc);
        values = reshape(loao_effect(aa,cc,:),[],1);
        aligned_values = reshape(loao_aligned(aa,cc,:),[],1);
        behavior_counts = reshape( ...
            loao_behavior_count(aa,cc,:),[],1);
        valid = isfinite(values);
        values = values(valid);
        aligned_values = aligned_values(valid);
        behavior_counts = behavior_counts(valid);

        out_area(end+1,1) = area_names(aa); %#ok<AGROW>
        out_condition(end+1,1) = condition_names(cc); %#ok<AGROW>
        out_pooled(end+1,1) = pooled_value; %#ok<AGROW>
        out_n_finite(end+1,1) = numel(values); %#ok<AGROW>
        out_aligned(end+1,1) = pooled_aligned(aa,cc); %#ok<AGROW>
        out_pooled_n_behaviors(end+1,1) = ...
            pooled_behavior_count(aa,cc); %#ok<AGROW>
        if isempty(values)
            out_loao_min(end+1,1) = NaN; %#ok<AGROW>
            out_loao_max(end+1,1) = NaN; %#ok<AGROW>
            out_max_deviation(end+1,1) = NaN; %#ok<AGROW>
            out_same_sign(end+1,1) = false; %#ok<AGROW>
            out_aligned_min(end+1,1) = NaN; %#ok<AGROW>
            out_aligned_max(end+1,1) = NaN; %#ok<AGROW>
            out_loao_min_n_behaviors(end+1,1) = NaN; %#ok<AGROW>
            out_loao_max_n_behaviors(end+1,1) = NaN; %#ok<AGROW>
        else
            out_loao_min(end+1,1) = min(values); %#ok<AGROW>
            out_loao_max(end+1,1) = max(values); %#ok<AGROW>
            out_max_deviation(end+1,1) = max( ...
                abs(values-pooled_value)); %#ok<AGROW>
            out_same_sign(end+1,1) = all( ...
                sign(values) == sign(pooled_value)); %#ok<AGROW>
            out_aligned_min(end+1,1) = min(aligned_values); %#ok<AGROW>
            out_aligned_max(end+1,1) = max(aligned_values); %#ok<AGROW>
            out_loao_min_n_behaviors(end+1,1) = ...
                min(behavior_counts); %#ok<AGROW>
            out_loao_max_n_behaviors(end+1,1) = ...
                max(behavior_counts); %#ok<AGROW>
        end
    end
end

table_out = table(out_area,out_condition,out_pooled,out_loao_min, ...
    out_loao_max,out_max_deviation,out_same_sign,out_aligned, ...
    out_aligned_min,out_aligned_max,out_n_finite, ...
    out_pooled_n_behaviors,out_loao_min_n_behaviors, ...
    out_loao_max_n_behaviors, ...
    'VariableNames',{'Area','Condition', ...
    'OriginalPooledTroughMinusPeak0to5s', ...
    'PooledLOAOMin','PooledLOAOMax', ...
    'MaximumAbsoluteLOAODeviationFromPooled', ...
    'AllLOAOEstimatesRetainPooledSign', ...
    'OriginalPooledDirectionAlignedEffect0to5s', ...
    'DirectionAlignedLOAOMin','DirectionAlignedLOAOMax', ...
    'NFiniteLOAOEstimates','OriginalPooledNAvailableBehaviors', ...
    'MinimumLOAONAvailableBehaviors', ...
    'MaximumLOAONAvailableBehaviors'});
end

function table_out = build_interaction_table( ...
        pooled_interaction,loao_interaction,area_names,animal_ids)
out_area = strings(0,1);
out_estimator = strings(0,1);
out_excluded = strings(0,1);
out_interaction = zeros(0,1);
for aa = 1:numel(area_names)
    for estimate_number = 0:numel(animal_ids)
        out_area(end+1,1) = area_names(aa); %#ok<AGROW>
        if estimate_number == 0
            out_estimator(end+1,1) = "Original pooled"; %#ok<AGROW>
            out_excluded(end+1,1) = ""; %#ok<AGROW>
            out_interaction(end+1,1) = pooled_interaction(aa); %#ok<AGROW>
        else
            out_estimator(end+1,1) = "Pooled LOAO"; %#ok<AGROW>
            out_excluded(end+1,1) = animal_ids(estimate_number); %#ok<AGROW>
            out_interaction(end+1,1) = ...
                loao_interaction(aa,estimate_number); %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_estimator,out_excluded,out_interaction, ...
    'VariableNames',{'Area','Estimator','ExcludedAnimal', ...
    'PlayMinusNonPlayTroughMinusPeakInteraction0to5s'});
end

function limits = shared_area_limits(primary,padding_fraction,varargin)
n_areas = size(primary,1);
limits = nan(n_areas,2);
for aa = 1:n_areas
    values = reshape(primary(aa,:,:,:,:),[],1);
    for extra_number = 1:numel(varargin)
        extra = varargin{extra_number};
        values = [values;reshape(extra(aa,:,:,:,:),[],1)]; %#ok<AGROW>
    end
    values = values(isfinite(values));
    if isempty(values)
        limits(aa,:) = [-1 1];
    else
        limits(aa,:) = padded_limits(values,padding_fraction);
    end
end
end

function limits = padded_limits(values,padding_fraction)
lower_limit = min([values(:);0]);
upper_limit = max([values(:);0]);
value_range = upper_limit-lower_limit;
if value_range <= eps
    value_range = max(1,abs(upper_limit));
end
padding = padding_fraction*value_range;
limits = [lower_limit-padding,upper_limit+padding];
end

function print_figure_both(figure_handle,output_folder,stem,settings)
drawnow
print(figure_handle,fullfile(output_folder,[stem,'.jpg']), ...
    '-djpeg',['-r',num2str(settings.jpeg_resolution)]);
print(figure_handle,fullfile(output_folder,[stem,'.svg']), ...
    '-dsvg','-vector');
end

function cohens = empty_cohens_result(n_areas,n_animals,n_time)
cohens = struct;
cohens.type_names = ["Peak-locked";"Trough-locked";"Unlocked"];
cohens.type_codes = [1 2 3];
n_types = numel(cohens.type_codes);
cohens.pooled_dz = nan(n_areas,n_types);
cohens.loao_dz = nan(n_areas,n_types,n_animals);
cohens.pooled_dav = nan(n_areas,n_types);
cohens.loao_dav = nan(n_areas,n_types,n_animals);
cohens.pooled_gz = nan(n_areas,n_types);
cohens.loao_gz = nan(n_areas,n_types,n_animals);
cohens.pooled_n = zeros(n_areas,n_types);
cohens.loao_n = zeros(n_areas,n_types,n_animals);
cohens.pooled_mean_play = nan(n_areas,n_types);
cohens.loao_mean_play = nan(n_areas,n_types,n_animals);
cohens.pooled_mean_nonplay = nan(n_areas,n_types);
cohens.loao_mean_nonplay = nan(n_areas,n_types,n_animals);
cohens.pooled_mean_difference = nan(n_areas,n_types);
cohens.loao_mean_difference = nan(n_areas,n_types,n_animals);
cohens.pooled_sd_play = nan(n_areas,n_types);
cohens.loao_sd_play = nan(n_areas,n_types,n_animals);
cohens.pooled_sd_nonplay = nan(n_areas,n_types);
cohens.loao_sd_nonplay = nan(n_areas,n_types,n_animals);
cohens.pooled_sd_difference = nan(n_areas,n_types);
cohens.loao_sd_difference = nan(n_areas,n_types,n_animals);
cohens.pooled_correlation = nan(n_areas,n_types);
cohens.loao_correlation = nan(n_areas,n_types,n_animals);
cohens.pooled_mean_n_play_behaviors = nan(n_areas,n_types);
cohens.loao_mean_n_play_behaviors = nan(n_areas,n_types,n_animals);
cohens.pooled_mean_n_nonplay_behaviors = nan(n_areas,n_types);
cohens.loao_mean_n_nonplay_behaviors = nan(n_areas,n_types,n_animals);
cohens.pooled_dz_time = nan(n_areas,n_types,n_time);
cohens.loao_dz_time = nan(n_areas,n_types,n_animals,n_time);
cohens.pooled_dz_time_n = zeros(n_areas,n_types,n_time);
cohens.loao_dz_time_n = zeros(n_areas,n_types,n_animals,n_time);
end

function cohens = assign_cohens_estimate(cohens,level,area_number, ...
        type_number,animal_number,stats,mean_n_play,mean_n_nonplay)
if strcmp(level,'pooled')
    cohens.pooled_dz(area_number,type_number) = stats.d_z;
    cohens.pooled_dav(area_number,type_number) = stats.d_av;
    cohens.pooled_gz(area_number,type_number) = stats.g_z;
    cohens.pooled_n(area_number,type_number) = stats.n;
    cohens.pooled_mean_play(area_number,type_number) = stats.mean_play;
    cohens.pooled_mean_nonplay(area_number,type_number) = ...
        stats.mean_nonplay;
    cohens.pooled_mean_difference(area_number,type_number) = ...
        stats.mean_difference;
    cohens.pooled_sd_play(area_number,type_number) = stats.sd_play;
    cohens.pooled_sd_nonplay(area_number,type_number) = ...
        stats.sd_nonplay;
    cohens.pooled_sd_difference(area_number,type_number) = ...
        stats.sd_difference;
    cohens.pooled_correlation(area_number,type_number) = ...
        stats.correlation;
    cohens.pooled_mean_n_play_behaviors(area_number,type_number) = ...
        mean_n_play;
    cohens.pooled_mean_n_nonplay_behaviors(area_number,type_number) = ...
        mean_n_nonplay;
else
    cohens.loao_dz(area_number,type_number,animal_number) = stats.d_z;
    cohens.loao_dav(area_number,type_number,animal_number) = stats.d_av;
    cohens.loao_gz(area_number,type_number,animal_number) = stats.g_z;
    cohens.loao_n(area_number,type_number,animal_number) = stats.n;
    cohens.loao_mean_play(area_number,type_number,animal_number) = ...
        stats.mean_play;
    cohens.loao_mean_nonplay(area_number,type_number,animal_number) = ...
        stats.mean_nonplay;
    cohens.loao_mean_difference(area_number,type_number,animal_number) = ...
        stats.mean_difference;
    cohens.loao_sd_play(area_number,type_number,animal_number) = ...
        stats.sd_play;
    cohens.loao_sd_nonplay(area_number,type_number,animal_number) = ...
        stats.sd_nonplay;
    cohens.loao_sd_difference(area_number,type_number,animal_number) = ...
        stats.sd_difference;
    cohens.loao_correlation(area_number,type_number,animal_number) = ...
        stats.correlation;
    cohens.loao_mean_n_play_behaviors( ...
        area_number,type_number,animal_number) = mean_n_play;
    cohens.loao_mean_n_nonplay_behaviors( ...
        area_number,type_number,animal_number) = mean_n_nonplay;
end
end

function stats = paired_contrast_stats(play_values,nonplay_values)
play_values = double(play_values(:));
nonplay_values = double(nonplay_values(:));
if numel(play_values) ~= numel(nonplay_values)
    error('Play and non-play neuron values are not paired.');
end
valid = isfinite(play_values) & isfinite(nonplay_values);
play_values = play_values(valid);
nonplay_values = nonplay_values(valid);
difference = play_values-nonplay_values;
stats = struct;
stats.n = numel(difference);
stats.mean_play = NaN;
stats.mean_nonplay = NaN;
stats.mean_difference = NaN;
stats.sd_play = NaN;
stats.sd_nonplay = NaN;
stats.sd_difference = NaN;
stats.correlation = NaN;
stats.d_z = NaN;
stats.d_av = NaN;
stats.g_z = NaN;
if stats.n == 0
    return
end
stats.mean_play = mean(play_values);
stats.mean_nonplay = mean(nonplay_values);
stats.mean_difference = mean(difference);
if stats.n < 2
    return
end
stats.sd_play = std(play_values,0);
stats.sd_nonplay = std(nonplay_values,0);
stats.sd_difference = std(difference,0);
if stats.sd_difference > 0
    stats.d_z = stats.mean_difference/stats.sd_difference;
    small_sample_correction = 1-3/(4*(stats.n-1)-1);
    stats.g_z = small_sample_correction*stats.d_z;
end
average_sd = (stats.sd_play+stats.sd_nonplay)/2;
if average_sd > 0
    stats.d_av = stats.mean_difference/average_sd;
end
if stats.sd_play > 0 && stats.sd_nonplay > 0
    play_centered = play_values-stats.mean_play;
    nonplay_centered = nonplay_values-stats.mean_nonplay;
    stats.correlation = sum(play_centered.*nonplay_centered)/ ...
        sqrt(sum(play_centered.^2)*sum(nonplay_centered.^2));
end
end

function [d_z,n_values] = paired_dz_time(play_matrix,nonplay_matrix)
n_time = size(play_matrix,2);
if isempty(play_matrix)
    d_z = nan(1,n_time);
    n_values = zeros(1,n_time);
    return
end
difference = play_matrix-nonplay_matrix;
difference(~(isfinite(play_matrix) & isfinite(nonplay_matrix))) = NaN;
n_values = sum(isfinite(difference),1);
mean_difference = mean(difference,1,'omitmissing');
sd_difference = std(difference,0,1,'omitmissing');
d_z = mean_difference./sd_difference;
d_z(n_values < 2 | ~(sd_difference > 0)) = NaN;
end

function value = mean_or_nan(values)
values = values(isfinite(values));
if isempty(values)
    value = NaN;
else
    value = mean(values);
end
end

function table_out = build_cohens_detail_table(cohens,area_names,animal_ids)
out_area = strings(0,1);
out_type = strings(0,1);
out_estimator = strings(0,1);
out_excluded = strings(0,1);
out_n = zeros(0,1);
out_n_play = zeros(0,1);
out_n_nonplay = zeros(0,1);
out_mean_play = zeros(0,1);
out_mean_nonplay = zeros(0,1);
out_mean_difference = zeros(0,1);
out_sd_play = zeros(0,1);
out_sd_nonplay = zeros(0,1);
out_sd_difference = zeros(0,1);
out_correlation = zeros(0,1);
out_dz = zeros(0,1);
out_dav = zeros(0,1);
out_gz = zeros(0,1);
for aa = 1:numel(area_names)
    for tt = 1:numel(cohens.type_names)
        for estimate_number = 0:numel(animal_ids)
            if estimate_number == 0
                estimator = "Original pooled";
                excluded = "";
                n_values = cohens.pooled_n(aa,tt);
                n_play = cohens.pooled_mean_n_play_behaviors(aa,tt);
                n_nonplay = cohens.pooled_mean_n_nonplay_behaviors(aa,tt);
                mean_play = cohens.pooled_mean_play(aa,tt);
                mean_nonplay = cohens.pooled_mean_nonplay(aa,tt);
                mean_difference = cohens.pooled_mean_difference(aa,tt);
                sd_play = cohens.pooled_sd_play(aa,tt);
                sd_nonplay = cohens.pooled_sd_nonplay(aa,tt);
                sd_difference = cohens.pooled_sd_difference(aa,tt);
                correlation = cohens.pooled_correlation(aa,tt);
                d_z = cohens.pooled_dz(aa,tt);
                d_av = cohens.pooled_dav(aa,tt);
                g_z = cohens.pooled_gz(aa,tt);
            else
                estimator = "Pooled LOAO";
                excluded = animal_ids(estimate_number);
                n_values = cohens.loao_n(aa,tt,estimate_number);
                n_play = cohens.loao_mean_n_play_behaviors( ...
                    aa,tt,estimate_number);
                n_nonplay = cohens.loao_mean_n_nonplay_behaviors( ...
                    aa,tt,estimate_number);
                mean_play = cohens.loao_mean_play(aa,tt,estimate_number);
                mean_nonplay = cohens.loao_mean_nonplay( ...
                    aa,tt,estimate_number);
                mean_difference = cohens.loao_mean_difference( ...
                    aa,tt,estimate_number);
                sd_play = cohens.loao_sd_play(aa,tt,estimate_number);
                sd_nonplay = cohens.loao_sd_nonplay( ...
                    aa,tt,estimate_number);
                sd_difference = cohens.loao_sd_difference( ...
                    aa,tt,estimate_number);
                correlation = cohens.loao_correlation( ...
                    aa,tt,estimate_number);
                d_z = cohens.loao_dz(aa,tt,estimate_number);
                d_av = cohens.loao_dav(aa,tt,estimate_number);
                g_z = cohens.loao_gz(aa,tt,estimate_number);
            end
            out_area(end+1,1) = area_names(aa); %#ok<AGROW>
            out_type(end+1,1) = cohens.type_names(tt); %#ok<AGROW>
            out_estimator(end+1,1) = estimator; %#ok<AGROW>
            out_excluded(end+1,1) = excluded; %#ok<AGROW>
            out_n(end+1,1) = n_values; %#ok<AGROW>
            out_n_play(end+1,1) = n_play; %#ok<AGROW>
            out_n_nonplay(end+1,1) = n_nonplay; %#ok<AGROW>
            out_mean_play(end+1,1) = mean_play; %#ok<AGROW>
            out_mean_nonplay(end+1,1) = mean_nonplay; %#ok<AGROW>
            out_mean_difference(end+1,1) = mean_difference; %#ok<AGROW>
            out_sd_play(end+1,1) = sd_play; %#ok<AGROW>
            out_sd_nonplay(end+1,1) = sd_nonplay; %#ok<AGROW>
            out_sd_difference(end+1,1) = sd_difference; %#ok<AGROW>
            out_correlation(end+1,1) = correlation; %#ok<AGROW>
            out_dz(end+1,1) = d_z; %#ok<AGROW>
            out_dav(end+1,1) = d_av; %#ok<AGROW>
            out_gz(end+1,1) = g_z; %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_type,out_estimator,out_excluded,out_n, ...
    out_n_play,out_n_nonplay,out_mean_play,out_mean_nonplay, ...
    out_mean_difference,out_sd_play,out_sd_nonplay,out_sd_difference, ...
    out_correlation,out_dz,out_dav,out_gz,'VariableNames', ...
    {'Area','CellType','Estimator','ExcludedAnimal','NPairedNeurons', ...
    'MeanNAvailablePlayBehaviors','MeanNAvailableNonPlayBehaviors', ...
    'MeanPlayNormalizedResponse0to5s', ...
    'MeanNonPlayNormalizedResponse0to5s', ...
    'MeanPlayMinusNonPlay0to5s','SDPlay','SDNonPlay','SDDifference', ...
    'PlayNonPlayCorrelation','CohensDz','CohensDav','HedgesGz'});
end

function table_out = build_cohens_summary_table(cohens,area_names)
out_area = strings(0,1);
out_type = strings(0,1);
out_dz = zeros(0,1);
out_dz_min = zeros(0,1);
out_dz_max = zeros(0,1);
out_deviation = zeros(0,1);
out_same_sign = false(0,1);
out_n = zeros(0,1);
out_dav = zeros(0,1);
out_dav_min = zeros(0,1);
out_dav_max = zeros(0,1);
out_gz = zeros(0,1);
out_n_loao = zeros(0,1);
for aa = 1:numel(area_names)
    for tt = 1:numel(cohens.type_names)
        pooled_value = cohens.pooled_dz(aa,tt);
        values = reshape(cohens.loao_dz(aa,tt,:),[],1);
        dav_values = reshape(cohens.loao_dav(aa,tt,:),[],1);
        valid = isfinite(values);
        values = values(valid);
        dav_values = dav_values(valid);
        out_area(end+1,1) = area_names(aa); %#ok<AGROW>
        out_type(end+1,1) = cohens.type_names(tt); %#ok<AGROW>
        out_dz(end+1,1) = pooled_value; %#ok<AGROW>
        out_n(end+1,1) = cohens.pooled_n(aa,tt); %#ok<AGROW>
        out_dav(end+1,1) = cohens.pooled_dav(aa,tt); %#ok<AGROW>
        out_gz(end+1,1) = cohens.pooled_gz(aa,tt); %#ok<AGROW>
        out_n_loao(end+1,1) = numel(values); %#ok<AGROW>
        if isempty(values)
            out_dz_min(end+1,1) = NaN; %#ok<AGROW>
            out_dz_max(end+1,1) = NaN; %#ok<AGROW>
            out_deviation(end+1,1) = NaN; %#ok<AGROW>
            out_same_sign(end+1,1) = false; %#ok<AGROW>
        else
            out_dz_min(end+1,1) = min(values); %#ok<AGROW>
            out_dz_max(end+1,1) = max(values); %#ok<AGROW>
            out_deviation(end+1,1) = max(abs(values-pooled_value)); %#ok<AGROW>
            out_same_sign(end+1,1) = all( ...
                sign(values) == sign(pooled_value)); %#ok<AGROW>
        end
        if isempty(dav_values)
            out_dav_min(end+1,1) = NaN; %#ok<AGROW>
            out_dav_max(end+1,1) = NaN; %#ok<AGROW>
        else
            out_dav_min(end+1,1) = min(dav_values,[],'omitmissing'); %#ok<AGROW>
            out_dav_max(end+1,1) = max(dav_values,[],'omitmissing'); %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_type,out_dz,out_dz_min,out_dz_max, ...
    out_deviation,out_same_sign,out_n,out_dav,out_dav_min,out_dav_max, ...
    out_gz,out_n_loao,'VariableNames',{'Area','CellType', ...
    'OriginalPooledCohensDz','PooledLOAOCohensDzMin', ...
    'PooledLOAOCohensDzMax','MaximumAbsoluteLOAODeviationFromPooled', ...
    'AllLOAOEstimatesRetainPooledSign','NPairedNeurons', ...
    'OriginalPooledCohensDav','PooledLOAOCohensDavMin', ...
    'PooledLOAOCohensDavMax','OriginalPooledHedgesGz', ...
    'NFiniteLOAOEstimates'});
end

function result = empty_mean_effect(n_areas,n_animals)
result = struct;
result.class_names = ["Peak-locked";"Trough-locked"];
result.class_codes = [1 2];
n_classes = numel(result.class_codes);
n_conditions = 2;
result.pooled_class = nan(n_areas,n_classes,n_conditions);
result.loao_class = nan(n_areas,n_classes,n_conditions,n_animals);
result.pooled_n = zeros(n_areas,n_classes,n_conditions);
result.loao_n = zeros(n_areas,n_classes,n_conditions,n_animals);
result.pooled_effect = nan(n_areas,n_conditions);
result.loao_effect = nan(n_areas,n_conditions,n_animals);
end

function result = assign_mean_effect_area(result,area_number, ...
        play_scalar,nonplay_scalar,type_index,animal_for_row,animal_ids)
condition_values = {play_scalar(:),nonplay_scalar(:)};
for condition_number = 1:numel(condition_values)
    values = condition_values{condition_number};
    for class_number = 1:numel(result.class_codes)
        included = type_index == result.class_codes(class_number) ...
            & isfinite(values);
        result.pooled_n(area_number,class_number,condition_number) = ...
            sum(included);
        result.pooled_class(area_number,class_number,condition_number) = ...
            mean_or_nan(values(included));
    end
    result.pooled_effect(area_number,condition_number) = ...
        result.pooled_class(area_number,2,condition_number) ...
        - result.pooled_class(area_number,1,condition_number);
    for animal_number = 1:numel(animal_ids)
        retained_animal = animal_for_row ~= animal_ids(animal_number);
        for class_number = 1:numel(result.class_codes)
            included = type_index == result.class_codes(class_number) ...
                & retained_animal & isfinite(values);
            result.loao_n(area_number,class_number, ...
                condition_number,animal_number) = sum(included);
            result.loao_class(area_number,class_number, ...
                condition_number,animal_number) = ...
                mean_or_nan(values(included));
        end
        result.loao_effect(area_number,condition_number,animal_number) = ...
            result.loao_class(area_number,2,condition_number, ...
            animal_number) ...
            - result.loao_class(area_number,1,condition_number, ...
            animal_number);
    end
end
end

function table_out = build_mean_effect_detail_table( ...
        mean_effect,area_names,condition_names,animal_ids)
out_area = strings(0,1);
out_condition = strings(0,1);
out_estimator = strings(0,1);
out_excluded = strings(0,1);
out_peak = zeros(0,1);
out_trough = zeros(0,1);
out_effect = zeros(0,1);
out_n_peak = zeros(0,1);
out_n_trough = zeros(0,1);
for aa = 1:numel(area_names)
    for cc = 1:numel(condition_names)
        for estimate_number = 0:numel(animal_ids)
            if estimate_number == 0
                estimator = "Original pooled";
                excluded = "";
                peak_value = mean_effect.pooled_class(aa,1,cc);
                trough_value = mean_effect.pooled_class(aa,2,cc);
                effect_value = mean_effect.pooled_effect(aa,cc);
                n_peak = mean_effect.pooled_n(aa,1,cc);
                n_trough = mean_effect.pooled_n(aa,2,cc);
            else
                estimator = "Pooled LOAO";
                excluded = animal_ids(estimate_number);
                peak_value = mean_effect.loao_class( ...
                    aa,1,cc,estimate_number);
                trough_value = mean_effect.loao_class( ...
                    aa,2,cc,estimate_number);
                effect_value = mean_effect.loao_effect( ...
                    aa,cc,estimate_number);
                n_peak = mean_effect.loao_n(aa,1,cc,estimate_number);
                n_trough = mean_effect.loao_n(aa,2,cc,estimate_number);
            end
            out_area(end+1,1) = area_names(aa); %#ok<AGROW>
            out_condition(end+1,1) = condition_names(cc); %#ok<AGROW>
            out_estimator(end+1,1) = estimator; %#ok<AGROW>
            out_excluded(end+1,1) = excluded; %#ok<AGROW>
            out_peak(end+1,1) = peak_value; %#ok<AGROW>
            out_trough(end+1,1) = trough_value; %#ok<AGROW>
            out_effect(end+1,1) = effect_value; %#ok<AGROW>
            out_n_peak(end+1,1) = n_peak; %#ok<AGROW>
            out_n_trough(end+1,1) = n_trough; %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_condition,out_estimator,out_excluded, ...
    out_peak,out_trough,out_effect,out_n_peak,out_n_trough, ...
    'VariableNames',{'Area','Condition','Estimator','ExcludedAnimal', ...
    'MeanPeakNormalizedResponse0to5s', ...
    'MeanTroughNormalizedResponse0to5s', ...
    'MeanTroughMinusPeak0to5s','NPeakNeurons','NTroughNeurons'});
end

function table_out = build_mean_effect_report_table( ...
        mean_effect,median_effect,area_names,condition_names)
out_area = strings(0,1);
out_condition = strings(0,1);
out_peak = zeros(0,1);
out_trough = zeros(0,1);
out_effect = zeros(0,1);
out_n_peak = zeros(0,1);
out_n_trough = zeros(0,1);
out_median = zeros(0,1);
out_loao_min = zeros(0,1);
out_loao_max = zeros(0,1);
out_deviation = zeros(0,1);
out_same_sign = false(0,1);
out_aligned = zeros(0,1);
out_n_loao = zeros(0,1);
for aa = 1:numel(area_names)
    for cc = 1:numel(condition_names)
        pooled_value = mean_effect.pooled_effect(aa,cc);
        values = reshape(mean_effect.loao_effect(aa,cc,:),[],1);
        valid = isfinite(values);
        values = values(valid);
        direction = 1;
        if cc == 2
            direction = -1;
        end
        out_area(end+1,1) = area_names(aa); %#ok<AGROW>
        out_condition(end+1,1) = condition_names(cc); %#ok<AGROW>
        out_peak(end+1,1) = mean_effect.pooled_class(aa,1,cc); %#ok<AGROW>
        out_trough(end+1,1) = mean_effect.pooled_class(aa,2,cc); %#ok<AGROW>
        out_effect(end+1,1) = pooled_value; %#ok<AGROW>
        out_n_peak(end+1,1) = mean_effect.pooled_n(aa,1,cc); %#ok<AGROW>
        out_n_trough(end+1,1) = mean_effect.pooled_n(aa,2,cc); %#ok<AGROW>
        out_median(end+1,1) = median_effect(aa,cc); %#ok<AGROW>
        out_aligned(end+1,1) = direction*pooled_value; %#ok<AGROW>
        out_n_loao(end+1,1) = numel(values); %#ok<AGROW>
        if isempty(values)
            out_loao_min(end+1,1) = NaN; %#ok<AGROW>
            out_loao_max(end+1,1) = NaN; %#ok<AGROW>
            out_deviation(end+1,1) = NaN; %#ok<AGROW>
            out_same_sign(end+1,1) = false; %#ok<AGROW>
        else
            out_loao_min(end+1,1) = min(values); %#ok<AGROW>
            out_loao_max(end+1,1) = max(values); %#ok<AGROW>
            out_deviation(end+1,1) = max( ...
                abs(values-pooled_value)); %#ok<AGROW>
            out_same_sign(end+1,1) = all( ...
                sign(values) == sign(pooled_value)); %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_condition,out_peak,out_trough,out_effect, ...
    out_n_peak,out_n_trough,out_median,out_loao_min,out_loao_max, ...
    out_deviation,out_same_sign,out_aligned,out_n_loao,'VariableNames', ...
    {'Area','Condition','PooledMeanPeak0to5s','PooledMeanTrough0to5s', ...
    'PooledMeanTroughMinusPeak0to5s','NPeakNeurons','NTroughNeurons', ...
    'PooledMedianTroughMinusPeak0to5s','LOAOMeanEffectMin', ...
    'LOAOMeanEffectMax','MaximumAbsoluteLOAODeviationFromPooled', ...
    'AllLOAOEstimatesRetainPooledSign', ...
    'DirectionAlignedMeanEffect0to5s','NFiniteLOAOEstimates'});
end

function result = empty_class_contrast( ...
        n_areas,n_animals,n_behaviors,n_time)
result = struct;
n_conditions = 2;
result.pooled_d = nan(n_areas,n_conditions);
result.loao_d = nan(n_areas,n_conditions,n_animals);
result.pooled_g = nan(n_areas,n_conditions);
result.pooled_mean_trough = nan(n_areas,n_conditions);
result.pooled_mean_peak = nan(n_areas,n_conditions);
result.pooled_sd_trough = nan(n_areas,n_conditions);
result.pooled_sd_peak = nan(n_areas,n_conditions);
result.pooled_n_trough = zeros(n_areas,n_conditions);
result.pooled_n_peak = zeros(n_areas,n_conditions);
result.loao_n_trough = zeros(n_areas,n_conditions,n_animals);
result.loao_n_peak = zeros(n_areas,n_conditions,n_animals);
result.behavior_d = nan(n_areas,n_behaviors);
result.behavior_g = nan(n_areas,n_behaviors);
result.behavior_n_trough = zeros(n_areas,n_behaviors);
result.behavior_n_peak = zeros(n_areas,n_behaviors);
result.behavior_loao_d = nan(n_areas,n_behaviors,n_animals);
result.pooled_d_time = nan(n_areas,n_conditions,n_time);
result.loao_d_time = nan(n_areas,n_conditions,n_animals,n_time);
end

function result = assign_class_contrast_area(result,area_number, ...
        play_scalar,nonplay_scalar,behavior_scalar, ...
        play_curve,nonplay_curve,type_index,animal_for_row,animal_ids)
condition_values = {play_scalar(:),nonplay_scalar(:)};
condition_curves = {play_curve,nonplay_curve};
trough = type_index == 2;
peak = type_index == 1;
for condition_number = 1:numel(condition_values)
    values = condition_values{condition_number};
    curve = condition_curves{condition_number};
    stats = independent_cohens_d(values(trough),values(peak));
    result = store_class_contrast(result,area_number, ...
        condition_number,0,stats);
    result.pooled_d_time(area_number,condition_number,:) = ...
        independent_cohens_d_time(curve(trough,:),curve(peak,:));
    for animal_number = 1:numel(animal_ids)
        retained = animal_for_row ~= animal_ids(animal_number);
        stats = independent_cohens_d( ...
            values(trough & retained),values(peak & retained));
        result = store_class_contrast(result,area_number, ...
            condition_number,animal_number,stats);
        result.loao_d_time(area_number,condition_number, ...
            animal_number,:) = independent_cohens_d_time( ...
            curve(trough & retained,:),curve(peak & retained,:));
    end
end
for behavior_number = 1:size(behavior_scalar,2)
    values = behavior_scalar(:,behavior_number);
    stats = independent_cohens_d(values(trough),values(peak));
    result.behavior_d(area_number,behavior_number) = stats.d;
    result.behavior_g(area_number,behavior_number) = stats.g;
    result.behavior_n_trough(area_number,behavior_number) = ...
        stats.n_trough;
    result.behavior_n_peak(area_number,behavior_number) = stats.n_peak;
    for animal_number = 1:numel(animal_ids)
        retained = animal_for_row ~= animal_ids(animal_number);
        stats = independent_cohens_d( ...
            values(trough & retained),values(peak & retained));
        result.behavior_loao_d(area_number,behavior_number, ...
            animal_number) = stats.d;
    end
end
end

function result = store_class_contrast(result,area_number, ...
        condition_number,animal_number,stats)
if animal_number == 0
    result.pooled_d(area_number,condition_number) = stats.d;
    result.pooled_g(area_number,condition_number) = stats.g;
    result.pooled_mean_trough(area_number,condition_number) = ...
        stats.mean_trough;
    result.pooled_mean_peak(area_number,condition_number) = ...
        stats.mean_peak;
    result.pooled_sd_trough(area_number,condition_number) = ...
        stats.sd_trough;
    result.pooled_sd_peak(area_number,condition_number) = stats.sd_peak;
    result.pooled_n_trough(area_number,condition_number) = ...
        stats.n_trough;
    result.pooled_n_peak(area_number,condition_number) = stats.n_peak;
else
    result.loao_d(area_number,condition_number,animal_number) = stats.d;
    result.loao_n_trough(area_number,condition_number,animal_number) = ...
        stats.n_trough;
    result.loao_n_peak(area_number,condition_number,animal_number) = ...
        stats.n_peak;
end
end

function stats = independent_cohens_d(trough_values,peak_values)
trough_values = double(trough_values(isfinite(trough_values)));
peak_values = double(peak_values(isfinite(peak_values)));
stats = struct;
stats.n_trough = numel(trough_values);
stats.n_peak = numel(peak_values);
stats.mean_trough = NaN;
stats.mean_peak = NaN;
stats.sd_trough = NaN;
stats.sd_peak = NaN;
stats.pooled_sd = NaN;
stats.d = NaN;
stats.g = NaN;
if stats.n_trough == 0 || stats.n_peak == 0
    return
end
stats.mean_trough = mean(trough_values);
stats.mean_peak = mean(peak_values);
if stats.n_trough < 2 || stats.n_peak < 2
    return
end
stats.sd_trough = std(trough_values,0);
stats.sd_peak = std(peak_values,0);
degrees_of_freedom = stats.n_trough+stats.n_peak-2;
stats.pooled_sd = sqrt(((stats.n_trough-1)*stats.sd_trough^2 ...
    +(stats.n_peak-1)*stats.sd_peak^2)/degrees_of_freedom);
if stats.pooled_sd > 0
    stats.d = (stats.mean_trough-stats.mean_peak)/stats.pooled_sd;
    stats.g = (1-3/(4*degrees_of_freedom-1))*stats.d;
end
end

function d_time = independent_cohens_d_time(trough_matrix,peak_matrix)
n_time = max(size(trough_matrix,2),size(peak_matrix,2));
if isempty(trough_matrix) || isempty(peak_matrix)
    d_time = nan(1,n_time);
    return
end
trough_matrix = double(trough_matrix);
peak_matrix = double(peak_matrix);
trough_matrix(~isfinite(trough_matrix)) = NaN;
peak_matrix(~isfinite(peak_matrix)) = NaN;
n_trough = sum(isfinite(trough_matrix),1);
n_peak = sum(isfinite(peak_matrix),1);
mean_trough = mean(trough_matrix,1,'omitmissing');
mean_peak = mean(peak_matrix,1,'omitmissing');
sd_trough = std(trough_matrix,0,1,'omitmissing');
sd_peak = std(peak_matrix,0,1,'omitmissing');
degrees_of_freedom = n_trough+n_peak-2;
pooled_sd = sqrt(((n_trough-1).*sd_trough.^2 ...
    +(n_peak-1).*sd_peak.^2)./degrees_of_freedom);
d_time = (mean_trough-mean_peak)./pooled_sd;
invalid = n_trough < 2 | n_peak < 2 | degrees_of_freedom < 1 ...
    | ~(pooled_sd > 0);
d_time(invalid) = NaN;
end

function table_out = build_class_contrast_table( ...
        class_contrast,area_names,condition_names)
out_area = strings(0,1);
out_condition = strings(0,1);
out_d = zeros(0,1);
out_g = zeros(0,1);
out_mean_trough = zeros(0,1);
out_mean_peak = zeros(0,1);
out_sd_trough = zeros(0,1);
out_sd_peak = zeros(0,1);
out_n_trough = zeros(0,1);
out_n_peak = zeros(0,1);
out_loao_min = zeros(0,1);
out_loao_max = zeros(0,1);
out_deviation = zeros(0,1);
out_same_sign = false(0,1);
out_aligned = zeros(0,1);
out_n_loao = zeros(0,1);
for aa = 1:numel(area_names)
    for cc = 1:numel(condition_names)
        pooled_value = class_contrast.pooled_d(aa,cc);
        values = reshape(class_contrast.loao_d(aa,cc,:),[],1);
        valid = isfinite(values);
        values = values(valid);
        direction = 1;
        if cc == 2
            direction = -1;
        end
        out_area(end+1,1) = area_names(aa); %#ok<AGROW>
        out_condition(end+1,1) = condition_names(cc); %#ok<AGROW>
        out_d(end+1,1) = pooled_value; %#ok<AGROW>
        out_g(end+1,1) = class_contrast.pooled_g(aa,cc); %#ok<AGROW>
        out_mean_trough(end+1,1) = ...
            class_contrast.pooled_mean_trough(aa,cc); %#ok<AGROW>
        out_mean_peak(end+1,1) = ...
            class_contrast.pooled_mean_peak(aa,cc); %#ok<AGROW>
        out_sd_trough(end+1,1) = ...
            class_contrast.pooled_sd_trough(aa,cc); %#ok<AGROW>
        out_sd_peak(end+1,1) = ...
            class_contrast.pooled_sd_peak(aa,cc); %#ok<AGROW>
        out_n_trough(end+1,1) = ...
            class_contrast.pooled_n_trough(aa,cc); %#ok<AGROW>
        out_n_peak(end+1,1) = class_contrast.pooled_n_peak(aa,cc); %#ok<AGROW>
        out_aligned(end+1,1) = direction*pooled_value; %#ok<AGROW>
        out_n_loao(end+1,1) = numel(values); %#ok<AGROW>
        if isempty(values)
            out_loao_min(end+1,1) = NaN; %#ok<AGROW>
            out_loao_max(end+1,1) = NaN; %#ok<AGROW>
            out_deviation(end+1,1) = NaN; %#ok<AGROW>
            out_same_sign(end+1,1) = false; %#ok<AGROW>
        else
            out_loao_min(end+1,1) = min(values); %#ok<AGROW>
            out_loao_max(end+1,1) = max(values); %#ok<AGROW>
            out_deviation(end+1,1) = max( ...
                abs(values-pooled_value)); %#ok<AGROW>
            out_same_sign(end+1,1) = all( ...
                sign(values) == sign(pooled_value)); %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_condition,out_d,out_g,out_mean_trough, ...
    out_mean_peak,out_sd_trough,out_sd_peak,out_n_trough,out_n_peak, ...
    out_loao_min,out_loao_max,out_deviation,out_same_sign,out_aligned, ...
    out_n_loao,'VariableNames',{'Area','Condition','CohensDTroughMinusPeak', ...
    'HedgesGTroughMinusPeak','MeanTrough0to5s','MeanPeak0to5s', ...
    'SDTrough','SDPeak','NTroughNeurons','NPeakNeurons', ...
    'LOAOCohensDMin','LOAOCohensDMax', ...
    'MaximumAbsoluteLOAODeviationFromPooled', ...
    'AllLOAOEstimatesRetainPooledSign', ...
    'DirectionAlignedCohensD0to5s','NFiniteLOAOEstimates'});
end

function table_out = build_class_contrast_behavior_table( ...
        class_contrast,area_names,behavior_names,n_play,animal_ids)
out_area = strings(0,1);
out_condition = strings(0,1);
out_behavior = strings(0,1);
out_d = zeros(0,1);
out_g = zeros(0,1);
out_n_trough = zeros(0,1);
out_n_peak = zeros(0,1);
out_loao_min = zeros(0,1);
out_loao_max = zeros(0,1);
out_same_sign = false(0,1);
for aa = 1:numel(area_names)
    for bb = 1:numel(behavior_names)
        if bb <= n_play
            condition = "Play";
        else
            condition = "Non-play";
        end
        pooled_value = class_contrast.behavior_d(aa,bb);
        values = reshape(class_contrast.behavior_loao_d(aa,bb,:),[],1);
        valid = isfinite(values);
        values = values(valid);
        out_area(end+1,1) = area_names(aa); %#ok<AGROW>
        out_condition(end+1,1) = condition; %#ok<AGROW>
        out_behavior(end+1,1) = behavior_names(bb); %#ok<AGROW>
        out_d(end+1,1) = pooled_value; %#ok<AGROW>
        out_g(end+1,1) = class_contrast.behavior_g(aa,bb); %#ok<AGROW>
        out_n_trough(end+1,1) = ...
            class_contrast.behavior_n_trough(aa,bb); %#ok<AGROW>
        out_n_peak(end+1,1) = ...
            class_contrast.behavior_n_peak(aa,bb); %#ok<AGROW>
        if isempty(values)
            out_loao_min(end+1,1) = NaN; %#ok<AGROW>
            out_loao_max(end+1,1) = NaN; %#ok<AGROW>
            out_same_sign(end+1,1) = false; %#ok<AGROW>
        else
            out_loao_min(end+1,1) = min(values); %#ok<AGROW>
            out_loao_max(end+1,1) = max(values); %#ok<AGROW>
            out_same_sign(end+1,1) = all( ...
                sign(values) == sign(pooled_value)); %#ok<AGROW>
        end
    end
end
table_out = table(out_area,out_condition,out_behavior,out_d,out_g, ...
    out_n_trough,out_n_peak,out_loao_min,out_loao_max,out_same_sign, ...
    'VariableNames',{'Area','Condition','Behavior', ...
    'CohensDTroughMinusPeak','HedgesGTroughMinusPeak', ...
    'NTroughNeurons','NPeakNeurons','LOAOCohensDMin','LOAOCohensDMax', ...
    'AllLOAOEstimatesRetainPooledSign'});
% animal_ids documents the exclusions represented by the LOAO range.
if isempty(animal_ids)
    table_out.NAnimals = zeros(height(table_out),1);
else
    table_out.NAnimals = repmat(numel(animal_ids),height(table_out),1);
end
end

function write_analysis_readme(output_folder,settings,area_names, ...
        animal_ids,play_indices,nonplay_indices)
file_name = fullfile(output_folder, ...
    'README_normalized_response_effect_size.txt');
file_id = fopen(file_name,'w');
if file_id < 0
    warning('Could not write %s.',file_name);
    return
end
cleanup = onCleanup(@() fclose(file_id)); %#ok<NASGU>
fprintf(file_id,'POOLED NORMALIZED NEURAL-RESPONSE EFFECT SIZE\n\n');
fprintf(file_id,['The primary effect is the median normalized response ' ...
    'of trough-locked neurons minus the median normalized response of ' ...
    'peak-locked neurons.\n']);
fprintf(file_id,['The source estimator smooths every neuron with five ' ...
    'bins and normally expresses activity relative to that neuron''s ' ...
    'baseline mean and SD. When baseline SD is <= 0.01, it instead uses ' ...
    'the whole-trace mean and SD. Values are therefore labeled normalized ' ...
    'activity (z units), not firing-rate changes in spikes/s.\n']);
fprintf(file_id,['Available behavior labels are weighted equally within ' ...
    'play and non-play; missing labels are omitted and the number included ' ...
    'is reported with each estimate. The scalar effect is the mean effect ' ...
    'from %g to %g s.\n'], ...
    settings.response_window_seconds);
fprintf(file_id,['Positive trough-minus-peak values indicate higher ' ...
    'trough-neuron activity. Negative values indicate lower ' ...
    'trough-neuron activity.\n']);
fprintf(file_id,['Direction-aligned values retain the play sign and reverse ' ...
    'the non-play sign, so positive values support the hypothesis of ' ...
    'stronger trough ' ...
    'activation in play or stronger trough inhibition in non-play.\n\n']);
fprintf(file_id,['For each LOAO estimate, one biological animal''s neurons ' ...
    'are removed before the same pooled class medians are recalculated.\n']);
fprintf(file_id,['LOAO estimates overlap strongly. They are sensitivity ' ...
    'estimates, not independent replicates, confidence limits, or inputs ' ...
    'to an inferential test.\n\n']);
fprintf(file_id,'COMPLEMENTARY PAIRED COHEN''S D\n\n');
fprintf(file_id,['This comparison does not replace the trough-minus-peak ' ...
    'normalized-response figures.\n']);
fprintf(file_id,['Within peak-locked, trough-locked, and unlocked neurons, ' ...
    'every neuron contributes the mean of its available play labels and ' ...
    'the mean of its available non-play labels.\n']);
fprintf(file_id,['The scalar first averages each of those responses from ' ...
    '%g to %g s. Cohen''s d_z divides the mean play-minus-non-play ' ...
    'difference by the sample SD of the paired differences. Cohen''s d_av ' ...
    'divides the same mean by the average of the two condition SDs. ' ...
    'Hedges'' g_z applies the paired small-sample correction to d_z. ' ...
    'Positive values mean higher normalized activity during play.\n'], ...
    settings.response_window_seconds);
fprintf(file_id,['The time-resolved curve applies the same paired d_z ' ...
    'formula independently at each time bin. The scalar is not the mean ' ...
    'of that curve.\n']);
fprintf(file_id,['Each LOAO value removes one animal and recalculates the ' ...
    'pooled paired effect. It remains a sensitivity estimate.\n\n']);
fprintf(file_id,'MEAN EFFECT DURING BEHAVIOR\n\n');
fprintf(file_id,['Each neuron is averaged from %g to %g s after its ' ...
    'available behavior labels have been averaged. The mean effect is the ' ...
    'mean of those trough-locked neurons minus the mean of those ' ...
    'peak-locked neurons. The bar plot shows the pooled value, and ' ...
    'mean_effect_during_behavior_for_reporting.csv collects that value, ' ...
    'the two class means, neuron counts, and the LOAO range for the ' ...
    'text.\n\n'],settings.response_window_seconds);
fprintf(file_id,'COHEN''S D BETWEEN TROUGH AND PEAK NEURONS\n\n');
fprintf(file_id,['For each behavior type, Cohen''s d divides the ' ...
    'trough-minus-peak difference of neuron means by the pooled ' ...
    'within-class SD. Positive values mean higher trough-neuron ' ...
    'activity. The behavior-type bars show play and non-play. The ' ...
    'behavior figure repeats the contrast for every behavior label. ' ...
    'The time course calculates that Cohen''s d independently at each ' ...
    'time bin for play and for non-play. Both summaries use the %g to ' ...
    '%g s window for the bars.\n\n'], ...
    settings.response_window_seconds);
fprintf(file_id,'Analysis areas: %s\n',strjoin(area_names,', '));
fprintf(file_id,'Animals (%d): %s\n',numel(animal_ids), ...
    strjoin(animal_ids,', '));
fprintf(file_id,'Play indices: %s\n',mat2str(play_indices));
fprintf(file_id,'Non-play indices: %s\n',mat2str(nonplay_indices));
fprintf(file_id,'\nFigures are saved as JPG and vector SVG with print.\n');
end
