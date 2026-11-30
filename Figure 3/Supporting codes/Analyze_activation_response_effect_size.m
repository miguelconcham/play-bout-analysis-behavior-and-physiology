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

selected_area_names = ["SupCol", "DLPAG", "LPAG", "VLPAG"];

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
        'pooled neural response effect size SupCol DLPAG LPAG VLPAG');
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
    'interaction_table','-v7.3');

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
fprintf(file_id,'Analysis areas: %s\n',strjoin(area_names,', '));
fprintf(file_id,'Animals (%d): %s\n',numel(animal_ids), ...
    strjoin(animal_ids,', '));
fprintf(file_id,'Play indices: %s\n',mat2str(play_indices));
fprintf(file_id,'Non-play indices: %s\n',mat2str(nonplay_indices));
fprintf(file_id,'\nFigures are saved as JPG and vector SVG with print.\n');
end
