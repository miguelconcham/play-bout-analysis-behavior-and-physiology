
two_animals_data = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\TWO ANIMALS';
saving_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Analysis results\Theta psth';
figure_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Figure codes\Figure Mutual informatin inputs';
animal_list = dir(two_animals_data);
animal_list(1:2) = [];
%%
n_strctut = 1;
cc_delta_structure = [];
animal_names = [];



freq_range_1    = [1 5];
sr              = 2500;
filter_order    = 2000;



Hd_freq = designfilt('bandpassfir', ...
'FilterOrder', filter_order, ...
'CutoffFrequency1', freq_range_1(1), ...
'CutoffFrequency2', freq_range_1(2), ...
'SampleRate', sr, ...
'DesignMethod', 'window', ...
'Window', 'hamming');
bin_size_freq = 0.1;

%%
for fn = 1:numel(animal_list)

    if fn==1
        cc_delta_structure = GENERATE_STRUCUTRE_animal_synch_cross_correlogram([two_animals_data, '\', animal_list(fn).name],Hd_freq);

        n_strctut = n_strctut+numel(cc_delta_structure);
        animal_names = [animal_names;[repmat(animal_list(fn).name,numel(cc_delta_structure),1) num2cell(1:numel(cc_delta_structure))']]
    else
        transt_psth =GENERATE_STRUCUTRE_animal_synch_cross_correlogram([two_animals_data, '\', animal_list(fn).name],Hd_freq);
        ([two_animals_data, '\', animal_list(fn).name] );

        for sub_j=1:numel(transt_psth)

            cc_delta_structure(n_strctut) = transt_psth(sub_j);
            n_strctut = n_strctut+1;
        end
        animal_names = [animal_names;[repmat(animal_list(fn).name,numel(transt_psth),1) num2cell(1:numel(transt_psth))']]


    end


end

% %%
% 
% behavior_structure = [];
% animal_names_behavior = [];
% n_strctut = 1;
% %%
% for fn = 1:numel(animal_list)
% 
%     if fn==1
%         behavior_structure = GENERATE_STRUCUTRE_animal_synch_only_behavior([two_animals_data, '\', animal_list(fn).name]);
% 
%         n_strctut = n_strctut+numel(behavior_structure);
%         animal_names_behavior = [animal_names_behavior;[repmat(animal_list(fn).name,numel(behavior_structure),1) num2cell(1:numel(behavior_structure))']];
%     else
%         transt_psth = GENERATE_STRUCUTRE_animal_synch_only_behavior([two_animals_data, '\', animal_list(fn).name] );
% 
%         for sub_j=1:numel(transt_psth)
% 
%             behavior_structure(n_strctut) = transt_psth(sub_j);
%             n_strctut = n_strctut+1;
%         end
%         animal_names_behavior = [animal_names_behavior;[repmat(animal_list(fn).name,numel(transt_psth),1) num2cell(1:numel(transt_psth))']]
% 
% 
%     end
% 
% 
% end


%%

% disp('saving')
% save([saving_folder,'\behavior_structure_20bins_delta_no_play.mat'],'behavior_structure');
% save([saving_folder,'\animal_names_behavior_mi_structure_20bins_delta_no_play.mat'],'animal_names_behavior');


%% SAve structure
% 
% disp('saving')
save([saving_folder,'\between_animals_cross_corr_structure_20bins_delta_play.mat'],'cc_delta_structure');
save([saving_folder,'\between_animals_cross_corr_mi_structure_20bins_delta_play.mat'],'animal_names');

%% LOAD DATA
figure_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Figure codes\Figure Mutual informatin inputs';

saving_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Analysis results\Theta psth';

disp('loading')
load([saving_folder,'\behavior_structure_20bins_delta.mat'],'behavior_structure');
load([saving_folder,'\between_animals_cross_corr_structure_20bins_delta_play.mat'],'cc_delta_structure');
load([saving_folder,'\animal_names_mi_structure_20bins_delta.mat'],'animal_names');



% 
% load([saving_folder,'\mi_structure_20bins_delta_no_play.mat'],'mi_structure');
% load([saving_folder,'\animal_names_mi_structure_20bins_delta_no_play.mat'],'animal_names');

% 
% load([saving_folder,'\mi_structure_20bins_delta_aggression.mat'],'mi_structure');
% load([saving_folder,'\animal_names_mi_structure_20bins_delta_aggression.mat'],'animal_names');
%% Pool cross-correlograms at the animal-pair level
nSessions = numel(cc_delta_structure);

% Sessions 4/5 belong to one animal pair and sessions 6/7 belong to
% another. Repeated sessions are averaged before population summaries.
session_pair_id = [1 2 3 4 4 5 5]';
assert(numel(session_pair_id) == nSessions, ...
    ['session_pair_id must contain one pair ID per cc_delta_structure ' ...
     'session (%d IDs for the currently loaded file).'], nSessions);

% Get lag axis (assume identical across all sessions).
lags_sec = cc_delta_structure(1).cross_corr_lags_sec;

session_mean_corr = nan(nSessions, numel(lags_sec));

for session_n = 1:nSessions
    cc = cc_delta_structure(session_n).cross_corr; % play bouts x lags
    session_mean_corr(session_n, :) = mean(cc, 1, 'omitnan');
end

pair_ids = unique(session_pair_id, 'stable');
nPairs = numel(pair_ids);
pair_mean_corr = nan(nPairs, numel(lags_sec));

for pair_n = 1:nPairs
    is_this_pair = session_pair_id == pair_ids(pair_n);
    pair_mean_corr(pair_n, :) = mean( ...
        session_mean_corr(is_this_pair, :), 1, 'omitnan');
end

% Population mean and 95% CI across independent animal pairs.
pop_mean = mean(pair_mean_corr, 1, 'omitnan');
n_per_lag = sum(~isnan(pair_mean_corr), 1);
pop_sem = std(pair_mean_corr, 0, 1, 'omitnan') ./ sqrt(n_per_lag);
pop_ci95 = nan(size(pop_sem));
has_ci = n_per_lag > 1;
pop_ci95(has_ci) = tinv(0.975, n_per_lag(has_ci) - 1) .* ...
    pop_sem(has_ci);

%% Fig 6f: plot
figure
hold on

% Individual animal pairs (light gray).
for pair_n = 1:nPairs
    plot(lags_sec, pair_mean_corr(pair_n, :), ...
        'Color', [.8 .8 .8], 'LineWidth', 1)
end

% 95% confidence interval and population mean.
fill([lags_sec fliplr(lags_sec)], ...
     [pop_mean+pop_ci95 fliplr(pop_mean-pop_ci95)], ...
     'k', ...
     'FaceAlpha', 0.2, ...
     'EdgeColor', 'none')

plot(lags_sec, pop_mean, 'k', 'LineWidth', 3)

xline(0, '--r')

xlabel('Lag (s)')
ylabel('Cross-correlation')

title('Delta-band cross-correlogram across animal pairs')

box off
set(gca, 'FontSize', 14)

%% save if neede 

print(gcf,'-vector','-dsvg',[figure_folder,'/cross correlogram between animals delta lfp.svg'])

