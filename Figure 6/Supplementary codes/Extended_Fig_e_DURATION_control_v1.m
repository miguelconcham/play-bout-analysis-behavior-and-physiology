% Author: Matias Mugnaini

% two_animals_data = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\TWO ANIMALS';

%% LOAD DATA
% load the corresponding data to plot play or non-play related mutual
% information plots.

figure_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Figure codes\Figure Mutual informatin inputs';

saving_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Analysis results\Theta psth';

disp('loading')
load([saving_folder,'\behavior_structure_20bins_delta.mat'],'behavior_structure');
load([saving_folder,'\mi_structure_20bins_delta.mat'],'mi_structure');
load([saving_folder,'\animal_names_mi_structure_20bins_delta.mat'],'animal_names');

% for all non playful behavior
% load([saving_folder,'\mi_structure_20bins_delta_no_play.mat'],'mi_structure');
% load([saving_folder,'\animal_names_mi_structure_20bins_delta_no_play.mat'],'animal_names');

% for aggresive behaviors
% load([saving_folder,'\mi_structure_20bins_delta_aggression.mat'],'mi_structure');
% load([saving_folder,'\animal_names_mi_structure_20bins_delta_aggression.mat'],'animal_names');
%%   mergind data

corr_win_size_sec         = .5;
baseline4corr             = [-1 0];
baseline4mi               = [-2 0];
overal_correlation_time     = [-1 2];


overal_correaltions = [];

animal_number = [1 2 3 4 4 5 5];

% behaviors_BL      = {'CC','CB','CD','Escape','Evasion','Pin','Pounce_B','Pounce_A','Boxing','Rearing','Grooming','Sniffing','Scratch','Pounce_Ai','Pounce_Bi','Bite'};
play_behaviors      = {'CC','CB','CD','Escape','Evasion','Pin','Pounce_B','Pounce_A','Boxing'}   ;
non_play_behaviors  = {'Rearing','Grooming','Sniffing','Scratch','Pounce_Ai','Pounce_Bi','Bite'} ;

for ns=1:numel(mi_structure)

    disp(ns)

    psth_time = mi_structure(ns).psth_time;
    psth_zscored   = mi_structure(ns).psth_zscored;
    playbout_table = mi_structure(ns).play_bouts_table; 

    partners = unique(behavior_structure(ns).Behavior.Animal);
              
                time_sel = psth_time>=overal_correlation_time(1) & psth_time<=overal_correlation_time(2);
                
                delta_A = reshape(psth_zscored(1,:,:),[],size(psth_zscored,3));
                delta_B = reshape(psth_zscored(2,:,:),[],size(psth_zscored,3));

                delta_A = delta_A(:,time_sel);
                delta_B = delta_B(:,time_sel);

                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% RAW INTERBRAIN CORRELATION - DURATION-MATCHED BOUT SHUFFLING 
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

                                        n_shuffle = 10000;
                                        min_bouts_per_group = 7;

                                        % min_bouts_per_group =3 nulls look weird
                                        % min_bouts_per_group =4 works also well, but 2 sessions are not significant. The good thing is that the Duration Mismatch is alwasy less than 1 s   
                                        % min_bouts_per_group =5 gives 3 non-significant
                                        % min_bouts_per_group =7 works also well, but 2 session are marginal (ps 0.06 and 0.07) and 1 is not. Duration Mismatch is ~1.2

                                        rng(1+ns)
                                        
                                        % Bout durations
                                        if istable(playbout_table), bout_times = playbout_table{:,1:2};
                                        else, bout_times = playbout_table(:,1:2);
                                        end
                                        duration = bout_times(:,2)-bout_times(:,1);

                                        % n_bouts
                                        
                                        n_bouts = size(delta_A,1);
                                        assert(size(delta_B,1)==n_bouts && numel(duration)==n_bouts,'Bout mismatch');
                                        assert(all(isfinite(duration) & duration>0),'Invalid bout durations');
                                        
                                        % Observed RAW correlation
                                        a = delta_A(:);
                                        b = delta_B(:);
                                        valid = isfinite(a) & isfinite(b);
                                        r_observed = corr(a(valid),b(valid),'Type','Pearson');
                                        
                                        % n_bouts
                                        % between 25 and 50 bouts per
                                        % session

                                        % Group bouts by similar duration
                                        n_groups = floor(n_bouts/min_bouts_per_group);
                                        group = zeros(n_bouts,1);
                                        
                                        if n_groups>=2
                                            [~,order] = sort(duration);
                                            group(order) = ceil((1:n_bouts)'*n_groups/n_bouts);
                                        end
                                        
                                        % Shuffle Rat B only within duration groups
                                        r_shuffle_duration = nan(n_shuffle,1);
                                        duration_mismatch  = nan(n_shuffle,1);
                                        
                                        if n_groups>=2
                                            for s = 1:n_shuffle
                                                idx = (1:n_bouts)';
                                                for g = 1:n_groups
                                                    members = find(group==g);
                                                    n = numel(members);
                                                    perm = randperm(n);

                                                    %%%% Every bout must be assigned a different bout. 
                                                    % Your while loop forces a complete derangement. Standard random permutations 
                                                    % are preferable because they sample the permissible pairings without this additional restriction.

                                                    while any(perm(:)==(1:n)')
                                                        perm = randperm(n);
                                                    end

                                                    idx(members) = members(perm);
                                                end
                                        
                                                shuffled_B = delta_B(idx,:);
                                                b_shuffled = shuffled_B(:);
                                                valid = isfinite(a) & isfinite(b_shuffled);
                                        
                                                if sum(valid)>=3
                                                    r_shuffle_duration(s) = corr(a(valid),b_shuffled(valid),'Type','Pearson');
                                                end
                                                duration_mismatch(s) = mean(abs(duration-duration(idx)));
                                            end
                                        end
                                        
                                        % Permutation significance
                                        r_null = r_shuffle_duration(isfinite(r_shuffle_duration));
                                        if isempty(r_null)
                                            p_duration = NaN;
                                        else
                                            p_duration = (sum(r_null>=r_observed)+1)/(numel(r_null)+1);
                                        end
                                        
                                        % Store
                                        results(ns).r_raw = r_observed;
                                        results(ns).r_shuffle_duration_raw = r_shuffle_duration;
                                        results(ns).p_duration_raw = p_duration;
                                        results(ns).duration_mismatch = mean(duration_mismatch,'omitnan');
                                        results(ns).n_duration_groups = n_groups;



                                        % Expected duration mismatch without grouping
                                        D = abs(duration(:)-duration(:)');
                                        duration_mismatch_ungrouped = mean(D(~eye(n_bouts)),'omitnan');
                                        
                                        % Compare grouped and ungrouped matching
                                        duration_mismatch_grouped = results(ns).duration_mismatch;
                                        if duration_mismatch_ungrouped>0
                                            duration_mismatch_reduction_pct = 100*(1-duration_mismatch_grouped/duration_mismatch_ungrouped);
                                        else
                                            duration_mismatch_reduction_pct = NaN;
                                        end
                                        
                                        results(ns).duration_mismatch_ungrouped = duration_mismatch_ungrouped;
                                        results(ns).duration_mismatch_reduction_pct = duration_mismatch_reduction_pct;
                                        
                                        fprintf('Duration mismatch | Grouped: %.3f s | Ungrouped: %.3f s | Reduction: %.1f%%\n',...
                                            duration_mismatch_grouped,duration_mismatch_ungrouped,duration_mismatch_reduction_pct);

                                        
                                        fprintf('Session %d | Raw r=%.3f | Duration-matched p=%.4g | Duration mismatch=%.2f s\n',...
                                            ns,r_observed,p_duration,results(ns).duration_mismatch);


end

%%
% RAW CORRELATION VS DURATION-MATCHED NULL
figure('Color','w','Position',[100 100 1100 650])
tiledlayout(2,4,'TileSpacing','compact')

for ns = 1:numel(results)
    nexttile; hold on
    r_null = results(ns).r_shuffle_duration_raw;
    r_null = r_null(isfinite(r_null));

    if ~isempty(r_null)
        histogram(r_null,40,'Normalization','probability',...
            'FaceColor',[.4 .7 .8],'EdgeColor','none');
        xline(mean(r_null),'k--','LineWidth',1.5);
    end
    xline(results(ns).r_raw,'r-','LineWidth',2);
    title(sprintf('Session %d | p=%.4g',ns,results(ns).p_duration_raw))
    xlabel('Raw interbrain correlation (r)')
    ylabel('Probability')
    box off
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% GLOBAL DURATION-MATCHED TEST - ANIMAL-PAIR WEIGHTED
animal_number = [1 2 3 4 4 5 5];
animals = unique(animal_number);

r_observed = [results.r_raw];
r_null = [results.r_shuffle_duration_raw]; % n_shuffle x 7 sessions
assert(numel(r_observed)==numel(animal_number),'Animal mapping mismatch');
assert(size(r_null,2)==numel(r_observed),'Null matrix mismatch');
assert(all(isfinite(r_observed)) && all(isfinite(r_null(:))),'Nonfinite correlations');

% Fisher transformation
fisherZ = @(r) atanh(max(min(r,1-1e-12),-1+1e-12));
z_observed = fisherZ(r_observed);
z_null = fisherZ(r_null);

% Average sessions within each animal pair
z_animal_observed = nan(1,numel(animals));
z_animal_null = nan(size(z_null,1),numel(animals));

for a = 1:numel(animals)
    sel = animal_number==animals(a);
    z_animal_observed(a) = mean(z_observed(sel));
    z_animal_null(:,a) = mean(z_null(:,sel),2);
end

% Global statistic: equal weight to each animal pair
z_global_observed = mean(z_animal_observed);
z_global_null = mean(z_animal_null,2);

% One-sided global surrogate p-value
p_global = (sum(z_global_null>=z_global_observed)+1)/(numel(z_global_null)+1);

% Excess correlation, in Fisher-z units
delta_z = z_animal_observed-mean(z_animal_null,1);
delta_z_global = mean(delta_z);

fprintf('\nGLOBAL DURATION CONTROL\n');
fprintf('Animal pairs: %d | Sessions: %d\n',numel(animals),numel(results));
fprintf('Observed mean Fisher z: %.3f\n',z_global_observed);
fprintf('Null mean Fisher z: %.3f\n',mean(z_global_null));
fprintf('Excess Fisher z: %.3f\n',delta_z_global);
fprintf('Global permutation p: %.5f\n',p_global);


% GLOBAL DURATION-MATCHED NULL
figure('Color','w','Position',[200 200 550 400]); hold on
histogram(z_global_null,40,'Normalization','probability',...
    'FaceColor',[.6 .6 .6],'EdgeColor','none');
xline(z_global_observed,'r-','LineWidth',2);
xline(mean(z_global_null),'k--','LineWidth',1.5);
xlabel('Animal-weighted interbrain correlation (Fisher z)')
ylabel('Probability')
title(sprintf('Duration-matched control | p = %.4g',p_global))
box off



%% DURATION MATCHING QUALITY - GROUPED VS UNGROUPED

m_grouped = [results.duration_mismatch];
m_ungrouped = [results.duration_mismatch_ungrouped];
reduction = [results.duration_mismatch_reduction_pct];

figure('Color','w','Position',[200 200 650 430]); hold on
for ns = 1:numel(results)
    plot([1 2],[m_ungrouped(ns) m_grouped(ns)],'-','Color',[.7 .7 .7],'LineWidth',1.5);
end
scatter(ones(size(m_ungrouped)),m_ungrouped,55,'k','filled');
scatter(2*ones(size(m_grouped)),m_grouped,55,'b','filled');

xlim([.65 2.35])
xticks([1 2])
xticklabels({'Ungrouped','Duration-grouped'})
ylabel('Mean absolute bout-duration mismatch (s)')
title(sprintf('Mean mismatch reduction: %.1f%%',mean(reduction,'omitnan')))
box off

%% DURATION-MATCHED NULL DISTRIBUTIONS - PER ANIMAL PAIR

nAnimals = numel(animals);
r_animal_observed = tanh(z_animal_observed);
r_animal_null = tanh(z_animal_null);
r_animal_null_mean = tanh(mean(z_animal_null,1,'omitnan'));
p_animal_duration = nan(nAnimals,1);

figure('Color','w','Position',[100 100 1100 650])
tiledlayout(2,3,'TileSpacing','compact','Padding','compact')

for a = 1:nAnimals
    nexttile; hold on
    r_null = r_animal_null(:,a);
    r_null = r_null(isfinite(r_null));
    r_obs = r_animal_observed(a);

    if isempty(r_null) || ~isfinite(r_obs), continue; end

    p_animal_duration(a) = ...
        (sum(r_null>=r_obs)+1)/(numel(r_null)+1);

    histogram(r_null,40,'Normalization','probability',...
        'FaceColor',[.4 .7 .8],'EdgeColor','none');
    xline(r_animal_null_mean(a),'k--','LineWidth',1.5);
    xline(r_obs,'r-','LineWidth',2);

    title(sprintf('Animal pair %d | p=%.4g',...
        animals(a),p_animal_duration(a)))
    xlabel('Interbrain delta correlation (r)')
    ylabel('Probability')
    box off
    set(gca,'FontSize',11,'TickDir','out')
end

% Global animal-weighted distribution
nexttile; hold on
histogram(tanh(z_global_null),40,'Normalization','probability',...
    'FaceColor',[.6 .6 .6],'EdgeColor','none');
xline(tanh(mean(z_global_null)),'k--','LineWidth',1.5);
xline(tanh(z_global_observed),'r-','LineWidth',2);

title(sprintf('All animal pairs | p=%.4g',p_global))
xlabel('Interbrain delta correlation (r)')
ylabel('Probability')
box off
set(gca,'FontSize',11,'TickDir','out')

sgtitle('Duration-matched bout shuffling')

% SUMMARY TABLE

summary_animal_duration = table(animals(:),...
    r_animal_observed(:),r_animal_null_mean(:),...
    r_animal_observed(:)-r_animal_null_mean(:),...
    delta_z(:),p_animal_duration,...
    'VariableNames',{'AnimalPair','Observed_r','Null_r',...
    'Excess_r','Excess_FisherZ','P_value'});

disp(summary_animal_duration)

%% DURATION MATCHING QUALITY - PER ANIMAL PAIR

animal_number = [1 2 3 4 4 5 5];
animals = unique(animal_number);
nAnimals = numel(animals);

m_grouped = [results.duration_mismatch];
m_ungrouped = [results.duration_mismatch_ungrouped];

assert(numel(m_grouped)==numel(animal_number) && ...
       numel(m_ungrouped)==numel(animal_number),...
       'Session mapping mismatch');

grouped_animal = nan(nAnimals,1);
ungrouped_animal = nan(nAnimals,1);
reduction_animal = nan(nAnimals,1);

% Average repeated sessions within each animal pair
for a = 1:nAnimals
    sel = animal_number==animals(a) & ...
          isfinite(m_grouped) & isfinite(m_ungrouped);

    if ~any(sel), continue; end

    grouped_animal(a) = mean(m_grouped(sel));
    ungrouped_animal(a) = mean(m_ungrouped(sel));

    if ungrouped_animal(a)>0
        reduction_animal(a) = 100*(1-...
            grouped_animal(a)/ungrouped_animal(a));
    end
end

figure('Color','w','Position',[200 200 650 430]); hold on

% Individual animal pairs
for a = 1:nAnimals
    plot([1 2],[ungrouped_animal(a) grouped_animal(a)],...
        '-','Color',[.7 .7 .7],'LineWidth',1.5);
end

scatter(ones(nAnimals,1),ungrouped_animal,55,'k','filled');
scatter(2*ones(nAnimals,1),grouped_animal,55,'b','filled');

% Population mean
plot([1 2],[mean(ungrouped_animal,'omitnan'),...
            mean(grouped_animal,'omitnan')],'-o',...
    'Color','k','LineWidth',3,'MarkerFaceColor','k',...
    'MarkerSize',8);

xlim([.65 2.35])
xticks([1 2])
xticklabels({'Ungrouped','Duration-grouped'})
ylabel('Mean absolute bout-duration mismatch (s)')
title(sprintf('Mean mismatch reduction: %.1f%%',...
    mean(reduction_animal,'omitnan')))
box off
set(gca,'FontSize',12,'TickDir','out')

% SUMMARY TABLE

summary_duration_matching = table(animals(:),...
    ungrouped_animal,grouped_animal,reduction_animal,...
    'VariableNames',{'AnimalPair','Ungrouped_mismatch',...
    'Grouped_mismatch','Reduction_pct'});

disp(summary_duration_matching)

fprintf('\nDuration mismatch across animal pairs (mean +/- SD)\n')
fprintf('Ungrouped: %.3f +/- %.3f s\n',...
    mean(ungrouped_animal,'omitnan'),std(ungrouped_animal,'omitnan'));
fprintf('Grouped: %.3f +/- %.3f s\n',...
    mean(grouped_animal,'omitnan'),std(grouped_animal,'omitnan'));
fprintf('Reduction: %.2f +/- %.2f %%\n',...
    mean(reduction_animal,'omitnan'),std(reduction_animal,'omitnan'));