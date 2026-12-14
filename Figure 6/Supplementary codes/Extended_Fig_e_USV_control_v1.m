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

%% USV INPUTS - ONE TABLE AND SYNCHRONIZATION MODEL PER SESSION

n_sessions = numel(mi_structure);

usv_stats = cell(1,n_sessions);
audio_sync = cell(1,n_sessions);
video_sync = cell(1,n_sessions);

% Populate these with the corresponding files for each session:

usv_stats = {};
two_animals_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\DataSets\TWO ANIMALS';
d = dir(two_animals_folder);
usv_stats_folders = {d([d.isdir] & ~ismember({d.name},{'.','..'})).name}';


for ns = 1:numel(mi_structure)
    folder = fullfile(two_animals_folder,usv_stats_folders{ns});
    audio_file = fullfile(folder,'synch_model_audio2NPX.mat');
    video_file = fullfile(folder,'synch_model_video2NPX.mat');

    audio_data = load(audio_file);
    video_data = load(video_file);

    audio_sync{ns} = audio_data.synch_model_audio2NPX;
    video_sync{ns} = video_data.synch_model_video2NPX;
end

% 'NPX' if play_bouts_table is already in Neuropixels seconds
% 'video' if play_bouts_table still contains raw video timestamps
bout_timebase = 'NPX';

%%   mergind data

corr_win_size_sec           = .5;
baseline4corr               = [-1 0];
baseline4mi                 = [-2 0];
overal_correlation_time     = [-1 2];
% overal_correlation_time     = [-5 10];
% overal_correlation_time     = [-2 4]; 

overal_correaltions = [];

animal_number = [1 2 3 4 4 5 5];

%% RAW DELTA CORRELATION - USV CALL-RATE-MATCHED SHUFFLING
n_shuffle = 10000;
min_bouts_per_group = 7;
results_USV = struct([]);

for ns = 1:numel(mi_structure)
    fprintf('\nSession %d\n',ns)
    rng(1+ns)

    psth_time = mi_structure(ns).psth_time;
    psth_zscored = mi_structure(ns).psth_zscored;
    playbout_table = mi_structure(ns).play_bouts_table;


    % T = usv_stats_folders{ns};
    T = readtable([two_animals_folder '\' usv_stats_folders{ns} '\USV_stats.xlsx'],'VariableNamingRule','preserve');

    assert(istable(T),'USV data must be a table');
    assert(all(ismember({'Begin Time (s)','End Time (s)'},T.Properties.VariableNames)),...
        'Missing DeepSqueak time columns');

    % Original binned delta activity: one row per play bout
    time_sel = psth_time>=overal_correlation_time(1) & psth_time<=overal_correlation_time(2);
    delta_A = reshape(psth_zscored(1,:,:),[],size(psth_zscored,3));
    delta_B = reshape(psth_zscored(2,:,:),[],size(psth_zscored,3));
    delta_A = delta_A(:,time_sel);
    delta_B = delta_B(:,time_sel);
    n_bouts = size(delta_A,1);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%% assumes each synchronization model maps seconds in its source clock to seconds in the NPX clock
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Play-bout timestamps
    if istable(playbout_table), bout_times = playbout_table{:,1:2};
    else, bout_times = playbout_table(:,1:2); end
    assert(size(bout_times,1)==n_bouts && size(delta_B,1)==n_bouts,'Bout mismatch');

    bout_start = bout_times(:,1);
    bout_end = bout_times(:,2);


    


    % Convert video timestamps only if they are not already in NPX time
    if strcmpi(bout_timebase,'video')
        bout_start = syncToNPX(bout_start,video_sync{ns});
        bout_end = syncToNPX(bout_end,video_sync{ns});
    end
    duration = bout_end-bout_start;
    assert(all(isfinite(duration) & duration>0),'Invalid bout durations');

    % DeepSqueak audio timestamps - to - NPX timestamps
    call_start = syncToNPX(T{:,'Begin Time (s)'},audio_sync{ns});
    call_end = syncToNPX(T{:,'End Time (s)'},audio_sync{ns});

    valid_calls = isfinite(call_start) & isfinite(call_end) & call_end>call_start;
    call_start = sort(call_start(valid_calls));

    % One call counted when its onset falls inside the bout
    n_calls = zeros(n_bouts,1);
    for i = 1:n_bouts
        n_calls(i) = sum(call_start>=bout_start(i) & call_start<bout_end(i));
    end
    call_rate_Hz = n_calls./duration;

    % Observed RAW delta correlation
    a = delta_A(:);
    b = delta_B(:);
    valid = isfinite(a) & isfinite(b);
    assert(sum(valid)>=3,'Insufficient valid neural observations');
    r_observed = corr(a(valid),b(valid),'Type','Pearson');

    % Group bouts by similar USV call rates
    % Whenever possible, keep silent bouts in a separate group
    n_zero = sum(n_calls==0);
    n_positive = n_bouts-n_zero;
    group = zeros(n_bouts,1);

    if n_zero==n_bouts
        group(:) = 1;
        n_groups = 1;
    elseif n_zero>=2 && n_positive>=2
        group(n_calls==0) = 1;
        pos = find(n_calls>0);
        n_positive_groups = max(1,floor(n_positive/min_bouts_per_group));
        [~,order] = sort(call_rate_Hz(pos));
        group(pos(order)) = 1+ceil((1:n_positive)'*n_positive_groups/n_positive);
        n_groups = 1+n_positive_groups;
    else
        % A singleton silent/vocal bout cannot form its own derangement group
        warning('Session %d: singleton USV category; approximate rate matching',ns);
        n_groups = max(1,floor(n_bouts/min_bouts_per_group));
        [~,order] = sort(call_rate_Hz);
        group(order) = ceil((1:n_bouts)'*n_groups/n_bouts);
    end

    % Matching quality before shuffling
    group_range = nan(n_groups,1);
    group_size = zeros(n_groups,1);
    for g = 1:n_groups
        vals = call_rate_Hz(group==g);
        group_range(g) = max(vals)-min(vals);
        group_size(g) = numel(vals);
    end
    assert(all(group_size>=2),'Cannot derange a group containing one bout');

    % Shuffle complete Rat B bouts within USV-rate groups
    r_shuffle_USV = nan(n_shuffle,1);
    USV_mismatch = nan(n_shuffle,1);
    USV_mismatch_p95 = nan(n_shuffle,1);

    for s = 1:n_shuffle


            % Expected mismatch when shuffling without USV grouping
            D = abs(call_rate_Hz(:)-call_rate_Hz(:)');
            USV_mismatch_ungrouped = mean(D(~eye(n_bouts)),'omitnan');
            
            % Compare grouped and ungrouped matching
            USV_mismatch_grouped = mean(USV_mismatch,'omitnan');
            USV_mismatch_reduction_pct = 100*(1-USV_mismatch_grouped/USV_mismatch_ungrouped);
            
            results_USV(ns).USV_mismatch_ungrouped = USV_mismatch_ungrouped;
            results_USV(ns).USV_mismatch_reduction_pct = USV_mismatch_reduction_pct;
            
            % fprintf('USV mismatch | Grouped: %.3f Hz | Ungrouped: %.3f Hz | Reduction: %.1f%%\n',...
            %     USV_mismatch_grouped,USV_mismatch_ungrouped,USV_mismatch_reduction_pct);


        idx = (1:n_bouts)';
        for g = 1:n_groups
            members = find(group==g);
            n = numel(members);
            perm = randperm(n);

            % Complete derangement: no bout is paired with itself
            while any(perm(:)==(1:n)')
                perm = randperm(n);
            end
            idx(members) = members(perm);
        end

        shuffled_B = delta_B(idx,:);
        b_shuffled = shuffled_B(:);
        valid = isfinite(a) & isfinite(b_shuffled);
        if sum(valid)>=3
            r_shuffle_USV(s) = corr(a(valid),b_shuffled(valid),'Type','Pearson');
        end

        mismatch = abs(call_rate_Hz-call_rate_Hz(idx));
        USV_mismatch(s) = mean(mismatch);
        USV_mismatch_p95(s) = prctile(mismatch,95);
    end

    % One-sided comparison: observed correlation > matched null
    r_null = r_shuffle_USV(isfinite(r_shuffle_USV));
    if isempty(r_null), p_USV = NaN;
    else, p_USV = (sum(r_null>=r_observed)+1)/(numel(r_null)+1); end

    % Store neural results
    results_USV(ns).r_raw = r_observed;
    results_USV(ns).r_shuffle_USV_raw = r_shuffle_USV;
    results_USV(ns).r_null_mean = mean(r_null,'omitnan');
    results_USV(ns).p_USV_raw = p_USV;

    % Store call statistics and matching diagnostics
    results_USV(ns).n_bouts = n_bouts;
    results_USV(ns).bout_duration = duration;
    results_USV(ns).n_calls = n_calls;
    results_USV(ns).call_rate_Hz = call_rate_Hz;
    results_USV(ns).USV_group = group;
    results_USV(ns).n_USV_groups = n_groups;
    results_USV(ns).group_size = group_size;
    results_USV(ns).group_rate_range = group_range;
    results_USV(ns).USV_mismatch = mean(USV_mismatch,'omitnan');
    results_USV(ns).USV_mismatch_p95 = mean(USV_mismatch_p95,'omitnan');
    results_USV(ns).max_group_rate_range = max(group_range);

    fprintf('Raw r=%.3f | Null mean=%.3f | USV-matched p=%.5f\n',...
        r_observed,results_USV(ns).r_null_mean,p_USV);
    fprintf('Bouts=%d | Vocal bouts=%d | Groups=%d | Mean USV mismatch=%.3f Hz | Max group range=%.3f Hz\n',...
        n_bouts,sum(n_calls>0),n_groups,...
        results_USV(ns).USV_mismatch,results_USV(ns).max_group_rate_range);
end

%% USV-MATCHED NULL DISTRIBUTIONS
figure('Color','w','Position',[100 100 1100 650])
tiledlayout(2,4,'TileSpacing','compact','Padding','compact')

for ns = 1:numel(results_USV)
    nexttile; hold on
    r_null = results_USV(ns).r_shuffle_USV_raw;
    r_null = r_null(isfinite(r_null));

    histogram(r_null,40,'Normalization','probability',...
        'FaceColor',[.4 .7 .8],'EdgeColor','none');
    xline(results_USV(ns).r_null_mean,'k--','LineWidth',1.5);
    xline(results_USV(ns).r_raw,'r-','LineWidth',2);

    title(sprintf('Session %d | p=%.4g',ns,results_USV(ns).p_USV_raw))
    xlabel('Raw delta correlation (r)')
    ylabel('Probability')
    box off
end


%% USV MATCHING QUALITY - GROUPED VS UNGROUPED

m_grouped = [results_USV.USV_mismatch];
m_ungrouped = [results_USV.USV_mismatch_ungrouped];
reduction = [results_USV.USV_mismatch_reduction_pct];

figure('Color','w','Position',[200 200 650 430]); hold on
for ns = 1:numel(results_USV)
    plot([1 2],[m_ungrouped(ns) m_grouped(ns)],'-','Color',[.7 .7 .7],'LineWidth',1.5);
end
scatter(ones(size(m_ungrouped)),m_ungrouped,55,'k','filled');
scatter(2*ones(size(m_grouped)),m_grouped,55,'b','filled');

xlim([.65 2.35])
xticks([1 2])
xticklabels({'Ungrouped','USV-grouped'})
ylabel('Mean absolute USV call-rate mismatch (Hz)')
title(sprintf('Mean mismatch reduction: %.1f%%',mean(reduction,'omitnan')))
box off

[x,y,st] = signrank(m_ungrouped',m_grouped')


%% USV MATCHING QUALITY
figure('Color','w','Position',[100 100 1100 650])
tiledlayout(2,4,'TileSpacing','compact','Padding','compact')

for ns = 1:numel(results_USV)
    nexttile; hold on
    rate = results_USV(ns).call_rate_Hz;
    group = results_USV(ns).USV_group;
    scatter(group,rate,40,'k','filled');

    for g = 1:results_USV(ns).n_USV_groups
        rg = rate(group==g);
        plot([g g],[min(rg) max(rg)],'r-','LineWidth',2);
    end

    title(sprintf('Session %d | mismatch=%.2f Hz',...
        ns,results_USV(ns).USV_mismatch))
    xlabel('USV matching group')
    ylabel('USV call rate (Hz)')
    box off
end

for ns = 1:numel(results_USV)
    fprintf('Session %d | Vocal bouts: %d/%d | Median rate: %.2f Hz\n',...
        ns,sum(results_USV(ns).n_calls>0),results_USV(ns).n_bouts,...
        median(results_USV(ns).call_rate_Hz));
end


%% GLOBAL USV-MATCHED NULL - FIVE ANIMAL PAIRS
animal_number = [1 2 3 4 4 5 5];
animals = unique(animal_number);

r_obs = [results_USV.r_raw];
r_null = cat(2,results_USV.r_shuffle_USV_raw);
assert(numel(r_obs)==numel(animal_number),'Animal mapping mismatch');
assert(all(isfinite(r_obs)) && all(isfinite(r_null(:))),'Nonfinite correlations');

fisherZ = @(r) atanh(max(min(r,1-1e-12),-1+1e-12));
z_obs = fisherZ(r_obs);
z_null = fisherZ(r_null);

z_animal_obs = nan(1,numel(animals));
z_animal_null = nan(size(z_null,1),numel(animals));

for i = 1:numel(animals)
    sel = animal_number==animals(i);
    z_animal_obs(i) = mean(z_obs(sel));
    z_animal_null(:,i) = mean(z_null(:,sel),2);
end

z_global_obs = mean(z_animal_obs);
z_global_null = mean(z_animal_null,2);
p_global_USV = (sum(z_global_null>=z_global_obs)+1)/(numel(z_global_null)+1);

fprintf('\nGlobal USV control | Observed z=%.3f | Null z=%.3f | p=%.5f\n',...
    z_global_obs,mean(z_global_null),p_global_USV);


% GLOBAL DURATION-MATCHED NULL
figure('Color','w','Position',[200 200 550 400]); hold on
histogram(z_global_null,40,'Normalization','probability',...
    'FaceColor',[.6 .6 .6],'EdgeColor','none');
xline(z_global_obs,'r-','LineWidth',2);
xline(mean(z_global_null),'k--','LineWidth',1.5);
xlabel('Animal-weighted interbrain correlation (Fisher z)')
ylabel('Probability')
title(sprintf('USV-matched control | p = %.4g',p_global_USV))
box off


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

%% USV-MATCHED NULL DISTRIBUTIONS - PER ANIMAL PAIR

nAnimals = numel(animals);
r_animal_observed = tanh(z_animal_obs);
r_animal_null = tanh(z_animal_null);
r_animal_null_mean = tanh(mean(z_animal_null,1,'omitnan'));
p_animal_USV = nan(nAnimals,1);
delta_z_USV = z_animal_obs-mean(z_animal_null,1,'omitnan');

figure('Color','w','Position',[100 100 1100 650])
tiledlayout(2,3,'TileSpacing','compact','Padding','compact')

for a = 1:nAnimals
    nexttile; hold on
    r_null = r_animal_null(:,a);
    r_null = r_null(isfinite(r_null));
    r_obs = r_animal_observed(a);

    if isempty(r_null) || ~isfinite(r_obs), continue; end

    p_animal_USV(a) = ...
        (sum(r_null>=r_obs)+1)/(numel(r_null)+1);

    histogram(r_null,40,'Normalization','probability',...
        'FaceColor',[.4 .7 .8],'EdgeColor','none');
    xline(r_animal_null_mean(a),'k--','LineWidth',1.5);
    xline(r_obs,'r-','LineWidth',2);

    title(sprintf('Animal pair %d | p=%.4g',...
        animals(a),p_animal_USV(a)))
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
xline(tanh(z_global_obs),'r-','LineWidth',2);

title(sprintf('All animal pairs | p=%.4g',p_global_USV))
xlabel('Interbrain delta correlation (r)')
ylabel('Probability')
box off
set(gca,'FontSize',11,'TickDir','out')

sgtitle('USV-matched bout shuffling')

% SUMMARY TABLE

summary_animal_USV = table(animals(:),...
    r_animal_observed(:),r_animal_null_mean(:),...
    r_animal_observed(:)-r_animal_null_mean(:),...
    delta_z_USV(:),p_animal_USV,...
    'VariableNames',{'AnimalPair','Observed_r','Null_r',...
    'Excess_r','Excess_FisherZ','P_value'});

disp(summary_animal_USV)

%% USV MATCHING QUALITY - PER ANIMAL PAIR

animal_number = [1 2 3 4 4 5 5];
animals = unique(animal_number);
nAnimals = numel(animals);

m_grouped = [results_USV.USV_mismatch];
m_ungrouped = [results_USV.USV_mismatch_ungrouped];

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

% Paired Wilcoxon test
valid = isfinite(grouped_animal) & isfinite(ungrouped_animal);
d = ungrouped_animal(valid)-grouped_animal(valid);

if isempty(d)
    p_matching_USV = NaN;
elseif all(d==0)
    p_matching_USV = 1;
else
    p_matching_USV = signrank(d,0,'method','exact');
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
xticklabels({'Ungrouped','USV-grouped'})
ylabel('Mean absolute USV call-rate mismatch (Hz)')

title(sprintf('Mean reduction: %.1f%% | p=%.4g',...
    mean(reduction_animal,'omitnan'),p_matching_USV))

box off
set(gca,'FontSize',12,'TickDir','out')

% SUMMARY TABLE

summary_USV_matching = table(animals(:),...
    ungrouped_animal,grouped_animal,reduction_animal,...
    'VariableNames',{'AnimalPair','Ungrouped_mismatch',...
    'Grouped_mismatch','Reduction_pct'});

disp(summary_USV_matching)

fprintf('\nUSV mismatch across animal pairs (mean +/- SD)\n')
fprintf('Ungrouped: %.3f +/- %.3f Hz\n',...
    mean(ungrouped_animal,'omitnan'),std(ungrouped_animal,'omitnan'));
fprintf('Grouped: %.3f +/- %.3f Hz\n',...
    mean(grouped_animal,'omitnan'),std(grouped_animal,'omitnan'));
fprintf('Reduction: %.2f +/- %.2f %%\n',...
    mean(reduction_animal,'omitnan'),std(reduction_animal,'omitnan'));
fprintf('Paired Wilcoxon p = %.5f\n',p_matching_USV);

%%



function t_npx = syncToNPX(t,model)
    t = double(t(:));
    if isa(model,'function_handle')
        t_npx = model(t);
    elseif isnumeric(model) && numel(model)==2
        t_npx = polyval(model(:)',t);
    elseif isa(model,'LinearModel') || isa(model,'CompactLinearModel')
        t_npx = predict(model,t);
    elseif isa(model,'cfit')
        t_npx = model(t);
    else
        error('Unsupported synch model format. Define its time conversion explicitly.');
    end
    t_npx = double(t_npx(:));
    assert(numel(t_npx)==numel(t),'Synchronization output size mismatch');
end