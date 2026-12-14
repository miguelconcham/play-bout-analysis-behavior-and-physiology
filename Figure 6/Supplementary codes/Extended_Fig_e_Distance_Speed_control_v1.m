% Author: Matias Mugnaini
%% LOAD DATA
% load the corresponding data to plot play or non-play related mutual
% information plots.

figure_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Figure codes\Figure Mutual informatin inputs';

saving_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Analysis results\Theta psth';

disp('loading')
load([saving_folder,'\behavior_structure_20bins_delta.mat'],'behavior_structure');
load([saving_folder,'\mi_structure_20bins_delta.mat'],'mi_structure');
load([saving_folder,'\animal_names_mi_structure_20bins_delta.mat'],'animal_names');

playbout_behavior_all = {};
for ns = 1:numel(mi_structure)
    
    filepath = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Analysis results\playbout behavior regressors two animals\';
    d = dir(filepath);
    playbout_behavior_all{ns} = load([filepath d(ns+2).name]);

end

%% RAW DELTA CORRELATION - BEHAVIOR-MATCHED BOUT SHUFFLING

variable_to_match = 'distance';  % 'speed', 'acceleration', 'distance'
match_mode = 'mean';          % 'both', 'A', 'B', 'mean'
overal_correlation_time = [-1 2];
n_shuffle = 10000;
min_bouts_per_group = 7;
animal_number = [1 2 3 4 4 5 5];

results_behavior = struct([]);

for ns = 1:numel(mi_structure)
    fprintf('\nSession %d | Matching: %s\n',ns,variable_to_match)
    rng(1+ns)

    pb = playbout_behavior_all{ns};
    psth_time = mi_structure(ns).psth_time;
    psth_zscored = mi_structure(ns).psth_zscored;

    
           pb = playbout_behavior_all{ns}.playbout_behavior;
        disp(fieldnames(pb))
        disp(pb.variable_names)
        
        disp('Tracking animal:')
        disp(class(pb.tracking_animal_pos))
        disp(size(pb.tracking_animal_pos))
        
        disp('Tracking partner:')
        disp(class(pb.tracking_partner_pos))
        disp(size(pb.tracking_partner_pos))

    

    % Delta PSTHs: rows = bouts, columns = time bins
    time_sel = psth_time>=overal_correlation_time(1) & psth_time<=overal_correlation_time(2);
    delta_A = reshape(psth_zscored(1,:,:),[],size(psth_zscored,3));
    delta_B = reshape(psth_zscored(2,:,:),[],size(psth_zscored,3));
    delta_A = delta_A(:,time_sel);
    delta_B = delta_B(:,time_sel);
    n_bouts = size(delta_A,1);
    assert(size(delta_B,1)==n_bouts,'Delta A/B bout mismatch');

    % Extract selected behavioral variable, one value per animal per bout
    % A = tracking_animal_pos; B = tracking_partner_pos
    [feature_A,feature_B] = getBoutBehaviorFeature(pb,variable_to_match,n_bouts);

    % Check correspondence with the play-bout table
    if istable(pb.play_bouts_table), pb_times = pb.play_bouts_table{:,1:2};
    else, pb_times = pb.play_bouts_table(:,1:2); end
    assert(size(pb_times,1)==n_bouts,'Behavior/PSTH bout-count mismatch');

    % Optional duration diagnostic (timestamps may have different origins)
    mi_times = mi_structure(ns).play_bouts_table;
    if istable(mi_times), mi_times = mi_times{:,1:2};
    else, mi_times = mi_times(:,1:2); end
    duration_difference = abs(diff(pb_times,1,2)-diff(mi_times,1,2));
    if any(duration_difference>0.1)
        warning('Session %d: bout durations differ; verify bout ordering',ns);
    end

    % Replace missing values with the median for each animal
    feature_A(~isfinite(feature_A)) = median(feature_A,'omitnan');
    feature_B(~isfinite(feature_B)) = median(feature_B,'omitnan');
    
    assert(all(isfinite(feature_A) & isfinite(feature_B)),...
        'Behavioral variables still contain missing values');

    % Observed interbrain delta correlation
    a = delta_A(:);
    b = delta_B(:);
    valid = isfinite(a) & isfinite(b);
    assert(sum(valid)>=3,'Insufficient valid neural data');
    r_observed = corr(a(valid),b(valid),'Type','Pearson');

    % Standardize the feature within session for matching
    zA = (feature_A-mean(feature_A))/max(std(feature_A),eps);
    zB = (feature_B-mean(feature_B))/max(std(feature_B),eps);

    switch lower(match_mode)
        case 'both'
            X = [zA,zB];                    % Joint A/B matching
        case 'a'
            X = zA;                         % Only tracking animal
        case 'b'
            X = zB;                         % Only partner
        case 'mean'
            % X = (zA+zB)/2;                  % Pair-average behavior
            X = (feature_A+feature_B)/2;
        otherwise
            error('Unknown match_mode');
    end

    % Make groups of similar bouts (at least 7 bouts per group)
    n_groups = floor(n_bouts/min_bouts_per_group);
    group = zeros(n_bouts,1);

    if n_groups<2
        warning('Session %d: too few bouts for matched groups',ns);
        continue
    end

    if size(X,2)==1
        [~,order] = sort(X);
        group(order) = ceil((1:n_bouts)'*n_groups/n_bouts);
    else
        group = makeMatchedGroups(X,n_groups);
    end

    % Shuffle B only within matched groups, with complete derangement
    r_shuffle = nan(n_shuffle,1);
    mismatch_A = nan(n_shuffle,1);
    mismatch_B = nan(n_shuffle,1);
    mismatch_joint = nan(n_shuffle,1);

    members_by_group = cell(n_groups,1);
    for g = 1:n_groups
        members_by_group{g} = find(group==g);
        assert(numel(members_by_group{g})>=2,'Group too small to derange');
    end

    for s = 1:n_shuffle
        idx = (1:n_bouts)';

        for g = 1:n_groups
            members = members_by_group{g};
            n = numel(members);
            perm = randperm(n);

            while any(perm(:)==(1:n)')
                perm = randperm(n);
            end
            idx(members) = members(perm);
        end

        shuffled_B = delta_B(idx,:);
        b_shuffled = shuffled_B(:);
        valid = isfinite(a) & isfinite(b_shuffled);

        if sum(valid)>=3
            r_shuffle(s) = corr(a(valid),b_shuffled(valid),'Type','Pearson');
        end

        mismatch_A(s) = mean(abs(feature_A-feature_A(idx)));
        mismatch_B(s) = mean(abs(feature_B-feature_B(idx)));
        mismatch_joint(s) = mean(sqrt(sum((X-X(idx,:)).^2,2)));
    end

    % Permutation significance: observed correlation > matched null
    r_null = r_shuffle(isfinite(r_shuffle));
    if isempty(r_null), p_behavior = NaN;
    else, p_behavior = (sum(r_null>=r_observed)+1)/(numel(r_null)+1); end

    % Store results
    results_behavior(ns).variable = variable_to_match;
    results_behavior(ns).match_mode = match_mode;
    results_behavior(ns).r_raw = r_observed;
    results_behavior(ns).r_shuffle_behavior_raw = r_shuffle;
    results_behavior(ns).r_null_mean = mean(r_null,'omitnan');
    results_behavior(ns).p_behavior_raw = p_behavior;
    results_behavior(ns).n_bouts = n_bouts;
    results_behavior(ns).feature_A = feature_A;
    results_behavior(ns).feature_B = feature_B;
    results_behavior(ns).behavior_group = group;
    results_behavior(ns).n_behavior_groups = n_groups;
    results_behavior(ns).mismatch_A = mean(mismatch_A,'omitnan');
    results_behavior(ns).mismatch_B = mean(mismatch_B,'omitnan');
    results_behavior(ns).mismatch_joint = mean(mismatch_joint,'omitnan');


            % Expected mismatch without behavioral grouping (all different-bout pairs)
            mask = ~eye(n_bouts);
            D_A = abs(feature_A(:)-feature_A(:)');
            D_B = abs(feature_B(:)-feature_B(:)');
            D_joint = sqrt(max(0,sum(X.^2,2)+sum(X.^2,2)'-2*(X*X')));
            
            m_ungrouped = [mean(D_A(mask)),mean(D_B(mask)),mean(D_joint(mask))];
            m_grouped = [results_behavior(ns).mismatch_A,...
                         results_behavior(ns).mismatch_B,...
                         results_behavior(ns).mismatch_joint];
            
            reduction = nan(1,3);
            valid = m_ungrouped>0;
            reduction(valid) = 100*(1-m_grouped(valid)./m_ungrouped(valid));
            
            results_behavior(ns).mismatch_A_ungrouped = m_ungrouped(1);
            results_behavior(ns).mismatch_B_ungrouped = m_ungrouped(2);
            results_behavior(ns).mismatch_joint_ungrouped = m_ungrouped(3);
            results_behavior(ns).mismatch_A_reduction_pct = reduction(1);
            results_behavior(ns).mismatch_B_reduction_pct = reduction(2);
            results_behavior(ns).mismatch_joint_reduction_pct = reduction(3);
            
            fprintf('%s mismatch | A: %.3f vs %.3f (%.1f%% reduction) | B: %.3f vs %.3f (%.1f%% reduction)\n',...
                variable_to_match,m_grouped(1),m_ungrouped(1),reduction(1),...
                m_grouped(2),m_ungrouped(2),reduction(2));
            fprintf('Joint mismatch | Grouped: %.3f | Ungrouped: %.3f | Reduction: %.1f%%\n',...
                m_grouped(3),m_ungrouped(3),reduction(3));


    fprintf('Raw r=%.3f | Null r=%.3f | %s-matched p=%.5f\n',...
        r_observed,results_behavior(ns).r_null_mean,variable_to_match,p_behavior);
    fprintf('Bouts=%d | Groups=%d | Mismatch A=%.3f | Mismatch B=%.3f\n',...
        n_bouts,n_groups,results_behavior(ns).mismatch_A,results_behavior(ns).mismatch_B);
end



%% PLOT BEHAVIOR-MATCHED NULL DISTRIBUTIONS
figure('Color','w','Position',[100 100 1100 650])
tiledlayout(2,4,'TileSpacing','compact','Padding','compact')

for ns = 1:numel(results_behavior)
    nexttile; hold on
    if isempty(results_behavior(ns).r_raw), continue; end

    r_null = results_behavior(ns).r_shuffle_behavior_raw;
    r_null = r_null(isfinite(r_null));

    histogram(r_null,40,'Normalization','probability',...
        'FaceColor',[.4 .7 .8],'EdgeColor','none');
    xline(results_behavior(ns).r_null_mean,'k--','LineWidth',1.5);
    xline(results_behavior(ns).r_raw,'r-','LineWidth',2);

    title(sprintf('Session %d | p=%.4g',ns,results_behavior(ns).p_behavior_raw))
    xlabel('Raw delta correlation (r)')
    ylabel('Probability')
    box off
end

sgtitle(sprintf('%s-matched bout shuffling',variable_to_match))


%% GLOBAL LOCOMOTION-MATCHED TEST - ANIMAL-PAIR WEIGHTED
animal_number = [1 2 3 4 4 5 5];
animals = unique(animal_number);
variable_to_match = results_behavior(1).variable;

r_observed = [results_behavior.r_raw];
r_null = [results_behavior.r_shuffle_behavior_raw]; % n_shuffle x 7 sessions
assert(numel(r_observed)==numel(animal_number),'Animal mapping mismatch');
assert(size(r_null,2)==numel(r_observed),'Null matrix mismatch');
assert(all(isfinite(r_observed)) && all(isfinite(r_null(:))),'Nonfinite correlations');
assert(all(strcmp({results_behavior.variable},variable_to_match)),'Mixed matching variables');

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
p_global_behavior = (sum(z_global_null>=z_global_observed)+1)/(numel(z_global_null)+1);

% Excess correlation in Fisher-z units
delta_z_behavior = z_animal_observed-mean(z_animal_null,1);
delta_z_global_behavior = mean(delta_z_behavior);

fprintf('\nGLOBAL %s-MATCHED CONTROL\n',upper(variable_to_match));
fprintf('Animal pairs: %d | Sessions: %d\n',numel(animals),numel(results_behavior));
fprintf('Observed mean Fisher z: %.3f\n',z_global_observed);
fprintf('Null mean Fisher z: %.3f\n',mean(z_global_null));
fprintf('Excess Fisher z: %.3f\n',delta_z_global_behavior);
fprintf('Global permutation p: %.5f\n',p_global_behavior);

% GLOBAL LOCOMOTION-MATCHED NULL
figure('Color','w','Position',[200 200 550 400]); hold on
histogram(z_global_null,40,'Normalization','probability',...
    'FaceColor',[.6 .6 .6],'EdgeColor','none');
xline(z_global_observed,'r-','LineWidth',2);
xline(mean(z_global_null),'k--','LineWidth',1.5);
xlabel('Animal-weighted interbrain correlation (Fisher z)')
ylabel('Probability')
title(sprintf('%s-matched control | p = %.4g',...
    ucfirstLocal(variable_to_match),p_global_behavior))
box off

function s = ucfirstLocal(s)
    s = char(s);
    s(1) = upper(s(1));
end




% Global statistic: equal weight to each animal pair
z_global_observed = mean(z_animal_observed);
z_global_null = mean(z_animal_null,2);

% One-sided global surrogate p-value
p_global = (sum(z_global_null>=z_global_observed)+1)/(numel(z_global_null)+1);

% Excess correlation, in Fisher-z units
delta_z = z_animal_observed-mean(z_animal_null,1);
delta_z_global = mean(delta_z);


%% BEHAVIOR MATCHING QUALITY - GROUPED VS UNGROUPED

fields_grouped = {'mismatch_A','mismatch_B','mismatch_joint'};
fields_ungrouped = {'mismatch_A_ungrouped','mismatch_B_ungrouped','mismatch_joint_ungrouped'};
fields_reduction = {'mismatch_A_reduction_pct','mismatch_B_reduction_pct','mismatch_joint_reduction_pct'};
labels = {'Animal A','Animal B','Joint A+B'};

figure('Color','w','Position',[100 100 1200 400])
tiledlayout(1,3,'TileSpacing','compact','Padding','compact')

for k = 1:3
    m_grouped = [results_behavior.(fields_grouped{k})];
    m_ungrouped = [results_behavior.(fields_ungrouped{k})];
    reduction = [results_behavior.(fields_reduction{k})];

    nexttile; hold on
    for ns = 1:numel(m_grouped)
        plot([1 2],[m_ungrouped(ns) m_grouped(ns)],'-','Color',[.7 .7 .7],'LineWidth',1.5);
    end
    scatter(ones(size(m_ungrouped)),m_ungrouped,55,'k','filled');
    scatter(2*ones(size(m_grouped)),m_grouped,55,'b','filled');

    xlim([.65 2.35])
    xticks([1 2])
    xticklabels({'Ungrouped','Grouped'})
    if k==3
        ylabel('Mean mismatch (standardized units)')
    else
        ylabel('Mean absolute mismatch (original units)')
    end
    title(sprintf('%s | Reduction: %.1f%%',labels{k},mean(reduction,'omitnan')))
    box off
end
sgtitle(sprintf('%s-matched bout shuffling',variable_to_match))


%% BEHAVIOR-MATCHED NULL DISTRIBUTIONS - PER ANIMAL PAIR

nAnimals = numel(animals);
r_animal_observed = tanh(z_animal_observed);
r_animal_null = tanh(z_animal_null);
r_animal_null_mean = tanh(mean(z_animal_null,1,'omitnan'));
p_animal_behavior = nan(nAnimals,1);

figure('Color','w','Position',[100 100 1100 650])
tiledlayout(2,3,'TileSpacing','compact','Padding','compact')

for a = 1:nAnimals
    nexttile; hold on

    r_null = r_animal_null(:,a);
    r_null = r_null(isfinite(r_null));
    r_obs = r_animal_observed(a);

    if isempty(r_null) || ~isfinite(r_obs), continue; end

    % One-sided permutation p-value
    p_animal_behavior(a) = ...
        (sum(r_null>=r_obs)+1)/(numel(r_null)+1);

    histogram(r_null,40,'Normalization','probability',...
        'FaceColor',[.4 .7 .8],'EdgeColor','none');

    xline(r_animal_null_mean(a),'k--','LineWidth',1.5);
    xline(r_obs,'r-','LineWidth',2);

    title(sprintf('Animal pair %d | p=%.4g',...
        animals(a),p_animal_behavior(a)))
    xlabel('Interbrain delta correlation (r)')
    ylabel('Probability')
    box off
    set(gca,'FontSize',11,'TickDir','out')
end

% Global animal-weighted distribution in the last panel
nexttile; hold on

histogram(tanh(z_global_null),40,'Normalization','probability',...
    'FaceColor',[.6 .6 .6],'EdgeColor','none');

xline(tanh(mean(z_global_null)),'k--','LineWidth',1.5);
xline(tanh(z_global_observed),'r-','LineWidth',2);

title(sprintf('All animal pairs | p=%.4g',p_global_behavior))
xlabel('Interbrain delta correlation (r)')
ylabel('Probability')
box off
set(gca,'FontSize',11,'TickDir','out')

sgtitle(sprintf('%s-matched bout shuffling',variable_to_match))

% SUMMARY TABLE

summary_animal_behavior = table(animals(:),...
    r_animal_observed(:),r_animal_null_mean(:),...
    r_animal_observed(:)-r_animal_null_mean(:),...
    delta_z_behavior(:),p_animal_behavior,...
    'VariableNames',{'AnimalPair','Observed_r','Null_r',...
    'Excess_r','Excess_FisherZ','P_value'});

disp(summary_animal_behavior)

%% BEHAVIOR MATCHING QUALITY - PER ANIMAL PAIR

animal_number = [1 2 3 4 4 5 5];
animals = unique(animal_number);
nAnimals = numel(animals);

fields_grouped = {'mismatch_A','mismatch_B','mismatch_joint'};
fields_ungrouped = {'mismatch_A_ungrouped','mismatch_B_ungrouped',...
                    'mismatch_joint_ungrouped'};
labels = {'Animal A','Animal B','Joint A+B'};

grouped_animal = nan(nAnimals,3);
ungrouped_animal = nan(nAnimals,3);
reduction_animal = nan(nAnimals,3);

figure('Color','w','Position',[100 100 1200 400])
tiledlayout(1,3,'TileSpacing','compact','Padding','compact')

for k = 1:3
    m_grouped = [results_behavior.(fields_grouped{k})];
    m_ungrouped = [results_behavior.(fields_ungrouped{k})];

    assert(numel(m_grouped)==numel(animal_number),...
        'Session mapping mismatch');

    % Average repeated sessions within each animal pair
    for a = 1:nAnimals
        sel = animal_number==animals(a) & ...
              isfinite(m_grouped) & isfinite(m_ungrouped);

        if ~any(sel), continue; end

        grouped_animal(a,k) = mean(m_grouped(sel));
        ungrouped_animal(a,k) = mean(m_ungrouped(sel));

        if ungrouped_animal(a,k)>0
            reduction_animal(a,k) = 100*(1-...
                grouped_animal(a,k)/ungrouped_animal(a,k));
        end
    end

    nexttile; hold on

    % Individual animal pairs
    for a = 1:nAnimals
        plot([1 2],[ungrouped_animal(a,k) grouped_animal(a,k)],...
            '-','Color',[.7 .7 .7],'LineWidth',1.5);
    end

    scatter(ones(nAnimals,1),ungrouped_animal(:,k),55,'k','filled');
    scatter(2*ones(nAnimals,1),grouped_animal(:,k),55,'b','filled');

    % Population mean
    plot([1 2],[mean(ungrouped_animal(:,k),'omitnan'),...
                mean(grouped_animal(:,k),'omitnan')],'-o',...
        'Color','k','LineWidth',3,'MarkerFaceColor','k',...
        'MarkerSize',8);

    xlim([.65 2.35])
    xticks([1 2])
    xticklabels({'Ungrouped','Grouped'})

    if k==3 && strcmpi(match_mode,'both')
        ylabel('Mean mismatch (standardized units)')
    else
        ylabel('Mean absolute mismatch (original units)')
        if k==3 && ~strcmpi(match_mode,'mean')
            ylabel('Mean mismatch (standardized units)')
        end
    end

    title(sprintf('%s | Reduction: %.1f%%',labels{k},...
        mean(reduction_animal(:,k),'omitnan')))
    box off
    set(gca,'FontSize',12,'TickDir','out')
end

sgtitle(sprintf('%s-matched bout shuffling',variable_to_match))

% SUMMARY - MISMATCH REDUCTION PER ANIMAL PAIR

summary_reduction_animal = table(animals(:),...
    reduction_animal(:,1),reduction_animal(:,2),...
    reduction_animal(:,3),...
    'VariableNames',{'AnimalPair','Reduction_A_pct',...
    'Reduction_B_pct','Reduction_joint_pct'});

disp(summary_reduction_animal)

fprintf('\nMismatch reduction across animal pairs (mean +/- SD)\n')
for k = 1:3
    fprintf('%s: %.2f +/- %.2f %%\n',labels{k},...
        mean(reduction_animal(:,k),'omitnan'),...
        std(reduction_animal(:,k),'omitnan'));
end


%%


function group = makeMatchedGroups(X,n_groups)
    n = size(X,1);
    group = zeros(n,1);
    target = floor(n/n_groups)*ones(1,n_groups);
    target(1:mod(n,n_groups)) = target(1:mod(n,n_groups))+1;
    remaining = (1:n)';

    for g = 1:n_groups-1
        % Start from the most peripheral remaining bout
        center = mean(X(remaining,:),1);
        d = sum((X(remaining,:)-center).^2,2);
        [~,k] = max(d);
        seed = remaining(k);

        % Group with nearest bouts in joint behavioral space
        d = sum((X(remaining,:)-X(seed,:)).^2,2);
        [~,order] = sort(d);
        members = remaining(order(1:target(g)));

        group(members) = g;
        remaining = remaining(~ismember(remaining,members));
    end
    group(remaining) = n_groups;
end


function [A,B] = getBoutBehaviorFeature(pb,varname,n_bouts)
    names = string(pb.variable_names);
    ivar = find(strcmpi(names,varname),1);
    assert(~isempty(ivar),'Selected variable not found in variable_names');
    V = pb.vars_by_animal;
    nv = numel(names);

    if isstruct(V) && isscalar(V) && ...
            all(isfield(V,{'tracking_animal_pos','tracking_partner_pos'}))
        A = readAnimalVariable(V.tracking_animal_pos,varname,ivar,n_bouts,nv);
        B = readAnimalVariable(V.tracking_partner_pos,varname,ivar,n_bouts,nv);

    elseif isstruct(V) && numel(V)==2
        A = readAnimalVariable(V(1),varname,ivar,n_bouts,nv);
        B = readAnimalVariable(V(2),varname,ivar,n_bouts,nv);

    elseif iscell(V) && numel(V)==2
        A = readAnimalVariable(V{1},varname,ivar,n_bouts,nv);
        B = readAnimalVariable(V{2},varname,ivar,n_bouts,nv);

    elseif isnumeric(V) && ndims(V)==3
        if size(V,1)==n_bouts && size(V,2)==nv && size(V,3)==2
            A = V(:,ivar,1); B = V(:,ivar,2);
        elseif size(V,1)==n_bouts && size(V,2)==2 && size(V,3)==nv
            A = V(:,1,ivar); B = V(:,2,ivar);
        elseif size(V,1)==2 && size(V,2)==n_bouts && size(V,3)==nv
            A = V(1,:,ivar); B = V(2,:,ivar);
        else
            error('Unsupported numeric vars_by_animal dimensions');
        end

    else
        error('Unsupported vars_by_animal layout: %s',class(V));
    end

    A = double(A(:));
    B = double(B(:));
    assert(numel(A)==n_bouts && numel(B)==n_bouts,...
        'Behavioral variable must have exactly one value per animal per bout');
end

function x = readAnimalVariable(S,varname,ivar,n_bouts,nv)
    if istable(S)
        j = find(strcmpi(string(S.Properties.VariableNames),varname),1);
        assert(~isempty(j),'Variable missing from animal table');
        x = S{:,j};
    elseif isstruct(S)
        fields = fieldnames(S);
        j = find(strcmpi(fields,varname),1);
        assert(~isempty(j),'Variable missing from animal struct');
        x = S.(fields{j});
    elseif isnumeric(S)
        if isvector(S) && numel(S)==n_bouts
            x = S;
        elseif size(S,1)==n_bouts && size(S,2)==nv
            x = S(:,ivar);
        elseif size(S,1)==nv && size(S,2)==n_bouts
            x = S(ivar,:);
        else
            error('Unsupported animal variable array dimensions');
        end
    else
        error('Unsupported animal variable type: %s',class(S));
    end
end