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
% overal_correlation_time     = [-1 2];
overal_correlation_time     = [-5 10];
% overal_correlation_time     = [-2 4]; 

overal_correaltions = [];

animal_number = [1 2 3 4 4 5 5];

behaviors_BL      = {'CC','CB','CD','Escape','Evasion','Pin','Pounce_B','Pounce_A','Boxing','Rearing','Grooming','Sniffing','Scratch','Pounce_Ai','Pounce_Bi','Bite'};

r_sel = [];
p_sel = [];

for ns=1:numel(mi_structure)

    disp(ns)

    psth_time = mi_structure(ns).psth_time;
    psth_zscored   = mi_structure(ns).psth_zscored;
    playbout_table = mi_structure(ns).play_bouts_table; 
    partners = unique(behavior_structure(ns).Behavior.Animal);

                % BEHAVIOR-REGRESSED INTERBRAIN CORRELATION %

                time_sel = psth_time>=overal_correlation_time(1) & psth_time<=overal_correlation_time(2);
                delta_A = reshape(psth_zscored(1,:,:),[],size(psth_zscored,3));
                delta_B = reshape(psth_zscored(2,:,:),[],size(psth_zscored,3));
                delta_A = delta_A(:,time_sel);
                delta_B = delta_B(:,time_sel);

                    bout_onsets = playbout_table(:,1);
                    t_abs = bout_onsets + reshape(psth_time(time_sel),1,[]);
                    valid_time = true(size(t_abs));
                    [~,order] = sort(bout_onsets);
                    
                    for k = 1:numel(order)-1
                        i = order(k); j = order(k+1);
                        overlap_start = bout_onsets(j)+overal_correlation_time(1);
                        overlap_end = bout_onsets(i)+overal_correlation_time(2);
                        if overlap_start < overlap_end
                            cut = (overlap_start+overlap_end)/2;
                            valid_time(i,:) = valid_time(i,:) & t_abs(i,:)<cut;
                            valid_time(j,:) = valid_time(j,:) & t_abs(j,:)>=cut;
                        end
                    end

%
    rats_regressors = {};
        for b_i = 1:numel(behaviors_BL)

            all_behaviors = behavior_structure(ns).Behavior.Type  ;
              
               
            sel = ismember(all_behaviors , behaviors_BL{b_i}); 
            
            beh_start= []; beh_end = [];
            beh_start = behavior_structure(ns).Behavior.Start(sel);
            beh_end   = behavior_structure(ns).Behavior.End(sel)  ;
    
            regressor=[];
            for pb_i = 1:size(playbout_table,1)
    
                % playbout_i = psth_time + playbout_table(pb_i,1);
                % sel_behs = beh_start > playbout_i(1) & beh_end < playbout_i(end);  
                % sel_behs = beh_start < playbout_i(end) & beh_end > playbout_i(1);

                playbout_i = t_abs(pb_i,:);
                sel_behs = beh_start < playbout_i(end) & beh_end > playbout_i(1);
    
                aux_regressor = [];
                to_sel = find(sel_behs);
                for b_i_instances = 1:numel(to_sel)
                    aux_regressor (b_i_instances,:) = playbout_i > beh_start(to_sel(b_i_instances)) & playbout_i < beh_end(to_sel(b_i_instances));  
                end
    
                % aux_regressor = sum(aux_regressor,1);
                aux_regressor = double(sum(aux_regressor,1)>0);
    
                if isempty(find(sel_behs))
                    regressor = [regressor ; zeros([1, numel(playbout_i)])];
                elseif numel(aux_regressor) > 1
                    regressor = [regressor ; aux_regressor];
                end
                
                
            end     

            % rats_regressors{b_i} = regressor;
            % regressor = logical(regressor);
            regressor = logical(regressor) & valid_time;

            delta_A_beh_sel = delta_A(:); delta_A_beh_sel = delta_A_beh_sel(regressor(:));
            delta_B_beh_sel = delta_B(:); delta_B_beh_sel = delta_B_beh_sel(regressor(:)); 


            if ~isempty(delta_A_beh_sel)
                [r_sel(ns,b_i),p_sel(ns,b_i)] = corr(delta_A_beh_sel,delta_B_beh_sel,'Type','Pearson','Rows','complete');
            else
                r_sel(ns,b_i) = NaN;
                p_sel(ns,b_i) = NaN;
            end

        end
          
end


%% BARPLOT - Pooled correlations per behavioral category (Mean ± STD)

group_mean = nan(1,4);
group_std = nan(1,4);
group_n = zeros(1,4);

for g = 1:4
    values = pooled_R(pooled_groups==group_positions(g));
    group_mean(g) = mean(values,'omitnan');
    group_std(g) = std(values,0,'omitnan');
    group_n(g) = numel(values);
end

figure('Color','w','Position',[200 200 700 450]); hold on

bh = bar(group_positions,group_mean,0.5,...
    'FaceColor','flat','EdgeColor','none');

bh.CData = [0.20 0.65 0.30;
            0.55 0.80 0.55;
            0.40 0.40 0.40;
            0.70 0.70 0.70];


yline(0,'k--')
ylim([-0.5 1])
xlim([0.3 6.1])
xticks(group_positions)
xticklabels(group_names)
xtickangle(30)
ylabel("Pearson's r")
title('Interbrain correlation by behavioral category')
box off
set(gca,'FontSize',12,'TickDir','out')




%% TWO-FACTOR LINEAR MIXED-EFFECTS MODEL
% All behavior-specific correlations retained, no averaging

group_positions = [1 2.3 4.1 5.4];
group_names = {'Play asymmetric','Play rest','Non-play asymmetric','Non-play rest'};
play_levels = ["Play","Play","NonPlay","NonPlay"];
sym_levels = ["Asymmetric","Rest","Asymmetric","Rest"];

% Same animal pair may appear in multiple recordings
animal_number = [1 2 3 4 4 5 5];
assert(numel(animal_number)==size(R,1),'Check animal_number against R rows')

correlation = [];
group_id = [];
animal_pair = [];
play_status = strings(0,1);
symmetry = strings(0,1);

for s = 1:size(R,1)
    for g = 1:4
        r = R(s,group_idx{g});
        r = r(isfinite(r) & abs(r)<1);
        n = numel(r);
        correlation = [correlation; r(:)];
        group_id = [group_id; repmat(g,n,1)];
        animal_pair = [animal_pair; repmat(animal_number(s),n,1)];
        play_status = [play_status; repmat(play_levels(g),n,1)];
        symmetry = [symmetry; repmat(sym_levels(g),n,1)];
    end
end

T = table(correlation,atanh(correlation),group_id,...
    categorical(play_status,["Play","NonPlay"]),...
    categorical(symmetry,["Asymmetric","Rest"]),...
    categorical(animal_pair),...
    'VariableNames',{'PearsonR','FisherZ','GroupID','PlayStatus','Symmetry','AnimalPair'});



% MIXED-EFFECTS MODEL
lme = fitlme(T,'FisherZ ~ PlayStatus*Symmetry + (1|AnimalPair)');

disp(lme)
disp(anova(lme))

% BUILD CONTRASTS FROM THE MODEL DESIGN MATRIX
% This avoids depending on the order of coefficient names

X = designMatrix(lme,'Fixed');

iPA = find(T.PlayStatus=='Play' & T.Symmetry=='Asymmetric',1);
iPR = find(T.PlayStatus=='Play' & T.Symmetry=='Rest',1);
iNA = find(T.PlayStatus=='NonPlay' & T.Symmetry=='Asymmetric',1);
iNR = find(T.PlayStatus=='NonPlay' & T.Symmetry=='Rest',1);

assert(all(~cellfun(@isempty,{iPA,iPR,iNA,iNR})),'One or more groups have no data')

xPA = X(iPA,:);
xPR = X(iPR,:);
xNA = X(iNA,:);
xNR = X(iNR,:);

% MAIN EFFECTS AND INTERACTION
% Equal-weight marginal comparisons of the four categories

H_play = (xPA+xPR-xNA-xNR)/2;
H_symmetry = (xPA+xNA-xPR-xNR)/2;
H_interaction = (xPA-xNA)-(xPR-xNR);

p_play = coefTest(lme,H_play);
p_symmetry = coefTest(lme,H_symmetry);
p_interaction = coefTest(lme,H_interaction);

% Overall four-category effect (3 degrees of freedom)
H_overall = [xPR-xPA; xNA-xPA; xNR-xPA];
p_overall = coefTest(lme,H_overall);

fprintf('\n===== TWO-FACTOR MIXED-EFFECTS MODEL =====\n')
fprintf('Overall category effect: p = %.5f\n',p_overall)
fprintf('Play vs Non-play:       p = %.5f\n',p_play)
fprintf('Asymmetric vs Rest:     p = %.5f\n',p_symmetry)
fprintf('Play x Symmetry:        p = %.5f\n',p_interaction)

% SIMPLE-EFFECT POSTHOC TESTS
% Compare play and non-play within each behavioral pattern,
% and asymmetric and rest within each play status

contrast_names = {
    'Play vs Non-play | Asymmetric'
    'Play vs Non-play | Rest'
    'Asymmetric vs Rest | Play'
    'Asymmetric vs Rest | Non-play'
};

H = [xPA-xNA;
     xPR-xNR;
     xPA-xPR;
     xNA-xNR];

p_posthoc = nan(4,1);
for i = 1:4
    p_posthoc(i) = coefTest(lme,H(i,:));
end

% Bonferroni correction across the four simple-effect comparisons
p_adjusted = min(p_posthoc*4,1);

posthoc_results = table(string(contrast_names),p_posthoc,p_adjusted,...
    'VariableNames',{'Comparison','P_uncorrected','P_Bonferroni'});

fprintf('\n===== POSTHOC COMPARISONS =====\n')
disp(posthoc_results)