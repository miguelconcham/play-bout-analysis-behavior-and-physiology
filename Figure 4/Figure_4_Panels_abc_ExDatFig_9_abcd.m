% Author: Matias Mugnaini
%%  Based on NeuronalResponse_AcrossAreas_DRbased_CoModulation_Warped_v4.m
%%  Matias Mugnaini 

%% load table

saving_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\DataSets\Analysis results\Theta psth';

load([saving_folder,'\delta_all_neurons_v2.mat'],'all_neurons');
all_neurons_TD = all_neurons;
all_neurons.area(ismember(all_neurons.area, {'isRT'}))  =     {'isRt'  };
all_neurons_TD.DeltaPartner1                            = all_neurons.Partner1;
all_neurons_TD.DeltaPartner2                            = all_neurons.Partner2;
all_neurons_TD.DeltaEntireSession                       = all_neurons.EntireSession;
all_neurons_TD.DeltaPlay                                = all_neurons.Play;
all_neurons_TD.DeltaPrePlay                             = all_neurons.PrePlay;
all_neurons_TD.Exited                                   = nan(size(all_neurons_TD,1),1);
all_neurons_TD.Inhibited                                = nan(size(all_neurons_TD,1),1);

sum(ismember(all_neurons_TD.session,'B4S2 0825 Single') & all_neurons_TD.DeltaEntireSession.PPCPval<0.01 & (all_neurons_TD.DeltaEntireSession.PreferedAngle>pi/2 | all_neurons_TD.DeltaEntireSession.PreferedAngle<-pi/2))


%%
alpha_level = 0.01;
non_entrained_level = 0.1;
non_entrained = all_neurons_TD.DeltaEntireSession.PPCPval>non_entrained_level;
entrained_cells = all_neurons_TD.DeltaEntireSession.PPCPval<alpha_level;
trough_cells = (all_neurons_TD.DeltaEntireSession.PreferedAngle<-pi/2 |  all_neurons_TD.DeltaEntireSession.PreferedAngle>pi/2) & entrained_cells;
real_peak = ~(all_neurons_TD.DeltaEntireSession.PreferedAngle<-pi/2 |  all_neurons_TD.DeltaEntireSession.PreferedAngle>pi/2) & entrained_cells;

[modulated_play,exited_play,inhibited_play,exited_non_play,inhibited_non_play,modulated_non_play,all_neurons_TD] = load_modulated_play();

session_and_id = all_neurons_TD (:,{'session', 'cluster_id', 'depth','ch'});

%% PARAMETERS

n_cat={'good','mua'};   % Cluster type  
ca=1;
sigma2=4;       % for shade plot smoothness
lim=5;
hist_ed = [-lim lim];
histogram_edges=hist_ed;
bin_size        = 0.2;
    bins=diff(histogram_edges)/bin_size;


post_onset=1; titlepostorpre='Post-Onset';% 1 if you want to evaluate the period posterior to the onset
% post_onset=0; titlepostorpre='Pre-Onset';

bins_to_eval=5; % use 10 for bin_size = 0.1; 5 for bin_size = 0.2

wrap_bins=10;

rat_to_plot=1;
pick_partner=2; % 2, 3 or 4

PlayBout=1; % Choose 1 if you want PlayBouts, 0 for individual behaviors
playbout_tittle='PlayBout';save_responses=1;
beh_to_plot='Pounce_A';
length_duration_threshold=0.25;

thebehaviors = 'PBP';
short_beh_list=0;


redundancies=1;


B1D1 = [1 2 3];
B1S3 = [4 5 6];
B2S2 = [7 8 9];
B3D2 = 10;

%%%%%%%%%%%%%%%%%%%%%%%% %%%%%%%%%%%%%%%%%CHECK THISSSSSS
B4D4 = [11 11] ; %   0 if medial 1 if lateral %% Dual 4rd Batch Probe 1
B4S2 = [12 12];                              %% Single 4rd Batch Probe 1

thisrat=[ 1 2 3 4 5 6 7 8 9 10 12 12 ];
MorL = {'_','_','_',  '_','_','_', '_','_','_',  '_','Med','Lat'};
probes=[              1 1 1 1 1  1 1 1 1 0  3 1  1 1 1  1 3  ]; %    3 is medial and 1 is lateral     for B4S2, oposite if it is B4D4


IsItAttack=[0 0];
pre_beh_event=1;

categories_play=[1 2 3 4 5 6 7 8 9  ]; % 
categories_non_play=[10 11 12 13 14 15 16  ];
categories = categories_play;

pval_th = 0.05/numel(categories);

behaviors_BL={'CC','CB','CD','Escape','Evasion','Pin','Pounce_B','Pounce_A','Boxing','Rearing','Grooming','Sniffing','Scratch','Pounce_Ai','Pounce_Bi','Bite'}; %% 

behaviors2check = behaviors_BL;

%%

exp_info = readtable('\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\Experiments_info.csv');

behavior_files = dir('*.txt');

mixed_combinations_cell = cell(5,4);
your_area={'SupCol','DLPAG','LPAG','VLPAG','DR'};
play_betas={};
            nonplay_betas={};

            mats =[];
            mat_sig_betas=[];
            indexes_areas=[];
            exc_or_inh_indx = [];
            play_sel = [];
            mats_NE = [];
            mats_Pk = [];
            mats_Th = [];
            mats_mod_play = [];
            mats_mod_non_play = [];

            AvFR_sensitivity = [];
            session_id_full_sensitivity = [];

            full_play_specificity = [];

for areas_id = 1:numel (your_area)

    area_n = find(ismember({'SupCol','DLPAG','LPAG','VLPAG','DR'},your_area{areas_id}));

            full_zscore = [];
            full_zscore_off = [];
            full_zscore_warp = [];
            full_zscore_warp_sh = [];
            full_FR = [];
            full_BL = [];
            full_COV = [];
            full_WF = [];
            full_WF_long = [];
            full_dyn_res= [];
            full_pie_exc= [];
            full_pie_inh= [];
            full_clusterID = [];

            full_indexes_onset = [];
            full_indexes_offset = [];

            full_sig_betas=[];
                        
            full_mat_exc=[];
            full_mat_inh=[];
            full_mat_all=[];
            full_is_play = [];

            full_depth=[];

            full_non_entrained=[];
            full_peak=[];
            full_through=[];
            full_modulated_play=[];

            AvFR_full=[];
            session_id_full=[];

full_modulated_non_play=[];

depth=[];

bins_this_area = cell(wrap_bins,1) ;

    
    bf_i=1;
    for bf = thisrat 
    
        aux_mydate=behavior_files(bf).name(6:9);
        ani_ID=behavior_files(bf).name(1:4);

        if str2double(behavior_files(bf).name(2))>3
            mydate=['2024' aux_mydate];
        else
            mydate=['2023' aux_mydate];
        end

        path='\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\Responses_Matrix\ModelCriterion\';


                load([path 'ResponsesMatrix_PPB_p1andp2_' num2str(length_duration_threshold) 's_' playbout_tittle '_' mydate '_' behavior_files(bf).name(1:4) '_' MorL{bf_i} '.mat'],"initial_cluster","AREAS","RM_areas","all_psth_zscore", ...
                    "pre_onset","post_onset","pre_offset","post_offset","all_psth_zscore_offset","all_features","all_this_psth","this_psth_shuffled","est_full","pval_full","mod_wrap", ...
                    "good_clusters","depth_or_Chn","all_psth_FR","all_psth_FR_offset","AvFR","av_FR_nonbehavior","width_ms","COV","width_ms_long","mean_wf","est","pval","Criterion","dev_test_p")

        
        depth = depth_or_Chn;

                        %% Select your area and its limits
    

                        areas={};    
                        if strcmp(ani_ID,'B1D1')
                            if bf_i > 12 & bf_i < 16
                                ratID={'Batch1Dual1'};probe=probes(bf_i);probe_area='mPFC';
                            else
                                ratID={'Batch1Dual1'};probe=probes(bf_i);probe_area='PAG';
                            end
                        elseif strcmp(ani_ID,'B1S3')
                            ratID={'Batch1Single3'};probe=probes(bf_i);probe_area='PAG';
                        elseif strcmp(ani_ID,'B2S2')
                            ratID={'Batch2Single2'};probe=probes(bf_i);probe_area='PAG';
                        elseif strcmp(ani_ID,'B3D2')
                            ratID={'Batch3Dual2'};probe=probes(bf_i);probe_area='PAG';
                        elseif strcmp(ani_ID,'B4S2')
                            if bf_i == 11
                                 ratID={'Batch4Single2'};probe=probes(bf_i);probe_area='PAG';
                            elseif bf_i == 12
                                ratID={'Batch4Single2'};probe=probes(bf_i);probe_area='PAG';
                            end
                        elseif strcmp(ani_ID,'B4D4')
                            if bf_i == 16
                                 ratID={'Batch4Dual4'};probe=probes(bf_i);probe_area='PAG';
                            elseif bf_i == 17
                                ratID={'Batch4Dual4'};probe=probes(bf_i);probe_area='PAG';
                            end
                        end

            [PAG_columns,available_AREAS,allareas] = take_PAG_area(ratID,probe,probe_area,[]);
        
        sel_area =[];

        sel_area=find(strcmp(available_AREAS,your_area{areas_id})) ;
    
            if sel_area==numel(available_AREAS)                
                init_area=PAG_columns(sel_area);
                end_area=max(depth);
                % end_area=3840;
            else
                init_area=PAG_columns(sel_area);
                end_area=PAG_columns(sel_area+1);
            end
        
            this_area_index = depth >= init_area & depth <= end_area;

        %% PEAK and THROUGH cells
        
        sel_session = strcmp(session_and_id{:,1}, behavior_files(bf).name(1:end-4));

        aux_goodClusters = [] ; aux_Depth = [] ; aux_session = [] ;
        aux_goodClusters = session_and_id{sel_session,2};
        aux_Depth = session_and_id{sel_session,3};
        aux_Ch = session_and_id{sel_session,4};

        path2='\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\Responses_Matrix\ModelCriterion_Onset_Miguel\';

        
        load([path2 'all_matched_tables.mat'])
        

        if bf == 12  %||  bf == 11 
            this_rat=all_matched_tables(:,6);

            idx = strfind(table2array(this_rat)', depth_or_Chn);  % works for numeric arrays too

            sel=all_matched_tables(idx:idx+numel(depth_or_Chn)-1,1);
            sel_session = table2array(sel);
            non_entrained_thisrat = non_entrained(sel_session); 
            all_neurons_TD.cluster_id(sel_session)
            trough_cells_thisrat  = trough_cells (sel_session);     
            real_peak_thisrat     = real_peak    (sel_session); 
             modulated_play_thisrat =  modulated_play(sel_session);
             modulated_non_play_thisrat = modulated_non_play(sel_session);

        else

            [new_aux_Depth,ord_by_depth] = sort(aux_Depth);
    
            aux_session = session_and_id{ord_by_depth,1};
            aux_goodClusters = aux_goodClusters(ord_by_depth);
            aux_Depth = aux_Depth(ord_by_depth);
    
            sel_goodClusters = aux_goodClusters==good_clusters';
            double_CHECK =     aux_Depth==depth_or_Chn';
    
            if ~all(double_CHECK) & ~all(sel_goodClusters)
                display('WARNING of mismatch')
            end
            non_entrained_thisrat = non_entrained(sel_session);             non_entrained_thisrat = non_entrained_thisrat(ord_by_depth);
            trough_cells_thisrat  = trough_cells (sel_session);             trough_cells_thisrat  = trough_cells_thisrat (ord_by_depth); 
            real_peak_thisrat     = real_peak    (sel_session);             real_peak_thisrat     = real_peak_thisrat    (ord_by_depth);       
             modulated_play_thisrat =  modulated_play(sel_session);         modulated_play_thisrat = modulated_play_thisrat(ord_by_depth);
             modulated_non_play_thisrat = modulated_non_play(sel_session);  modulated_non_play_thisrat = modulated_non_play_thisrat(ord_by_depth);

        end      
    
            %%


            session_id_full = [session_id_full this_area_index(this_area_index)*bf]; 

            AvFR_full = [AvFR_full AvFR(this_area_index)];

            heatmap_values_exc  = est_full > 0 & pval_full < pval_th;
            heatmap_values_inh  = est_full < 0 & pval_full < pval_th;
            heatmap_values_all  = pval_full < pval_th;

            significant_betas_sel = heatmap_values_exc | heatmap_values_inh;
            significant_betas     = est_full;
            significant_betas(~significant_betas_sel) = NaN;

            indx_exc = any (heatmap_values_exc,2);
            indx_inh = any (heatmap_values_inh,2);

            full_mat_exc=[full_mat_exc; heatmap_values_exc(this_area_index,:)];
            full_mat_inh=[full_mat_inh; heatmap_values_inh(this_area_index,:)];
            full_mat_all=[full_mat_all; heatmap_values_all(this_area_index,:)];

            full_depth  =[full_depth; depth(this_area_index)'];

            full_sig_betas=[full_sig_betas; significant_betas(this_area_index,:)];

            full_non_entrained=       [full_non_entrained ; non_entrained_thisrat(this_area_index)];
            full_peak=                [full_peak ; real_peak_thisrat(this_area_index)];
            full_through=             [full_through ; trough_cells_thisrat(this_area_index)];
            full_modulated_play     = [full_modulated_play ; modulated_play_thisrat(this_area_index)];
            full_modulated_non_play = [full_modulated_non_play ; modulated_non_play_thisrat(this_area_index)];


            %% Deviance
                                play_models    = [ 1 2 3 4 ];
                                nonplay_models = [ 1 5 6 7 ];
                                
                                deviance=[];
                                model_aic_mat = false(numel(Criterion),numel(Criterion{1}));
                                for i = 1:numel(Criterion)
                                    for j= 1:numel(Criterion{1})
                                
                                        if j ==1
                                            deviance(i,j)=Criterion{i}{j};
                                        else
                                            deviance(i,j)=Criterion{i}{j}.deviance;
                                        end
                                    end
                                    deviance_array = deviance(i,:);
                                    number_of_param = [0 1 2 sum(est{i}{4}~=0)-1];
                                    [p_val_matrix, best_model]= assign_lower_deviance(deviance_array(play_models), number_of_param, 0.05);
                                    model_aic_mat(i,best_model)= true;
                                    
                                    number_of_param2 = [0 1 2 sum(est{i}{7}~=0)-1];
                                    [p_val_matrix, best_model]= assign_lower_deviance_nonplay(deviance_array(nonplay_models), number_of_param2, 0.05);
                                    if best_model ~= 1
                                        model_aic_mat(i,best_model+3)= true;
                                    end
                                
                                end

                                is_play = any(model_aic_mat(:,play_models(2:end)),2);

                                full_is_play = [full_is_play;is_play(this_area_index)];
                               

            %% %%%%%%%%%%%%%%%%% Warped play specificity %%%%%%%%%%%%%%%%% 
            %% Filtering both the non-modulated and the at least play responsive
            
            aux1=heatmap_values_exc(this_area_index,:);
            aux2=heatmap_values_inh(this_area_index,:);
            pre_sel_exc=find(aux1==1);
            pre_sel_inh=find(aux2==1);

            pre_matrix = zeros(size(aux1,1),size(aux2,2));
            pre_matrix(pre_sel_exc) = 1;
            pre_matrix(pre_sel_inh) = -1;

                    X_thisarea = pre_matrix(:,categories);
                    aux_X=X_thisarea;
                    aux_X(find(X_thisarea==-1))=1;
                    sel_cell_type = real_peak_thisrat;
                    aux3=is_play(this_area_index) & sel_cell_type(this_area_index);
                    sel_mod_0 = sum(aux_X,2)>0 & aux3;
                    X_thisarea_sel = X_thisarea(sel_mod_0,:);
                    variance_measure_mean_thisarea = 1 - mean(abs(X_thisarea_sel),2);
                    aux_depth = depth(this_area_index);
                    aux_depth_sel = aux_depth(sel_mod_0);
          
            sel_area2=find(strcmp(available_AREAS,your_area{areas_id})) ;

            if ~isempty(sel_area2)

                if sel_area2==numel(available_AREAS)
                    initial_area=PAG_columns(sel_area2);
                        ending_area=3840;
                else
                    initial_area=PAG_columns(sel_area2);
                    ending_area=PAG_columns(sel_area2+1);
                end
    

                    if ~isempty(aux_depth_sel)
                        values_per_bin={};
                        [values_per_bin, index, selected_idx] = estimate_wrapped_column_play_specificity(aux_depth_sel,  initial_area, ending_area,  wrap_bins, variance_measure_mean_thisarea');
                        output_bin = unique(index);
                        
                        if ~isempty(index)
                            for i = 1:numel(output_bin)

                               ind = output_bin(i);
                                
                               bins_this_area{ind} = [bins_this_area{ind}; values_per_bin{ind}'];
                                
                            end
                        end
                        
                    end
            end
            %%
    
            limit_day(bf_i)=numel(this_area_index);bf_i=bf_i+1;
                
    end

    acum=0;
    for bf2 = 1:numel(thisrat)
        limit_days(bf2)=acum+limit_day(bf2);
        acum=sum(limit_day(1:bf2));
    end
        
fntsize = 16;
  
%%



sel_exc=find(full_mat_exc==1);
sel_inh=find(full_mat_inh==1);
matrix = zeros(size(full_mat_exc,1),size(full_mat_exc,2));
matrix(sel_exc) = 1;
matrix(sel_inh) = -1;
mat=matrix;

mat_sig_betas = [mat_sig_betas; full_sig_betas];


mats_NE = [mats_NE ;full_non_entrained];
mats_Pk = [mats_Pk ;full_peak];
mats_Th = [mats_Th ;full_through];

mats_mod_play = [mats_mod_play ;full_modulated_play];
mats_mod_non_play = [mats_mod_non_play ;full_modulated_non_play];


mats = [mats; mat] ;
indx_area = ones(size(mat,1),1)*areas_id;
indexes_areas = [indexes_areas; indx_area];
play_sel = [play_sel; full_is_play];

AvFR_sensitivity = [AvFR_sensitivity; AvFR_full'];
session_id_full_sensitivity = [session_id_full_sensitivity; session_id_full'];
   
    aux_warpped_specificity=[];
    for k = 1:wrap_bins
        if ~isempty(bins_this_area{k})
            aux_warpped_specificity(k) = mean(bins_this_area{k},"omitmissing");
        else
            aux_warpped_specificity(k) = NaN;
        end
    end

    full_play_specificity = [full_play_specificity; aux_warpped_specificity'];

end

       %% Plot classification overlap

                SELF_name   = cellfun(@(X) strcat('Self-', X), behaviors2check, 'UniformOutput',false);    
                OTHER_name  = cellfun(@(X) strcat('Other-', X), behaviors2check, 'UniformOutput',false);
                all_names = [SELF_name,OTHER_name];
                behaviors2check4={};

        %%

        

        X = mats(:,categories);
        co_modulation_number2 = sum(~mats(:, 1:18)==0,2);

        X_Play_and_nonPlay = mats(:, [categories, categories_non_play]);
        X_other = mats(:,categories+16); %% For Other-driven behaviors
 
        % sel_mod = sum(X,2)>0; %%%%% Select MODULATED cells only
        aux_X=X;
        aux_X(find(X==-1))=1;
        sel_mod = sum(aux_X,2)>0 & play_sel; %%%%% Select MODULATED cells and play only
        co_modulation_number2 = co_modulation_number2(sel_mod);
        X_sel = X(sel_mod,:);
        indexes_areas_sel = indexes_areas(sel_mod);


        X_other_sel = X_other(sel_mod,:);

        mat_sig_betas_sel =mat_sig_betas(sel_mod,:);
        
        mats_NE_sel = mats_NE(sel_mod);
        mats_Pk_sel = mats_Pk(sel_mod);
        mats_Th_sel = mats_Th(sel_mod);

        mats_mod_play_sel = mats_mod_play(sel_mod);
        mats_mod_non_play_sel = mats_mod_non_play(sel_mod);
        X_sel_Play_and_nonPlay = X_Play_and_nonPlay(sel_mod,:);

        [coeff, score, latent, tsquared, explained] = pca(zscore(X_sel));

        scores_80prc=1:9;

        %% Sensitivity analysis for the influence of FR and Behavior events
        %  on the significance of the coefficients



                % FIRING RATE VS SIGNIFICANT RESPONSIVENESS, PER BEHAVIOR
                rho = nan(1,size(X,2));
                p = nan(1,size(X,2));
                n_resp = nan(1,size(X,2));
                
                for i = 1:size(X,2)
                    responsive = double(abs(X(sel_mod,i))>0);
                    fr = AvFR_sensitivity(sel_mod);
                    valid = isfinite(X(sel_mod,i)) & isfinite(fr);
                
                    n_resp(i) = sum(responsive(valid));
                    if numel(unique(responsive(valid)))<2, continue; end
                
                    [rho(i),p(i)] = corr(responsive(valid),fr(valid),...
                        'Type','Spearman','Rows','complete');
                end
                
                p_bonf = min(p*size(X,2),1);
                results_FR = table((1:size(X,2))',n_resp',rho',p_bonf',...
                    'VariableNames',{'Behavior_idx','N_responsive','Rho','P_Bonferroni'});
                disp(results_FR)



        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%% BEHAVIOR COUTNS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        file = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\Session_behavior_counts.mat';
        load(file,'session_behavior_counts');

        % Number of behavioral events across sessions
        figure('Position',[200 200 1100 450])
        boxplot(session_behavior_counts.N_total, ...
            categorical(session_behavior_counts.Behavior))
        ylabel('Number of events per session')
        xtickangle(45)
        box off
%%
        neuron_session = session_id_full_sensitivity;
                             
                                % BEHAVIORAL SAMPLING SENSITIVITY - 9 SELF PLAY BEHAVIORS

                                        % IMPORTANT: same order as the 9 columns of X
                                        behaviors = ["CC","CB","CD","Escape","Evasion","Pin","Pounce_B","Pounce_A","Boxing"];
                                        
                                        assert(size(X,2)==numel(behaviors),'Behavior columns do not match X');
                                        assert(numel(neuron_session)==size(X,1),'Neuron-session mapping does not match X');
                                        
                                        X_sub = X(sel_mod,:);
                                        session_sub = neuron_session(sel_mod);
                                        S = session_behavior_counts;
                                        T = table();
                                        
                                        for ns = unique(session_sub(:))'
                                            rows = session_sub==ns;
                                            n_cells = sum(rows);
                                        
                                            for b = 1:size(X_sub,2)
                                                ix = S.ns==ns & string(S.Behavior)==behaviors(b);
                                                if sum(ix)~=1
                                                    error('Missing or duplicated session/behavior: ns=%d | %s',ns,behaviors(b));
                                                end
                                        
                                                n_events = S.N_self(ix);
                                                duration = S.Duration_self_s(ix);
                                                v = X_sub(rows,b);
                                                n_valid = sum(isfinite(v));
                                                n_resp = sum(isfinite(v) & abs(v)>0);
                                        
                                                row = table(ns,behaviors(b),n_cells,n_valid,n_resp,n_events,duration,...
                                                    'VariableNames',{'Session','Behavior','Ncells','Nvalid','Nresponsive','Nevents','Duration_s'});
                                                T = [T;row];
                                            end
                                        end
                                        
                                        T.Proportion = T.Nresponsive./T.Nvalid;
                                        T.LogEvents = log1p(T.Nevents);
                                        T.LogDuration = log1p(T.Duration_s);
                                        T.Session = categorical(T.Session);
                                        T.Behavior = categorical(T.Behavior);
                                        
                                        % Exclude cases without behavioral exposure or evaluated neurons
                                        T = T(T.Nvalid>0 & T.Nevents>0,:);
                                        disp(T)

                                        % TEST ASSOCIATION BETWEEN BEHAVIORAL SAMPLING AND RESPONSIVENESS
                                        % Expand session-behavior counts into binary neuronal observations
                                                    
                                                        % BEHAVIORAL SAMPLING SENSITIVITY - NEURON AND SESSION RANDOM EFFECTS
                                                        X_sub = X(sel_mod,:);
                                                        session_sub = string(neuron_session(sel_mod));
                                                        if islogical(sel_mod), neuron_idx = find(sel_mod);
                                                        else, neuron_idx = sel_mod(:);
                                                        end
                                                        
                                                        T_binary = table();
                                                        for i = 1:height(T)
                                                            ns = string(T.Session(i));
                                                            b = find(behaviors==string(T.Behavior(i)),1);
                                                            rows = find(session_sub==ns & isfinite(X_sub(:,b)));
                                                            if isempty(rows), continue; end
                                                        
                                                            aux = table( ...
                                                                repmat(ns,numel(rows),1), ...
                                                                "N"+string(neuron_idx(rows)), ...
                                                                repmat(string(T.Behavior(i)),numel(rows),1), ...
                                                                repmat(T.LogEvents(i),numel(rows),1), ...
                                                                repmat(T.LogDuration(i),numel(rows),1), ...
                                                                double(abs(X_sub(rows,b))>0), ...
                                                                'VariableNames',{'Session','Neuron','Behavior','LogEvents','LogDuration','Responsive'});
                                                            T_binary = [T_binary;aux];
                                                        end
                                                        
                                                        T_binary.Session = categorical(T_binary.Session);
                                                        T_binary.Neuron = categorical(T_binary.Neuron);
                                                        T_binary.Behavior = categorical(T_binary.Behavior);

                                                        % GLMM: session + neuron random intercepts
                                                        lme_events = fitglme(T_binary,...
                                                            'Responsive ~ LogEvents + Behavior + (1|Session) + (1|Neuron)',...
                                                            'Distribution','Binomial','Link','logit','FitMethod','Laplace');
                                                        
                                                        lme_duration = fitglme(T_binary,...
                                                            'Responsive ~ LogDuration + Behavior + (1|Session) + (1|Neuron)',...
                                                            'Distribution','Binomial','Link','logit','FitMethod','Laplace');
                                                        
                                                        % BONFERRONI CORRECTION
                                                        ix_events = strcmp(lme_events.Coefficients.Name,'LogEvents');
                                                        ix_duration = strcmp(lme_duration.Coefficients.Name,'LogDuration');
                                                        
                                                        p_raw = [lme_events.Coefficients.pValue(ix_events);
                                                                 lme_duration.Coefficients.pValue(ix_duration)];
                                                        p_bonf = min(p_raw*2,1);
                                                        
                                                        sampling_results = table(["Event count";"Behavior duration"],p_raw,p_bonf,...
                                                            'VariableNames',{'Predictor','P_uncorrected','P_Bonferroni'});
                                                        disp(sampling_results)

        %%


        %%
        eva = evalclusters(score(:,scores_80prc), 'linkage', 'gap', ...
                   'KList', 1:size(X_sel,2)*2, 'Distance','Correlation');
        bestK = eva.OptimalK;
        fprintf('Best number of clusters (gap statistic) = %d\n', bestK);
        %%

        nClusters = bestK;
        D = pdist(score(:,scores_80prc), 'euclidean'); 
        Z = linkage(D, 'ward'); % cluster on first 2 PCs
        leafOrder = optimalleaforder(Z, D);
        cluster_labels_responsetype = cluster(Z, 'maxclust', nClusters);

        Xr = X_sel(leafOrder,:);
        indexes_areas_r = indexes_areas_sel(leafOrder);
        cluster_labels_responsetype_r = cluster_labels_responsetype(leafOrder);
        Xr_Play_and_nonPlay = X_sel_Play_and_nonPlay(leafOrder,:);

        Xr_other = X_other_sel(leafOrder,:);

        mat_r_sig_betas = mat_sig_betas_sel(leafOrder,:);

        clusters = unique(cluster_labels_responsetype_r);
         
        mats_NE_r = mats_NE_sel(leafOrder);
        mats_Pk_r = mats_Pk_sel(leafOrder);
        mats_Th_r = mats_Th_sel(leafOrder);

        mats_mod_play_r = mats_mod_play_sel(leafOrder);
        mats_mod_non_play_r =mats_mod_non_play_sel(leafOrder);

        %%

        Stop = 0;

        %% Control: STABILITY per cluster %%
        %% Resampling-based assignment stability %%

        original_matrix = score;          % nNeurons x 9 matrix
        labels0  =  cluster_labels_responsetype;            % original cluster labels (1..K)
        K = nClusters;

        % % %  Bootstrap / subsample % % %

        nIter = 500;
        n = size(original_matrix,1);        
        C = zeros(n,n);   % co-clustering counts
        N = zeros(n,n);   % number of times both neurons appear

        for it = 1:nIter
            idx = randperm(n, round(0.8*n));
            Xsub = original_matrix(idx,:);
            alt_D = pdist(Xsub, 'euclidean'); 
            
            alt_Z = linkage(alt_D, 'ward');        % or your method
            labels_sub = cluster(alt_Z, 'maxclust', K);
            
            for i = 1:length(idx)
                for j = i+1:length(idx)
                    ii = idx(i);
                    jj = idx(j);
                    N(ii,jj) = N(ii,jj) + 1;
                    if labels_sub(i) == labels_sub(j)
                        C(ii,jj) = C(ii,jj) + 1;
                    end
                end
            end
        end

        P = nan(n,n);
        mask = N > 0;
        P(mask) = C(mask) ./ N(mask);
        P = P + P';

        for i = 1:size(original_matrix,1)

            sameCluster = labels0 == labels0(i);
            sameCluster(i) = false;

            if sum(sameCluster) == 0
                stability(i) = NaN;
            else
                stability(i) = mean(P(i, sameCluster), 'omitnan');
            end

        end

        for k = 1:K

            idxk = labels0 == k;
            clusterStability(k) = mean(stability(idxk));   

        end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FIGURE 4 PANEL A %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        %%  Plot GLM-based neurons modulation by behavior with Cluster-based dedrogram - Unchanged

        Xr_excinh = Xr;
        indexes_areas_r_excinh = indexes_areas_r;
        cluster_labels_responsetype_r_excinh = cluster_labels_responsetype_r;
        excinh ='Modulated';


        figure('units','normalized','outerposition',[0 0 0.35 1]);
        

        subplot(4,2,[1 3 5 7]);
                                            % --- you already have this from your dendrogram call:

                                [h,T,outperm] = dendrogram(Z,0,'Orientation','left','Reorder',leafOrder, 'ClusterIndices', cluster_labels_responsetype);

                                % number of leaves (should equal numel(outperm))
                                nLeaves = numel(outperm);

                                % Prepare leafColors: one RGB per leaf position (in plotted order 1..nLeaves)
                                leafColors = nan(nLeaves,3);

                                ax = gca;
                                axDir = get(ax,'YDir'); % 'normal' or 'reverse'

                                for hh = 1:numel(h)
                                    xd = get(h(hh),'XData');
                                    yd = get(h(hh),'YData');

                                    % For 'left' orientation, leaves are Y positions roughly 1..nLeaves
                                    % find elements where yd is (close to) an integer between 1 and nLeaves
                                    leaf_mask = round(yd)==yd & yd>=1 & yd<=nLeaves; % crude integer check
                                    if any(leaf_mask)
                                        leaf_positions = unique(yd(leaf_mask));
                                        for lp = leaf_positions
                                            leafColors(lp, :) = get(h(hh), 'Color');
                                        end
                                    end
                                end

                                % If some leafColors remain NaN (rare), fill them with the nearest non-NaN color:
                                missing = find(any(isnan(leafColors),2));
                                if ~isempty(missing)
                                    validIdx = find(~any(isnan(leafColors),2));
                                    for m = missing'
                                        % find nearest valid index
                                        [~, nearest] = min(abs(validIdx - m));
                                        leafColors(m,:) = leafColors(validIdx(nearest), :);
                                    end
                                end

                                % Now T gives cluster id for each leaf position (in the plotted order)
                                % Build clusterColorMap(clusterID, :) by picking the first leaf that has that cluster
                                clusterIDs = unique(T);
                                nClusters = max(clusterIDs);
                                clusterColorMap = zeros(nClusters,3);
                                for ci = clusterIDs(:)'
                                    leaf_pos_for_cluster = find(T == ci, 1, 'first'); % take first leaf of that cluster
                                    clusterColorMap(ci, :) = leafColors(leaf_pos_for_cluster, :);
                                end

        %%%%%

        set(h,'LineWidth',1.5);
        axis off
        title('Ward clustering');
        
        % Right: reordered matrix
        subplot(4,2,[2 4 6 8]);
        aux_Xr =Xr; aux_Xr(aux_Xr==1)=0.8; aux_Xr(aux_Xr==-1)=-0.8; %aux_Xr(aux_Xr==0)=nan;
        imagesc(aux_Xr);
        colormap([ 0 0.2 0.8; 1 1 1; 0.7 0.2 0]);  % white, blue, red
        caxis([-1 1]);
        set(gca, 'YDir','normal') 

        yticks(1:2:numel(cluster_labels_responsetype(leafOrder)))
        aux_lab = cluster_labels_responsetype(leafOrder);
        aux_lab = aux_lab(1:2:numel(aux_lab));
        yticklabels(aux_lab)
        xticks(1:numel(all_names(categories)))
        xticklabels([all_names(categories)])
        title('Reordered matrix');

        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



                    %% Calculate the dispertion of dots around the clusters centroids

                  unique_clusters = unique(aux_lab,'stable');
                  unique_colors = unique(clusterColorMap, 'rows','stable');
                    
                    %%%%%%%% SUM %%%%%%%%
                    % variance_measure_alternative_mean = sum(abs(Xr),2);  %%%% FLIP to match the plot
                    % variance_measure_alternative_mean_nonPlay = sum(abs(Xr_Play_and_nonPlay(:,categories_non_play)),2);                  
                    % variance_measure_alternative_mean_Other = sum(abs(Xr_other),2);

                    %%%%%%%% MEAN %%%%%%%%
                    variance_measure_alternative_mean = mean(abs(Xr),2);  %%%% FLIP to match the plot
                    variance_measure_alternative_mean_nonPlay = mean(abs(Xr_Play_and_nonPlay(:,categories_non_play)),2);                  
                    variance_measure_alternative_mean_Other = mean(abs(Xr_other),2);
                    
                    Xr_aux = Xr;Xr_aux(Xr_aux==1)= NaN;
                    variance_measure_alternative_mean_neg = mean(Xr_aux,2,'omitmissing');
                    Xr_aux = Xr;Xr_aux(Xr_aux==-1)= NaN;
                    variance_measure_alternative_mean_pos = mean(Xr_aux,2,'omitmissing');


                    %
                    K = numel(unique_clusters);
                    
                    
                    swarmX = []; % for plotting mean/std if needed
                    
                    order_p=[];g_order_p=[];
                    for k = 1:K
                        idx = unique_clusters(k);

                        yvals= variance_measure_alternative_mean(cluster_labels_responsetype_r == idx);

                        order_e(k) = mean(yvals);%/sum(yvals);
                        order_p = [order_p; yvals];
                        g_order_p = [g_order_p; yvals*0+k];

                        sig_from_0(k) = signrank(yvals,1);
                    end

                    
                    [ord,reOrdered_cluster]=sort(order_e)  ; 


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FIGURE 4 PANEL B %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

                     %% Ordered in ascending dispertion

                    uniqueClusters = unique_clusters(reOrdered_cluster);
                    clusterColors   = unique_colors(reOrdered_cluster,:);
                    figure("Units","normalized","OuterPosition",[0 0 0.2 .8]); hold on

                    colors_turbo = flip(turbo(17));%colors_turbo = flipud(turbo(17));

                    newOrder = [];
                    excess_com = [];
                    g_excess_com = [];
                      
                    xlim([0 K+1]);
                    % ylim([-1 1])
                    ylim([0 1])
% 
                    for k = 1:K

                        idx = uniqueClusters(k);

                        yvals = variance_measure_alternative_mean(cluster_labels_responsetype_r == idx);

                        yvals_nonPlay = variance_measure_alternative_mean_nonPlay(cluster_labels_responsetype_r == idx);

                        yvals_Other = variance_measure_alternative_mean_Other(cluster_labels_responsetype_r == idx);

                        yvals_ind = 1 - yvals;  Wlcx_yvals= 1;
                        % yvals_ind = 1 - yvals_Other;  Wlcx_yvals= 1;                      
                        % yvals_ind =  ((1 - yvals) - (1 -yvals_nonPlay)) ; Wlcx_yvals= yvals_nonPlay;
                        % yvals_ind =  ((1 - yvals) - (1 -yvals_Other)) ; Wlcx_yvals= yvals_Other;
                        % yvals_ind =  ((1 - yvals_Other) - (1 -yvals)) ; Wlcx_yvals= yvals_Other;

                        newOrder = [newOrder; find(cluster_labels_responsetype_r == idx)];

                        xvals = yvals_ind*0+k;

                        jitter = 0.750;
                        scatter(xvals + (rand(size(xvals))-0.5)*jitter, yvals_ind, 50, ...
                                'MarkerFaceColor', colors_turbo(k,:), 'MarkerEdgeColor', 'k', 'LineWidth',0.5);

                        % Mean and std
                        meanVal = mean(yvals_ind);
                        stdVal = std(yvals_ind);
                        errorbar(k, meanVal, stdVal, 'k', 'LineWidth', 2, 'CapSize', 10);

                        yline(0,'--k')

                        hold on

                        excess_com = [excess_com; yvals_ind];
                        g_excess_com = [g_excess_com; yvals_ind*0+k];

                    end                    
                    xticks(1:K);
                    xticklabels(uniqueClusters)
                    xlabel('Cluster ID');
                    ylabel('Play specifity (self - other)');
                    set(gca,'XDir','reverse')
                    view([90 -90])
                     

                    [rho,pval] = corr(excess_com,g_excess_com,"Type","Spearman");%,"Rows","pairwise")
                    title(['r= ' num2str(round(rho,2)) '; p= ' num2str(round(pval,5))])

                    %% STATS             
                    
                    [~,~,stats]=kruskalwallis(excess_com,g_excess_com)
                    multcompare(stats)

%% 

                                            %% Reordered matrix and dendrogram (BLACK AND WHITE) for FIGURE 4 PANEL A
                                                    %% Play vs Non-play and Self vs Other

        figure('units','normalized','outerposition',[0 0 0.15 1]);

        aux_Xr_Self_Other = [Xr Xr_other]; aux_Xr_Self_Other(aux_Xr_Self_Other==1)=0.8; aux_Xr_Self_Other(aux_Xr_Self_Other==-1)=-0.8;
        imagesc(flip(aux_Xr_Self_Other(newOrder,1:9))); 

        colormap([ 0 0 0; 0.7 0.7 0.7; 1 1 1]);
        caxis([-1 1]);
        set(gca, 'YDir','normal') 

        yticks(1:2:numel(cluster_labels_responsetype_r(newOrder)))
        aux_lab2 = cluster_labels_responsetype_r(newOrder);
        aux_lab2 = aux_lab2(1:2:numel(aux_lab2));
        yticklabels(flip(aux_lab2))
        xticks(1:numel(all_names(categories)))
        xticklabels([all_names(categories)])


        %% PLOT Control: STABILITY per cluster %%

            figure('units','normalized','outerposition',[0 0 0.6 0.3]); hold on;
    
            for ii = 1:K
                k = uniqueClusters(ii);
                
                idxk = labels0 == k;
                y = stability(idxk);
                y = y(~isnan(y));   % remove singletons
                mean_y = mean(y,"omitmissing");
                
                x = ii + 0.15*(rand(size(y)) - 0.5);  % horizontal jitter
    
                plot([ii-.3 ii+.3],[mean_y mean_y],'k',LineWidth=2)
                
                scatter(x, y, 50, ...
                    'filled', ...
                    'MarkerFaceColor', 'b', ...
                    'MarkerFaceAlpha', 0.4, ...
                    'MarkerEdgeColor', 'none');
            end
    
            yline(0.8,'r')
            yline(0.5,'r--')
            
            xlim([0.5 K+0.5]);
            ylim([0 2.1]);
            xticks(1:K);
            xticklabels(uniqueClusters);
            xtickangle(45);
            
            ylabel('Assignment stability');
            xlabel('Cluster (ordered by mean specificity)');
            title('Stability of neurons within each cluster');
            box off;


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FIGURE 4 PANEL C %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




%% Figure Specificity panel C

figure('units','normalized','outerposition',[0 0 0.2 1]);
ii=1;

numRegions = 5;
for r = 1:numRegions
    
        sel = (indexes_areas_r_excinh == r); % --- Subset indices for this structure
            CL=uniqueClusters;
        for k = 1:numel(CL)
            cl_i = CL(k);
            prc(k,1) = sum(mats_NE_r(cluster_labels_responsetype_r==(cl_i) & sel));
            prc(k,2) = sum(mats_Pk_r(cluster_labels_responsetype_r==(cl_i) & sel));
            prc(k,3) = sum(mats_Th_r(cluster_labels_responsetype_r==(cl_i) & sel));
            total_this_cluster = prc(k,1) + prc(k,2) + prc(k,3);
            prc(k,1) = prc(k,1)/total_this_cluster;
            prc(k,2) = prc(k,2)/total_this_cluster;
            prc(k,3) = prc(k,3)/total_this_cluster;

            % total_this_cluster1 = sum(mats_NE_r(sel));
            % prc(k,1) = prc(k,1)/total_this_cluster1;
            % total_this_cluster2 = sum(mats_Pk_r(sel));
            % prc(k,2) = prc(k,2)/total_this_cluster2;
            % total_this_cluster3 = sum(mats_Th_r(sel));
            % prc(k,3) = prc(k,3)/total_this_cluster3;

        end

        for k = 1:numel(CL)
            cl_i = CL(k);
            prc_cum(k,1) = sum(mats_NE_r(cluster_labels_responsetype_r==(cl_i) & sel));
            prc_cum(k,2) = sum(mats_Pk_r(cluster_labels_responsetype_r==(cl_i) & sel));
            prc_cum(k,3) = sum(mats_Th_r(cluster_labels_responsetype_r==(cl_i) & sel));
        end

        

        for cell_class = 1:4
            subplot(5,4,cell_class+(4*(r-1)))
            
            if cell_class~=4
                br = bar(flip(prc(:,cell_class))*100,"stacked")
                % br(1).BarWidth=1.1
                xticks(1:numel(CL));
                
                xlim([0.5 17.5])
                ylim([0 100])
                view([90 -90]);

            else
                cdf_h=[];
                for i = 1:size(prc_cum,2)
                    cdf_h(:,i) = cumsum(flip(prc_cum(:,i)))/sum(prc_cum(:,i));
                    plot(cdf_h(:,i),1:numel(CL),LineWidth=2)
        
                    hold on
                end

                [d,p ] = kstest2(cdf_h(:,1),cdf_h(:,2))
                [d,p ] = kstest2(cdf_h(:,2),cdf_h(:,3))
                [d,p ] = kstest2(cdf_h(:,1),cdf_h(:,3))

                ylim([1 17])
            end

            if cell_class == 1
                title(your_area{r})
            end
        end

end


                                            
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  Extended Data   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FIGURE 6 PANEL A %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

                        %% Peak vs Trough specificity

 
                
                        select_cell_types = logical([mats_NE_r, mats_Pk_r, mats_Th_r]);
                        select_cell_types = select_cell_types(newOrder,:);        
                        cluster_labels_ordered = cluster_labels_responsetype_r(newOrder);

                                        % NONENTRAINED 1 - PEAK 2 - TROUGH 3 ... in that order
                        select_cell_types_3 = zeros(size(select_cell_types,2),1);
                        for c = 1:3
                            select_cell_types_3(select_cell_types(:,c)) = c;
                        end

                        for bhs = 1:9
                            select_cell_types_4(:,bhs) =  select_cell_types_3;
                        end


                        sel_area = indexes_areas_r_excinh == 3;
                        
                        Xr_new       = Xr(sel_area,:);
                        Xr_other_new = Xr_other(sel_area,:);
                        types        = select_cell_types_4(:,1);
                        types_new    = types(sel_area,:);
                        cluster_labels_responsetype_r_new = cluster_labels_responsetype_r(sel_area);

                       
                        self_spec  = 1 - mean(abs(Xr_new(:,categories)),2,'omitnan');
                        other_spec = 1 - mean(abs(Xr_other_new(:,categories)),2,'omitnan');
                        specificity = self_spec - other_spec;
                        
                        peak   = specificity(types_new==2);
                        trough = specificity(types_new==3);
                        
                        figure; hold on
                        
                        jitter = 0.25;
                        
                        scatter(ones(size(peak))   +(rand(size(peak))-0.5)*jitter,...
                            peak,200,'MarkerEdgeColor',[1 .2 .2])
                        
                        scatter(2*ones(size(trough))+(rand(size(trough))-0.5)*jitter,...
                            trough,200,'MarkerEdgeColor',[.2 .2 1])
                        
                        errorbar(1,mean(peak),std(peak),'k','LineWidth',2)
                        errorbar(2,mean(trough),std(trough),'k','LineWidth',2)
                        
                        [p,~,stats] = ranksum(peak,trough);
                        
                        xlim([0.5 2.5])
                        xticks([1 2])
                        xticklabels({'Peak','Trough'})
                        ylabel('Specificity')
                        title(sprintf('Rank-sum p = %.4g',p))
                        box off



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  Extended Data   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FIGURE 6 PANEL B %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


            %% Excited/Inhibited composition per delta locking type

            % for r = 1:numRegions

            sel_area = (indexes_areas_r_excinh == 3);

            Xr_self_other = [Xr Xr_other];
            types         = select_cell_types_4;

            % filter_by_area
            Xr_self_other = Xr_self_other(sel_area,:);
            types         = types        (sel_area,:);

            categories_full       = [categories categories*2 ];
            categories_full_index = [categories categories+16 ];

            figure
            
            delta_names = {'Unlocked','Peak','Trough'};

            
            for delta_type = 1:3
            
                subplot(1,3,delta_type)
                hold on
            
                % Select neurons belonging to this delta category
                delta_idx = types(:,1) == delta_type;
            
                betas = Xr_self_other(delta_idx,:);
            
                % Only behaviors
                betas = betas(:,categories_full);
            
                % Percentage excited and inhibited per behavior
            
                perc_exc = zeros(1,size(betas,2));
                perc_inh = zeros(1,size(betas,2));
                perc_ratio = zeros(1,size(betas,2));
            
            
                for bh = 1:size(betas,2)
            
                    b = betas(:,bh);
            
                    % remove NaNs
                    b = b(~isnan(b));
            
                    perc_exc(bh) =  0%sum(b>0)/numel(b)*100;
                    perc_inh(bh) =  0%sum(b<0)/numel(b)*100;
                    perc_ratio(bh) = (sum(b>0)/numel(b)*100) + (sum(b<0)/numel(b)*100);
            
                end
            
            
                % Matrix for stacked bar
                % First row = inhibited
                % Second row = excited
            
                perc_matrix = [perc_inh; perc_exc; perc_ratio]';
            
            
                b = bar(perc_matrix,'stacked');
            
            
                b(1).FaceColor = [0.3 0.3 1]; % inhibited
                b(2).FaceColor = [1 0.3 0.3]; % excited
                b(3).FaceColor = [0.3 1 0.3]; % excited
            
            
                ylim([0 50])
            
                xticks(1:length(categories_full_index))
                xticklabels([all_names(categories_full_index)])
                xtickangle(45)
            
                ylabel('% neurons')
            
                title(delta_names{delta_type})
            
                box off
            
            end
            
            
            legend({'Inhibited','Excited','Difference'})
            sgtitle('LPAG')


            %% Comparison per area of the cumulative self-to-other percentage of recruitment per behavior

          
delta_order = [3 2 1];
delta_names = {'Trough','Peak','Unlocked'};

cum_all = cell(3,1);

for d = 1:3

    delta_type = delta_order(d);

    subplot(3,1,d)
    hold on

    delta_idx = types(:,1)==delta_type;

    betas = Xr_self_other(delta_idx,:);
    betas = betas(:,categories_full);

    perc_exc   = zeros(1,size(betas,2));
    perc_inh   = zeros(1,size(betas,2));
    perc_total = zeros(1,size(betas,2));

    for bh=1:size(betas,2)

        b = betas(:,bh);
        b = b(~isnan(b));

        if isempty(b)
            continue
        end

        perc_exc(bh)  = 100*sum(b>0)/numel(b);
        perc_inh(bh)  = 100*sum(b<0)/numel(b);
        perc_total(bh)= (100*sum(b>0)/numel(b))+(100*sum(b<0)/numel(b));

    end

    perc_matrix=[perc_inh;perc_exc;perc_total*0]';

   

    % ---------- cumulative recruited ----------
    c = cumsum(perc_total);

    if c(end)>0
        c = c/c(end);
    end

    cum_all{d}=c;

end

figure
hold on

plot(cum_all{1},'-b','LineWidth',2,'MarkerFaceColor','b')
plot(cum_all{2},'-r','LineWidth',2,'MarkerFaceColor','r')
plot(cum_all{3},'-g','LineWidth',2,'MarkerFaceColor','g')

[h,p,stat]=kstest([cum_all{1}' ,cum_all{2}'])

ylim([0 1])

xticks(1:length(categories_full_index))
xticklabels(all_names(categories_full_index))
xtickangle(45)

ylabel('Normalized cumulative')
xlabel('Behavior (Self → Other)')
axis square

legend({'Trough','Peak','Unlocked'},'Location','northwest')

box off

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% leave-one-animal-out sensitivity analysis %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% FIGURE 4 - LEAVE-ONE-ANIMAL-OUT (fixed clusters, Panels B/C)


% Run after Figure 4C. Original clustering, cluster IDs and order are fixed.
% All recordings/probes of the omitted animal are removed together.
% Positive effects mean Trough or Unlocked is MORE specific than Peak.
loao_areas = {'LPAG','VLPAG'};
loao_types = {'Unlocked','Peak','Trough'};
loao_colors = [.15 .65 .25; .85 .20 .20; .15 .35 .85];
loao_min_n = 1; % Minimum neurons per compared class; report counts even when small
loao_plot_panelB = true;

% Recover animal IDs in the exact row order of Xr (selection, then leaf order)
assert(numel(session_id_full_sensitivity)==size(X,1),'Session IDs do not match original neuron rows');
assert(numel(sel_mod)==size(X,1),'Selection does not match X');
loao_bf = session_id_full_sensitivity(:);
loao_bf = loao_bf(sel_mod); loao_bf = loao_bf(leafOrder(:));
loao_n = size(Xr,1);
assert(numel(loao_bf)==loao_n && isequal(Xr,X_sel(leafOrder,:)), 'Row alignment with Xr failed');
assert(all(isfinite(loao_bf) & loao_bf==round(loao_bf) & loao_bf>=1 & loao_bf<=numel(behavior_files)), 'Invalid behavior-file indices');
loao_file = string({behavior_files.name})';
loao_animal = extractBetween(loao_file(loao_bf),1,4);
loao_animals = unique(loao_animal,'stable');
assert(numel(loao_animals)>=2,'At least two animals needed');
loao_mapping = unique(table(loao_bf,loao_file(loao_bf),loao_animal,'VariableNames',{'BehaviorFileIndex','File','Animal'}),'rows');
disp(loao_mapping)

% Original cluster order: uniqueClusters = high -> low specificity.
% Reverse it, as in Panel C, so ranks increase with specificity.
loao_labels = cluster_labels_responsetype_r(:);
loao_CL = flipud(uniqueClusters(:));
loao_K = numel(loao_CL);
assert(numel(unique(loao_CL))==loao_K && all(ismember(loao_labels,loao_CL)), ...
    'Cluster order missing IDs. Check unique_clusters: use all cluster_labels_responsetype_r, not every second label in aux_lab.');
[~,loao_rank] = ismember(loao_labels,loao_CL);
loao_spec = 1-mean(abs(Xr),2); % Panel B: self-driven play specificity
loao_region = indexes_areas_r(:);
loao_lock = double([mats_NE_r(:),mats_Pk_r(:),mats_Th_r(:)]);
assert(numel(loao_labels)==loao_n && numel(loao_region)==loao_n && size(loao_lock,1)==loao_n,'Neuron metadata misalignment');
assert(isequal(loao_region,indexes_areas_r_excinh(:)),'Panel C area labels differ');
assert(all(ismember(loao_lock(:),[0 1])) && all(sum(loao_lock,2)<=1),'Invalid/overlapping phase-locking categories');
assert(all(isfinite(loao_spec)),'Nonfinite specificity');
loao_area_idx = zeros(1,numel(loao_areas));
for la = 1:numel(loao_areas)
    li = find(strcmp(your_area,loao_areas{la}));
    assert(isscalar(li),'Area not found or duplicated: %s',loao_areas{la});
    loao_area_idx(la) = li;
end

% Full dataset (first iteration), then one entire animal omitted per iteration.
loao_excluded = ["None (full)";loao_animals(:)];
loao_n_iter = numel(loao_excluded);
loao_pairs = [3 2;1 2]; % Trough - Peak; Unlocked - Peak
loao_pair_names = ["Trough - Peak";"Unlocked - Peak"];
loao_pair_colors = loao_colors([3 1],:);
loao_counts = table(); loao_results = table(); loao_cluster_B = table();
loao_CDF = nan(loao_K,3,numel(loao_areas),loao_n_iter);
loao_composition = nan(loao_K,3,numel(loao_areas),loao_n_iter);
loao_B_mean = nan(loao_K,loao_n_iter);
loao_B_n = zeros(loao_K,loao_n_iter);
loao_rank_effect = nan(loao_n_iter,2,numel(loao_areas));
loao_spec_effect = loao_rank_effect; loao_D = loao_rank_effect;
loao_rank_biserial = loao_rank_effect;
for ll = 1:loao_n_iter
    loao_keep = true(loao_n,1);
    if ll>1, loao_keep = loao_animal~=loao_excluded(ll); end
    % Panel B: original clusters, original order, recomputed specificity means
    for lk = 1:loao_K
        lm = loao_keep & loao_rank==lk;
        loao_B_n(lk,ll) = nnz(lm);
        if any(lm), loao_B_mean(lk,ll) = mean(loao_spec(lm)); end
        loao_cluster_B = [loao_cluster_B;table(loao_excluded(ll),loao_CL(lk),lk,nnz(lm),loao_B_mean(lk,ll), ...
            'VariableNames',{'ExcludedAnimal','ClusterID','Rank','N','MeanSpecificity'})]; %#ok<AGROW>
    end
    % Panel C: same classified-neuron counts and cumulative curves as original
    for la = 1:numel(loao_areas)
        lm = loao_keep & loao_region==loao_area_idx(la);
        lcounts = zeros(loao_K,3);
        for lt = 1:3
            lsel = lm & loao_lock(:,lt)==1;
            lcounts(:,lt) = accumarray(loao_rank(lsel),ones(nnz(lsel),1),[loao_K 1]);
            ln = nnz(lsel); lmeanrank=NaN; lmeanspec=NaN;
            if ln>0
                loao_CDF(:,lt,la,ll) = cumsum(lcounts(:,lt))/ln;
                lmeanrank=mean(loao_rank(lsel)); lmeanspec=mean(loao_spec(lsel));
            end
            loao_counts = [loao_counts;table(loao_excluded(ll),string(loao_areas{la}),string(loao_types{lt}),ln, ...
                numel(unique(loao_animal(lsel))),lmeanrank,lmeanspec,nnz(lm & sum(loao_lock,2)==0), ...
                'VariableNames',{'ExcludedAnimal','Area','CellType','N','NAnimals','MeanRank','MeanSpecificity','NUnclassifiedInArea'})]; %#ok<AGROW>
        end
        loao_composition(:,:,la,ll) = 100*lcounts./sum(lcounts,2); % NaN when no classified neuron
        for lp = 1:2
            lc1=loao_pairs(lp,1); lc2=loao_pairs(lp,2);
            l1=lm & loao_lock(:,lc1)==1; l2=lm & loao_lock(:,lc2)==1;
            n1=nnz(l1); n2=nnz(l2);
            if n1>=loao_min_n && n2>=loao_min_n
                loao_rank_effect(ll,lp,la) = mean(loao_rank(l1))-mean(loao_rank(l2));
                loao_spec_effect(ll,lp,la) = mean(loao_spec(l1))-mean(loao_spec(l2));
                loao_D(ll,lp,la) = max(abs(loao_CDF(:,lc1,la,ll)-loao_CDF(:,lc2,la,ll)));
                % Signed probability-of-superiority effect, accounting for ties
                ld = loao_rank(l1)-loao_rank(l2)';
                loao_rank_biserial(ll,lp,la) = mean(sign(ld),'all');
            end
            loao_results = [loao_results;table(loao_excluded(ll),string(loao_areas{la}),loao_pair_names(lp),n1,n2, ...
                loao_rank_effect(ll,lp,la),loao_spec_effect(ll,lp,la),loao_D(ll,lp,la),loao_rank_biserial(ll,lp,la), ...
                'VariableNames',{'ExcludedAnimal','Area','Contrast','N1','N2','DeltaMeanRank','DeltaSpecificity','KS_D','RankBiserial'})]; %#ok<AGROW>
        end
    end
end

% Contribution of individual animals to each area/type in the pooled sample
loao_contributions = table();
for la=1:numel(loao_areas)
    for ll=1:numel(loao_animals)
        lm=loao_animal==loao_animals(ll) & loao_region==loao_area_idx(la);
        lc=sum(loao_lock(lm,:),1);
        loao_contributions=[loao_contributions;table(loao_animals(ll),string(loao_areas{la}),nnz(lm),lc(1),lc(2),lc(3),nnz(lm)-sum(lc), ...
            'VariableNames',{'Animal','Area','NTotal','Unlocked','Peak','Trough','Unclassified'})]; %#ok<AGROW>
    end
end
disp(loao_contributions)
disp(loao_results)

% Summarize direction stability; missing contrasts are not counted as successes.
loao_summary=table();
for la=1:numel(loao_areas)
    for lp=1:2
        lv=loao_rank_effect(:,lp,la); ls=loao_spec_effect(:,lp,la);
        ld=loao_D(:,lp,la); lok=isfinite(lv(2:end)); lvalid=lv(find(lok)+1); %#ok<FNDSB>
        lmin=NaN; lmax=NaN; lsmin=NaN; lsmax=NaN; ldmin=NaN; ldmax=NaN; lsame=NaN;
        if any(lok)
            lmin=min(lvalid); lmax=max(lvalid); lsmin=min(ls(1+find(lok))); lsmax=max(ls(1+find(lok)));
            ldmin=min(ld(1+find(lok))); ldmax=max(ld(1+find(lok)));
            if isfinite(lv(1)) && lv(1)~=0, lsame=nnz(sign(lvalid)==sign(lv(1))); end
        end
        loao_summary=[loao_summary;table(string(loao_areas{la}),loao_pair_names(lp),lv(1),lmin,lmax,ls(1),lsmin,lsmax,ld(1),ldmin,ldmax, ...
            lsame,nnz(lok),numel(loao_animals),'VariableNames',{'Area','Contrast','FullDeltaRank','MinLOAORank','MaxLOAORank', ...
            'FullDeltaSpecificity','MinLOAOSpecificity','MaxLOAOSpecificity','FullKS_D','MinLOAO_D','MaxLOAO_D','SameDirection','ValidOmissions','TotalOmissions'})]; %#ok<AGROW>
    end
end
disp(loao_summary)

% Plot Panel C sensitivity: CDFs and two signed effects
loao_fig = figure('Color','w','Position',[80 80 1450 710],'Name','Figure 4 - Leave one animal out');
tiledlayout(numel(loao_areas),3,'TileSpacing','compact','Padding','compact');
for la=1:numel(loao_areas)
    ax=nexttile; hold(ax,'on');
    for lt=1:3
        for ll=2:loao_n_iter
            stairs(ax,0:loao_K,[0;loao_CDF(:,lt,la,ll)],'Color',.72+.28*loao_colors(lt,:),'LineWidth',1,'HandleVisibility','off');
        end
    end
    lh=gobjects(3,1);
    for lt=1:3
        lh(lt)=stairs(ax,0:loao_K,[0;loao_CDF(:,lt,la,1)],'Color',loao_colors(lt,:),'LineWidth',2.5);
    end
    xlim(ax,[0 loao_K]); ylim(ax,[0 1]); xlabel(ax,'Cluster rank (low to high specificity)'); ylabel(ax,'Cumulative fraction');
    title(ax,[loao_areas{la} ' | Panel C']); if la==1, legend(ax,lh,loao_types,'Location','southeast'); end
    box(ax,'off');

end
sgtitle('Fixed-cluster LOAO: thick curves = full sample; pale curves = one animal omitted');

% Optional Panel B: specificity means in original clusters after each omission
if loao_plot_panelB
    loao_fig_B=figure('Color','w','Position',[120 120 1000 440],'Name','Figure 4B - LOAO'); hold on
    for ll=2:loao_n_iter, plot(1:loao_K,loao_B_mean(:,ll),'-o','Color',[.7 .7 .7],'MarkerSize',3,'HandleVisibility','off'); end
    plot(1:loao_K,loao_B_mean(:,1),'-ok','MarkerFaceColor','k','LineWidth',2,'DisplayName','Full sample');
    xticks(1:loao_K); xticklabels(string(loao_CL)); xlabel('Original cluster ID (low to high specificity)');
    ylabel('Mean self-play specificity'); ylim([0 1]); box off; legend('Location','best');
    title('Panel B: fixed clusters; grey = leave one animal out');
end

% Results remain in workspace; optionally save manually:
% writetable(loao_results,'Fig4_LOAO_results.csv'); writetable(loao_summary,'Fig4_LOAO_summary.csv');
% writetable(loao_contributions,'Fig4_LOAO_animal_counts.csv');
% save('Fig4_LOAO.mat','loao_results','loao_summary','loao_counts','loao_contributions','loao_cluster_B','loao_CDF','loao_composition','loao_CL','loao_excluded','loao_areas','loao_types');
% No pooled-neuron significance tests: LOAO is sensitivity, not independent replication.








% LOAO - Difference in mean cluster rank (boxplots)
figure('Color','w','Position',[100 100 650 400]);
tiledlayout(1,numel(loao_areas),'TileSpacing','compact','Padding','compact');

for la = 1:numel(loao_areas)
    ax = nexttile; hold on
    yline(0,'k--','HandleVisibility','off');

    for lp = 1:2
        % Leave-one-animal-out estimates only
        lv = loao_rank_effect(2:end,lp,la);
        lv = lv(isfinite(lv));
        if isempty(lv), continue; end

        boxchart(ones(size(lv))*lp,lv,...
            'BoxFaceColor',loao_pair_colors(lp,:),...
            'BoxFaceAlpha',0.35,...
            'MarkerColor',loao_pair_colors(lp,:),...
            'BoxWidth',0.5,...
            'LineWidth',1.5);

        scatter(lp + 0.12*(rand(size(lv))-0.5),lv,35,...
            'MarkerFaceColor',loao_pair_colors(lp,:),...
            'MarkerEdgeColor','none',...
            'MarkerFaceAlpha',0.7);

        % Full-dataset estimate
        plot(lp,loao_rank_effect(1,lp,la),'d',...
            'MarkerFaceColor',loao_pair_colors(lp,:),...
            'MarkerEdgeColor','k','MarkerSize',8);
    end

    xlim([0.5 2.5]);
    xticks(1:2);
    xticklabels(loao_pair_names);
    xtickangle(25);
    ylabel('Difference in mean cluster rank');
    title(loao_areas{la});
    box off
    set(gca,'FontSize',12,'TickDir','out');
end

% Common y-axis across areas
linkaxes(findall(gcf,'Type','axes'),'y');














