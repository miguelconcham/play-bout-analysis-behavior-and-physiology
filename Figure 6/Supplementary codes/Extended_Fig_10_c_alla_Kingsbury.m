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
%
    rats_regressors = {};
    for p_i = 1:2
        
        all_behaviors = behavior_structure(ns).Behavior.Type  ;
        

        sel = strcmp(behavior_structure(ns).Behavior.Animal,partners{p_i}); beh_category = 'All';

        % sel = sel & ismember(all_behaviors , play_behaviors); beh_category = 'Play'; % PLAY or non-PLAY
        % sel = sel & ismember(all_behaviors , non_play_behaviors); beh_category = 'Non-play';

        beh_start = behavior_structure(ns).Behavior.Start(sel);
        beh_end   = behavior_structure(ns).Behavior.End(sel)  ;

        regressor=[];
        
        regressor = zeros(size(playbout_table,1),numel(psth_time));
        
        for pb_i = 1:size(playbout_table,1)
            playbout_i = psth_time(:)' + playbout_table(pb_i,1);
            sel_behs = beh_start < playbout_i(end) & beh_end > playbout_i(1);
            to_sel = find(sel_behs);
        
            for b_i = 1:numel(to_sel)
                active = playbout_i > beh_start(to_sel(b_i)) & ...
                         playbout_i < beh_end(to_sel(b_i));
                regressor(pb_i,:) = regressor(pb_i,:) | active;
            end
        end
        
        rats_regressors{p_i} = double(regressor);


    end
   %                 
            
          
            %% BEHAVIOR-REGRESSED INTERBRAIN CORRELATION + KINGSBURY GLM
            
            time_sel = psth_time>=overal_correlation_time(1) & psth_time<=overal_correlation_time(2);
            
            % delta_A = reshape(psth_zscored(1,:,:),[],size(psth_zscored,3));
            % delta_B = reshape(psth_zscored(2,:,:),[],size(psth_zscored,3));

            
            delta_A = squeeze(psth_zscored(1,:,:));
            delta_B = squeeze(psth_zscored(2,:,:));
            
            % Ensure rows = bouts, columns = time bins
            if size(delta_A,2)~=numel(psth_time)
                delta_A = delta_A';
                delta_B = delta_B';
            end
            
            assert(size(delta_A,2)==numel(psth_time),'PSTH time dimension mismatch');

                    
            delta_A = delta_A(:,time_sel);
            delta_B = delta_B(:,time_sel);
            reg_A = rats_regressors{1}(:,time_sel);
            reg_B = rats_regressors{2}(:,time_sel);
            
            % Temporal smoothing of neural activity
            smooth_window_sec = 0.5;
            dt = median(diff(psth_time));
            smooth_window_bins = max(1,round(smooth_window_sec/dt));
            
            delta_A = smoothdata(delta_A,2,'gaussian',smooth_window_bins);
            delta_B = smoothdata(delta_B,2,'gaussian',smooth_window_bins);
            
            fprintf('Neural A: %d bouts x %d bins\n',size(delta_A))
            fprintf('Behavior A: %d bouts x %d bins\n',size(reg_A))
            assert(isequal(size(delta_A),size(delta_B),size(reg_A),size(reg_B)))

            
            yA = delta_A(:);
            yB = delta_B(:);
            X = [reg_A(:),reg_B(:)];
            
            nBouts = size(delta_A,1);
            nTime = size(delta_A,2);
            bout_id = repmat((1:nBouts)',nTime,1);
            
            valid = all(isfinite([yA,yB,X]),2);
            yA = yA(valid);
            yB = yB(valid);
            bout_id = bout_id(valid);
            
            X1 = [ones(sum(valid),1),X(valid,:)];   % Model 1: behavior A + B
            X2 = [X1,yB];                           % Model 2: behavior A + B + neural B
            
            fprintf('\nSession %d | rank X1 = %d/%d | rank X2 = %d/%d\n', ...
                ns,rank(X1),size(X1,2),rank(X2),size(X2,2));
            
            % Original regression and residual correlations
            betaA = X1\yA;
            betaB = X1\yB;
            resA = yA-X1*betaA;
            resB = yB-X1*betaB;
            
            [r_raw,p_raw] = corr(yA,yB,'Type','Pearson');
            [r_residual,p_residual] = corr(resA,resB,'Type','Pearson');
            R2_A = 1-sum(resA.^2)/sum((yA-mean(yA)).^2);
            R2_B = 1-sum(resB.^2)/sum((yB-mean(yB)).^2);
            
            % fold cross-validation (entire play bouts assigned to the same fold)
            k_fold = 3;
            nfold = min(k_fold,nBouts);
            rng(42+ns)
            fold_bout = zeros(nBouts,1);
            fold_bout(randperm(nBouts)) = mod(0:nBouts-1,nfold)+1;
            fold = fold_bout(bout_id);
            
            pred1 = nan(size(yA));
            pred2 = nan(size(yA));

            %  Does knowing the neural activity of animal B improve the prediction of animal A beyond what can already be predicted from their behaviors?
            



            for f = 1:nfold
                train = fold~=f;
                test = fold==f;
                pred1(test) = fitPredictGLM(X1,yA,train,test);
                pred2(test) = fitPredictGLM(X2,yA,train,test);
            end

            
            r_model1 = corr(yA,pred1,'Rows','complete');
            r_model2 = corr(yA,pred2,'Rows','complete');
            
            
            % Absolute improvement in cross-validated predictive correlation
            glm_difference = r_model2-r_model1;

            
            
                % PHASE-RANDOMIZED NEURAL B CONTROL - INDEPENDENT PLAY BOUTS
                n_shuff_glm = 1000;
                r_null = nan(n_shuff_glm,1);
                
                signal = delta_B;
                for b = 1:nBouts
                    x = signal(b,:);
                    bad = ~isfinite(x);
                    if all(bad), x(:) = 0;
                    elseif any(bad), x(bad) = mean(x(~bad)); end
                    signal(b,:) = x;
                end
                
                F0 = fft(signal,[],2);
                nTime = size(signal,2);
                pos = 2:(floor((nTime-1)/2)+1);
                
                for sh = 1:n_shuff_glm
                    F = F0;
                    F(:,pos) = F(:,pos).*exp(1i*2*pi*rand(nBouts,numel(pos)));
                    F(:,nTime-pos+2) = conj(F(:,pos));
                    B_rand = real(ifft(F,[],2));
                
                    B_rand = B_rand(:);
                    Xnull = [X1,B_rand(valid)];
                
                    pred_null = nan(size(yA));
                    for f = 1:nfold
                        train = fold~=f;
                        test = fold==f;
                        pred_null(test) = fitPredictGLM(Xnull,yA,train,test);
                    end
                    r_null(sh) = corr(yA,pred_null,'Rows','complete');
                end


            % After computing r_null
            glm_difference_null = r_null-r_model1;
            p_glm = (1+sum(glm_difference_null>=glm_difference))/(numel(r_null)+1);

            
            fprintf('Model 1 PCC = %.3f | Model 2 PCC = %.3f\n',r_model1,r_model2)
            fprintf('GLM difference = %.3f | Null = %.3f | p = %.4f\n', ...
                glm_difference,mean(glm_difference_null,'omitnan'),p_glm)
            fprintf('Raw r = %.3f | Residual r = %.3f | R2 A = %.3f | R2 B = %.3f\n', ...
                r_raw,r_residual,R2_A,R2_B)
            
            % Original outputs
            results(ns).r_raw = r_raw;
            results(ns).r_residual = r_residual;
            results(ns).p_raw = p_raw;
            results(ns).p_residual = p_residual;
            results(ns).betaA = betaA;
            results(ns).betaB = betaB;
            results(ns).R2_A = R2_A;
            results(ns).R2_B = R2_B;
            
            % Kingsbury-style outputs
            results(ns).r_model1 = r_model1;
            results(ns).r_model2 = r_model2;
            results(ns).glm_difference = glm_difference;
            results(ns).glm_difference_null = glm_difference_null;
            results(ns).p_glm = p_glm;


end

%% GLM IMPROVEMENT - ANIMAL-PAIR LEVEL

animal_number = [1 2 3 4 4 5 5];
animals = unique(animal_number);
nAnimals = numel(animals);

real_diff_session = [results.glm_difference];
null_diff_session = arrayfun(@(s) mean(s.glm_difference_null,'omitnan'),results);

assert(numel(real_diff_session)==numel(animal_number),'Session mapping mismatch');
assert(numel(null_diff_session)==numel(animal_number),'Session mapping mismatch');

% Retain only sessions with both real and null estimates
valid_session = isfinite(real_diff_session) & isfinite(null_diff_session);

real_diff_animal = nan(nAnimals,1);
null_diff_animal = nan(nAnimals,1);

for a = 1:nAnimals
    sel = animal_number==animals(a) & valid_session;
    real_diff_animal(a) = mean(real_diff_session(sel),'omitnan');
    null_diff_animal(a) = mean(null_diff_session(sel),'omitnan');
end

valid = isfinite(real_diff_animal) & isfinite(null_diff_animal);
Y = [real_diff_animal(valid),null_diff_animal(valid)];
n = size(Y,1);
assert(n>=2,'Insufficient animal pairs');

% One-sided Wilcoxon signed-rank test: Real > Null
if all(Y(:,1)==Y(:,2))
    p_animal = 1;
else
    p_animal = signrank(Y(:,1),Y(:,2),'tail','right','method','exact');
end

fprintf('\nANIMAL-PAIR LEVEL GLM IMPROVEMENT\n');
fprintf('Animal pairs: %d\n',n);
fprintf('Real: %.4f +/- %.4f SEM\n',mean(Y(:,1)),std(Y(:,1))/sqrt(n));
fprintf('Null: %.4f +/- %.4f SEM\n',mean(Y(:,2)),std(Y(:,2))/sqrt(n));
fprintf('One-sided signrank: p = %.5f\n',p_animal);

% PAIRED GLM IMPROVEMENT - ANIMAL PAIRS

figure('Color','w','Position',[100 100 450 450]); hold on

for a = 1:n
    plot([1 2],Y(a,:),'-o','Color',[.65 .65 .65],...
        'MarkerFaceColor',[.65 .65 .65],'MarkerSize',7);
end

errorbar(1:2,mean(Y,1),std(Y,0,1)/sqrt(n),...
    'kd','MarkerFaceColor','k','LineWidth',2,...
    'MarkerSize',9,'CapSize',10,'LineStyle','none');

yline(0,'k--')
xlim([.5 2.5])
xticks([1 2])
xticklabels({'Real neural B','Phase randomized B'})
ylabel('\Delta predictive r (Model 2 - Model 1)')
title(sprintf('GLM improvement | p = %.4f | n = %d',p_animal,n))
box off
set(gca,'FontSize',12,'TickDir','out')

% BOXPLOT GLM IMPROVEMENT - ANIMAL PAIRS

figure('Color','w','Position',[100 100 450 450]); hold on

boxplot(Y,'Labels',{'Real neural B','Phase randomized B'},...
    'Symbol','','Widths',.5,'Colors','k');

% Jittered individual animal-pair observations
rng(42)
for i = 1:2
    x = i+(rand(n,1)-.5)*.18;
    scatter(x,Y(:,i),45,'k','filled','MarkerFaceAlpha',.65);
end

yline(0,'k--')
ylabel('\Delta predictive r (Model 2 - Model 1)')
title(sprintf('GLM improvement | %d animal pairs',n))
box off

% Significance annotation
yl = ylim;
yr = diff(yl);
line_y = max(Y(:))+.08*yr;
text_y = line_y+.04*yr;

plot([1 1 2 2],...
    [line_y-.01*yr line_y line_y line_y-.01*yr],...
    'k','LineWidth',1.5);

text(1.5,text_y,sprintf('p = %.3g',p_animal),...
    'HorizontalAlignment','center');

ylim([min(yl(1),min(Y(:))-.05*yr),text_y+.08*yr])
set(gca,'FontSize',12,'TickDir','out')

%%%%%
%% FUNCTIONS
%%%%%
function pred = fitPredictGLM(X,y,train,test)
    Xtrain = X(train,:);
    Xtest = X(test,:);
    keep = true(1,size(Xtrain,2));
    keep(2:end) = std(Xtrain(:,2:end),0,1)>1e-12;
    pred = Xtest(:,keep)*(Xtrain(:,keep)\y(train));
end
