% Author: Matias Mugnaini
%% BEHAVIOR-REGRESSED INTERBRAIN DELTA CORRELATION
% Non-overlapping [-5,+10] s play-bout windows + within-segment lag correlations
saving_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Analysis results\Theta psth';
disp('loading')
load(fullfile(saving_folder,'behavior_structure_20bins_delta.mat'),'behavior_structure');
load(fullfile(saving_folder,'mi_structure_20bins_delta.mat'),'mi_structure');
load(fullfile(saving_folder,'animal_names_mi_structure_20bins_delta.mat'),'animal_names');

%% PARAMETERS
% overal_correlation_time = [-1 2]; %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% for PANEL B
overal_correlation_time = [-5 10]; %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% for PANEL D
max_lag_sec = 2;
lag_step_sec = 0.05;
n_shuffle = 10000;
smooth_window_sec = 0; % 0 = no smoothing; e.g. 0.3 for within-trimmed-segment Gaussian smoothing
animal_number = [1 2 3 4 4 5 5];
results = struct([]);
nSessions = numel(mi_structure);
assert(numel(animal_number)==nSessions,'Animal mapping does not match number of sessions');
lag_sec = -max_lag_sec:lag_step_sec:max_lag_sec;
lag_raw_all = nan(nSessions,numel(lag_sec));
lag_res_all = nan(nSessions,numel(lag_sec));

%% SESSION ANALYSES
for ns = 1:nSessions
    fprintf('\nSession %d\n',ns)
    psth_time = double(mi_structure(ns).psth_time(:)');
    psth_zscored = mi_structure(ns).psth_zscored;
    playbout_table = mi_structure(ns).play_bouts_table;
    if istable(playbout_table), bout_start = double(playbout_table{:,1});
    else, bout_start = double(playbout_table(:,1)); end
    bout_start = bout_start(:);
    nBouts = size(psth_zscored,2);
    assert(numel(bout_start)==nBouts,'Play-bout table/PSTH bout-count mismatch');
    assert(size(psth_zscored,3)==numel(psth_time),'PSTH time dimension mismatch');
    assert(all(isfinite(bout_start)),'Nonfinite bout onset');
    time_sel = psth_time>=overal_correlation_time(1) & psth_time<=overal_correlation_time(2);
    t = psth_time(time_sel);
    nTime = numel(t);
    assert(nTime>=3,'Too few time bins');
    dt = median(diff(t));
    assert(dt>0 && max(abs(diff(t)-dt))<1e-4*dt,'PSTH bins must be equally spaced');
    delta_A = reshape(psth_zscored(1,:,:),nBouts,[]);
    delta_B = reshape(psth_zscored(2,:,:),nBouts,[]);
    delta_A = delta_A(:,time_sel);
    delta_B = delta_B(:,time_sel);

    % Compute binary behavior indicators (one row per bout, including silent bouts)
    partners = unique(behavior_structure(ns).Behavior.Animal);
    % assert(numel(partners)==2,'Expected exactly two animals');
    reg = cell(1,2);
    for p_i = 1:2
        sel = strcmp(behavior_structure(ns).Behavior.Animal,partners{p_i});
        beh_start = double(behavior_structure(ns).Behavior.Start(sel));
        beh_end = double(behavior_structure(ns).Behavior.End(sel));
        R = zeros(nBouts,nTime);
        for pb_i = 1:nBouts
            t_abs = bout_start(pb_i)+t;
            hit = find(beh_start<t_abs(end) & beh_end>t_abs(1));
            for b_i = hit(:)'
                R(pb_i,:) = R(pb_i,:) | (t_abs>beh_start(b_i) & t_abs<beh_end(b_i));
            end
        end
        reg{p_i} = R;
    end
    reg_A = reg{1};
    reg_B = reg{2};
    assert(isequal(size(delta_A),size(delta_B),size(reg_A),size(reg_B)),'Matrix dimensions mismatch');

    % Split overlap between adjacent chronologically sorted windows at its midpoint
    abs_t = bout_start+t; % one absolute time per bout x bin
    keep_time = true(nBouts,nTime);
    [~,ord] = sort(bout_start);
    n_overlaps = 0;
    for k = 1:nBouts-1
        i = ord(k);
        j = ord(k+1);
        overlap_start = bout_start(j)+t(1);
        overlap_end = bout_start(i)+t(end);
        if overlap_start<=overlap_end
            cut = (overlap_start+overlap_end)/2;
            keep_time(i,:) = keep_time(i,:) & abs_t(i,:)<cut;
            keep_time(j,:) = keep_time(j,:) & abs_t(j,:)>=cut;
            n_overlaps = n_overlaps+1;
        end
    end
    kept_per_bout = sum(keep_time,2);
    fprintf('Overlapping neighboring windows: %d | Samples kept: %d/%d (%.1f%%) | Bouts with samples: %d/%d\n',...
        n_overlaps,nnz(keep_time),numel(keep_time),100*nnz(keep_time)/numel(keep_time),sum(kept_per_bout>0),nBouts);

    % Optional smoothing, restricted to each bout's RETAINED contiguous segment
    if smooth_window_sec>0
        smooth_bins = max(1,round(smooth_window_sec/dt));
        for b = 1:nBouts
            cols = find(keep_time(b,:));
            if numel(cols)>1
                delta_A(b,cols) = smoothdata(delta_A(b,cols),2,'gaussian',min(smooth_bins,numel(cols)));
                delta_B(b,cols) = smoothdata(delta_B(b,cols),2,'gaussian',min(smooth_bins,numel(cols)));
            end
        end
    end
    delta_A(~keep_time) = NaN;
    delta_B(~keep_time) = NaN;
    reg_A(~keep_time) = NaN;
    reg_B(~keep_time) = NaN;

    % Behavior-only regressions on UNIQUE retained samples
    rawA = delta_A(:);
    rawB = delta_B(:);
    behA = reg_A(:);
    behB = reg_B(:);
    valid = isfinite(rawA) & isfinite(rawB) & isfinite(behA) & isfinite(behB);
    assert(nnz(valid)>=3,'Insufficient valid samples after overlap trimming');
    yA = rawA(valid);
    yB = rawB(valid);
    X = [ones(nnz(valid),1),behA(valid),behB(valid)];
    fprintf('Behavior-design rank: %d/%d\n',rank(X),size(X,2));
    betas = pinv(X)*[yA,yB]; % Stable if a behavioral regressor is constant
    betaA = betas(:,1);
    betaB = betas(:,2);
    resA = yA-X*betaA;
    resB = yB-X*betaB;
    [r_raw,p_raw] = corr(yA,yB,'Type','Pearson');
    [r_residual,p_residual] = corr(resA,resB,'Type','Pearson');
    R2_A = 1-sum(resA.^2)/sum((yA-mean(yA)).^2);
    R2_B = 1-sum(resB.^2)/sum((yB-mean(yB)).^2);

    % Reconstruct bout x bin matrices with discarded/invalid time points as NaNs
    a_full = nan(numel(delta_A),1);
    b_full = nan(numel(delta_B),1);
    resA_full = nan(numel(delta_A),1);
    resB_full = nan(numel(delta_B),1);
    a_full(valid) = yA;
    b_full(valid) = yB;
    resA_full(valid) = resA;
    resB_full(valid) = resB;
    A_mat = reshape(a_full,nBouts,nTime);
    B_mat = reshape(b_full,nBouts,nTime);
    resA_mat = reshape(resA_full,nBouts,nTime);
    resB_mat = reshape(resB_full,nBouts,nTime);

    % Lag correlations within retained contiguous segments; positive lag = B later
    lag_bins = round(lag_sec/dt);
    [lag_raw,n_lag_raw] = lagCorrBouts(A_mat,B_mat,lag_bins);
    [lag_res,n_lag_res] = lagCorrBouts(resA_mat,resB_mat,lag_bins);
    lag_raw_all(ns,:) = lag_raw;
    lag_res_all(ns,:) = lag_res;
    [~,zero_idx] = min(abs(lag_sec));
    assert(abs(lag_raw(zero_idx)-r_raw)<1e-9 && abs(lag_res(zero_idx)-r_residual)<1e-9,...
        'Zero-lag correlation does not match pooled correlation');

    % Existing whole-bout residual shuffle (now using only unique, retained data)
    rng(1+ns)
    r_shuffle = nan(n_shuffle,1);
    n_null_pairs = nan(n_shuffle,1);
    active = find(any(isfinite(resA_mat),2) & any(isfinite(resB_mat),2));
    if numel(active)>=3
        for s = 1:n_shuffle
            p = randperm(numel(active));
            while any(p==1:numel(active)), p = randperm(numel(active)); end
            idx = 1:nBouts;
            idx(active) = active(p);
            shuffled_B = resB_mat(idx,:);
            sel = isfinite(resA_mat) & isfinite(shuffled_B);
            n_null_pairs(s) = nnz(sel);
            if nnz(sel)>=3
                r_shuffle(s) = corr(resA_mat(sel),shuffled_B(sel),'Type','Pearson');
            end
        end
    end
    r_null = r_shuffle(isfinite(r_shuffle));
    if isempty(r_null), p_perm = NaN; r_null_mean = NaN;
    else, p_perm = (sum(r_null>=r_residual)+1)/(numel(r_null)+1); r_null_mean = mean(r_null); end
    fprintf('Raw r=%.3f | Residual r=%.3f | R2 A=%.3f | R2 B=%.3f | Residual shuffle p=%.5f\n',...
        r_raw,r_residual,R2_A,R2_B,p_perm);

    % Outputs
    results(ns).r_raw = r_raw;
    results(ns).r_residual = r_residual;
    results(ns).p_raw = p_raw;
    results(ns).p_residual = p_residual;
    results(ns).betaA = betaA;
    results(ns).betaB = betaB;
    results(ns).R2_A = R2_A;
    results(ns).R2_B = R2_B;
    results(ns).r_shuffle = r_shuffle;
    results(ns).r_null_mean = r_null_mean;
    results(ns).p_perm = p_perm;
    results(ns).n_bouts = nBouts;
    results(ns).n_overlapping_neighbors = n_overlaps;
    results(ns).n_unique_samples = nnz(valid);
    results(ns).kept_per_bout = kept_per_bout;
    results(ns).keep_time = keep_time;
    results(ns).n_null_pairs = n_null_pairs;
    results(ns).lag_seconds = lag_sec;
    results(ns).lag_raw = lag_raw;
    results(ns).lag_residual = lag_res;
    results(ns).n_lag_raw = n_lag_raw;
    results(ns).n_lag_residual = n_lag_res;
end



%%

% ============================================================
% INTERBRAIN CORRELATION ACROSS SESSIONS
% ============================================================

r_raw = [results.r_raw];
p_raw = [results.p_raw];
r_residual = [results.r_residual];
sessions = 1:numel(results);


%% INTERBRAIN CORRELATION ACROSS ANIMAL PAIRS

animal_number = [1 2 3 4 4 5 5];
animals = unique(animal_number);
nAnimals = numel(animals);
alpha = 0.05;

r_raw = [results.r_raw];
p_raw = [results.p_raw];
r_residual = [results.r_residual];

assert(numel(r_raw)==numel(animal_number),'Session mapping mismatch');

fisherZ = @(r) atanh(max(min(r,1-1e-12),-1+1e-12));

r_raw_animal = nan(nAnimals,1);
r_residual_animal = nan(nAnimals,1);
p_raw_animal = nan(nAnimals,1);

valid_session = isfinite(r_raw) & isfinite(r_residual);

for a = 1:nAnimals
    sel = animal_number==animals(a) & valid_session;
    if ~any(sel), continue; end

    % Fisher-z averaging across repeated sessions
    r_raw_animal(a) = tanh(mean(fisherZ(r_raw(sel))));
    r_residual_animal(a) = tanh(mean(fisherZ(r_residual(sel))));

    % Combine session p-values using signed Stouffer's method
    ps = p_raw(sel);
    rs = r_raw(sel);

    if all(isfinite(ps))
        z = -norminv(max(ps/2,realmin)).*sign(rs);
        z_combined = sum(z)/sqrt(numel(z));
        p_raw_animal(a) = 2*normcdf(-abs(z_combined));
    end
end

%% PAIRED PLOT - ANIMAL PAIRS

if overal_correlation_time == [-1 2]
    valid = isfinite(r_raw_animal) & isfinite(r_residual_animal);
    
    figure('Color','w','Position',[200 200 650 400]); hold on
    
    for a = find(valid(:))'
        plot([1 2],[r_raw_animal(a) r_residual_animal(a)],'-o',...
            'Color',[.65 .65 .65],'LineWidth',1,...
            'MarkerFaceColor',[.65 .65 .65],'MarkerSize',10);
    
        % Red border for significant raw correlation
        if p_raw_animal(a)<alpha
            plot(1,r_raw_animal(a),'o',...
                'Color',[.8 .2 .2],'LineWidth',1.5,...
                'MarkerFaceColor',[.65 .65 .65],'MarkerSize',10);
        end
    end
    
    % Global mean, equally weighted across animal pairs
    mean_raw = tanh(mean(fisherZ(r_raw_animal(valid))));
    mean_residual = tanh(mean(fisherZ(r_residual_animal(valid))));
    
    plot([1 2],[mean_raw mean_residual],'-o',...
        'Color','k','LineWidth',3,'MarkerFaceColor','k','MarkerSize',8);
    
    xlim([.7 2.3])
    xticks([1 2])
    xticklabels({'Raw','Behavior-regressed'})
    ylabel('Interbrain correlation (r)')
    yline(0,'k--')
    box off
    set(gca,'FontSize',12,'TickDir','out')
    
    % STATISTICS - ANIMAL-PAIR LEVEL
    
    assert(nnz(valid)>=2,'Insufficient animal pairs');
    
    if all(r_raw_animal(valid)==r_residual_animal(valid))
        p_animal = 1;
        stats_animal = [];
    else
        [p_animal,~,stats_animal] = signrank(...
            r_raw_animal(valid),r_residual_animal(valid),'Method','exact');
    end
    
    title(sprintf('Animal pairs | p = %.4f | n = %d',p_animal,nnz(valid)));
    
    fprintf('Paired Wilcoxon signed-rank: p = %.4f, n = %d\n',...
        p_animal,nnz(valid));
    
    % SUMMARY TABLE
    
    summary_animal = table(animals(:),r_raw_animal,r_residual_animal,...
        r_raw_animal-r_residual_animal,p_raw_animal,...
        'VariableNames',{'AnimalPair','Raw_r','Residual_r',...
        'Reduction_r','P_raw'});
    
    disp(summary_animal)


            % EFFECT SIZE - RAW VS BEHAVIOR-REGRESSED CORRELATION
            r_raw = summary_animal.Raw_r;
            r_res = summary_animal.Residual_r;
            
            fisherZ = @(r) atanh(max(min(r,1-1e-12),-1+1e-12));
            dz = fisherZ(r_raw)-fisherZ(r_res);
            dz = dz(isfinite(dz));
            
            cohens_dz = mean(dz)/std(dz);
            
            % Complementary parametric test
            [~,p_two,ci,stats] = ttest(dz,0,'Tail','both');
            [~,p_one] = ttest(dz,0,'Tail','right');
            
            fprintf('Paired Cohen''s dz = %.4f\n',cohens_dz)
            fprintf('t(%d) = %.4f\n',stats.df,stats.tstat)
            fprintf('Two-sided paired t-test: p = %.4f\n',p_two)
            fprintf('One-sided paired t-test (Raw > Residual): p = %.4f\n',p_one)
            fprintf('95%% CI of mean difference: [%.4f, %.4f]\n',ci)

end


%% OVERLAID LAGGED INTERBRAIN CORRELATIONS - ORIGINAL AND NORMALIZED

if overal_correlation_time == [-5 10]

    select_corr = 'raw'; % 'raw', 'residual', 'both'
    average_by = 'animal'; % 'session' or 'animal'
    show_individual = false;
    symmetrize_lags = true;
    shade_alpha = 0.2;
    lag_limit = 2;
    
    lag_matrices = {lag_raw_all,lag_res_all};
    colors = {[0.2 0.45 0.8],[0.85 0.3 0.25]};
    corr_names = {'Raw','Behavior-regressed'};
    
    switch select_corr
        case 'raw', selected = 1;
        case 'residual', selected = 2;
        case 'both', selected = 1:2;
    end
    
    % SYMMETRIZE POSITIVE AND NEGATIVE LAGS
    
    lag_original = lag_sec(:)';
    
    if symmetrize_lags
        tol = median(diff(lag_original))*1e-4;
        pos_idx = find(lag_original>=-tol);
        neg_idx = nan(size(pos_idx));
    
        for j = 1:numel(pos_idx)
            [err,idx] = min(abs(lag_original+lag_original(pos_idx(j))));
            if err<tol, neg_idx(j)=idx; end
        end
    
        valid = isfinite(neg_idx);
        pos_idx = pos_idx(valid);
        neg_idx = neg_idx(valid);
        lag_plot = abs(lag_original(pos_idx));
    
        for c = 1:numel(lag_matrices)
            M = lag_matrices{c};
            lag_matrices{c} = (M(:,pos_idx)+M(:,neg_idx))/2;
        end
    else
        lag_plot = lag_original;
    end
    
    % PLOT
    
    animals = unique(animal_number);
    titles = {'Original correlation','Peak-normalized correlation'};
    ylabels = {'Interbrain correlation (r)',...
        'Normalized correlation (r/r_{max})'};
    
    figure('Color','w','Position',[200 200 800 350]);
    
    for sp = 1:2
        subplot(1,2,sp); hold on
    
        for c = selected
            M = lag_matrices{c};
    
            % Normalize each session by its own maximum
            if sp == 2
                max_r = max(M,[],2,'omitnan');
                valid_peak = isfinite(max_r) & max_r>0;
                M(valid_peak,:) = M(valid_peak,:)./max_r(valid_peak);
                M(~valid_peak,:) = NaN;
            end
    
            % Average repeated sessions within each animal pair
            if strcmp(average_by,'animal')
                M_animal = nan(numel(animals),numel(lag_plot));
                for a = 1:numel(animals)
                    M_animal(a,:) = mean(M(animal_number==animals(a),:),1,'omitnan');
                end
                M = M_animal;
            end
    
            % Mean and SD
            mean_r = mean(M,1,'omitnan');
            std_r = std(M,0,1,'omitnan');
    
            fill([lag_plot fliplr(lag_plot)],...
                [mean_r+std_r fliplr(mean_r-std_r)],...
                colors{c},'FaceAlpha',shade_alpha,...
                'EdgeColor','none','HandleVisibility','off');
    
            if show_individual
                for i = 1:size(M,1)
                    plot(lag_plot,M(i,:),'Color',colors{c}*.4+.6,...
                        'LineWidth',0.8,'HandleVisibility','off');
                end
            end
    
            plot(lag_plot,mean_r,'Color',colors{c},...
                'LineWidth',3,'DisplayName',corr_names{c});
        end
    
    
        if symmetrize_lags
            xlim([0 lag_limit]);
            xlabel('Absolute lag (s)');
        else
            xline(0,'k--','HandleVisibility','off');
            xlim([-lag_limit lag_limit]);
            xlabel('Lag (s; + = B later)');
        end
    
        ylabel(ylabels{sp});
        title(titles{sp});
        legend('Location','best','Box','off');
        set(gca,'FontSize',12);
        axis square
        box off
    end
    
    sgtitle(['Mean \pm SD | Averaged by ' average_by]);

end

%% LOCAL FUNCTION
function [r,n] = lagCorrBouts(A,B,lags)
    nTime = size(A,2);
    r = nan(1,numel(lags));
    n = zeros(1,numel(lags));
    for k = 1:numel(lags)
        d = lags(k);
        if abs(d)>=nTime, continue; end
        if d>=0
            a = A(:,1:nTime-d);
            b = B(:,1+d:nTime);
        else
            d = -d;
            a = A(:,1+d:nTime);
            b = B(:,1:nTime-d);
        end
        good = isfinite(a) & isfinite(b);
        n(k) = nnz(good);
        if n(k)>=3
            r(k) = corr(a(good),b(good),'Type','Pearson');
        end
    end
end
