% Author: Matias Mugnaini
%% BEHAVIOR-REGRESSED INTERBRAIN DELTA CORRELATION
% Four time conditions, using unique available samples and a common session regression.
% Baseline: all outside-bout samples OR clean pre-onset windows.
% Whole available = union of retained PSTH windows, not the full continuous recording.
saving_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\play bout analysis behavior and physiology\Data\Analysis results\Theta psth';
disp('loading')
load(fullfile(saving_folder,'behavior_structure_20bins_delta.mat'),'behavior_structure');
load(fullfile(saving_folder,'mi_structure_20bins_delta.mat'),'mi_structure');
load(fullfile(saving_folder,'animal_names_mi_structure_20bins_delta.mat'),'animal_names');

%% PARAMETERS

signal_type = 'raw';

overal_correlation_time = [-5 10];
bout_onset_sec = 1; % First N seconds after actual play-bout onset, capped at bout end
outside_mode = 'pre_onset'; % 'outside' = all non-bout time; 'pre_onset' = clean pre-onset windows
pre_onset_sec = 1; % Duration before onset (s); entire interval must be free of other play bouts
match_onset_to_clean_pre = true; % true: onset condition also restricted to bouts with clean pre-onset windows
min_condition_bins = 3; % Minimum paired samples for a correlation
max_lag_sec = 1;
lag_step_sec = 0.05;
n_shuffle = 10000;
smooth_window_sec = 0; % 0 = no smoothing; e.g. 0.3 for within-trimmed-segment Gaussian smoothing
remove_delta_outliers = true;
outlier_threshold = 20;% 20; % Robust SD (median absolute deviation scaled to SD)
outlier_padding_sec = 0.5; % Exclude +/- this many seconds around each outlier
animal_number = [1 2 3 4 4 5 5];
results = struct([]);
nSessions = numel(mi_structure);
assert(numel(animal_number)==nSessions,'Animal mapping does not match number of sessions');
assert(isfinite(bout_onset_sec) && bout_onset_sec>0,'Invalid onset duration');
outside_mode = validatestring(outside_mode,{'outside','pre_onset'});
assert(isscalar(pre_onset_sec) && isfinite(pre_onset_sec) && pre_onset_sec>0,'Invalid pre-onset duration');
if strcmp(outside_mode,'pre_onset') && pre_onset_sec > max(0,-overal_correlation_time(1))
    warning('Pre-onset duration exceeds the nominal pre-bout PSTH window; only available samples can contribute.');
end
if strcmp(outside_mode,'outside')
    outside_label = 'Outside bout'; outside_key = 'Outside';
else
    outside_label = sprintf('Pre-onset (%.3g s)',pre_onset_sec); outside_key = 'PreOnset';
end
onset_label = sprintf('Onset (first %.3g s)',bout_onset_sec);
assert(min_condition_bins>=3 && min_condition_bins==round(min_condition_bins),'Invalid minimum sample count');
assert(max_lag_sec>0 && lag_step_sec>0,'Invalid lag settings');
assert(isscalar(outlier_threshold) && isfinite(outlier_threshold) && outlier_threshold>0,'Invalid outlier threshold');
assert(isscalar(outlier_padding_sec) && isfinite(outlier_padding_sec) && outlier_padding_sec>=0,'Invalid outlier padding');
lag_sec = (-floor(max_lag_sec/lag_step_sec+1e-9):floor(max_lag_sec/lag_step_sec+1e-9))*lag_step_sec;
lag_raw_all = nan(nSessions,numel(lag_sec));
lag_res_all = nan(nSessions,numel(lag_sec));
condition_names = {'Within bout',outside_label,'Whole available',onset_label};
nConditions = numel(condition_names);
r_raw_condition = nan(nSessions,nConditions);
r_res_condition = nan(nSessions,nConditions);
n_condition_bins = zeros(nSessions,nConditions);
lag_raw_condition = nan(nSessions,nConditions,numel(lag_sec));
lag_res_condition = lag_raw_condition;
n_lag_condition = zeros(nSessions,nConditions,numel(lag_sec));

%% SESSION ANALYSES
for ns = 1:nSessions
    fprintf('\nSession %d\n',ns)
    psth_time = double(mi_structure(ns).psth_time(:)');
    psth_zscored = mi_structure(ns).psth_zscored;
    playbout_table = mi_structure(ns).play_bouts_table;
    if istable(playbout_table), bt = double(playbout_table{:,1:2});
    else, bt = double(playbout_table(:,1:2)); end
    bout_start = bt(:,1); bout_end = bt(:,2);
    assert(all(isfinite(bt(:))) && all(bout_end>bout_start),'Invalid bout start/end times');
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
    T = behavior_structure(ns).Behavior;
    animal_labels = string(T.Animal(:));
    partners = unique(animal_labels);
    partners = partners(~ismissing(partners) & strlength(strtrim(partners))>0);
    % assert(numel(partners)==2,'Expected exactly two annotated animals; inspect Behavior.Animal');
    reg = cell(1,2);
    for p_i = 1:2
        sel = strcmp(animal_labels,partners(p_i));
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
    % Additional deduplication of coincident timestamps, without regridding.
    keep_time = keep_time & isfinite(delta_A) & isfinite(delta_B);
    ix = find(keep_time);
    [sorted_t,order_t] = sort(abs_t(ix));
    tol_t = max(1e-7*dt,4*eps(max([1;abs(sorted_t(:))])));
    distinct = [true;diff(sorted_t(:))>tol_t];
    keep_time(ix) = false;
    if ~isempty(ix), keep_time(ix(order_t(distinct))) = true; end
    assert(all(diff(sort(abs_t(keep_time)))>tol_t),'Duplicate time bins');
    % Delta outliers: estimate robust center/scale on unique paired samples only.
    % Reject both animals at the same absolute times, including the padding.
    keep_before_outliers = keep_time;
    ix = find(keep_before_outliers); ix = ix(:);
    sample_t = abs_t(ix);
    [sample_t,ord_t] = sort(sample_t(:));
    ix = ix(ord_t);
    outlier_seed_mask = false(nBouts,nTime,2);
    outlier_mask = false(nBouts,nTime);
    outlier_center = nan(1,2); outlier_scale = nan(1,2);
    outlier_scale_method = strings(1,2);
    if remove_delta_outliers && ~isempty(ix)
        xA = double(delta_A(ix)); xB = double(delta_B(ix));
        D = [xA(:),xB(:)];
        seed = false(numel(ix),2);
        for a = 1:2
            x = D(:,a);
            med = median(x);
            sd = 1.4826*median(abs(x-med));
            outlier_scale_method(a) = "MAD";
            if ~isfinite(sd) || sd<=0
                sd = std(x,0);
                outlier_scale_method(a) = "STD fallback";
                warning('Session %d animal %d: zero/invalid MAD; using ordinary SD',ns,a);
            end
            outlier_center(a) = med; outlier_scale(a) = sd;
            if isfinite(sd) && sd>0
                seed(:,a) = abs(x-med)>outlier_threshold*sd;
            end
            tmp = false(nBouts,nTime); tmp(ix(seed(:,a))) = true;
            outlier_seed_mask(:,:,a) = tmp;
        end
        seed_t = sample_t(any(seed,2));
        % Nearest outlier in absolute time; padding crosses PSTH-row boundaries.
        if numel(seed_t)==1
            reject = abs(sample_t-seed_t)<=outlier_padding_sec+tol_t;
        elseif numel(seed_t)>1
            nearest_seed = interp1(seed_t,seed_t,sample_t,'nearest','extrap');
            reject = abs(sample_t-nearest_seed)<=outlier_padding_sec+tol_t;
        else
            reject = false(size(sample_t));
        end
        outlier_mask(ix(reject)) = true;
        keep_time = keep_time & ~outlier_mask;
    end
    n_before_outliers = nnz(keep_before_outliers);
    n_removed_outliers = nnz(outlier_mask);
    fprintf('Delta outliers | A=%d | B=%d | union=%d | removed with padding=%d/%d (%.2f%%)\n',...
        nnz(outlier_seed_mask(:,:,1)),nnz(outlier_seed_mask(:,:,2)),...
        nnz(any(outlier_seed_mask,3)),n_removed_outliers,n_before_outliers,...
        100*n_removed_outliers/max(n_before_outliers,1));
    kept_per_bout = sum(keep_time,2);
    fprintf('Overlapping neighboring windows: %d | Samples kept: %d/%d (%.1f%%) | Bouts with samples: %d/%d\n',...
        n_overlaps,nnz(keep_time),numel(keep_time),100*nnz(keep_time)/numel(keep_time),sum(kept_per_bout>0),nBouts);

    % Optional smoothing, restricted to each bout's RETAINED contiguous segment
    if smooth_window_sec>0
        smooth_bins = max(1,round(smooth_window_sec/dt));
        for b = 1:nBouts
            cols = find(keep_time(b,:)); cols = cols(:)';
            if isempty(cols), continue; end
            edges = [0,find(diff(cols)>1),numel(cols)];
            for j = 1:numel(edges)-1
                cc = cols(edges(j)+1:edges(j+1));
                if numel(cc)>1
                    delta_A(b,cc) = smoothdata(delta_A(b,cc),2,'gaussian',min(smooth_bins,numel(cc)));
                    delta_B(b,cc) = smoothdata(delta_B(b,cc),2,'gaussian',min(smooth_bins,numel(cc)));
                end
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
    if max(abs(lag_sec-lag_bins*dt))>1e-6*dt
        warning('Session %d: requested lags rounded to nearest neural bin',ns);
    end
    [lag_raw,n_lag_raw] = lagCorrBouts(A_mat,B_mat,lag_bins,3);
    [lag_res,n_lag_res] = lagCorrBouts(resA_mat,resB_mat,lag_bins,3);
    lag_raw_all(ns,:) = lag_raw;
    lag_res_all(ns,:) = lag_res;
    [~,zero_idx] = min(abs(lag_sec));
    assert(isequaln(isnan(lag_raw(zero_idx)),isnan(r_raw)) && ...
        (isnan(r_raw) || abs(lag_raw(zero_idx)-r_raw)<1e-9) && ...
        isequaln(isnan(lag_res(zero_idx)),isnan(r_residual)) && ...
        (isnan(r_residual) || abs(lag_res(zero_idx)-r_residual)<1e-9),...
        'Zero-lag correlation does not match pooled correlation');

    % Four conditions on absolute time, independent of the source PSTH window.
    valid_mat = reshape(valid,nBouts,nTime);
    within = false(nBouts,nTime); onset = within; pre_onset = within;
    clean_pre_bouts = false(nBouts,1);
    for b = 1:nBouts
        within = within | (abs_t>=bout_start(b) & abs_t<bout_end(b));
        pre_start = bout_start(b)-pre_onset_sec;
        pre_end = bout_start(b);
        % Reject the ENTIRE pre-onset interval if any actual play bout overlaps it.
        % Half-open intervals: a previous bout ending exactly at pre_start is OK.
        clean_pre_bouts(b) = ~any(bout_start<pre_end & bout_end>pre_start);
        if clean_pre_bouts(b)
            pre_onset = pre_onset | (abs_t>=pre_start & abs_t<pre_end);
        end
        if ~strcmp(outside_mode,'pre_onset') || ~match_onset_to_clean_pre || clean_pre_bouts(b)
            onset = onset | (abs_t>=bout_start(b) & abs_t<min(bout_end(b),bout_start(b)+bout_onset_sec));
        end
    end
    % Use one common baseline mask for outlier diagnostics and correlations.
    outside_all = ~within;
    if strcmp(outside_mode,'pre_onset')
        outside_selected = pre_onset & outside_all;
    else
        outside_selected = outside_all;
    end
    n_pre_bins_per_bout = zeros(nBouts,1);
    for b = find(clean_pre_bouts(:))'
        n_pre_bins_per_bout(b) = nnz(valid_mat & abs_t>=bout_start(b)-pre_onset_sec & abs_t<bout_start(b));
    end
    fprintf('Clean %.3g s pre-onset windows: %d/%d | With retained bins: %d | Baseline: %s\n',...
        pre_onset_sec,nnz(clean_pre_bouts),nBouts,nnz(n_pre_bins_per_bout>0),outside_label);
    % Count removed samples separately for each time condition.
    pre_masks = {within & keep_before_outliers,outside_selected & keep_before_outliers,...
        keep_before_outliers,onset & keep_before_outliers};
    n_before_condition = cellfun(@nnz,pre_masks);
    n_removed_condition = cellfun(@(m) nnz(m & outlier_mask),pre_masks);
    pct_removed_condition = 100*n_removed_condition./max(n_before_condition,1);
    pct_removed_condition(n_before_condition==0) = NaN;
    within = within & valid_mat;
    outside = outside_selected & valid_mat;
    onset = onset & valid_mat;
    condition_masks = {within,outside,valid_mat,onset};
    assert(~any(within(:) & outside(:)) && ~any(onset(:) & ~within(:)),...
        'Condition masks inconsistent');
    if strcmp(outside_mode,'outside')
        assert(nnz(within)+nnz(outside)==nnz(valid_mat),'Outside/within must partition all retained samples');
    end

    for c = 1:nConditions
        mask = condition_masks{c};
        n_condition_bins(ns,c) = nnz(mask);
        [r_raw_condition(ns,c),~] = safeConditionCorr(A_mat(mask),B_mat(mask),min_condition_bins);
        [r_res_condition(ns,c),~] = safeConditionCorr(resA_mat(mask),resB_mat(mask),min_condition_bins);
        % Both lagged samples must belong to the SAME contiguous retained condition segment.
        a = A_mat; b = B_mat; ea = resA_mat; eb = resB_mat;
        a(~mask) = NaN; b(~mask) = NaN; ea(~mask) = NaN; eb(~mask) = NaN;
        [lr,nr] = lagCorrBouts(a,b,lag_bins,min_condition_bins);
        [le,ne] = lagCorrBouts(ea,eb,lag_bins,min_condition_bins);
        assert(isequal(nr,ne),'Raw/residual sample counts differ');
        lag_raw_condition(ns,c,:) = reshape(lr,1,1,[]);
        lag_res_condition(ns,c,:) = reshape(le,1,1,[]);
        n_lag_condition(ns,c,:) = reshape(nr,1,1,[]);
        assert((isnan(lr(zero_idx)) && isnan(r_raw_condition(ns,c))) || ...
            abs(lr(zero_idx)-r_raw_condition(ns,c))<1e-9,'Raw condition zero lag mismatch');
        assert((isnan(le(zero_idx)) && isnan(r_res_condition(ns,c))) || ...
            abs(le(zero_idx)-r_res_condition(ns,c))<1e-9,'Residual condition zero lag mismatch');
        fprintf('%-23s | bins=%6d | raw r=% .3f | residual r=% .3f\n',...
            condition_names{c},n_condition_bins(ns,c),r_raw_condition(ns,c),r_res_condition(ns,c));
    end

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
    if isempty(r_null) || ~isfinite(r_residual), p_perm = NaN; r_null_mean = mean(r_null,'omitnan');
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
    results(ns).remove_delta_outliers = remove_delta_outliers;
    results(ns).outlier_threshold = outlier_threshold;
    results(ns).outlier_padding_sec = outlier_padding_sec;
    results(ns).outlier_center = outlier_center;
    results(ns).outlier_scale = outlier_scale;
    results(ns).outlier_scale_method = outlier_scale_method;
    results(ns).outlier_seed_mask = outlier_seed_mask;
    results(ns).outlier_mask = outlier_mask;
    results(ns).keep_before_outliers = keep_before_outliers;
    results(ns).n_removed_outliers = n_removed_outliers;
    results(ns).pct_removed_outliers = 100*n_removed_outliers/max(n_before_outliers,1);
    results(ns).n_before_condition = n_before_condition;
    results(ns).n_removed_condition = n_removed_condition;
    results(ns).pct_removed_condition = pct_removed_condition;
    results(ns).n_null_pairs = n_null_pairs;
    results(ns).lag_seconds = lag_sec;
    results(ns).lag_raw = lag_raw;
    results(ns).lag_residual = lag_res;
    results(ns).n_lag_raw = n_lag_raw;
    results(ns).n_lag_residual = n_lag_res;
    results(ns).outside_mode = outside_mode;
    results(ns).pre_onset_sec = pre_onset_sec;
    results(ns).match_onset_to_clean_pre = match_onset_to_clean_pre;
    results(ns).clean_pre_bouts = clean_pre_bouts;
    results(ns).n_pre_bins_per_bout = n_pre_bins_per_bout;
    results(ns).n_clean_pre_bouts = nnz(clean_pre_bouts);
    results(ns).n_clean_pre_bouts_with_data = nnz(n_pre_bins_per_bout>0);
    results(ns).condition_names = condition_names;
    results(ns).condition_masks = condition_masks;
    results(ns).bout_times = bt;
    results(ns).psth_time_selected = t;
    results(ns).r_raw_condition = r_raw_condition(ns,:);
    results(ns).r_res_condition = r_res_condition(ns,:);
    results(ns).n_condition_bins = n_condition_bins(ns,:);
    results(ns).lag_raw_condition = reshape(lag_raw_condition(ns,:,:),nConditions,[]);
    results(ns).lag_res_condition = reshape(lag_res_condition(ns,:,:),nConditions,[]);
    results(ns).n_lag_condition = reshape(n_lag_condition(ns,:,:),nConditions,[]);

     % PLAY VS NON-PLAY TIME - PER SESSION
    
    % PROPORTION OF TIME SPENT PLAYING - PER SESSION

    pre_time = 5;
    post_time = 10;
    last_reference = 'onset'; % 'onset' or 'offset'
    
    nSessions = numel(results);
    
    total_session_time = nan(nSessions,1);
    total_play_time = nan(nSessions,1);
    total_nonplay_time = nan(nSessions,1);
    pct_play_session = nan(nSessions,1);
    
    available_neural_time = nan(nSessions,1);
    available_play_time = nan(nSessions,1);
    available_nonplay_time = nan(nSessions,1);
    pct_play_available = nan(nSessions,1);
    
    for ns = 1:nSessions
        bt = sortrows(results(ns).bout_times,1);
    
        % Continuous session boundaries
        session_start = min(bt(:,1))-pre_time;
    
        if strcmpi(last_reference,'onset')
            session_end = max(bt(:,1))+post_time;
        else
            session_end = max(bt(:,2))+post_time;
        end
    
        total_session_time(ns) = session_end-session_start;
    
        % Clip bouts to session boundaries
        bt(:,1) = max(bt(:,1),session_start);
        bt(:,2) = min(bt(:,2),session_end);
        bt = bt(bt(:,2)>bt(:,1),:);
    
        % Merge overlapping play bouts to avoid counting time twice
        merged = bt(1,:);
        for b = 2:size(bt,1)
            if bt(b,1)<=merged(end,2)
                merged(end,2) = max(merged(end,2),bt(b,2));
            else
                merged(end+1,:) = bt(b,:);
            end
        end
    
        total_play_time(ns) = sum(merged(:,2)-merged(:,1));
        total_nonplay_time(ns) = total_session_time(ns)-total_play_time(ns);
        pct_play_session(ns) = 100*total_play_time(ns)/total_session_time(ns);
    
        % Actual available neural time after overlap and outlier removal
        dt = median(diff(results(ns).psth_time_selected));
        n_bins = results(ns).n_condition_bins;
    
        available_play_time(ns) = n_bins(1)*dt;
        available_nonplay_time(ns) = n_bins(2)*dt;
        available_neural_time(ns) = n_bins(3)*dt;
    
        pct_play_available(ns) = ...
            100*available_play_time(ns)/available_neural_time(ns);
    end
    

end


 % SUMMARY TABLE
    
    play_time_summary = table((1:nSessions)',animal_number(:),...
        total_session_time,total_play_time,total_nonplay_time,...
        pct_play_session,available_neural_time,available_play_time,...
        available_nonplay_time,pct_play_available,...
        'VariableNames',{'Session','AnimalPair',...
        'Session_time_s','Play_time_s','Nonplay_time_s','Play_pct_session',...
        'Available_time_s','Available_play_s','Available_nonplay_s',...
        'Play_pct_available'});
    
    disp(play_time_summary)
    
    fprintf('\nMean percentage of session spent playing: %.2f +/- %.2f SD\n',...
        mean(pct_play_session,'omitnan'),std(pct_play_session,'omitnan'));
    
    fprintf('Mean percentage of available neural time spent playing: %.2f +/- %.2f SD\n',...
        mean(pct_play_available,'omitnan'),std(pct_play_available,'omitnan'));

    mean(pct_play_available)
    std(pct_play_available)

%% OUTLIER REMOVAL DIAGNOSTICS
outlier_summary = array2table(vertcat(results.pct_removed_condition),...
    'VariableNames',{'Within_pct',[outside_key '_pct'],'Whole_pct','Onset_pct'});
outlier_summary = addvars(outlier_summary,(1:nSessions)',animal_number(:),...
    'Before',1,'NewVariableNames',{'Session','AnimalPair'});
disp(outlier_summary)




%% FOUR CONDITIONS - ZERO-LAG CORRELATIONS AND ANIMAL-PAIR MEANS

% figure;plot(pct_play_available,session_wide,'o');[r,p] = corr(pct_play_available,session_wide)




% Fisher-z average repeated sessions; preserve missing observations.
z_raw_condition = fisherCondition(r_raw_condition);
z_res_condition = fisherCondition(r_res_condition);
z_raw_pair = nan(numel(animals),nConditions);
z_res_pair = z_raw_pair;
lag_raw_pair = nan(numel(animals),nConditions,numel(lag_sec));
lag_res_pair = lag_raw_pair;
for a = 1:numel(animals)
    sel = animal_number(:)==animals(a);
    z_raw_pair(a,:) = mean(z_raw_condition(sel,:),1,'omitnan');
    z_res_pair(a,:) = mean(z_res_condition(sel,:),1,'omitnan');
    lag_raw_pair(a,:,:) = tanh(mean(fisherCondition(lag_raw_condition(sel,:,:)),1,'omitnan'));
    lag_res_pair(a,:,:) = tanh(mean(fisherCondition(lag_res_condition(sel,:,:)),1,'omitnan'));
end
r_raw_pair = tanh(z_raw_pair);
r_res_pair = tanh(z_res_pair);
condition_keys = {'Within',outside_key,'Whole','Onset'};
summary_conditions = table((1:nSessions)',animal_number(:),'VariableNames',{'Session','AnimalPair'});
for c = 1:nConditions
    key = condition_keys{c};
    summary_conditions.(['Raw_' key]) = r_raw_condition(:,c);
    summary_conditions.(['Residual_' key]) = r_res_condition(:,c);
    summary_conditions.(['Bins_' key]) = n_condition_bins(:,c);
end
disp(summary_conditions)



%% LAG CORRELATIONS - FOUR CONDITIONS, ANIMAL-PAIR MEAN +/- STD
figure('Color','w','Position',[100 100 1050 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
lag_values = {lag_raw_pair,lag_res_pair};
for m = 1:2
    nexttile; hold on
    for c = 1:nConditions
        M = reshape(lag_values{m}(:,c,:),numel(animals),[]);
        mu = mean(M,1,'omitnan'); sd = std(M,0,1,'omitnan');
        sd(sum(isfinite(M),1)<2) = NaN;
        % Draw separate shaded runs to avoid spanning missing lags.
        ok = isfinite(mu) & isfinite(sd);
        edges = diff([false,ok,false]); lo = find(edges==1); hi = find(edges==-1)-1;
        for j = 1:numel(lo)
            ix = lo(j):hi(j);
            if numel(ix)>1
                fill([lag_sec(ix),fliplr(lag_sec(ix))],...
                    [mu(ix)-sd(ix),fliplr(mu(ix)+sd(ix))],condition_colors(c,:),...
                    'FaceAlpha',.12,'EdgeColor','none','HandleVisibility','off');
            end
        end
        plot(lag_sec,mu,'Color',condition_colors(c,:),'LineWidth',2,'DisplayName',condition_names{c});
    end
    xline(0,'k:','HandleVisibility','off'); yline(0,'k:','HandleVisibility','off');
    if max_lag_sec>0, xlim([-max_lag_sec max_lag_sec]); end
    xlabel('Lag (s; + = B later)'); ylabel('Pearson r');
    if m==1, title('Raw'); else, title('Behavior residual'); end
    legend('Location','best','Box','off'); box off
end
sgtitle(sprintf('Mean +/- SD across %d animal pairs | same-condition contiguous segments',numel(animals)));


%% NONPARAMETRIC REPEATED-MEASURES ANOVA + SELECTABLE CONDITIONS

analysis_level = 'animal'; % 'session' or 'animal'
signal_type = 'raw';       % 'raw' or 'residual'
alpha = 0.05;

% Select conditions and their plotting order
conditions_to_compare = {'Preonset','Onset','Wholeavailable'};

% Available: 'Within', 'Preonset' (or 'Outside'), 'Wholeavailable', 'Onset'
if strcmpi(outside_mode,'pre_onset')
    available_conditions = {'Within','Preonset','Wholeavailable','Onset'};
else
    available_conditions = {'Within','Outside','Wholeavailable','Onset'};
end

[found,selected_idx] = ismember(lower(string(conditions_to_compare)),...
    lower(string(available_conditions)));
assert(all(found),'Unknown condition or incompatible outside_mode');
assert(numel(unique(selected_idx))==numel(selected_idx),'Repeated conditions');
assert(numel(selected_idx)>=2,'Select at least two conditions');

selected_names = condition_names(selected_idx);

switch lower(signal_type)
    case 'raw'
        R = r_raw_condition;
        R_animal = r_raw_pair;
    case 'residual'
        R = r_res_condition;
        R_animal = r_res_pair;
end

switch lower(analysis_level)
    case 'session'
        M = R(:,selected_idx);
    case 'animal'
        M = R_animal(:,selected_idx);
end

% Retain complete observations across selected conditions only
valid = all(isfinite(M),2);
M = M(valid,:);
[n,k] = size(M);
assert(n>=2,'Insufficient complete observations');

% Friedman test (or signrank if only two conditions)
if k>=3
    [p_friedman,tbl_friedman,stats_friedman] = friedman(M,1,'off');
    chi2_friedman = tbl_friedman{2,5};
    kendall_W = chi2_friedman/(n*(k-1));

    fprintf('\nFRIEDMAN TEST | %s | %s\n',analysis_level,signal_type);
    fprintf('N = %d | Chi-square(%d) = %.4f | p = %.5f\n',...
        n,k-1,chi2_friedman,p_friedman);
    fprintf('Kendall''s W = %.4f\n',kendall_W);
    disp(tbl_friedman)
else
    d = M(:,1)-M(:,2);
    if all(d==0), p_friedman = 1;
    else, p_friedman = signrank(d,0,'Method','exact'); end
    kendall_W = NaN;
    fprintf('\nPAIRED SIGNRANK | N = %d | p = %.5f\n',n,p_friedman);
end

% POSTHOC - PAIRED WILCOXON SIGNED-RANK TESTS

C = nchoosek(1:k,2);
nComparisons = size(C,1);
p_posthoc = nan(nComparisons,1);
median_difference = nan(nComparisons,1);

for i = 1:nComparisons
    d = M(:,C(i,1))-M(:,C(i,2));
    median_difference(i) = median(d);
    if all(d==0)
        p_posthoc(i) = 1;
    else
        p_posthoc(i) = signrank(d,0,'Method','exact');
    end
end

% Bonferroni correction
p_adjusted = min(p_posthoc*nComparisons,1);

labels = string(selected_names(:));
posthoc_results = table(labels(C(:,1)),labels(C(:,2)),...
    median_difference,p_posthoc,p_adjusted,p_adjusted<alpha,...
    'VariableNames',{'Condition_1','Condition_2',...
    'Median_difference','P_raw','P_Bonferroni','Significant'});

disp(posthoc_results)

% PAIRED PLOT - SELECTED CONDITIONS

figure('Color','w','Position',[100 100 550 450]); hold on

all_colors = [.55 0 .45;      % Within
              .65 .65 .65;   % Preonset / Outside
              .20 .45 .80;   % Whole available
              .20 .70 .30];  % Onset

colors = all_colors(selected_idx,:);

% Individual sessions or animal pairs
for i = 1:n
    plot(1:k,M(i,:),'-','Color',[.75 .75 .75],'LineWidth',1);
end

for c = 1:k
    scatter(c*ones(n,1),M(:,c),60,colors(c,:),'filled',...
        'MarkerEdgeColor','k');
end

% Fisher-z averaged correlations
Z = atanh(max(min(M,1-1e-12),-1+1e-12));
mean_R = tanh(mean(Z,1));

plot(1:k,mean_R,'-ok','LineWidth',2.5,...
    'MarkerFaceColor','k','MarkerSize',8);

yline(0,'k--');
xlim([.5 k+.5]);
xticks(1:k);
xticklabels(selected_names);
xtickangle(25);
ylabel('Interbrain correlation (r)');

if k>=3
    title(sprintf('Friedman: p = %.4f | W = %.3f | n = %d',...
        p_friedman,kendall_W,n));
else
    title(sprintf('Signrank: p = %.4f | n = %d',p_friedman,n));
end

box off
set(gca,'FontSize',12,'TickDir','out');


%% POSTHOC - ONE-SIDED WILCOXON + COHEN'S dz
labels = string(selected_names(:));
play_idx = find(labels=="Onset (first 1 s)");
assert(isscalar(play_idx),'Could not uniquely identify play onset');

% Compare play onset against all remaining conditions
other_idx = setdiff(1:k,play_idx,'stable');
C = [repmat(play_idx,numel(other_idx),1),other_idx(:)];
nComparisons = size(C,1);

p_posthoc = nan(nComparisons,1);
median_difference = nan(nComparisons,1);
cohens_d = nan(nComparisons,1);
n_pairs = nan(nComparisons,1);

% Fisher-z transformation for effect size calculation
Z = atanh(max(min(M,1-1e-12),-1+1e-12));
Z(~isfinite(M)) = NaN;

for i = 1:nComparisons
    d = M(:,C(i,1))-M(:,C(i,2));
    dz = Z(:,C(i,1))-Z(:,C(i,2));
    ok = isfinite(d) & isfinite(dz);
    d = d(ok); dz = dz(ok);
    n_pairs(i) = numel(d);
    if numel(d)<2, continue; end

    median_difference(i) = median(d);

    % Paired Cohen's dz on Fisher-transformed correlations
    if std(dz)>0
        cohens_d(i) = mean(dz)/std(dz);
    elseif all(dz==0)
        cohens_d(i) = 0;
    end

    % One-sided exact Wilcoxon: Play onset > comparison
    if all(d==0)
        p_posthoc(i) = 1;
    else
        p_posthoc(i) = signrank(d,0,'Method','approximate','Tail','right');
    end
end

% Bonferroni correction
p_bonferroni = min(p_posthoc*nComparisons,1);
p_bonferroni(~isfinite(p_posthoc)) = NaN;

% Holm-Bonferroni correction
[p_sorted,idx] = sort(p_posthoc);
valid_p = isfinite(p_sorted);
p_adjusted = nan(size(p_posthoc));
p_adjusted(idx(valid_p)) = min(cummax(p_sorted(valid_p).*...
    (nComparisons:-1:nComparisons-sum(valid_p)+1)'),1);

% Summary
posthoc_results = table(labels(C(:,1)),labels(C(:,2)),n_pairs,...
    median_difference,cohens_d,p_posthoc,p_bonferroni,...
    p_adjusted,p_adjusted<alpha,...
    'VariableNames',{'Condition_1','Condition_2','N_pairs',...
    'Median_difference','Cohens_dz','P_raw','P_Bonferroni',...
    'P_Holm','Significant'});

disp(posthoc_results)
%% POSTHOC - PAIRED T-TESTS ON FISHER Z + HOLM CORRECTION
% C = nchoosek(1:k,2);

C = [1 2; 2 3]; % Both conditions compared against play onset
nComparisons = size(C,1);
p_posthoc = nan(nComparisons,1);
median_difference = nan(nComparisons,1);
cohens_d = nan(nComparisons,1);
t_stat = nan(nComparisons,1);
df = nan(nComparisons,1);

Z = atanh(max(min(M,1-1e-12),-1+1e-12));

for i = 1:nComparisons
    d = M(:,C(i,1))-M(:,C(i,2));
    dz = Z(:,C(i,1))-Z(:,C(i,2));
    ok = isfinite(d) & isfinite(dz);
    d = d(ok); dz = dz(ok);
    if numel(dz)<2, continue; end
    median_difference(i) = median(d);

    if std(dz)>0
        cohens_d(i) = mean(dz)/std(dz);
    elseif all(dz==0)
        cohens_d(i) = 0;
    end

    [~,p_posthoc(i),~,stats] = ttest(dz,0);
    t_stat(i) = stats.tstat;
    df(i) = stats.df;
end

% Holm correction
[p_sorted,idx] = sort(p_posthoc);
p_adjusted = nan(size(p_posthoc));
p_adjusted(idx) = min(cummax(p_sorted.*(nComparisons:-1:1)'),1);

labels = string(selected_names(:));
posthoc_results = table(labels(C(:,1)),labels(C(:,2)),...
    median_difference,cohens_d,t_stat,df,p_posthoc,p_adjusted,...
    p_adjusted<alpha,...
    'VariableNames',{'Condition_1','Condition_2',...
    'Median_difference','Cohens_dz','t','DF','P_raw',...
    'P_Holm','Significant'});

disp(posthoc_results)




%% REPEATED-MEASURES ANOVA - FISHER Z
Z = atanh(max(min(M,1-1e-12),-1+1e-12));
var_names = cellstr("C"+string(1:k));
T = array2table(Z,'VariableNames',var_names);
within = table(categorical((1:k)'),...
    'VariableNames',{'Condition'});

rm = fitrm(T,sprintf('C1-C%d ~ 1',k),'WithinDesign',within);
ranova_table = ranova(rm,'WithinModel','Condition');

disp(ranova_table)
disp(mauchly(rm))
disp(epsilon(rm))
%% LOCAL FUNCTIONS
function p = corrPfromR(r,n)
    p = nan(size(r));
    ok = isfinite(r) & isfinite(n) & n>2 & abs(r)<1;
    if any(ok)
        t = abs(r(ok)).*sqrt((n(ok)-2)./max(1-r(ok).^2,eps));
        p(ok) = 2*tcdf(-t,n(ok)-2);
    end
    p(isfinite(r) & isfinite(n) & n>2 & abs(r)>=1) = 0;
end

function p = combineCorrPvals(r_vec,n_vec)
    % Legacy nominal pair-level statistic; not autocorrelation-adjusted.
    % Retained from the supplied script for compatibility.
    ok = isfinite(r_vec) & isfinite(n_vec) & n_vec>3 & abs(r_vec)<1;
    p = NaN;
    if ~any(ok), return; end
    z = atanh(max(min(r_vec(ok),1-1e-12),-1+1e-12));
    w = sqrt(n_vec(ok)-3);
    zmeta = sum(w.*z)/sqrt(sum(w.^2));
    p = erfc(abs(zmeta)/sqrt(2)); % two-sided p from standard normal
end

function z = fisherCondition(r)
    z = nan(size(r));
    ok = isfinite(r);
    z(ok) = atanh(max(min(r(ok),1-1e-12),-1+1e-12));
end

%% LOCAL FUNCTIONS
function [r,n] = safeConditionCorr(a,b,min_bins)
    good = isfinite(a) & isfinite(b); a = a(good); b = b(good);
    n = numel(a); r = NaN;
    if n>=min_bins && std(a)>0 && std(b)>0
        r = corr(a(:),b(:),'Type','Pearson');
    end
end
function [r,n] = lagCorrBouts(A,B,lags,min_bins)
    % Same original row and contiguous valid segment, never bridge missing bins.
    good = isfinite(A) & isfinite(B);
    segment = cumsum(~good,2);
    nt = size(A,2); r = nan(1,numel(lags)); n = zeros(1,numel(lags));
    for k = 1:numel(lags)
        d = lags(k);
        if abs(d)>=nt, continue; end
        if d>=0, ia = 1:nt-d; ib = 1+d:nt;
        else, ia = 1-d:nt; ib = 1:nt+d; end
        same = good(:,ia) & good(:,ib) & segment(:,ia)==segment(:,ib);
        a = A(:,ia); b = B(:,ib);
        [r(k),n(k)] = safeConditionCorr(a(same),b(same),min_bins);
    end
end
