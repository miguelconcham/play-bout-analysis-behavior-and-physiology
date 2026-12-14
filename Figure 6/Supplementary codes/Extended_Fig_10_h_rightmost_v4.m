% Author: Matias Mugnaini
%% VERY FAR CONCURRENT BEHAVIOR EVENTS (Q60)
% Parameters
min_overlap = 0.50;          % Minimum overlap relative to BOTH events
min_pairs = min_events;      % Minimum number of concurrent event pairs
quartile_scope = 'behavior'; % 'behavior' or 'session'

% all_behaviors = {'CC','CB','CD','Escape','Evasion','Pin',...
%     'Pounce_B','Pounce_A','Boxing','Rearing','Grooming',...
%     'Sniffing','Scratch','Pounce_Ai','Pounce_Bi','Bite'};

all_behaviors = {'CD','Escape','Rearing','Grooming',...
    'Sniffing','Scratch'};

analysis_behaviors = unique([string(behaviors(:)); string(all_behaviors(:))],'stable');
% Initialize concurrent-event outputs
r_far_concurrent = nan(nSessions,1);
n_far_concurrent = zeros(nSessions,1);
n_bins_far_concurrent = zeros(nSessions,1);
duration_far_concurrent = zeros(nSessions,1);

results_far_concurrent = repmat(struct(),nSessions,1);

for ns = 1:nSessions
    fprintf('\nSESSION %d\n',ns)
    pb = playbout_behavior_all{ns}.playbout_behavior;
    T = behavior_structure(ns).Behavior;
    psth_time = mi_structure(ns).psth_time(:)';
    psth_zscored = mi_structure(ns).psth_zscored;
    bout_times = mi_structure(ns).play_bouts_table;
    tracking_bouts = pb.play_bouts_table;

    if istable(bout_times), bout_times = bout_times{:,1:2}; end
    if istable(tracking_bouts), tracking_bouts = tracking_bouts{:,1:2}; end
    bout_start = bout_times(:,1);
    nBouts = numel(bout_start);

    % Check correspondence between tracking and neural bouts
    assert(size(tracking_bouts,1)==nBouts,'Bout count mismatch');
    assert(all(abs(diff(tracking_bouts,1,2)-diff(bout_times,1,2))<0.1),...
        'Tracking/neural bout durations mismatch');
    onset_offset = tracking_bouts(:,1)-bout_start;
    assert(max(abs(onset_offset-median(onset_offset)))<0.1,...
        'Tracking/neural bout onset mismatch');

    %% NEURAL ACTIVITY
    delta_A = reshape(psth_zscored(1,:,:),[],size(psth_zscored,3));
    delta_B = reshape(psth_zscored(2,:,:),[],size(psth_zscored,3));
    assert(isequal(size(delta_A),[nBouts,numel(psth_time)]));
    assert(isequal(size(delta_A),size(delta_B)));

    time_sel = psth_time>=overall_correlation_time(1) & ...
               psth_time<=overall_correlation_time(2);
    delta_A = delta_A(:,time_sel);
    delta_B = delta_B(:,time_sel);
    neural_time = bout_start+psth_time(time_sel);
    dt_neural = median(diff(psth_time));

    % Reconstruct timestamps and remove overlapping samples
    neural_time = neural_time(:);
    delta_A = delta_A(:);
    delta_B = delta_B(:);
    valid = isfinite(delta_A) & isfinite(delta_B) & isfinite(neural_time);
    neural_time = neural_time(valid);
    delta_A = delta_A(valid);
    delta_B = delta_B(valid);

    [~,idx] = unique(round(neural_time/dt_neural),'sorted');
    neural_time = neural_time(idx);
    delta_A = delta_A(idx);
    delta_B = delta_B(idx);

    %% TIME-RESOLVED INTER-ANIMAL DISTANCE
    ivar = find(strcmpi(pb.variable_names,'distance'),1);
    assert(~isempty(ivar),'Distance variable not found');
    tracking_t = pb.psth_time(:)';
    field_name = ['vars_' char(pb.tracking_animal_pos)];
    distance = reshape(pb.(field_name)(:,ivar,:),nBouts,[]);
    assert(size(distance,2)==numel(tracking_t),'Tracking time mismatch');

    tracking_time = bout_start+tracking_t;
    dt_tracking = median(diff(tracking_t));

    % Remove overlapping tracking samples
    tracking_time = tracking_time(:);
    distance = distance(:);
    valid = isfinite(tracking_time) & isfinite(distance) & distance>=0;
    tracking_time = tracking_time(valid);
    distance = distance(valid);

    [~,idx] = unique(round(tracking_time/dt_tracking),'sorted');
    tracking_time = tracking_time(idx);
    distance = distance(idx);

    %% ESTIMATE ALL INDIVIDUAL EVENTS ONCE
    event_idx = find(ismember(string(T.Type),analysis_behaviors));
    nEvents = numel(event_idx);

    E = table(event_idx(:),string(T.Type(event_idx)),...
        string(T.Animal(event_idx)),T.Start(event_idx),T.End(event_idx),...
        'VariableNames',{'EventRow','Type','Animal','Start','End'});

    E.Duration = E.End-E.Start;
    E.Distance = nan(nEvents,1);
    E.R = nan(nEvents,1);
    E.TrackingCoverage = nan(nEvents,1);
    E.NeuralCoverage = nan(nEvents,1);
    E.Q60 = nan(nEvents,1);
    E.VeryFar = false(nEvents,1);

    for e = 1:nEvents
        onset = E.Start(e);
        offset = E.End(e);
        duration = E.Duration(e);
        if ~isfinite(duration) || duration<=0, continue; end

        sel_tracking = tracking_time>=onset & tracking_time<offset;
        sel_neural = neural_time>=onset & neural_time<offset;

        E.TrackingCoverage(e) = min(1,nnz(sel_tracking)*dt_tracking/duration);
        E.NeuralCoverage(e) = min(1,nnz(sel_neural)*dt_neural/duration);

        if E.TrackingCoverage(e)<min_coverage || ...
                E.NeuralCoverage(e)<min_coverage
            continue
        end
        if nnz(sel_neural)<3 || ~any(sel_tracking), continue; end

        E.Distance(e) = mean(distance(sel_tracking),'omitnan');
        E.R(e) = corr(delta_A(sel_neural),delta_B(sel_neural),...
            'Type','Pearson','Rows','pairwise');
    end

    valid_events = isfinite(E.Distance);

    %% CALCULATE BEHAVIOR-SPECIFIC DISTANCE THRESHOLDS
    for b = 1:numel(analysis_behaviors)
        sel = E.Type==analysis_behaviors(b);
        valid = sel & valid_events;
        if ~any(valid), continue; end

        E.Q60(sel) = prctile(E.Distance(valid),60);
    end

    % Optional session-wide upper quartile across all 16 behaviors
    sel_all16 = ismember(E.Type,string(all_behaviors));

    switch lower(quartile_scope)
        case 'behavior'
            % Retain behavior-specific upper quartiles
        case 'session'
            valid = valid_events & sel_all16;
            if any(valid)
                E.Q60(:) = prctile(E.Distance(valid),75);
            end
        otherwise
            error('Unknown quartile_scope');
    end

    E.VeryFar = valid_events & E.Distance>=E.Q60 & sel_all16;

    %% VERY FAR CONCURRENT EVENTS (Q60)
    fprintf('\nVERY FAR CONCURRENT EVENTS (Q60)\n');

    valid_animal = ~ismissing(E.Animal) & strlength(E.Animal)>0 & ...
                   E.Animal~="NaN";
    animal_ids = unique(E.Animal(valid_animal & sel_all16));
    assert(numel(animal_ids)<=2,'More than two animal identities found');

    mask_far_concurrent = false(size(neural_time));
    pairs_far = zeros(0,8);

    if numel(animal_ids)==2
        events_A = find(E.VeryFar & E.Animal==animal_ids(1));
        events_B = find(E.VeryFar & E.Animal==animal_ids(2));

        for a = events_A'
            for b = events_B'

                % Temporal intersection between the two events
                overlap_start = max(E.Start(a),E.Start(b));
                overlap_end = min(E.End(a),E.End(b));
                overlap_duration = overlap_end-overlap_start;

                if overlap_duration<=0, continue; end

                % Overlap relative to each event's duration
                fraction_A = overlap_duration/E.Duration(a);
                fraction_B = overlap_duration/E.Duration(b);

                if fraction_A<min_overlap || fraction_B<min_overlap
                    continue
                end

                % Retain exclusively the concurrent temporal portion
                sel_neural = neural_time>=overlap_start & ...
                             neural_time<overlap_end;

                if ~any(sel_neural), continue; end
                mask_far_concurrent = mask_far_concurrent | sel_neural;

                pairs_far(end+1,:) = [a,b,overlap_start,overlap_end,...
                    overlap_duration,fraction_A,fraction_B,nnz(sel_neural)];
            end
        end
    end

    pairs_far = array2table(pairs_far,'VariableNames',...
        {'Event_A','Event_B','Start','End','Duration',...
         'Fraction_A','Fraction_B','NeuralBins'});

    % Add behavior identity and individual event distances
    pairs_far.Behavior_A = E.Type(pairs_far.Event_A);
    pairs_far.Behavior_B = E.Type(pairs_far.Event_B);
    pairs_far.Distance_A = E.Distance(pairs_far.Event_A);
    pairs_far.Distance_B = E.Distance(pairs_far.Event_B);

    % Pool unique samples across all concurrent event pairs
    n_far_concurrent(ns) = height(pairs_far);
    n_bins_far_concurrent(ns) = nnz(mask_far_concurrent);
    duration_far_concurrent(ns) = nnz(mask_far_concurrent)*dt_neural;

    if n_far_concurrent(ns)>=min_pairs && ...
            n_bins_far_concurrent(ns)>=min_bins
        r_far_concurrent(ns) = corr(delta_A(mask_far_concurrent),...
            delta_B(mask_far_concurrent),'Rows','pairwise');
    end

    % Store concurrent-event results separately
    results_far_concurrent(ns).events = E;
    results_far_concurrent(ns).pairs_far = pairs_far;
    results_far_concurrent(ns).animal_ids = animal_ids;
    results_far_concurrent(ns).quartile_scope = quartile_scope;
    results_far_concurrent(ns).min_overlap = min_overlap;
    results_far_concurrent(ns).n_pairs = n_far_concurrent(ns);
    results_far_concurrent(ns).n_unique_events = ...
        numel(unique([pairs_far.Event_A; pairs_far.Event_B]));
    results_far_concurrent(ns).n_bins = n_bins_far_concurrent(ns);
    results_far_concurrent(ns).duration = duration_far_concurrent(ns);
    results_far_concurrent(ns).r_far_concurrent = r_far_concurrent(ns);
    results_far_concurrent(ns).neural_time_far = neural_time(mask_far_concurrent);
    results_far_concurrent(ns).delta_A = delta_A(mask_far_concurrent);
    results_far_concurrent(ns).delta_B = delta_B(mask_far_concurrent);

    fprintf('Concurrent pairs: %d | Unique bins: %d | Duration: %.2f s | r=%.3f\n',...
        n_far_concurrent(ns),n_bins_far_concurrent(ns),...
        duration_far_concurrent(ns),r_far_concurrent(ns));
end

%% VERY FAR CONCURRENT EVENTS - ANIMAL-PAIR LEVEL
animals = unique(animal_number);
nAnimals = numel(animals);
assert(numel(animal_number)==nSessions,'Animal mapping mismatch');
fisherZ = @(r) atanh(max(min(r,1-1e-12),-1+1e-12));

% Average session correlations within animal pair in Fisher-z space
z_far_concurrent_session = nan(nSessions,1);
valid = isfinite(r_far_concurrent);
z_far_concurrent_session(valid) = fisherZ(r_far_concurrent(valid));
z_far_concurrent_animal = nan(nAnimals,1);
for a = 1:nAnimals
    sel = animal_number(:)==animals(a);
    z_far_concurrent_animal(a) = mean(z_far_concurrent_session(sel),'omitnan');
end
r_far_concurrent_animal = tanh(z_far_concurrent_animal);

% Animal-pair level test against zero (same signrank settings as original)
far_z_pooled = z_far_concurrent_animal(isfinite(z_far_concurrent_animal));
far_r_pooled = tanh(far_z_pooled);
p_far_concurrent_zero = NaN;
if ~isempty(far_z_pooled)
    p_far_concurrent_zero = signrank(far_z_pooled,0);
    figure('Color','w','Position',[100 100 350 400]); hold on
    mean_far = tanh(mean(far_z_pooled));
    bar(1,mean_far,0.5,'FaceColor',[.65 .65 .65],'EdgeColor','none');
  
    yline(0,'k--');
    ylim([-0.2 0.4])
    xlim([.4 1.6]); xticks(1);
    xticklabels({'Very far concurrent'});
    ylabel('Interbrain correlation (r)');
    title(sprintf('p = %.4f | n = %d',p_far_concurrent_zero,numel(far_r_pooled)));
    box off
else
    warning('No valid animal-pair correlations for very far concurrent events.');
end
