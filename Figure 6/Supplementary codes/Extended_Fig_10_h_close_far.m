% Author: Matias Mugnaini

%% NON-PLAY BEHAVIORS - CLOSE VS FAR INTERBRAIN CORRELATION
distance_threshold = 50; % In original tracking distance units
behaviors = {'Rearing','Grooming','Scratch','Sniffing'};
overall_correlation_time = [-5 10];
min_events = 1;
min_bins = 10;
min_coverage = 0.5;
animal_number = [1 2 3 4 4 5 5];

nSessions = numel(mi_structure);
nBehaviors = numel(behaviors);
r_close = nan(nSessions,nBehaviors);
r_far = nan(nSessions,nBehaviors);
n_close = zeros(nSessions,nBehaviors);
n_far = zeros(nSessions,nBehaviors);
results_proximity = struct([]);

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

    % Neural activity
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

    % Reconstruct neural timestamps and remove overlapping samples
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

    % Time-resolved distance between animals
    ivar = find(strcmpi(pb.variable_names,'distance'),1);
    tracking_t = pb.psth_time(:)';
    field_name = ['vars_' char(pb.tracking_animal_pos)];
    distance = reshape(pb.(field_name)(:,ivar,:),nBouts,[]);
    assert(size(distance,2)==numel(tracking_t),'Tracking time mismatch');

    % figure; histogram(distance)
% 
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

    % Classify individual non-play events
    for b = 1:nBehaviors
        event_idx = find(strcmp(T.Type,behaviors{b}));
        nEvents = numel(event_idx);
        event_distance = nan(nEvents,1);
        event_duration = nan(nEvents,1);
        event_r = nan(nEvents,1);
        event_class = nan(nEvents,1);
        mask_close = false(size(neural_time));
        mask_far = false(size(neural_time));

        for e = 1:nEvents
            onset = T.Start(event_idx(e));
            offset = T.End(event_idx(e));
            duration = offset-onset;
            event_duration(e) = duration;
            if ~isfinite(duration) || duration<=0, continue; end

            sel_tracking = tracking_time>=onset & tracking_time<offset;
            sel_neural = neural_time>=onset & neural_time<offset;

            % Require sufficient coverage of the actual behavior
            tracking_coverage = min(1,nnz(sel_tracking)*dt_tracking/duration);
            neural_coverage = min(1,nnz(sel_neural)*dt_neural/duration);
            if tracking_coverage<min_coverage || neural_coverage<min_coverage
                continue
            end
            if nnz(sel_neural)<3 || ~any(sel_tracking), continue; end

            event_distance(e) = mean(distance(sel_tracking),'omitnan');
            event_r(e) = corr(delta_A(sel_neural),delta_B(sel_neural),...
                'Type','Pearson','Rows', 'pairwise');

            % if event_distance(e)<=distance_threshold
            % if event_distance(e)<=median(event_distance,"omitnan")
            % median(event_distance,"omitnan")
            if event_distance(e)<=median(event_distance,"omitnan")
                event_class(e) = 1;
                mask_close = mask_close | sel_neural;
            else
                event_class(e) = 2;
                mask_far = mask_far | sel_neural;
            end
        end

         % Exclude ambiguous samples from overlapping close/far events
        ambiguous = mask_close & mask_far;
        mask_close(ambiguous) = false;
        mask_far(ambiguous) = false;

        n_close(ns,b) = sum(event_class==1);
        n_far(ns,b) = sum(event_class==2);

        % Pool unique time samples within each condition
        if n_close(ns,b)>=min_events && nnz(mask_close)>=min_bins
            r_close(ns,b) = corr(delta_A(mask_close),delta_B(mask_close),'Rows', 'pairwise');
        end
        if n_far(ns,b)>=min_events && nnz(mask_far)>=min_bins
            r_far(ns,b) = corr(delta_A(mask_far),delta_B(mask_far),'Rows', 'pairwise');
        end

       

        % Store detailed results
        results_proximity(ns,b).behavior = behaviors{b};
        results_proximity(ns,b).event_distance = event_distance;
        results_proximity(ns,b).event_duration = event_duration;
        results_proximity(ns,b).event_r = event_r;
        results_proximity(ns,b).event_class = event_class;
        results_proximity(ns,b).n_close = n_close(ns,b);
        results_proximity(ns,b).n_far = n_far(ns,b);
        results_proximity(ns,b).r_close = r_close(ns,b);
        results_proximity(ns,b).r_far = r_far(ns,b);
        results_proximity(ns,b).n_bins_close = nnz(mask_close);
        results_proximity(ns,b).n_bins_far = nnz(mask_far);
        results_proximity(ns,b).n_bins_ambiguous = nnz(ambiguous);

        fprintf('%s | Close: n=%d, r=%.3f | Far: n=%d, r=%.3f\n',...
            behaviors{b},n_close(ns,b),r_close(ns,b),...
            n_far(ns,b),r_far(ns,b));
    end
end


%% CLOSE VS FAR - SESSION AND ANIMAL-PAIR LEVEL ANALYSIS
animals = unique(animal_number);
nAnimals = numel(animals);
nSessions = size(r_close,1);
nBehaviors = numel(behaviors);
plot_labels = [behaviors,{'All behaviors'}];
fisherZ = @(r) atanh(max(min(r,1-1e-12),-1+1e-12));

% SESSION LEVEL
z_close_session = fisherZ(r_close);
z_far_session = fisherZ(r_far);

% Retain only matched observations
valid_both = isfinite(r_close) & isfinite(r_far);
z_close_session(~valid_both) = NaN;
z_far_session(~valid_both) = NaN;

% ANIMAL-PAIR LEVEL
z_close_animal = nan(nAnimals,nBehaviors);
z_far_animal = nan(nAnimals,nBehaviors);

for a = 1:nAnimals
    sel = animal_number(:)==animals(a);
    z_close_animal(a,:) = mean(z_close_session(sel,:),1,'omitnan');
    z_far_animal(a,:) = mean(z_far_session(sel,:),1,'omitnan');
end

% Overall behavior-averaged correlations
z_close_session(:,end+1) = mean(z_close_session,2,'omitnan');
z_far_session(:,end+1) = mean(z_far_session,2,'omitnan');
z_close_animal(:,end+1) = mean(z_close_animal,2,'omitnan');
z_far_animal(:,end+1) = mean(z_far_animal,2,'omitnan');


%% BAR  - SESSIONS AND ANIMAL PAIRS (MEAN ± STD, NO PAIRED LINES)
% close_color = [0.55 0 0.45];
close_color = [0.2 0.8 0.2];
far_color = [.65 .65 .65];
plot_labels = [behaviors,{'All behaviors'}];

% Session-level correlations
r_close_session = r_close;
r_far_session = r_far;

% Overall average across matched behaviors within each session
valid_both = isfinite(r_close) & isfinite(r_far);
aux_close = nan(size(r_close));
aux_far = nan(size(r_far));
aux_close(valid_both) = fisherZ(r_close(valid_both));
aux_far(valid_both) = fisherZ(r_far(valid_both));

r_close_session(:,end+1) = tanh(mean(aux_close,2,'omitnan'));
r_far_session(:,end+1) = tanh(mean(aux_far,2,'omitnan'));

p_session = nan(1,numel(plot_labels));
n_valid_sessions = zeros(1,numel(plot_labels));

figure('Color','w','Position',[100 100 1450 750])

% TOP ROW - SESSIONS
for b = 1:numel(plot_labels)
    subplot(2,5,b); hold on
    valid = isfinite(r_close_session(:,b)) & isfinite(r_far_session(:,b));
    close_vals = r_close_session(valid,b);
    far_vals = r_far_session(valid,b);
    n_valid_sessions(b) = sum(valid);

    if sum(valid)>=2
        p_session(b) = signrank(close_vals,far_vals);
    end

    mean_close = tanh(mean(fisherZ(close_vals),'omitnan'));
    mean_far = tanh(mean(fisherZ(far_vals),'omitnan'));
    std_close = std(close_vals,0,'omitnan');
    std_far = std(far_vals,0,'omitnan');

    bh = bar([1 2],[mean_close mean_far],0.7,'FaceColor','flat','EdgeColor','none');
    bh.CData(1,:) = close_color;
    bh.CData(2,:) = far_color;


    yline(0,'k:')
    xlim([0.4 2.6])
    ylim([-0.2 0.8])
    xticks([1 2])
    xticklabels({'Close','Far'})
    ylabel('Interbrain correlation (r)')
    title(sprintf('%s - Sessions\np = %.3f | n = %d',...
        plot_labels{b},p_session(b),n_valid_sessions(b)))
    box off
    set(gca,'TickDir','out','FontSize',11)
end

% BOTTOM ROW - ANIMAL PAIRS
for b = 1:numel(plot_labels)
    subplot(2,5,b+5); hold on
    valid = isfinite(z_close_animal(:,b)) & isfinite(z_far_animal(:,b));
    close_vals = tanh(z_close_animal(valid,b));
    far_vals = tanh(z_far_animal(valid,b));

    if sum(valid)>=2
        p_proximity(b) = signrank(close_vals,far_vals);
    end

    mean_close = tanh(mean(z_close_animal(valid,b),'omitnan'));
    mean_far = tanh(mean(z_far_animal(valid,b),'omitnan'));
    std_close = std(close_vals,0,'omitnan');
    std_far = std(far_vals,0,'omitnan');

    bh = bar([1 2],[mean_close mean_far],0.7,'FaceColor','flat','EdgeColor','none');
    bh.CData(1,:) = close_color;
    bh.CData(2,:) = far_color;


    yline(0,'k:')
    xlim([0.4 2.6])
    ylim([-0.2 0.8])
    xticks([1 2])
    xticklabels({'Close','Far'})
    ylabel('Interbrain correlation (r)')
    % title(sprintf('%s - Animal pairs\np = %.3f | n = %d',...
    %     plot_labels{b},p_proximity(b),sum(valid)))
    box off
    set(gca,'TickDir','out','FontSize',11)
end

sgtitle(sprintf('Non-play delta comodulation | Distance threshold = %.1f',...
    distance_threshold))