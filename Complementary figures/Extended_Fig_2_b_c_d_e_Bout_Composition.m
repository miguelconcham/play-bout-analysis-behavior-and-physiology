% Author: Matias Mugnaini
%% PLAY-BOUT COMPOSITION - ALL BEHAVIORAL SESSIONS
clearvars
root = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM';
analysis_dir = fullfile(root,'PlayBout Analysis');
behavior_files = dir(fullfile(analysis_dir,'*.txt'));

% ============================================================
% PARAMETERS
% ============================================================
onset_window_sec = 1;
follow_window_sec = 2.5;
follow_reference = 'start'; % 'end' = after behavior offset; 'start' = after onset
exclude_single_behavior_bouts = true;

behaviors_BL = {'CC','CB','CD','Escape','Evasion','Pin','Pounce_B','Pounce_A',...
    'Boxing','Rearing','Grooming','Sniffing','Scratch','Pounce_Ai','Pounce_Bi','Bite'};
behaviors = string(behaviors_BL);
nonplay_behaviors = behaviors(end-6:end);
play_behaviors = {'CC','CB','CD','Escape','Evasion','Pounce','Boxing','Pin'};
follow_types = ["Pounce_A","Pounce_B","CC","Pin"];
follow_labels = {'Pounce neck','Pounce rear','Chase','Pin'};

B1D1 = [1 2 3]; B1S3 = [4 5 6]; B2S2 = [7 8 9]; B3D2 = 10;
B4D4 = [11 11]; B4S2 = [12 12];
thisrat = [B1D1 B1S3 B2S2 B3D2 B4S2 B4D4];

% Each behavior file analyzed once, irrespective of the number of probes
sessions = unique(thisrat,'stable');
n_sessions = numel(sessions);
n_behaviors = numel(behaviors);

first_counts = zeros(1,n_behaviors+1);
n_total = 0; n_nonplay = 0; n_same_partners = 0;
follow_total = zeros(1,4);
follow_matched = zeros(1,4);
session_summary = zeros(n_sessions,3);

% ============================================================
% LOAD BEHAVIOR AND CONSTRUCT PLAY BOUTS
% ============================================================

% BEHAVIOR COUNTS FOR GLM SENSITIVITY ANALYSIS
session_behavior_counts = table();

partner_latencies = [];


for ns = 1:n_sessions
    bf = sessions(ns);
    filename = behavior_files(bf).name;
    fprintf('\nSession %d/%d: %s\n',ns,n_sessions,filename);

    Behavior = readtable(fullfile(analysis_dir,filename));
    Behavior(:,2) = [];
    Behavior.Properties.VariableNames = {'Animal','Start','End','Length','Type'};
    Behavior(ismember(string(Behavior.Animal),"Reversal"),:) = [];

    % Identify implanted rat using the original filename convention
    parts = strsplit(filename,' ');
    repeated_animal = {erase(parts{3},'.txt')};
    implanted_rat = string(repeated_animal{1});


                                        % ============================================================
                                        % COUNT ALL 16 BEHAVIORS PER SESSION: SELF AND OTHER
                                        % ============================================================
                                        beh_type = string(Behavior.Type);
                                        beh_animal = string(Behavior.Animal);
                                        beh_start = double(Behavior.Start);
                                        beh_end = double(Behavior.End);
                                        valid = ismember(beh_type,behaviors) & isfinite(beh_start) & ...
                                            isfinite(beh_end) & beh_end>beh_start;
                                        dur = beh_end-beh_start;
                                        
                                        n_self = zeros(n_behaviors,1);
                                        n_other = zeros(n_behaviors,1);
                                        dur_self = zeros(n_behaviors,1);
                                        dur_other = zeros(n_behaviors,1);
                                        
                                        for b = 1:n_behaviors
                                            sel_self = valid & beh_type==behaviors(b) & beh_animal==implanted_rat;
                                            sel_other = valid & beh_type==behaviors(b) & beh_animal~=implanted_rat;
                                            n_self(b) = sum(sel_self);
                                            n_other(b) = sum(sel_other);
                                            dur_self(b) = sum(dur(sel_self));
                                            dur_other(b) = sum(dur(sel_other));
                                        end
                                        
                                        aux = table( ...
                                            repmat(ns,n_behaviors,1), ...
                                            repmat(string(filename),n_behaviors,1), ...
                                            repmat(string(filename(1:4)),n_behaviors,1), ...
                                            repmat(implanted_rat,n_behaviors,1), ...
                                            behaviors(:),n_self,n_other,n_self+n_other, ...
                                            dur_self,dur_other,dur_self+dur_other, ...
                                            'VariableNames',{'ns','Session','Rat','ImplantedRat','Behavior', ...
                                            'N_self','N_other','N_total','Duration_self_s', ...
                                            'Duration_other_s','Duration_total_s'});
                                        
                                        session_behavior_counts = [session_behavior_counts;aux];



    % Preserve original behavioral labels and build Type2 for play_bout
    types = string(Behavior.Type);
    types2 = types;
    types2(ismember(types,["Pounce_A","Pounce_B"])) = "Pounce";
    types2(ismember(types,["Pounce_Ai","Pounce_Bi"])) = "PounceI";
    types2(ismissing(types2) | strlength(types2)==0) = "Other";
    Behavior.Type2 = cellstr(types2);

    % ============================================================
    % CONSTRUCT PLAY BOUTS
    % ============================================================
    beh_bin = 0.01;
    conv_length = 1;
    behavior_window = 1;
    
    animal_types = unique(Behavior.Animal);
    play_behaviors = {'CC','CB','CD','Escape','Evasion','Pounce','Boxing','Pin'};
    
    % Preserve original Type and create grouped Type2
    Behavior.Type2 = Behavior.Type;
    sel = ismember(Behavior.Type,{'Pounce_A','Pounce_B'});
    Behavior.Type2(sel) = {'Pounce'};
    sel = ismember(Behavior.Type,{'Pounce_Ai','Pounce_Bi'});
    Behavior.Type2(sel) = {'PounceI'};
    
    config = struct();
    config.Behavior = Behavior;
    config.repeated_animal = repeated_animal;
    config.animal_types = animal_types;
    config.play_behaviors = play_behaviors;
    config.beh_bin = beh_bin;
    config.conv_length = conv_length;
    config.behavior_window = behavior_window;
    
    [play_table,play_bout_behaviors] = play_bout(config);
    
    fprintf('Detected %d play bouts before filtering\n',size(play_table,1));
    
    if istable(play_table), play_table = table2array(play_table); end
    if isempty(play_table), continue; end
    
    if exclude_single_behavior_bouts
        keep = cellfun(@(x) size(x,1)>1,play_bout_behaviors);
        play_table = play_table(keep,:);
    end
    
    fprintf('Retained %d play bouts after filtering\n',size(play_table,1));
    
    bouts = play_table(:,1:2);
    bouts = bouts(all(isfinite(bouts),2) & bouts(:,2)>bouts(:,1),:);
    if isempty(bouts), continue; end

    animals = string(Behavior.Animal);
    starts = double(Behavior.Start);
    ends = double(Behavior.End);
    valid_beh = ismember(types,behaviors) & isfinite(starts) & ...
        isfinite(ends) & ends>starts;

    partner_ids = unique(animals(valid_beh & animals~=implanted_rat));
    has_partner = any(animals(valid_beh)==implanted_rat) && numel(partner_ids)>1;

    n_total = n_total+size(bouts,1);
    session_summary(ns,1) = size(bouts,1);

    % ========================================================
    % ANALYSES 1-3: PLAY-BOUT COMPOSITION
    % ========================================================
    for pb = 1:size(bouts,1)
        t0 = bouts(pb,1);
        t1 = bouts(pb,2);
        tw = min(t0+onset_window_sec,t1);

                    % First play behavior identifies which rat initiated the bout
                    is_play = valid_beh & ismember(string(Behavior.Type2),string(play_behaviors));
                    idx_first = find(is_play & starts>=t0 & starts<t1);
                    
                    % Fallback if the first behavior already overlaps bout onset
                    if isempty(idx_first)
                        idx_first = find(is_play & starts<t0 & ends>t0);
                    end
                    
                    if ~isempty(idx_first)
                        [~,j] = min(starts(idx_first));
                        ix = idx_first(j);
                        initiator = animals(ix);
                    
                        % First subsequent behavior initiated by the other rat
                        idx_partner = find(valid_beh & animals~=initiator & ...
                            starts>max(t0,starts(ix)) & starts<t1);
                    
                        if ~isempty(idx_partner)
                            latency = min(starts(idx_partner))-t0;
                            partner_latencies(end+1,1) = latency;
                        end
                    end

        % 1. First behavior starting within each play bout
        idx = find(valid_beh & starts>=t0 & starts<t1);
        if ~isempty(idx)
            [~,j] = min(starts(idx));
            first_type = types(idx(j));
        else
            idx = find(valid_beh & starts<t0 & ends>t0);
            if ~isempty(idx)
                [~,j] = max(starts(idx));
                first_type = types(idx(j));
            else
                first_type = "";
            end
        end
        b = find(behaviors==first_type,1);
        if isempty(b), b = n_behaviors+1; end
        first_counts(b) = first_counts(b)+1;

        % 2. Non-play behavior overlapping the first seconds of the bout
        in_window = valid_beh & starts<tw & ends>t0;
        has_nonplay = any(in_window & ismember(types,nonplay_behaviors));
        n_nonplay = n_nonplay+has_nonplay;
        session_summary(ns,2) = session_summary(ns,2)+has_nonplay;

        % 3. Same behavior initiated by different partners
        starts_window = valid_beh & starts>=t0 & starts<tw;
        same_partners = false;
        for b = 1:n_behaviors
            sel = starts_window & types==behaviors(b);
            if numel(unique(animals(sel)))>=2
                same_partners = true;
                break
            end
        end
        n_same_partners = n_same_partners+same_partners;
        session_summary(ns,3) = session_summary(ns,3)+same_partners;
    end

    % ========================================================
    % ANALYSIS 4: IMPLANTED RAT FOLLOWED BY PLAY PARTNER
    % ========================================================
    if ~has_partner
        warning('No unique play partner found for %s',filename);
        continue
    end
    partner_rat = partner_ids(1);

    for b = 1:4
        % self_idx = find(valid_beh & animals==implanted_rat & types==follow_types(b));

        self_idx = find(valid_beh & animals==partner_rat & types==follow_types(b));

        for j = 1:numel(self_idx)
            ix = self_idx(j);

            % % Require event onset within one of the detected play bouts
            % pb = find(starts(ix)>=bouts(:,1) & starts(ix)<bouts(:,2),1);
            % if isempty(pb), continue; end
            % follow_total(b) = follow_total(b)+1;
            % 
            % if strcmpi(follow_reference,'start')
            %     t_ref = starts(ix);
            % else
            %     t_ref = ends(ix);
            % end
            % 
            % % Same behavior, initiated later by the other animal
            % partner_match = valid_beh & animals==partner_rat & ...
            %     types==follow_types(b) & starts>t_ref & ...
            %     starts<t_ref+follow_window_sec & starts<bouts(pb,2);
            % 
            % follow_matched(b) = follow_matched(b)+any(partner_match);

            % Count all events initiated by the implanted rat
            follow_total(b) = follow_total(b)+1;
            
            if strcmpi(follow_reference,'start')
                t_ref = starts(ix);
            else
                t_ref = ends(ix);
            end
            
            % Same behavior initiated by the play partner within 0.5 s
            % partner_match = valid_beh & animals==partner_rat & ...
            %     types==follow_types(b) & starts>t_ref & ...
            %     starts<t_ref+follow_window_sec;

            partner_match = valid_beh & animals==implanted_rat & ...
                types==follow_types(b) & starts>t_ref & ...
                starts<t_ref+follow_window_sec;
            
            follow_matched(b) = follow_matched(b)+any(partner_match);
        end
    end
end

% SAVE BEHAVIORAL SAMPLING DATA
save(fullfile(analysis_dir,'Session_behavior_counts.mat'),'session_behavior_counts');
writetable(session_behavior_counts,fullfile(analysis_dir,'Session_behavior_counts.csv'));

disp(session_behavior_counts)

if n_total==0, error('No valid play bouts found'); end

%% SUMMARY
first_names = [behaviors,"Unclassified"];
first_percent = 100*first_counts/n_total;
follow_percent = 100*follow_matched./max(follow_total,1);
follow_percent(follow_total==0) = NaN;

first_summary = table(first_names',first_counts',first_percent',...
    'VariableNames',{'Behavior','N_bouts','Percentage'});
follow_summary = table(follow_types',follow_total',follow_matched',follow_percent',...
    'VariableNames',{'Behavior','N_implanted_events','N_followed','Percentage'});
session_table = array2table([(1:n_sessions)',session_summary],...
    'VariableNames',{'Session','N_bouts','N_nonplay','N_same_partners'});

fprintf('\nTotal play bouts: %d\n',n_total)
fprintf('Non-play in first %.2f s: %.2f%%\n',onset_window_sec,100*n_nonplay/n_total)
fprintf('Same behavior in first %.2f s: %.2f%%\n',onset_window_sec,100*n_same_partners/n_total)
disp(first_summary)
disp(follow_summary)
disp(session_table)

%% FIGURE 1: PLAY-BOUT COMPOSITION
figure('Color','w','Position',[100 100 1850 650]);
tiledlayout(1,3,'TileSpacing','loose','Padding','compact');

ax = nexttile;
show = first_counts>0;
labels = arrayfun(@(i) sprintf('%s (%.1f%%)',...
    char(first_names(i)),first_percent(i)),find(show),'UniformOutput',false);
pie(ax,first_counts(show),labels);
title(ax,sprintf('First annotated behavior\nn = %d bouts',n_total))
set(findobj(ax,'Type','text'),'FontSize',8)

ax = nexttile;
pct = 100*n_nonplay/n_total;
pie(ax,[n_nonplay,n_total-n_nonplay],...
    {sprintf('Non-play: %.1f%%',pct),sprintf('None: %.1f%%',100-pct)});
title(ax,sprintf('Non-play behavior in first %.1f s',onset_window_sec))

ax = nexttile;
pct = 100*n_same_partners/n_total;
pie(ax,[n_same_partners,n_total-n_same_partners],...
    {sprintf('Same behavior: %.1f%%',pct),sprintf('Different: %.1f%%',100-pct)});
title(ax,sprintf('Same behavior by both partners\nFirst %.1f s',onset_window_sec))
sgtitle('Play-bout composition')

%% FIGURE 2: SAME-BEHAVIOR FOLLOW-UP
figure('Color','w','Position',[100 100 1600 450]);
tiledlayout(1,4,'TileSpacing','loose','Padding','compact');

for b = 1:4
    ax = nexttile;
    n = follow_total(b);
    if n>0
        pct = follow_percent(b);
        pie(ax,[follow_matched(b),n-follow_matched(b)],...
            {sprintf('Followed: %.1f%%',pct),...
             sprintf('Not followed: %.1f%%',100-pct)});
    else
        text(ax,0.5,0.5,'No events','HorizontalAlignment','center');
        axis(ax,'off')
    end
    title(ax,sprintf('%s\nn = %d',follow_labels{b},n))
end
% sgtitle(sprintf('Implanted rat followed by partner within %.2f s after %s',...
%     follow_window_sec,follow_reference))

sgtitle(sprintf('Partner rat followed by implanted within %.2f s after %s',...
    follow_window_sec,follow_reference))


%% FIGURE 3: LATENCY TO FIRST PARTNER BEHAVIOR
figure('Color','w','Position',[200 200 750 500]);

sel = partner_latencies< 5;
partner_latencies = partner_latencies(sel);

if ~isempty(partner_latencies)
    mu = mean(partner_latencies);
    med = median(partner_latencies);
    sd = std(partner_latencies);

    histogram(partner_latencies,'BinWidth',0.5,'Normalization', 'percentage', ...
        'FaceColor',[0.35 0.55 0.75],'EdgeColor','none');
    hold on
    xline(mu,'r-','LineWidth',2.5);
    xline(med,'r--','LineWidth',2.5);

    xlabel('Latency from play-bout onset [s]')
    ylabel('Percentage of play behaviors')
    title(sprintf('First partner behavior | n = %d / %d bouts',numel(partner_latencies),n_total))
    legend('Latency distribution',sprintf('Mean = %.2f ± %.2f s',mu,sd),sprintf('Median = %.2f s',med),...
        'Location','best','Box','off')
    box off
else
    text(0.5,0.5,'No partner responses detected','HorizontalAlignment','center')
    axis off
end