% Author: Matias Mugnaini
%% PLAY BEHAVIOR TEMPORAL OVERLAP - SINGLE IMPLANTED ANIMAL
clearvars

root = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM';
analysis_dir = fullfile(root,'PlayBout Analysis');
behavior_files = dir(fullfile(analysis_dir,'*.txt'));

% PARAMETERS
min_overlap_sec = 0.25;
reference_mode = 'both'; % 'both', 'self', 'other'

behaviors_BL = {'CC','CB','CD','Escape','Evasion','Pin','Pounce_B','Pounce_A',...
    'Boxing','Rearing','Grooming','Sniffing','Scratch','Pounce_Ai','Pounce_Bi','Bite'};
behaviors = string(behaviors_BL);
play_behaviors = behaviors(1:9);
n_behaviors = numel(play_behaviors);

% Original session selection
B1D1 = [1 2 3]; B1S3 = [4 5 6]; B2S2 = [7 8 9]; B3D2 = 10;
B4D4 = [11 11]; B4S2 = [12 12];
thisrat = [B1D1 B1S3 B2S2 B3D2 B4S2 B4D4];

sessions = unique(thisrat,'stable');
n_sessions = numel(sessions);

assert(max(sessions)<=numel(behavior_files),'Missing behavioral files')
assert(isscalar(min_overlap_sec) && isfinite(min_overlap_sec) && ...
    min_overlap_sec>=0,'Invalid minimum overlap')
assert(ismember(reference_mode,{'both','self','other'}),'Invalid reference mode')

% Initialize
total_counts = zeros(n_behaviors,1);
overlap_counts = zeros(n_behaviors,n_behaviors);
overlap_duration = cell(n_behaviors,n_behaviors);

session_total = zeros(n_sessions,n_behaviors);
session_overlap = zeros(n_sessions,n_behaviors,n_behaviors);
session_names = strings(n_sessions,1);
session_implanted_rat = strings(n_sessions,1);
session_included = false(n_sessions,1);

%% LOAD BEHAVIOR AND ESTIMATE TEMPORAL OVERLAP
for ns = 1:n_sessions
    bf = sessions(ns);
    filename = behavior_files(bf).name;
    session_names(ns) = string(filename);
    fprintf('\nSession %d/%d: %s\n',ns,n_sessions,filename);

    Behavior = readtable(fullfile(analysis_dir,filename));
    Behavior(:,2) = [];
    Behavior.Properties.VariableNames = {'Animal','Start','End','Length','Type'};
    Behavior(ismember(string(Behavior.Animal),"Reversal"),:) = [];

    % Identify implanted rat using original filename convention
    parts = strsplit(filename,' ');
    implanted_rat = string(erase(parts{3},'.txt'));
    session_implanted_rat(ns) = implanted_rat;

    animals = string(Behavior.Animal);
    types = string(Behavior.Type);
    starts = double(Behavior.Start);
    ends = double(Behavior.End);

    valid_all = ismember(types,behaviors) & ...
        isfinite(starts) & isfinite(ends) & ends>starts & ...
        ~ismissing(animals) & animals~="";

    valid_beh = valid_all & ismember(types,play_behaviors);

    % Identify implanted animal and all its play partners
    is_self = valid_all & animals==implanted_rat;
    is_other = valid_all & animals~=implanted_rat;
    partner_ids = unique(animals(is_other));

    if ~any(is_self) || isempty(partner_ids)
        warning('Could not identify implanted rat and partner in %s',filename)
        continue
    end

    session_included(ns) = true;
    fprintf('Implanted rat: %s | Partners: %s\n',...
        char(implanted_rat),char(strjoin(partner_ids,', ')));

    % Select reference events
    switch reference_mode
        case 'both'
            reference_events = valid_beh;
        case 'self'
            reference_events = valid_beh & is_self;
        case 'other'
            reference_events = valid_beh & is_other;
    end

    for b = 1:n_behaviors
        idx_events = find(reference_events & types==play_behaviors(b));
        total_counts(b) = total_counts(b)+numel(idx_events);
        session_total(ns,b) = numel(idx_events);

        for i = idx_events(:)'
            % Restrict comparison to implanted-partner interactions
            if is_self(i)
                candidate_partner = valid_beh & is_other;
            else
                candidate_partner = valid_beh & is_self;
            end

            % Find temporally overlapping partner events
            idx_partner = find(candidate_partner & ...
                starts<ends(i) & ends>starts(i));

            % Actual temporal overlap in seconds
            overlap = min(ends(i),ends(idx_partner))-...
                      max(starts(i),starts(idx_partner));

            for bp = 1:n_behaviors
                sel = types(idx_partner)==play_behaviors(bp) & ...
                    overlap>=min_overlap_sec & overlap>0;

                if any(sel)
                    overlap_counts(b,bp) = overlap_counts(b,bp)+1;
                    session_overlap(ns,b,bp) = session_overlap(ns,b,bp)+1;

                    % Maximum overlap with corresponding partner behavior
                    overlap_duration{b,bp}(end+1) = max(overlap(sel));
                end
            end
        end
    end
end

assert(sum(total_counts)>0,'No valid play behavior events found')

%% SUMMARY
overlap_pct = 100*overlap_counts./total_counts;
same_counts = diag(overlap_counts);
same_pct = diag(overlap_pct);
different_counts = total_counts-same_counts;

mean_same_overlap = nan(n_behaviors,1);
median_same_overlap = nan(n_behaviors,1);

for b = 1:n_behaviors
    if ~isempty(overlap_duration{b,b})
        mean_same_overlap(b) = mean(overlap_duration{b,b});
        median_same_overlap(b) = median(overlap_duration{b,b});
    end
end

behavior_summary = table(play_behaviors',total_counts,same_counts,...
    different_counts,same_pct,mean_same_overlap,median_same_overlap,...
    'VariableNames',{'Behavior','N_events','N_same_overlap',...
    'N_no_same_overlap','Percentage_overlap','Mean_overlap_sec',...
    'Median_overlap_sec'});

n_total = sum(total_counts);
n_same = sum(same_counts);
pct_same = 100*n_same/n_total;

fprintf('\nPLAY BEHAVIOR TEMPORAL OVERLAP\n')
fprintf('Sessions included: %d/%d\n',sum(session_included),n_sessions)
fprintf('Reference mode: %s\n',reference_mode)
fprintf('Minimum temporal overlap: %.3f s\n',min_overlap_sec)
fprintf('Total play behavior events: %d\n',n_total)
fprintf('Events overlapping identical partner behavior: %.2f%% (%d/%d)\n',...
    pct_same,n_same,n_total)
disp(behavior_summary)

overlap_table = array2table(overlap_pct,...
    'VariableNames',cellstr(play_behaviors),...
    'RowNames',cellstr(play_behaviors));
disp(overlap_table)



%% FIGURE 1 - INDIVIDUAL PLAY BEHAVIOR OVERLAP
figure('Color','w','Position',[100 100 1150 950]);
tiledlayout(3,3,'TileSpacing','compact','Padding','compact');

color_overlap = [0.75 0.20 0.45];
color_no_overlap = [0.85 0.85 0.85];

for b = 1:n_behaviors
    ax = nexttile;

    if total_counts(b)==0
        axis(ax,'off')
        title(ax,sprintf('%s | No events',play_behaviors(b)),...
            'Interpreter','none')
        continue
    end

    counts = [same_counts(b),different_counts(b)];
    pct = 100*counts/total_counts(b);
    labels = {sprintf('%.1f%%',pct(1)),sprintf('%.1f%%',pct(2))};

    show = counts>0;
    h = pie(ax,counts(show),labels(show));
    colors = [color_overlap;color_no_overlap];
    colors = colors(show,:);

    patches = h(1:2:end);
    for j = 1:numel(patches)
        set(patches(j),'FaceColor',colors(j,:),'EdgeColor','w')
    end

    title(ax,sprintf('%s\nn = %d events',play_behaviors(b),total_counts(b)),...
        'Interpreter','none')
    set(findobj(ax,'Type','text'),'FontSize',11)
end

sgtitle(sprintf(['Simultaneous display of identical play behaviors\n',...
    'Minimum overlap = %.2f s | Reference: %s'],...
    min_overlap_sec,reference_mode))

%% FIGURE 2 - POOLED SAME BEHAVIOR OVERLAP
n_same = sum(same_counts);
n_total = sum(total_counts);
pct_same = 100*n_same/n_total;

figure('Color','w','Position',[100 100 500 500]);
counts = [n_same,n_total-n_same];
labels = {sprintf('Same behavior\n%.1f%%',pct_same),...
    sprintf('No same behavior\n%.1f%%',100-pct_same)};

show = counts>0;
h = pie(counts(show),labels(show));
colors = [color_overlap;color_no_overlap];
colors = colors(show,:);

patches = h(1:2:end);
for j = 1:numel(patches)
    set(patches(j),'FaceColor',colors(j,:),'EdgeColor','w')
end

title(sprintf(['Simultaneous identical play behaviors\n',...
    'Overlap >= %.2f s | n = %d events'],min_overlap_sec,n_total))
set(findobj(gca,'Type','text'),'FontSize',12)


%% FIGURE 3 - PLAY BEHAVIOR OVERLAP MATRIX
figure('Color','w','Position',[100 100 850 750]);

im = imagesc(overlap_pct);
set(im,'AlphaData',isfinite(overlap_pct))
axis square
colormap(flipud(gray(256)))
cb = colorbar;
cb.Label.String = 'Overlapping events (%)';
clim([0 100])

xticks(1:n_behaviors)
yticks(1:n_behaviors)
xticklabels(play_behaviors)
yticklabels(play_behaviors)
xtickangle(45)

xlabel('Partner behavior')
ylabel('Reference animal behavior')
set(gca,'TickLabelInterpreter','none','FontSize',11)

for i = 1:n_behaviors
    for j = 1:n_behaviors
        val = overlap_pct(i,j);
        if ~isfinite(val), continue; end
        txt_color = 'k';
        if val>50, txt_color = 'w'; end
        text(j,i,sprintf('%.1f',val),...
            'HorizontalAlignment','center',...
            'Color',txt_color,'FontSize',25)
    end
end

% Highlight identical behaviors
hold on
for b = 1:n_behaviors
    rectangle('Position',[b-0.5,b-0.5,1,1],...
        'EdgeColor',color_overlap,'LineWidth',1.8)
end

title(sprintf('Temporal overlap across play behaviors (>= %.2f s)',...
    min_overlap_sec))


%% FIGURE 4 - SAME BEHAVIOR OVERLAP PER SESSION
session_same_counts = zeros(n_sessions,n_behaviors);

for b = 1:n_behaviors
    session_same_counts(:,b) = session_overlap(:,b,b);
end

session_same_pct = 100*session_same_counts./session_total;
session_global_pct = 100*sum(session_same_counts,2)./sum(session_total,2);

figure('Color','w','Position',[100 100 1050 500]);
hold on
rng(42)

for b = 1:n_behaviors
    vals = session_same_pct(:,b);
    sel = isfinite(vals);
    vals = vals(sel);
    if isempty(vals), continue; end

    jitter = (rand(size(vals))-0.5)*0.25;
    scatter(b+jitter,vals,40,color_overlap,'filled',...
        'MarkerFaceAlpha',0.5,'MarkerEdgeColor','none');

    mu = mean(vals);
    sem = std(vals)/sqrt(numel(vals));
    errorbar(b,mu,sem,'k','LineWidth',1.8,'CapSize',10)
    plot(b,mu,'ko','MarkerFaceColor','k','MarkerSize',6)
end

% Global per-session estimates
b = n_behaviors+1.5;
vals = session_global_pct(isfinite(session_global_pct));

if ~isempty(vals)
    jitter = (rand(size(vals))-0.5)*0.25;
    scatter(b+jitter,vals,50,color_overlap,'filled',...
        'MarkerFaceAlpha',0.5,'MarkerEdgeColor','none');
    errorbar(b,mean(vals),std(vals)/sqrt(numel(vals)),...
        'k','LineWidth',1.8,'CapSize',10)
    plot(b,mean(vals),'ko','MarkerFaceColor','k','MarkerSize',6)
end

xline(n_behaviors+0.75,'--','Color',[0.6 0.6 0.6])
xticks([1:n_behaviors,n_behaviors+1.5])
xticklabels([play_behaviors,"Pooled"])
xtickangle(45)
xlim([0.5,n_behaviors+2.2])
ylim([0 100])
ylabel('Identical behavior overlap (%)')
title(sprintf('Same behavior overlap across sessions | >= %.2f s',...
    min_overlap_sec))
set(gca,'TickLabelInterpreter','none','FontSize',11)
box off

session_summary = table(sessions(:),session_names,session_implanted_rat,...
    session_included,sum(session_total,2),sum(session_same_counts,2),...
    session_global_pct,...
    'VariableNames',{'File_ID','Session','ImplantedRat','Included',...
    'N_events','N_same_overlap','Percentage_overlap'});
disp(session_summary)