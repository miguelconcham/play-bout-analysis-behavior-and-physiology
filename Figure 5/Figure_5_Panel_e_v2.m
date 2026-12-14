% Author: Matias Mugnaini
%% POUNCE DECODER - SPATIAL MAP AND PER-ANIMAL LPAG/VLPAG COMPARISON
% Based on Play_map_Dynamic_GLM_Wrap_Decoder_V2_EntrainmentComparison_stacked.m
% Retains the original decoder, phase-locking thresholds and anatomical boundaries.
% Run from the same directory containing the behavior .txt files as the original.

%% PARAMETERS AND DATA
saving_folder = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\DataSets\Analysis results\Theta psth';
root = '\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\Responses_Matrix';
response_folder = fullfile(root,'ModelCriterion');
matching_file = fullfile(root,'ModelCriterion_Onset_Miguel','all_matched_tables.mat');
length_duration_threshold = 0.25;
playbout_tittle = 'PlayBout';
alpha_level = 0.01; non_entrained_level = 0.1; alpha = 0.05;
wrap_bins = 20; bxfilterpar = 8; nperm = 1000; lim_y = 40;
selfother_title = {'Self','Other','SelfvsOther','Self_Pre_and_Early'};
sel_selfother = 4; decoder_index = 3; decoder_column = 1;
measure_to_plot = 'decoder_all'; % 'cell_type', 'decoder_all', 'decoder_type'
plot_spatial_map = true;
compute_spatial_shuffle = true;
cell_type_names = ["Trough","Peak","Unlocked"];
colors = [.15 .35 .85; .85 .20 .20; .15 .65 .25];
your_area = {'DR','VLPAG','LPAG','DLPAG','SupCol'};
areas_plot = ["LPAG","VLPAG"];

S = load(fullfile(saving_folder,'delta_all_neurons_v2.mat'),'all_neurons');
all_neurons_TD = S.all_neurons;
all_neurons_TD.DeltaPartner1 = all_neurons_TD.Partner1;
all_neurons_TD.DeltaPartner2 = all_neurons_TD.Partner2;
all_neurons_TD.DeltaEntireSession = all_neurons_TD.EntireSession;
all_neurons_TD.DeltaPlay = all_neurons_TD.Play;
all_neurons_TD.DeltaPrePlay = all_neurons_TD.PrePlay;
% No load_modulated_play call: these analyses need only the phase-locking and decoder data.
ppc_p = all_neurons_TD.DeltaEntireSession.PPCPval(:);
phase = all_neurons_TD.DeltaEntireSession.PreferedAngle(:);
non_entrained = isfinite(ppc_p) & ppc_p>non_entrained_level;
entrained_cells = isfinite(ppc_p) & ppc_p<alpha_level;
trough_cells = entrained_cells & isfinite(phase) & (phase<-pi/2 | phase>pi/2);
real_peak = entrained_cells & isfinite(phase) & phase>=-pi/2 & phase<=pi/2;
assert(numel(ppc_p)==height(all_neurons_TD) && numel(phase)==height(all_neurons_TD),'Phase-locking table mismatch');
session_and_id = all_neurons_TD(:,{'session','cluster_id','depth','ch'});
source_session = strtrim(string(session_and_id.session));
source_cluster = double(session_and_id.cluster_id(:));
source_depth = double(session_and_id.depth(:));
M = load(matching_file,'all_matched_tables');
all_matched_tables = M.all_matched_tables;

%% RECORDINGS AND PROBES (original order)
B1D1 = [1 2 3]; B1S3 = [4 5 6]; B2S2 = [7 8 9]; B3D2 = 10;
B4D4 = [11 11]; B4S2 = [12 12];
thisrat = [B1D1 B1S3 B2S2 B3D2 B4S2 B4D4];
probes = [1 1 1 1 1 1 1 1 1 0 3 1 1 3];
MorL = {'_','_','_','_','_','_','_','_','_','_','Med','Lat','Med','Lat'};
behavior_files = dir('*.txt');
assert(numel(behavior_files)>=max(thisrat),'Run in original behavior-file directory');
assert(numel(thisrat)==numel(probes) && numel(thisrat)==numel(MorL),'Probe mapping mismatch');
expected_animals = [repmat("B1D1",1,3),repmat("B1S3",1,3),repmat("B2S2",1,3),"B3D2","B4S2","B4S2","B4D4","B4D4"];
nRecordings = numel(thisrat); nTypes = numel(cell_type_names); nMapAreas = numel(your_area);

%% INITIALIZE OUTPUTS
neuron_table = table;
p_accuracy_all = cell(nMapAreas,nTypes);
p_accuracy_all_shuff = cell(nMapAreas,nTypes);
all_aux_exc = cell(nMapAreas,nTypes); all_numbers_per_are = cell(nMapAreas,nTypes);
ids_exc = cell(nMapAreas,nTypes); % now includes animal/session/probe identity
for j = 1:nMapAreas
    for c = 1:nTypes
        p_accuracy_all{j,c} = nan(nRecordings,wrap_bins);
        if compute_spatial_shuffle, p_accuracy_all_shuff{j,c} = nan(nRecordings,wrap_bins,nperm); end
        all_aux_exc{j,c} = zeros(1,wrap_bins);
        all_numbers_per_are{j,c} = zeros(1,wrap_bins);
        ids_exc{j,c} = table;
    end
end
rng(42);

%% LOAD EACH RECORDING ONCE AND KEEP SINGLE-NEURON IDENTITIES
for bf_i = 1:nRecordings
    bf = thisrat(bf_i);
    session_name = string(behavior_files(bf).name(1:end-4));
    ani_ID = string(behavior_files(bf).name(1:4));
    assert(ani_ID==expected_animals(bf_i),'Behavior-file order mismatch at position %d: %s',bf_i,session_name);
    aux_mydate = behavior_files(bf).name(6:9);
    if str2double(behavior_files(bf).name(2))>3, mydate = ['2024' aux_mydate];
    else, mydate = ['2023' aux_mydate]; end
    fname = ['ResponsesMatrix_PPB_p1andp2_' num2str(length_duration_threshold) 's_' playbout_tittle '_' mydate '_' char(ani_ID) '_' MorL{bf_i} '.mat'];
    R = load(fullfile(response_folder,fname),'good_clusters','depth_or_Chn');
    D = load(fullfile(response_folder,'Decoder',selfother_title{sel_selfother},fname),'p_accuracy_distr');
    depth = double(R.depth_or_Chn(:)'); ids_gcl = R.good_clusters(:);
    n = numel(ids_gcl);
    assert(numel(depth)==n && all(isfinite(depth)),'Invalid depth vector: %s',fname);
    decoder_p = D.p_accuracy_distr{decoder_index}(:,decoder_column);
    decoder_p = double(decoder_p(:));
    assert(numel(decoder_p)==n,'Decoder and neuron counts differ: %s',fname);

    % Match phase-locking data by session, cluster and depth, in decoder row order.
    session_rows = find(source_session==strtrim(session_name));
    assert(~isempty(session_rows),'Session not found in phase-locking table: %s',session_name);
    idx = nan(n,1);
    for i = 1:n
        match = session_rows(source_cluster(session_rows)==double(ids_gcl(i)) & source_depth(session_rows)==depth(i));
        if numel(match)==1, idx(i)=match; end
    end
    matched_by = "SessionClusterDepth";
    if any(~isfinite(idx)) && bf==12
        % Preserve original B4S2 matched-table fallback; require a unique session-specific block.
        % Column 6 contains the matched depth sequence; column 1 contains source row indices.
        legacy_depth = double(all_matched_tables{:,6});
        starts = strfind(legacy_depth(:)',depth);
        candidates = {};
        for k = 1:numel(starts)
            rows = double(all_matched_tables{starts(k):starts(k)+n-1,1}); rows=rows(:);
            if numel(rows)~=n || any(~isfinite(rows) | rows<1 | rows>height(all_neurons_TD) | rows~=round(rows)), continue; end
            if numel(unique(rows))~=n || ~all(source_session(rows)==strtrim(session_name)), continue; end
            already = isfinite(idx);
            if any(rows(already)~=idx(already)), continue; end
            candidates{end+1} = rows; %#ok<SAGROW>
        end
        assert(numel(candidates)==1,'Ambiguous or missing B4S2 matched-table block: %s',fname);
        idx = candidates{1}; matched_by = "LegacyMatchedTable";
        if any(source_cluster(idx)~=double(ids_gcl))
            warning('Legacy B4S2 mapping has different cluster IDs; verify all_matched_tables for %s',fname);
        end
    end
    assert(all(isfinite(idx)) && numel(unique(idx))==n,'Unmatched/duplicate neurons in %s; verify session, cluster and depth mapping',fname);
    trough = trough_cells(idx); peak = real_peak(idx); unlocked = non_entrained(idx);
    assert(all(double(trough)+double(peak)+double(unlocked)<=1),'Overlapping cell-type classifications');
    cell_type = repmat("Unclassified",n,1);
    cell_type(trough)="Trough"; cell_type(peak)="Peak"; cell_type(unlocked)="Unlocked";
    decoder_valid = isfinite(decoder_p);
    significant = decoder_valid & decoder_p<alpha;
    masks = [trough,peak,unlocked];

    % Anatomical mapping: use the original probe assignment for all six rats.
    % B4D4 occupies positions 13/14, not 16/17 as in the older conditional.
    switch char(ani_ID)
        case 'B1D1', ratID = {'Batch1Dual1'};
        case 'B1S3', ratID = {'Batch1Single3'};
        case 'B2S2', ratID = {'Batch2Single2'};
        case 'B3D2', ratID = {'Batch3Dual2'};
        case 'B4S2', ratID = {'Batch4Single2'};
        case 'B4D4', ratID = {'Batch4Dual4'};
        otherwise, error('Unknown animal: %s',ani_ID);
    end
    probe = probes(bf_i); probe_area = 'PAG';
    [PAG_columns,available_AREAS,~] = take_PAG_area(ratID,probe,probe_area,[]);
    area_assigned = false(n,1);
    for j = 1:nMapAreas
        sel_area = find(strcmp(available_AREAS,your_area{j}));
        if isempty(sel_area), continue; end
        assert(isscalar(sel_area),'Ambiguous anatomical boundary for %s',your_area{j});
        init_area = PAG_columns(sel_area);
        if sel_area==numel(available_AREAS), end_area = max(depth);
        else, end_area = PAG_columns(sel_area+1); end
        % Original strict anatomical-boundary rule.
        sel = depth(:)>init_area & depth(:)<end_area;
        N = nnz(sel);
        if N==0, continue; end
        assert(~any(area_assigned & sel),'Overlapping anatomical areas: %s',fname);
        area_assigned = area_assigned | sel;
        depths_col = depth(:);
        T = table(repmat(ani_ID,N,1),repmat(session_name,N,1),repmat(string(MorL{bf_i}),N,1),...
            repmat(probe,N,1),repmat(bf_i,N,1),ids_gcl(sel),depths_col(sel),idx(sel),...
            source_cluster(idx(sel)),source_depth(idx(sel)),repmat(matched_by,N,1),...
            repmat(string(your_area{j}),N,1),cell_type(sel),ppc_p(idx(sel)),phase(idx(sel)),...
            decoder_p(sel),decoder_valid(sel),significant(sel),...
            'VariableNames',{'Animal','Session','Probe','ProbeNumber','RecordingIndex','ClusterID','Depth',...
            'SourceRow','SourceClusterID','SourceDepth','MatchedBy','Area','CellType','PPCP','PreferredAngle',...
            'DecoderP','DecoderValid','Significant'});
        neuron_table = [neuron_table;T];
        for c = 1:nTypes
            ids_exc{j,c} = [ids_exc{j,c};T(T.CellType==cell_type_names(c) & T.Significant,:)];
            if ~plot_spatial_map, continue; end
            p_acc = significant & masks(:,c);
            [aux_exc,numbers_per_area,~,~] = estimate_wrapped_column(depth,init_area,end_area,wrap_bins,p_acc');
            aux_exc=aux_exc(:)'; numbers_per_area=numbers_per_area(:)';
            assert(numel(aux_exc)==wrap_bins && numel(numbers_per_area)==wrap_bins,'Wrapped-column size mismatch');
            v=100*aux_exc./numbers_per_area; v(numbers_per_area==0)=NaN;
            p_accuracy_all{j,c}(bf_i,:)=v;
            all_aux_exc{j,c}=all_aux_exc{j,c}+aux_exc;
            all_numbers_per_are{j,c}=all_numbers_per_are{j,c}+numbers_per_area;
            if compute_spatial_shuffle
                for p=1:nperm
                    r_ind=randi(wrap_bins,1,wrap_bins);
                    vsh=100*aux_exc(r_ind)./numbers_per_area(r_ind);
                    vsh(numbers_per_area(r_ind)==0)=NaN;
                    p_accuracy_all_shuff{j,c}(bf_i,:,p)=vsh;
                end
            end
        end
    end
    fprintf('%s | %s | %d/%d neurons assigned to selected areas | %s\n',session_name,MorL{bf_i},nnz(area_assigned),n,matched_by);
end
assert(~isempty(neuron_table),'No neurons assigned to selected areas');
assert(numel(unique(neuron_table.SourceRow))==height(neuron_table),'A phase-locking neuron was counted more than once. Verify cross-probe matching.');

%% ORIGINAL SPATIAL DECODER MAP (session-averaged percentages)
if plot_spatial_map
    all_percentage=nan(nMapAreas*wrap_bins,nTypes);
    pvals=nan(nMapAreas*wrap_bins,nTypes);
    for c=1:nTypes
        for j=1:nMapAreas
            rows=(j-1)*wrap_bins+(1:wrap_bins);
            obs=mean(p_accuracy_all{j,c},1,'omitnan');
            all_percentage(rows,c)=obs(:);
            if compute_spatial_shuffle
                null=reshape(mean(p_accuracy_all_shuff{j,c},1,'omitnan'),wrap_bins,nperm);
                for b=1:wrap_bins
                    q=null(b,isfinite(null(b,:)));
                    if isfinite(obs(b)) && ~isempty(q), pvals(rows(b),c)=mean(obs(b)>q); end
                end
            end
        end
    end
    % As in original map, empty spatial bins are zero for visualization only.
    map_for_plot=all_percentage; map_for_plot(~isfinite(map_for_plot))=0;
    res_area=nan(size(map_for_plot));
    for c=1:nTypes
        v=boxFilter(map_for_plot(:,c)',bxfilterpar); res_area(:,c)=v(:);
    end
    figure('Units','normalized','OuterPosition',[0 0 .1 .7]); hold on
    ar=area(res_area);
    for c=1:nTypes, ar(c).FaceColor=colors(c,:); end
    xlim([0 nMapAreas*wrap_bins]); ylim([0 lim_y]);
    ylabel('Significant decoder neurons (% of all neurons)');
    for j=1:nMapAreas
        xline(j*wrap_bins,'--r','LineWidth',3);
        text(j*wrap_bins-1.5,lim_y-5,your_area{j},'FontSize',14,'Color','red');
    end
    title([selfother_title{sel_selfother} ' - Discriminant']);
    legend(cell_type_names,'Location','best'); camroll(90); set(gca,'YDir','reverse');
end
%%

% SETTINGS - ANIMAL OR SESSION LEVEL

comparison_level = 'animal'; % 'animal' or 'session'
% measure_to_plot = 'decoder_all'; % 'cell_type', 'decoder_all', 'decoder_type'

switch lower(comparison_level)
    case 'animal'
        grouping_variable=string(neuron_table.Animal);
        unit_label='Animal';
    case 'session'
        grouping_variable=string(neuron_table.Animal)+" | "+string(neuron_table.Session);
        unit_label='Session';
    otherwise
        error('Unknown comparison_level');
end

[unit_ids,first_idx,unit_idx]=unique(grouping_variable,'stable');
unit_animal_ids=string(neuron_table.Animal(first_idx));
nUnits=numel(unit_ids);
area_names=string(your_area);
nMapAreas=numel(area_names);
nTypes=numel(cell_type_names);
% COUNTS AND PERCENTAGES - ALL MIDBRAIN AREAS

N_total=zeros(nUnits,nMapAreas);
N_type=zeros(nUnits,nMapAreas,nTypes);
N_significant=zeros(nUnits,nMapAreas,nTypes);
N_valid_decoder=zeros(nUnits,nMapAreas,nTypes);

pct_cell_type=nan(nUnits,nMapAreas,nTypes);
pct_decoder_all=nan(nUnits,nMapAreas,nTypes);
pct_decoder_type=nan(nUnits,nMapAreas,nTypes);

unit_summary=table;

for a=1:nUnits
    for j=1:nMapAreas
        sa=unit_idx==a & neuron_table.Area==area_names(j);
        N_total(a,j)=nnz(sa);

        for c=1:nTypes
            st=sa & neuron_table.CellType==cell_type_names(c);
            N_type(a,j,c)=nnz(st);
            N_significant(a,j,c)=nnz(st & neuron_table.Significant);
            N_valid_decoder(a,j,c)=nnz(st & neuron_table.DecoderValid);

            if N_total(a,j)>0
                pct_cell_type(a,j,c)=100*N_type(a,j,c)/N_total(a,j);
                pct_decoder_all(a,j,c)=100*N_significant(a,j,c)/N_total(a,j);
            end

            if N_valid_decoder(a,j,c)>0
                pct_decoder_type(a,j,c)=100*N_significant(a,j,c)/N_valid_decoder(a,j,c);
            end

            T=table(unit_ids(a),unit_animal_ids(a),area_names(j),cell_type_names(c),...
                N_total(a,j),N_type(a,j,c),N_significant(a,j,c),...
                N_valid_decoder(a,j,c),pct_cell_type(a,j,c),...
                pct_decoder_all(a,j,c),pct_decoder_type(a,j,c),...
                'VariableNames',{'Unit','Animal','Area','CellType',...
                'N_total','N_type','N_significant','N_valid_decoder',...
                'Pct_cell_type','Pct_decoder_all','Pct_decoder_type'});

            unit_summary=[unit_summary;T];
        end
    end
end

unit_summary_LPAG_VLPAG=unit_summary(ismember(unit_summary.Area,areas_plot),:);
disp(unit_summary_LPAG_VLPAG)

fprintf('\nComparison level: %s\n',comparison_level);
fprintf('Number of units: %d\n',nUnits);
fprintf('Number of animals: %d\n',numel(unique(unit_animal_ids)));

% SELECT MEASURE FOR LPAG VS VLPAG COMPARISON

[found,area_idx]=ismember(areas_plot,area_names);
assert(all(found),'Comparison areas not found');

switch lower(measure_to_plot)
    case 'cell_type'
        Y=pct_cell_type(:,area_idx,:);
        y_label='Neurons (% of all neurons)';
    case 'decoder_all'
        Y=pct_decoder_all(:,area_idx,:);
        y_label='Significant decoder neurons (% of all neurons)';
    case 'decoder_type'
        Y=pct_decoder_type(:,area_idx,:);
        y_label='Significant decoder neurons (% within cell type)';
    otherwise
        error('Unknown measure_to_plot: %s',measure_to_plot);
end

% COMPUTE STATISTICS

p_area=nan(1,nTypes);
n_paired=zeros(1,nTypes);
n_unique_animals=zeros(1,nTypes);

mean_area=nan(2,nTypes);
std_area=nan(2,nTypes);
median_area=nan(2,nTypes);
q25_area=nan(2,nTypes);
q75_area=nan(2,nTypes);
median_difference=nan(1,nTypes);

paired_unit_ids=cell(1,nTypes);
paired_animal_ids=cell(1,nTypes);
paired_values=cell(1,nTypes);

for c=1:nTypes
    values=Y(:,:,c);
    valid=all(isfinite(values),2);
    V=values(valid,:);

    paired_values{c}=V;
    paired_unit_ids{c}=unit_ids(valid);
    paired_animal_ids{c}=unit_animal_ids(valid);
    n_paired(c)=size(V,1);
    n_unique_animals(c)=numel(unique(unit_animal_ids(valid)));

    if isempty(V), continue; end

    mean_area(:,c)=mean(V,1)';
    std_area(:,c)=std(V,0,1)';
    median_area(:,c)=median(V,1)';
    q25_area(:,c)=prctile(V,25,1)';
    q75_area(:,c)=prctile(V,75,1)';

    d=V(:,1)-V(:,2);
    median_difference(c)=median(d);

    % Exact two-sided Wilcoxon signed-rank test
    if size(V,1)>=2
        if all(d==0)
            p_area(c)=1;
        else
            p_area(c)=signrank(d,0,'method','approximate','tail','both');

            [p_area_2(c),h,sts(c)]=signrank(d,0,'tail','both');
        end
    end
end

p_corrected=min(p_area*nTypes,1);
p_corrected(~isfinite(p_area))=NaN;

% LPAG VS VLPAG - MEAN +/- SD AND MEDIAN + IQR

summary_modes={'mean','median'};

for m=2%:numel(summary_modes)

    summary_mode=summary_modes{m};

    figure('Color','w','Position',[100 100 1050 420]);
    tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

    for c=1:nTypes
        nexttile; hold on
        V=paired_values{c};

        % Individual paired observations
        for a=1:size(V,1)
            plot([1 2],V(a,:),'-','Color',[.7 .7 .7],'LineWidth',1.2);
        end

        if ~isempty(V)
            h1=scatter(ones(size(V,1),1),V(:,1),65,colors(c,:),'filled');
            h2=scatter(2*ones(size(V,1),1),V(:,2),65,colors(c,:),'filled');

            h1.DataTipTemplate.DataTipRows(end+1)=...
                dataTipTextRow(unit_label,paired_unit_ids{c});
            h2.DataTipTemplate.DataTipRows(end+1)=...
                dataTipTextRow(unit_label,paired_unit_ids{c});

            % Select summary statistic
            switch summary_mode
                case 'mean'
                    central=mean_area(:,c);
                    lower_error=std_area(:,c);
                    upper_error=std_area(:,c);
                case 'median'
                    central=median_area(:,c);
                    lower_error=median_area(:,c)-q25_area(:,c);
                    upper_error=q75_area(:,c)-median_area(:,c);
            end

            errorbar([1 2],central',lower_error',upper_error',...
                'k-d','MarkerFaceColor','k','LineWidth',2,...
                'MarkerSize',8,'CapSize',10);
        end

        xlim([.6 2.4]);
        xticks([1 2]);
        xticklabels(areas_plot);
        ylabel(y_label);

        title(sprintf('%s | n=%d | p=%.4g',...
            cell_type_names(c),n_paired(c),p_area(c)));

        set(gca,'FontSize',12,'TickDir','out');
        box off
    end

    switch summary_mode
        case 'mean'
            sgtitle(sprintf('LPAG vs VLPAG - Per %s (Mean +/- SD)',comparison_level));
        case 'median'
            sgtitle(sprintf('LPAG vs VLPAG - Per %s (Median and IQR)',comparison_level));
    end
end



%% STATISTICAL SUMMARY - MEDIAN AND IQR

stats_area_median=table(cell_type_names(:),n_paired(:),n_unique_animals(:),...
    median_area(1,:)',q25_area(1,:)',q75_area(1,:)',...
    median_area(2,:)',q25_area(2,:)',q75_area(2,:)',...
    median_difference(:),p_area(:),p_corrected(:),...
    'VariableNames',{'CellType','N_units','N_animals',...
    'LPAG_median','LPAG_Q25','LPAG_Q75',...
    'VLPAG_median','VLPAG_Q25','VLPAG_Q75',...
    'Median_paired_difference','P_raw','P_Bonferroni'});

fprintf('\nMEDIAN AND IQR - PER %s\n',upper(comparison_level));
disp(stats_area_median)

% STATISTICAL SUMMARY - KS TEST

stats_KS=table(cell_type_names(:),n_KS(:),n_unique_animals(:),D_KS(:),...
    p_KS(:),p_KS_corrected(:),...
    'VariableNames',{'CellType','N_units','N_animals','KS_statistic',...
    'P_raw','P_Bonferroni'});

fprintf('\nKS TEST - PER %s\n',upper(comparison_level));
disp(stats_KS)

% STORE RESULTS ACCORDING TO COMPARISON LEVEL

comparison_results.(comparison_level).unit_summary=unit_summary;
comparison_results.(comparison_level).stats_mean=stats_area_mean;
comparison_results.(comparison_level).stats_median=stats_area_median;
comparison_results.(comparison_level).stats_KS=stats_KS;
comparison_results.(comparison_level).Y=Y;
comparison_results.(comparison_level).unit_ids=unit_ids;
comparison_results.(comparison_level).animal_ids=unit_animal_ids;
comparison_results.(comparison_level).paired_values=paired_values;
comparison_results.(comparison_level).paired_unit_ids=paired_unit_ids;
comparison_results.(comparison_level).measure=measure_to_plot;



%% LOAO PLOTS - AREA PROFILES AND PAIRED DIFFERENCES
figure('Color','w','Position',[100 100 1050 650]);
tiledlayout(2,nC_L,'TileSpacing','compact','Padding','compact');
for c=1:nC_L
    nexttile; hold on
    for k=2:nA_L+1
        if all(isfinite(loao_area(k,:,c)))
            plot([1 2],loao_area(k,:,c),'-o','Color',[.7 .7 .7],'MarkerFaceColor',[.7 .7 .7]);
        end
    end
    plot([1 2],loao_area(1,:,c),'-d','Color','k','MarkerFaceColor','k','LineWidth',2.5,'MarkerSize',8);
    xlim([.6 2.4]); xticks([1 2]); xticklabels(area_L); ylabel('Percentage of neurons');
    title(sprintf('%s | n=%d animals',cell_type_names(c),loao_n_animals(1,c))); box off
    set(gca,'FontSize',11,'TickDir','out');
end
for c=1:nC_L
    nexttile; hold on
    yline(0,'k:');
    if isfinite(loao_delta(1,c)), yline(loao_delta(1,c),'k--','LineWidth',1.5); end
    x=(1:nA_L+1)'; valid=isfinite(loao_delta(:,c));
    omit=valid & x>1;
    if any(omit)
        scatter(x(omit),loao_delta(omit,c),55,colors(c,:),'filled');
    end
    if valid(1), scatter(1,loao_delta(1,c),80,'k','d','filled'); end
    xticks(x); xticklabels(loao_labels); xtickangle(45); xlim([.5 nA_L+1.5]);
    ylabel('LPAG - VLPAG (percentage points)'); box off
    set(gca,'FontSize',10,'TickDir','out');
end
sgtitle(sprintf('LOAO | %s | %s weighting',measure_to_plot,loao_weighting),'Interpreter','none');

loao_summary=table;
for c=1:nC_L
    T=table(repmat(string(cell_type_names(c)),nA_L+1,1),loao_labels,loao_n_animals(:,c),...
        loao_n_sessions(:,c),loao_area(:,1,c),loao_area(:,2,c),loao_delta(:,c),...
        loao_delta(:,c)-loao_delta(1,c),...
        'VariableNames',{'CellType','OmittedAnimal','N_animals','N_sessions','LPAG','VLPAG','Delta','ChangeFromFull'});
    loao_summary=[loao_summary;T];
end
loao_min=nan(nC_L,1); loao_max=nan(nC_L,1); loao_same_direction=nan(nC_L,1);
for c=1:nC_L
    v=loao_delta(2:end,c); v=v(isfinite(v));
    if isempty(v), continue; end
    loao_min(c)=min(v); loao_max(c)=max(v);
    if isfinite(loao_delta(1,c)) && loao_delta(1,c)~=0
        loao_same_direction(c)=all(sign(v)==sign(loao_delta(1,c)));
    end
end
loao_robustness=table(cell_type_names(:),loao_delta(1,:)',loao_min,loao_max,loao_same_direction,...
    'VariableNames',{'CellType','FullDelta','LOAO_min','LOAO_max','AllOmissionsSameDirection'});
disp(loao_summary); disp(loao_robustness);



%% STORE RESULTS (BY MEASURE)
LOAO_LME_results.(measure_to_plot).loao_summary=loao_summary;
LOAO_LME_results.(measure_to_plot).loao_robustness=loao_robustness;
LOAO_LME_results.(measure_to_plot).loao_delta=loao_delta;
LOAO_LME_results.(measure_to_plot).loao_area=loao_area;
LOAO_LME_results.(measure_to_plot).loao_labels=loao_labels;
LOAO_LME_results.(measure_to_plot).loao_weighting=loao_weighting;
LOAO_LME_results.(measure_to_plot).session_tables=session_tables_L;
LOAO_LME_results.(measure_to_plot).(lme_mode).stats=stats_LME;
LOAO_LME_results.(measure_to_plot).(lme_mode).models=lme_models;
LOAO_LME_results.(measure_to_plot).(lme_mode).input=lme_input;
