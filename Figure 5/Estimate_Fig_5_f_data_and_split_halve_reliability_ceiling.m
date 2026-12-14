% Author: Matias Mugnaini
%% POA/PWIA: continuous split-half population reliability, shuffle-referenced
% Same response reference, half normalization and shape-correlation weights
% as pounce_correlation_weighted_OI_shuffle_period.m.
% Population r is calculated from the continuous effects of ALL eligible neurons,
% BEFORE applying neuronal shape-r thresholds (avoids circular reliability inflation).
% Shape-weighted OI is also calculated from the SAME input splits and neurons.
clearvars -except session_and_id trough_cells real_peak non_entrained
rng(42)
root='\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis';
mode='whole'; % 'whole' or 'partner'
partner_index=1;
choose_cell_type=1;
periods_plot=2; % 1 Ant, 2 Early, 3 Late, 4 Sust, 5 Post; may use 2:3
areas_plot={'VLPAG','LPAG'};
weight_mode='shape_correlation'; % 'shape_correlation' or 'sign_agreement'
effect_units='half_z'; % 'half_z': normalize each half PSTH by its own temporal SD; 'session_z': no extra normalization
min_abs_shuffled_diff=0; % signed observed-minus-shuffle difference per half; 0 = sign only
min_temporal_r=0.1; % used only with temporal_filter='r_threshold'
temporal_filter='r_threshold'; % 'event_shuffle_p', 'r_threshold', 'pooled_p', 'joint_time_permutation'
temporal_alpha=0.05; % one-sided positive association for permutations, pooled Pearson two-sided plus positive r
time_perm_n=1000; % random time permutations if >7 bins; exact for <=7 bins
min_valid_splits=2; min_neurons=1; max_splits=200; max_cross_pairs=200; n_shuffles=1000;
fixed_cohort=true; % true: same neurons valid in every half of BOTH behaviors, as in original population-r analysis
sustained_requires_early_late=true;
population_gate='POA'; % 'POA', 'both', or 'none': gate OI animals, NOT the reliability calculation
min_population_r=0;
early_bins_override=20:30; %20:30; % [] = use saved Early bins; 21:26 = requested restricted Early window
% Unlike a correlation coefficient, the sign of the shuffle-referenced effect
% determines excitation (+) or inhibition (-). Zero-weight neurons stay in N.

summary_path=fullfile(root,'Responses_Matrix','ModelCriterion_SplitHalve_Overlap_n4_rand');
if strcmpi(mode,'partner')
    input_path=fullfile(root,'Responses_Matrix','SplitHalf_Pounce_ByPartner');
    out_path=fullfile(root,'Responses_Matrix',sprintf('Continuous_ShuffleShape_Partner%d_%s',partner_index,temporal_filter));
else
    input_path=fullfile(root,'Responses_Matrix','SplitHalf_Pounce_Combinations_corr_pval');
    % input_path=fullfile(root,'Responses_Matrix','SplitHalf_Pounce_Combinations');
    out_path=fullfile(root,'Responses_Matrix',['Continuous_ShuffleShape_WholeSession_' temporal_filter]);
end
if ~exist(out_path,'dir'), mkdir(out_path); end
assert(ismember(lower(weight_mode),{'shape_correlation','sign_agreement'}),'Invalid weight_mode');
assert(ismember(lower(effect_units),{'half_z','session_z'}),'Invalid effect_units');
assert(ismember(lower(population_gate),{'poa','both','none'}),'Invalid population_gate');
assert(min_abs_shuffled_diff>=0 && min_temporal_r>=0 && min_temporal_r<1,'Invalid thresholds');
assert(ismember(lower(temporal_filter),{'r_threshold','pooled_p','joint_time_permutation','event_shuffle_p'}),'Invalid temporal_filter');
assert(temporal_alpha>0 && temporal_alpha<1,'Invalid temporal_alpha');
A=load(fullfile(summary_path,sprintf('All_rats_self_POA_combinations_%d.mat',choose_cell_type)), ...
    'sessions','time_indxs','time_labels');
B=load(fullfile(summary_path,sprintf('All_rats_self_PWIA_combinations_%d.mat',choose_cell_type)), ...
    'sessions','time_indxs','time_labels');
assert(~isempty(A.sessions) && ~isempty(B.sessions),'Missing session metadata');
assert(isequal(A.time_indxs,B.time_indxs),'POA/PWIA saved time windows differ');
if ~isempty(early_bins_override)
    A.time_indxs{2}=early_bins_override; B.time_indxs{2}=early_bins_override;
end
response_bins=A.time_indxs; period_labels=A.time_labels;
early=response_bins{2}; late=response_bins{3};
assert(all(ismember(periods_plot,1:numel(response_bins))),'Invalid periods_plot');

session_table=table; oi_sessions=table; neuron_table=table; types={'exc','inh'};
for si=1:numel(A.sessions)
    sa=A.sessions(si); ib=find([B.sessions.bf_i]==sa.bf_i,1);
    if isempty(ib), continue; end
    sb=B.sessions(ib);
    assert(strcmp(sa.probe_label,sb.probe_label),'Probe mismatch in session %d',sa.bf_i);
    ani=sa.filename(1:4); dt=sa.filename(6:9);
    if str2double(ani(2))>3, yr='2024'; else, yr='2023'; end
    if strcmpi(mode,'partner')
        fname=sprintf('SplitHalf_%s_%s_%s_Partner%d.mat',[yr dt],ani,sa.probe_label,partner_index);
    else
        fname=sprintf('SplitHalf_%s_%s_%s.mat',[yr dt],ani,sa.probe_label);
    end
    infile=fullfile(input_path,fname);
    if ~isfile(infile), warning('Missing %s',infile); continue; end
    % The shuffled PSTHs are required to form the response reference.
    D=load(infile,'split_results','split_masks_self','good_clusters','area_idx','AREAS','event_counts','shuffle_scheme');
    if strcmpi(temporal_filter,'event_shuffle_p')
        assert(isfield(D,'shuffle_scheme') && strcmp(D.shuffle_scheme,'event_coherent_v1'), ...
            ['event_shuffle_p needs event-coherent surrogate PSTHs. Rebuild this file with ' ...
            'compute_mean_and_shuffled_split_halve_event_coherent, then save shuffle_scheme: %s'],infile);
    end
    if numel(D.event_counts)<2 || any(D.event_counts(1:2)<4) || numel(D.split_masks_self)<2
        clear D; continue
    end
    if isempty(D.split_masks_self{1}) || isempty(D.split_masks_self{2}) || ...
            ~isfield(D.split_results,'POA') || ~isfield(D.split_results,'PWIA')
        clear D; continue
    end
    DA=D.split_results.POA; DB=D.split_results.PWIA;
    D=rmfield(D,'split_results');
    useA=distinct_halves(D.split_masks_self{1});
    useB=distinct_halves(D.split_masks_self{2});
    if numel(useA)>max_splits, useA=sort(useA(randperm(numel(useA),max_splits))); end
    if numel(useB)>max_splits, useB=sort(useB(randperm(numel(useB),max_splits))); end
    if numel(useA)<min_valid_splits || numel(useB)<min_valid_splits
        clear D DA DB; continue
    end
    ids=double(D.good_clusters(:)); n=numel(ids);
    [hasA,locA]=ismember(ids,double(sa.good_clusters(:)));
    [hasB,locB]=ismember(ids,double(sb.good_clusters(:)));
    type_ok=false(n,1); ix=find(hasA&hasB);
    if ~isempty(ix)
        type_ok(ix)=any(sa.valid_pair(locA(ix),:),2) & any(sb.valid_pair(locB(ix),:),2);
    end
    fprintf('%s probe=%s | POA/PWIA events %d/%d | distinct splits %d/%d\n', ...
        ani,sa.probe_label,D.event_counts(1),D.event_counts(2),numel(useA),numel(useB));
    for ai=1:numel(areas_plot)
        area_id=find(strcmp(string(D.AREAS),areas_plot{ai}),1);
        if isempty(area_id), continue; end
        local_area=find(type_ok & D.area_idx(:)==area_id);
        if numel(local_area)<min_neurons, continue; end
        for t=periods_plot
            local=local_area; rb=response_bins{t};
            [A1,A2,wae,wai,ra,na,nae,nai,meanA,pPoolA,pPermA,pEventA]=shuffle_metrics(DA,local,useA,rb,early,late, ...
                t,sustained_requires_early_late,effect_units,min_abs_shuffled_diff, ...
                weight_mode,min_temporal_r,temporal_filter,temporal_alpha,time_perm_n,strcmpi(temporal_filter,'event_shuffle_p'));
            [B1,B2,wbe,wbi,rc,nc,nbe,nbi,meanB,pPoolB,pPermB,pEventB]=shuffle_metrics(DB,local,useB,rb,early,late, ...
                t,sustained_requires_early_late,effect_units,min_abs_shuffled_diff, ...
                weight_mode,min_temporal_r,temporal_filter,temporal_alpha,time_perm_n,strcmpi(temporal_filter,'event_shuffle_p'));


                        % Neurons with positive weights in BOTH POA and PWIA
                        n_shared_exc = sum(wae(:)>0 & wbe(:)>0);
                        n_shared_inh = sum(wai(:)>0 & wbi(:)>0);
                        
                        % Append one row per session and area
                        new_row = table(string(ani),string(areas_plot{ai}),n_shared_exc,n_shared_inh, ...
                            'VariableNames',{'Rat','Area','Shared_exc','Shared_inh'});
                        
                        if ~exist('shared_neurons_table','var')
                            shared_neurons_table = new_row;
                        else
                            shared_neurons_table = [shared_neurons_table;new_row];
                        end


            % Same inclusion rule as weighted OI: >=min_valid_splits in BOTH behaviours.
            % We do NOT require a positive neuronal shape correlation for inclusion.
            keep=na>=min_valid_splits & nc>=min_valid_splits;
            if fixed_cohort, keep=keep & all(isfinite([A1 A2 B1 B2]),2); end
            if sum(keep)<min_neurons, continue; end
            local=local(keep); A1=A1(keep,:); A2=A2(keep,:); B1=B1(keep,:); B2=B2(keep,:);
            wae=wae(keep); wai=wai(keep); wbe=wbe(keep); wbi=wbi(keep);
            ra=ra(keep); rc=rc(keep); pPoolA=pPoolA(keep); pPoolB=pPoolB(keep); pPermA=pPermA(keep); pPermB=pPermB(keep); pEventA=pEventA(keep); pEventB=pEventB(keep); na=na(keep); nc=nc(keep);
            nae=nae(keep); nai=nai(keep); nbe=nbe(keep); nbi=nbi(keep);
            meanA=meanA(keep); meanB=meanB(keep); N=numel(local);
            % Correlate across NEURONS, one correlation for each complementary split.
            % Missing split values are pairwise omitted; at least 3 neurons needed for r.
            rPOA_splits=nan(1,size(A1,2)); rPWIA_splits=nan(1,size(B1,2));
            for k=1:size(A1,2), rPOA_splits(k)=pearson_neurons(A1(:,k),A2(:,k)); end
            for k=1:size(B1,2), rPWIA_splits(k)=pearson_neurons(B1(:,k),B2(:,k)); end
            [pa,pb]=ndgrid(1:size(A1,2),1:size(B1,2)); pairs=[pa(:) pb(:)];
            if size(pairs,1)>max_cross_pairs
                pairs=pairs(randperm(size(pairs,1),max_cross_pairs),:);
            end
            cross=nan(size(pairs,1),1);
            for k=1:size(pairs,1)
                i=pairs(k,1); j=pairs(k,2);
                cross(k)=mean([pearson_neurons(A1(:,i),B1(:,j)), ...
                    pearson_neurons(A1(:,i),B2(:,j)), ...
                    pearson_neurons(A2(:,i),B1(:,j)), ...
                    pearson_neurons(A2(:,i),B2(:,j))],'omitnan');
            end
            poa=mean(rPOA_splits,'omitnan'); pwia=mean(rPWIA_splits,'omitnan');
            between=mean(cross,'omitnan');
            if ~all(isfinite([poa pwia between])), continue; end
            ceiling=NaN;
            if poa>0 && pwia>0, ceiling=sqrt(poa*pwia); end



            within=(poa+pwia)/2;
            row=table(string(ani),string(sa.filename),sa.bf_i,string(sa.probe_label), ...
                string(areas_plot{ai}),string(period_labels{t}),t,N, ...
                D.event_counts(1),D.event_counts(2),numel(useA),numel(useB), ...
                nnz(isfinite(rPOA_splits)),nnz(isfinite(rPWIA_splits)),nnz(isfinite(cross)), ...
                poa,pwia,between,within,within-between,ceiling,ceiling-between, ...
                'VariableNames',{'animal','recording','bf_i','probe','area','period','period_id', ...
                'n_neurons','n_POA_events','n_PWIA_events','n_POA_splits','n_PWIA_splits', ...
                'n_valid_POA_correlations','n_valid_PWIA_correlations','n_valid_cross_correlations', ...
                'r_POA','r_PWIA','r_cross','r_within','within_minus_cross', ...
                'predicted_cross_ceiling','ceiling_minus_cross'});
            session_table=[session_table;row]; %#ok<AGROW>
            % OI uses identical weights and eligibility as the existing shape-correlation script.
            for typ=1:2
                if typ==1, wa=wae; wb=wbe; else, wa=wai; wb=wbi; end
                label=types{typ};
                expected=sum(wa)*sum(wb)/N; oi=NaN; null_mean=NaN; p_hi=NaN; p_lo=NaN;
                if expected>0
                    oi=sum(wa.*wb)/expected;
                    null=nan(n_shuffles,1);
                    for sh=1:n_shuffles, null(sh)=sum(wa.*wb(randperm(N)))/expected; end
                    null_mean=mean(null,'omitnan');
                    p_hi=(1+sum(null>=oi))/(n_shuffles+1); %%%%%%%%%%%%%%%% ENRICHED overlap
                    p_lo=(1+sum(null<=oi))/(n_shuffles+1);
                end
                row=table(string(ani),string(sa.filename),sa.bf_i, ...
                    string(areas_plot{ai}),string(period_labels{t}),t,string(label),N, ...
                    poa,pwia,mean(wa),mean(wb),nnz(wa>0),nnz(wb>0), ...
                    oi,null_mean,p_hi,p_lo, ...
                    'VariableNames',{'animal','recording','bf_i','area','period','period_id', ...
                    'type','n_neurons','r_POA','r_PWIA','weight_POA_mean','weight_PWIA_mean', ...
                    'n_POA_weighted','n_PWIA_weighted','session_OI','null_OI','p_enrichment','p_depletion'});
                oi_sessions=[oi_sessions;row]; %#ok<AGROW>
                nt=table(repmat(string(ani),N,1),repmat(sa.bf_i,N,1), ...
                    repmat(string(areas_plot{ai}),N,1),repmat(string(period_labels{t}),N,1), ...
                    repmat(string(label),N,1),ids(local),ra,rc,pPoolA,pPoolB,pPermA,pPermB,pEventA,pEventB,meanA,meanB,na,nc, ...
                    nae,nai,nbe,nbi,wa,wb, ...
                    'VariableNames',{'animal','bf_i','area','period','type','cluster_id','r_shape_POA', ...
                    'r_shape_PWIA','p_pooled_POA','p_pooled_PWIA', ...
                    'p_jointperm_POA','p_jointperm_PWIA','p_eventshuffle_POA','p_eventshuffle_PWIA','mean_effect_POA','mean_effect_PWIA','n_valid_POA','n_valid_PWIA', ...
                    'n_exc_POA','n_inh_POA','n_exc_PWIA','n_inh_PWIA','weight_POA','weight_PWIA'});
                neuron_table=[neuron_table;nt]; %#ok<AGROW>
            end
        end
    end
    clear D DA DB
end
if isempty(session_table), error('No eligible session/area data. Inspect event counts, neurons and split validity.'); end

%% Animal-level reliability is calculated before applying any positive-r gate
animal_table=groupsummary(session_table,{'animal','area','period','period_id'},'mean', ...
    {'r_POA','r_PWIA','r_cross','r_within','within_minus_cross', ...
    'predicted_cross_ceiling','ceiling_minus_cross'});
animal_table.poa_positive=isfinite(animal_table.mean_r_POA) & ...
    animal_table.mean_r_POA>min_population_r;
animal_table.pwia_positive=isfinite(animal_table.mean_r_PWIA) & ...
    animal_table.mean_r_PWIA>min_population_r;
summary_table=table;
for ai=1:numel(areas_plot)
    for t=periods_plot
        z=animal_table(animal_table.area==string(areas_plot{ai}) & animal_table.period_id==t,:);
        if isempty(z), continue; end
        x=z.mean_ceiling_minus_cross; x=x(isfinite(x)); p=NaN; pPOA=NaN; pPWIA=NaN;
        if numel(x)>=3 && any(x~=0), p=signrank(x,0,'tail','right'); end
        u=z.mean_r_POA; u=u(isfinite(u)); v=z.mean_r_PWIA; v=v(isfinite(v));
        if numel(u)>=3 && any(u~=0), pPOA=signrank(u,0,'tail','right'); end
        if numel(v)>=3 && any(v~=0), pPWIA=signrank(v,0,'tail','right'); end
        row=table(string(areas_plot{ai}),string(period_labels{t}),t,height(z), ...
            sum(z.poa_positive),sum(z.pwia_positive),mean(u,'omitnan'),mean(v,'omitnan'), ...
            mean(z.mean_r_cross,'omitnan'),mean(x,'omitnan'),numel(x),p,pPOA,pPWIA, ...
            'VariableNames',{'area','period','period_id','n_animals','n_POA_positive', ...
            'n_PWIA_positive','r_POA','r_PWIA','r_cross','ceiling_minus_cross', ...
            'n_ceiling_animals','p_ceiling_gt_cross','p_POA_gt_zero','p_PWIA_gt_zero'});
        summary_table=[summary_table;row]; %#ok<AGROW>
    end
end



%% Figure 1: within/between POPULATION correlations (all animals, before gate)
C=[.15 .55 .83; .16 .63 .39; .64 .32 .66];
fig=figure('Color','w','Position',[70 90 1240 640]);
tiledlayout(numel(areas_plot),numel(periods_plot),'TileSpacing','compact','Padding','compact');
for ai=1:numel(areas_plot)
    for ti=1:numel(periods_plot)
        t=periods_plot(ti); ax=nexttile; hold(ax,'on');
        ss=session_table(session_table.area==string(areas_plot{ai}) & session_table.period_id==t,:);
        aa=animal_table(animal_table.area==string(areas_plot{ai}) & animal_table.period_id==t,:);
        for k=1:3
            col={'r_POA','r_PWIA','r_cross'}; ac={'mean_r_POA','mean_r_PWIA','mean_r_cross'};
            if ~isempty(ss)
                v=ss.(col{k}); scatter(ax,k+.12*(rand(numel(v),1)-.5),v,18, ...
                    [.72 .72 .72],'filled','MarkerFaceAlpha',.6);
            end
            if ~isempty(aa)
                v=aa.(ac{k}); scatter(ax,k+.16*(rand(numel(v),1)-.5),v,50, ...
                    C(k,:),'filled','MarkerEdgeColor','k','LineWidth',.5);
                if any(isfinite(v))
                    m=mean(v,'omitnan'); plot(ax,[k-.27 k+.27],[m m],'k-','LineWidth',2);
                end
            end
        end
        if ~isempty(aa)
            cap=aa.mean_predicted_cross_ceiling; cap=cap(isfinite(cap));
            if ~isempty(cap)
                scatter(ax,3.27*ones(numel(cap),1),cap,30,'k','d','LineWidth',1);
                plot(ax,[2.7 3.3],mean(cap)*[1 1],'k--','LineWidth',1.5);
            end
        end
        yline(ax,0,'k:'); xlim(ax,[.5 3.5]); ylim(ax,[-1 1]);
        xticks(ax,1:3); xticklabels(ax,{'POA/POA','PWIA/PWIA','POA/PWIA'});
        xtickangle(ax,25); box(ax,'off');
        title(ax,sprintf('%s | %s | n=%d rats; POA>0: %d',areas_plot{ai}, ...
            period_labels{t},height(aa),sum(aa.poa_positive)),'FontSize',10);
        if ti==1, ylabel(ax,'Pearson r across neurons'); end
    end
end
sgtitle(sprintf('Shuffle-referenced split-half reliability | %s | %s',effect_units,weight_mode));



%% RELIABILITY CEILING - SESSION-LEVEL STATISTICS
summary_session = table;

for ai = 1:numel(areas_plot)
    for t = periods_plot
        z = session_table(session_table.area==string(areas_plot{ai}) & ...
            session_table.period_id==t,:);
        z = z(isfinite(z.ceiling_minus_cross),:);
        if isempty(z), continue; end

        x = z.ceiling_minus_cross;
        n = numel(x);
        p = NaN; p_t = NaN; cohens_d = NaN;

        if n>=2
            % One-sided Wilcoxon: ceiling > cross-behavior correlation
            if all(x==0)
                p = 1;
                cohens_d = 0;
            else
                p = signrank(x,0,'Tail','right','Method','approximate');
            end

            % Complementary parametric test and effect size
            if std(x)>0
                cohens_d = mean(x)/std(x);
                [~,p_t] = ttest(x,0,'Tail','right');
            end
        end

        row = table(string(areas_plot{ai}),string(period_labels{t}),...
            n,numel(unique(z.animal)),...
            mean(z.r_POA),mean(z.r_PWIA),mean(z.r_cross),...
            mean(z.predicted_cross_ceiling),mean(x),std(x),...
            cohens_d,p,p_t,...
            'VariableNames',{'area','period','n_sessions','n_animals',...
            'r_POA','r_PWIA','r_cross','ceiling','ceiling_minus_cross',...
            'SD_difference','Cohens_dz','p_ceiling_gt_cross','p_ttest'});

        summary_session = [summary_session;row];
    end
end

% Same FDR correction as in the original analysis
summary_session.q_ceiling_gt_cross = ...
    bh_fdr(summary_session.p_ceiling_gt_cross);
summary_session.q_ttest = bh_fdr(summary_session.p_ttest);

disp(summary_session)

%% Save new files; original baseline analyses remain untouched
writetable(session_table,fullfile(out_path,'shuffle_shape_sessions.csv'));
writetable(animal_table,fullfile(out_path,'shuffle_shape_animals.csv'));
writetable(summary_table,fullfile(out_path,'shuffle_shape_summary.csv'));
writetable(oi_sessions,fullfile(out_path,'shuffle_shape_OI_sessions_unfiltered.csv'));
writetable(neuron_table,fullfile(out_path,'shuffle_shape_neuron_weights.csv'));
save(fullfile(out_path,'continuous_shuffle_shape_results_r_threshold.mat'), ...
    'session_table','animal_table','summary_table','oi_sessions', ...
    'neuron_table','mode','partner_index','choose_cell_type','periods_plot','response_bins', ...
    'effect_units','weight_mode','min_temporal_r','temporal_filter','temporal_alpha', ...
    'time_perm_n','min_abs_shuffled_diff', ...
    'min_valid_splits','fixed_cohort','max_splits','max_cross_pairs','population_gate','min_population_r','-v7.3');
savefig(fig,fullfile(out_path,'shuffle_shape_population_correlations.fig'));
exportgraphics(fig,fullfile(out_path,'shuffle_shape_population_correlations.png'),'Resolution',200);

%% Local helpers
function idx=distinct_halves(mask)
    ns=size(mask,2); keys=strings(ns,1);
    for s=1:ns
        v=logical(mask(:,s)); p=char('0'+double(v(:)')); q=char('0'+double(~v(:)'));
        k=sort([string(p),string(q)]); keys(s)=k(1);
    end
    [~,idx]=unique(keys,'stable'); idx=idx(:)';
end
function [x,y,wexc,winh,rmean,nvalid,nexc,ninh,effectMean,pPool,pPerm,pEvent]=shuffle_metrics(d,local,splits,rb,early,late, ...
    period,require_sustained,effect_units,minDiff,weight_mode,minR,filterMode,alpha,nTimePerm,coherentShuffles)
    N=numel(local); S=numel(splits);
    x=nan(N,S); y=nan(N,S); wexc=zeros(N,1); winh=zeros(N,1);
    rmean=nan(N,1); nvalid=zeros(N,1); nexc=zeros(N,1); ninh=zeros(N,1);
    effectMean=nan(N,1); pPool=nan(N,1); pPerm=nan(N,1); pEvent=nan(N,1);
    for i=1:N
        j=local(i);
        if isempty(d.first{j})||isempty(d.second{j})||isempty(d.first_rand{j})||isempty(d.second_rand{j}), continue; end
        a=d.first{j}; b=d.second{j}; ra=d.first_rand{j}; rr=d.second_rand{j};
        if min([size(a,1),size(b,1),size(ra,1),size(rr,1)])<max(splits), continue; end
        nb=size(a,2);
        if size(b,2)~=nb || size(ra,3)~=nb || size(rr,3)~=nb, continue; end
        if max([rb(:);early(:);late(:)])>nb, continue; end
        valids=false(S,1); ex=false(S,1); inh=false(S,1); corrs=nan(S,1); eff=nan(S,2);
        X=nan(numel(rb),S); Y=X;
        for k=1:S
            s=splits(k); real1=double(a(s,:)); real2=double(b(s,:));
            sh1=double(reshape(ra(s,:,:),[],nb)); sh2=double(reshape(rr(s,:,:),[],nb));
            if isempty(sh1)||isempty(sh2)||any(~isfinite(real1(rb)))||any(~isfinite(real2(rb))), continue; end
            sd1=1; sd2=1;
            if strcmpi(effect_units,'half_z')
                sd1=std(real1,'omitnan'); sd2=std(real2,'omitnan');
                if ~isfinite(sd1)||sd1<=0||~isfinite(sd2)||sd2<=0, continue; end
            end
            dx=(real1(rb)-mean(sh1(:,rb),1,'omitnan'))/sd1;
            dy=(real2(rb)-mean(sh2(:,rb),1,'omitnan'))/sd2;
            if any(~isfinite(dx))||any(~isfinite(dy)), continue; end
            d1=mean(dx); d2=mean(dy); valids(k)=true;
            x(i,k)=d1; y(i,k)=d2; eff(k,:)=[d1,d2];
            ex(k)=d1>minDiff && d2>minDiff;
            inh(k)=d1<(-minDiff) && d2<(-minDiff);
            if period==4 && require_sustained
                de1=(real1(early)-mean(sh1(:,early),1,'omitnan'))/sd1;
                de2=(real2(early)-mean(sh2(:,early),1,'omitnan'))/sd2;
                dl1=(real1(late)-mean(sh1(:,late),1,'omitnan'))/sd1;
                dl2=(real2(late)-mean(sh2(:,late),1,'omitnan'))/sd2;
                if any(~isfinite([de1 de2 dl1 dl2]))
                    valids(k)=false; ex(k)=false; inh(k)=false;
                    x(i,k)=NaN; y(i,k)=NaN; continue
                end
                ex(k)=all([mean(de1),mean(de2),mean(dl1),mean(dl2)]>minDiff);
                inh(k)=all([mean(de1),mean(de2),mean(dl1),mean(dl2)]<(-minDiff));
            end
            corrs(k)=pearson_neurons(dx(:),dy(:));
            X(:,k)=dx(:); Y(:,k)=dy(:);
        end
        nvalid(i)=sum(valids); nexc(i)=sum(ex&valids); ninh(i)=sum(inh&valids);
        if nvalid(i)==0, continue; end
        effectMean(i)=mean(eff(valids,:),'all','omitnan');
        rmean(i)=mean(corrs(valids),'omitnan');
        good=valids & isfinite(corrs);
        if sum(good)>=2
            xx=X(:,good); yy=Y(:,good);
            % Exploratory pooled Pearson p: split x time observations are NOT independent.
            [rP,pP]=corr(xx(:),yy(:),'Rows','complete');
            if isfinite(rP), pPool(i)=pP; end
            % Use ONE common permutation of time-bin labels across ALL splits.
            % Split reuse/dependence is preserved in the aggregate mean-r statistic.
            % Caveat: temporal autocorrelation makes time-bin exchangeability approximate.
            pPerm(i)=joint_timebin_perm_p(xx,yy,nTimePerm);
        end
        if strcmpi(filterMode,'event_shuffle_p') && sum(good)>=2
            assert(coherentShuffles,'Coherent shuffle provenance required');
            pEvent(i)=event_coherent_p(a,b,ra,rr,splits,rb,good);
        end
        if strcmpi(weight_mode,'sign_agreement')
            wexc(i)=nexc(i)/nvalid(i); winh(i)=ninh(i)/nvalid(i);
        else
            q=zeros(S,1);
            switch lower(filterMode)
                case 'r_threshold'
                    ok=good & corrs>minR;
                case 'pooled_p'
                    ok=good & isfinite(pPool(i)) & pPool(i)<alpha & rmean(i)>0 & corrs>0;
                case 'joint_time_permutation'
                    ok=good & isfinite(pPerm(i)) & pPerm(i)<alpha & rmean(i)>0 & corrs>0;
                case 'event_shuffle_p'
                    ok=good & isfinite(pEvent(i)) & pEvent(i)<alpha & rmean(i)>0 & corrs>0;
            end
            q(ok)=max(0,corrs(ok));
            wexc(i)=sum(q.*double(ex))/nvalid(i);
            winh(i)=sum(q.*double(inh))/nvalid(i);
        end
    end
end
function r=pearson_neurons(x,y)
    x=x(:); y=y(:); ok=isfinite(x)&isfinite(y); x=x(ok); y=y(ok); r=NaN;
    if numel(x)<3, return; end
    x=x-mean(x); y=y-mean(y); den=sqrt(sum(x.^2)*sum(y.^2));
    if den>0, r=sum(x.*y)/den; end
end
function q=bh_fdr(p)
    q=nan(size(p)); ix=find(isfinite(p)); m=numel(ix);
    if m==0, return; end
    [sp,ord]=sort(p(ix)); adj=sp.*m./(1:m)';
    adj=flipud(cummin(flipud(adj))); q(ix(ord))=min(adj,1);
end

function p=joint_timebin_perm_p(X,Y,nperm)
    % Same time-bin permutation in EVERY split: retains cross-split dependence.
    % Does NOT preserve within-PSTH temporal autocorrelation; exploratory only.
    p=NaN; [nb,nSplit]=size(X);
    if nb<3 || nSplit<2, return; end
    X=X-mean(X,1); Y=Y-mean(Y,1);
    nx=sqrt(sum(X.^2,1)); ny=sqrt(sum(Y.^2,1));
    ok=isfinite(nx)&isfinite(ny)&nx>0&ny>0;
    if nnz(ok)<2, return; end
    X=X(:,ok)./nx(ok); Y=Y(:,ok)./ny(ok);
    M=(X*Y')/nnz(ok); obs=trace(M);
    if nb<=7
        P=perms(1:nb); % exact 6! = 720 permutations for Early bins 21:26
    else
        P=zeros(nperm,nb);
        for sh=1:nperm, P(sh,:)=randperm(nb); end
        P=[1:nb;P]; % include observed arrangement
    end
    rows=repmat(1:nb,size(P,1),1);
    ix=sub2ind([nb nb],rows,P);
    null=sum(M(ix),2);
    p=sum(null>=obs-1e-12)/numel(null); % directional: positive temporal association
end

function p=event_coherent_p(a,b,ra,rr,splits,rb,good)
    % Each shuffle k MUST be one coherent event-level realization reused in
    % every split/half. For the null reference use a leave-one-shuffle-out
    % mean, avoiding subtraction of the tested surrogate from itself.
    p=NaN; splits=splits(good); K=size(ra,2); T=numel(rb);
    if K<20 || numel(splits)<2 || size(rr,2)~=K, return; end
    A=double(reshape(ra(splits,:,rb),numel(splits),K,T));
    B=double(reshape(rr(splits,:,rb),numel(splits),K,T));
    % Real reference = mean of ALL available surrogate realizations.
    refA=reshape(mean(A,2,'omitnan'),numel(splits),T);
    refB=reshape(mean(B,2,'omitnan'),numel(splits),T);
    realA=double(a(splits,rb))-refA; realB=double(b(splits,rb))-refB;
    rObs=nan(numel(splits),1);
    for s=1:numel(splits), rObs(s)=pearson_neurons(realA(s,:)',realB(s,:)'); end
    obs=mean(rObs,'omitnan'); if ~isfinite(obs), return; end
    % Leave-one-out reference for each test shuffle. Assumes finite shuffles.
    if any(~isfinite(A(:))) || any(~isfinite(B(:)))
        % Bins with missing surrogate data need per-bin leave-one-out counts.
        cntA=sum(isfinite(A),2); cntB=sum(isfinite(B),2);
        sumA=sum(A,2,'omitnan'); sumB=sum(B,2,'omitnan');
    else
        cntA=K*ones(numel(splits),1,T); cntB=cntA;
        sumA=sum(A,2); sumB=sum(B,2);
    end
    null=nan(K,1);
    for k=1:K
        ak=reshape(A(:,k,:),numel(splits),T); bk=reshape(B(:,k,:),numel(splits),T);
        na=reshape(cntA-isfinite(A(:,k,:)),numel(splits),T);
        nb=reshape(cntB-isfinite(B(:,k,:)),numel(splits),T);
        ra0=(reshape(sumA,numel(splits),T)-ak)./na;
        rb0=(reshape(sumB,numel(splits),T)-bk)./nb;
        da=ak-ra0; db=bk-rb0; rs=nan(numel(splits),1);
        for s=1:numel(splits), rs(s)=pearson_neurons(da(s,:)',db(s,:)'); end
        null(k)=mean(rs,'omitnan');
    end
    null=null(isfinite(null));
    if numel(null)>=20, p=(1+sum(null>=obs))/(numel(null)+1); end
end
