% Author: Matias Mugnaini
%% Early POA-PWIA overlap percentages: correlation-filtered and weighted
% Uses the SAME saved neuron weights as continuous shuffle-shape analysis.
% Each recording is calculated separately; animal values average recordings.
% clearvars
rng(42)
root='\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis';
mode='whole'; partner_index=1;
period='Early'; areas_plot={'VLPAG','LPAG'}; types={'exc','inh'};
population_gate='POA'; % 'POA', 'both', 'none' (animal-level population r)
min_population_r=0;
min_temporal_r=0.1; % already applied in saved shape-correlation weights
if strcmpi(mode,'partner')
    folder=fullfile(root,'Responses_Matrix',sprintf('Continuous_ShuffleShape_Partner%d',partner_index));
else
    % folder=fullfile(root,'Responses_Matrix','Continuous_ShuffleShape_WholeSession');
    folder=fullfile(root,'Responses_Matrix','Continuous_ShuffleShape_WholeSession_r_threshold');
    % folder=fullfile(root,'Responses_Matrix','Continuous_ShuffleShape_WholeSession_r_threshold_2');

end
F=fullfile(folder,'continuous_shuffle_shape_results_r_threshold.mat');
assert(isfile(F),'Run pounce_continuous_split_half_shuffle_shape.m first: %s',F);
S=load(F,'neuron_table','animal_table','weight_mode','min_temporal_r','response_bins');
assert(strcmpi(S.weight_mode,'shape_correlation'),'Saved weights are not shape_correlation weights.');
if isfield(S,'min_temporal_r')
    assert(abs(S.min_temporal_r-min_temporal_r)<1e-10,'Saved min_temporal_r differs from requested 0.1.');
else
    warning('Cannot verify min_temporal_r in saved file. Check upstream settings.');
end
T=S.neuron_table;
T=T(T.period==string(period) & ismember(T.area,string(areas_plot)),:);
assert(~isempty(T),'No neuron weights for requested period/areas.');
% Apply population reliability gate to animals, never to individual neurons.
if ~strcmpi(population_gate,'none')
    A=S.animal_table; keep=false(height(T),1);
    for i=1:height(T)
        ix=A.animal==T.animal(i) & A.area==T.area(i) & A.period==T.period(i);
        if nnz(ix)~=1, continue; end
        a=A.mean_r_POA(ix); b=A.mean_r_PWIA(ix);
        keep(i)=isfinite(a) && a>min_population_r;
        if strcmpi(population_gate,'both')
            keep(i)=keep(i) && isfinite(b) && b>min_population_r;
        end
    end
    T=T(keep,:);
end
assert(~isempty(T),'No neurons survived the animal-level reliability gate.');
% The neuron_table has one row per neuron per response type.
% Use each session's matched neuron cohort (including zero-weight neurons).
[G,animal,bf_i,area,type]=findgroups(T.animal,T.bf_i,T.area,T.type);
session_pct=table;
for g=1:max(G)
    z=T(G==g,:); wa=z.weight_POA; wb=z.weight_PWIA;
    ok=isfinite(wa)&isfinite(wb); wa=wa(ok); wb=wb(ok);
    N=numel(wa); na=nnz(wa>0); nb=nnz(wb>0); nab=nnz(wa>0 & wb>0);
    pct_filtered=NaN; pct_weighted=NaN;

    %%%%% the established Sørensen–Dice coefficient, expressed as a
    %%%%% percentage.  

    if na+nb>0, pct_filtered=200*(nab/(na+nb)); end
    if sum(wa)+sum(wb)>0
        % Product overlap: same joint weight term used in weighted OI numerator.
        pct_weighted=200*sum(wa.*wb)/(sum(wa)+sum(wb));
    end
    row=table(animal(g),bf_i(g),area(g),type(g),N,na,nb,nab, ...
        pct_filtered,pct_weighted, ...
        'VariableNames',{'animal','bf_i','area','type','n_neurons','n_POA','n_PWIA','n_shared', ...
        'pct_filtered','pct_weighted'});
    session_pct=[session_pct;row]; %#ok<AGROW>
end



%% FILTERED OVERLAP PERCENTAGE + CHANCE-NORMALIZED OI
rng(42)
n_shuffles = 10000;
alpha = .05;
S = session_pct;

% Retain recordings where both representations exist
S = S(S.n_POA>0 & S.n_PWIA>0 & S.n_neurons>0,:);

% Observed overlap percentage (Dice coefficient)
S.pct_overlap = 200*S.n_shared./(S.n_POA+S.n_PWIA);

% Expected overlap under independence
S.expected_overlap = S.n_POA.*S.n_PWIA./S.n_neurons;

% Observed overlap index
S.OI = S.n_shared./S.expected_overlap;

% Fixed-marginal shuffle null per recording
null_OI = nan(height(S),n_shuffles);
for s = 1:height(S)
    null_shared = hygernd(S.n_neurons(s),S.n_POA(s),...
        S.n_PWIA(s),1,n_shuffles);
    null_OI(s,:) = null_shared/S.expected_overlap(s);
end

%% ANIMAL-LEVEL OVERLAP AND SIGNIFICANCE
summary_OI = table;
animal_overlap = table;
for ai = 1:numel(areas_plot)
    for ti = 1:numel(types)
        ix = S.area==string(areas_plot{ai}) & ...
             S.type==string(types{ti});
        animals = unique(S.animal(ix));
        n = numel(animals);
        if n==0, continue; end

        pct_animal = nan(n,1);
        OI_animal = nan(n,1);
        null_animal = nan(n,n_shuffles);

        for a = 1:n
            sel = ix & S.animal==animals(a);
            pct_animal(a) = mean(S.pct_overlap(sel));
            OI_animal(a) = mean(S.OI(sel));
            null_animal(a,:) = mean(null_OI(sel,:),1);
        end

        % Equal weighting of animals
        observed = mean(OI_animal);
        null_global = mean(null_animal,1);

        % Upper and lower tails
        p_enrichment = (1+sum(null_global>=observed))/(n_shuffles+1);
        p_depletion = (1+sum(null_global<=observed))/(n_shuffles+1);
        p_two = min(1,2*min(p_enrichment,p_depletion));

        % Complementary animal-level Wilcoxon against chance
        p_wilcoxon = NaN;
        if n>=2
            if all(OI_animal==1)
                p_wilcoxon = 1;
            else
                p_wilcoxon = signrank(OI_animal,1,'Method','exact');
            end
        end

        row = table(string(areas_plot{ai}),string(types{ti}),n,...
            mean(pct_animal),std(pct_animal),...
            observed,std(OI_animal),mean(null_global),...
            p_enrichment,p_depletion,p_two,p_wilcoxon,...
            'VariableNames',{'Area','Type','N_animals',...
            'Overlap_pct','Overlap_SD','Mean_OI','OI_SD','Null_OI',...
            'P_enrichment','P_depletion','P_two','P_Wilcoxon'});

        summary_OI = [summary_OI;row];

        row = table(animals,repmat(string(areas_plot{ai}),n,1),...
            repmat(string(types{ti}),n,1),pct_animal,OI_animal,...
            'VariableNames',{'Animal','Area','Type','Overlap_pct','OI'});
        animal_overlap = [animal_overlap;row];
    end
end

% Holm correction across the four area x modulation groups
[p_sorted,idx] = sort(summary_OI.P_two);
m = numel(areas_plot)*numel(types);
summary_OI.P_Holm = nan(height(summary_OI),1);
summary_OI.P_Holm(idx) = min(cummax(p_sorted.*...
    (m:-1:m-numel(p_sorted)+1)'),1);

summary_OI.Significant = summary_OI.P_Holm<alpha;
disp(summary_OI)


% Animal is the independent biological unit; multiple recordings averaged.
animal_pct=groupsummary(session_pct,{'animal','area','type'},'mean', ...
    {'pct_filtered','pct_weighted'});
% Summary: unweighted mean across animals, and SEM.
summary=table;
for ai=1:numel(areas_plot)
    for ti=1:2
        z=animal_pct(animal_pct.area==string(areas_plot{ai}) & animal_pct.type==string(types{ti}),:);
        x=z.mean_pct_filtered; y=z.mean_pct_weighted;
        x=x(isfinite(x)); y=y(isfinite(y));
        mx=mean(x,'omitnan'); my=mean(y,'omitnan');
        sx=NaN; sy=NaN;
        if numel(x)>1, sx=std(x)/sqrt(numel(x)); end
        if numel(y)>1, sy=std(y)/sqrt(numel(y)); end
        summary=[summary;table(string(areas_plot{ai}),string(types{ti}),numel(x),numel(y), ...
            mx,sx,my,sy,'VariableNames',{'area','type','n_animals_filtered','n_animals_weighted', ...
            'mean_filtered','sem_filtered','mean_weighted','sem_weighted'})]; %#ok<AGROW>
    end
end
disp(summary)
%% Main-figure-style: mean animal percentage by area and response type
C=[.8 .5 .2;.2 .5 .8];
fig=figure('Color','w','Position',[140 120 1050 470]);
tiledlayout(1,1,'TileSpacing','compact','Padding','compact');
for m=1
    nexttile; hold on
    m==1, f='mean_filtered'; e='sem_filtered'; title_text='Correlation-filtered overlap';
  
    Y=nan(numel(areas_plot),2); E=Y;
    for ai=1:numel(areas_plot)
        for ti=1:2
            ix=summary.area==string(areas_plot{ai}) & summary.type==string(types{ti});
            if any(ix), Y(ai,ti)=summary.(f)(ix); E(ai,ti)=summary.(e)(ix); end
        end
    end
    b=bar(Y,'grouped');
    for ti=1:2
        b(ti).FaceColor=C(ti,:);
        xx=b(ti).XEndPoints;
        errorbar(xx,Y(:,ti),E(:,ti),'k.','LineWidth',1,'CapSize',7);
    end
    xticks(1:numel(areas_plot)); xticklabels(areas_plot);
    ylabel('Shared POA-PWIA neurons (%)'); ylim([0 60]);
    title(title_text); box off
    if m==1, legend({'Exc','Inh'},'Location','northeast'); end
end
sgtitle(sprintf('%s | %s | animal means | gate: %s',period,'shape correlation',population_gate));
