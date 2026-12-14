% Author: Matias Mugnaini
%% ANALYZE SAVED 16-BEHAVIOR PSTHs (PARALLEL, CHECKPOINTED)
% No raw LFP loading or PSTH regeneration. Based on Miguel's Analyze script.
% GitHub source SHA 288a44392e04d9f05ec8849d760a0c004b54f2d3.
saving_folder = fullfile(getenv('USERPROFILE'),'Documents','Delta_PSTH_16_behaviors');
analysis_window = [0 5]; % warped bout only; use [-5 10] for full time course
use_parallel = true;    % Parallel Computing Toolbox if available
max_workers = 4;        % reduce if memory is limited
resume_checkpoints = true;
psth_file = fullfile(saving_folder,'psth_structure_delta_all_behaviors_self_other_partner.mat');
names_file = fullfile(saving_folder,'animal_names_delta_all_behaviors_self_other_partner.mat');
result_file = fullfile(saving_folder,'results_full_lfp_per_behavior_time_warpped_16.mat');
assert(isfile(psth_file) && isfile(names_file),'Local PSTH or animal-names MAT file missing; check saving_folder');
load(psth_file,'psth_structure');
load(names_file,'animal_names');
assert(~isempty(psth_structure) && size(animal_names,1)==numel(psth_structure),'PSTH/animal_names mismatch');
assert(isfield(psth_structure,'all_behaviors'), 'PSTH metadata missing. Do not assign new labels to a pooled PSTH structure.');
canonical = @(x) replace(lower(strip(string(x))),'scratching','scratch');
play_codes = ["Pounce_A","Pounce_B","CC","Boxing","Evasion","Pin","Escape","CB","CD"];
nonplay_codes = ["Grooming","Rearing","Sniffing","Scratch","Pounce_Ai","Pounce_Bi","Bite"];
all_behaviors = cellstr([play_codes nonplay_codes]);
all_behaviors_2x = cellstr([string(all_behaviors)+" self",string(all_behaviors)+" other"]);
group1 = 1:9; group2 = 10:16; beh_groups = {group1,group2};
map = zeros(numel(psth_structure),16);
for j = 1:numel(psth_structure)
    S = psth_structure(j);
    labels = canonical(S.all_behaviors);
    assert(numel(labels)==16 && numel(unique(labels))==16 && ...
        size(S.all_behavior_psth_self,2)==16 && size(S.all_behavior_psth_other,2)==16,...
        'Recording %d contains pooled or incomplete PSTH columns. Need genuine 16-behavior PSTHs.',j);
    [ok,idx] = ismember(canonical(all_behaviors),labels);
    assert(all(ok),'Recording %d: behavior labels do not match the 16 requested codes',j);
    map(j,:) = idx;
end
fprintf('Verified %d recording/probe entries, 16 distinct behaviors per entry, %d role labels.\n',numel(psth_structure),numel(all_behaviors_2x));
disp(all_behaviors_2x(:))

%% BUILD TIME-WARPED MATRICES WITH ORIGINAL BASELINE NORMALIZATION
animal_label = {'B1D1','B1S3','B2S2','B3D2','B4S2','B4D4'};
bin_size = psth_structure(1).wind_length-psth_structure(1).wind_overlap;
wrap_range = psth_structure(1).range_time_wrap;
n_pre = round(abs(wrap_range(1))/bin_size);
n_post = round(abs(wrap_range(2))/bin_size);
n_warp = psth_structure(1).n_bins_time_wrap;
% Original Miguel time-warp convention (behavior duration mapped to 0-5 s).
time_wrap_time = [(1:n_pre)*bin_size+wrap_range(1),linspace(bin_size,5,n_warp),5+(1:n_post)*bin_size];
baseline_idx = time_wrap_time>=-5 & time_wrap_time<=0;
analysis_idx = time_wrap_time>=analysis_window(1) & time_wrap_time<=analysis_window(2);
time_analysis_time_wrapped = time_wrap_time(analysis_idx);
assert(any(analysis_idx) && nnz(baseline_idx)>1,'Invalid analysis/baseline window');
Y = cell(1,32); sessions = cell(1,32);
for i = 1:32, Y{i} = zeros(0,nnz(analysis_idx)); sessions{i} = zeros(0,1); end
included = false(numel(psth_structure),1);
for j = 1:numel(psth_structure)
    % Original grouping and original electrode selection (first probe only).
    animal_num = find(cellfun(@(x)contains(animal_names{j,1},x),animal_label));
    if isempty(animal_num) || animal_names{j,2}~=1, continue; end
    assert(isscalar(animal_num),'Ambiguous animal batch for %s',animal_names{j,1});
    S = psth_structure(j);
    assert(abs(S.wind_length-S.wind_overlap-bin_size)<1e-10 && ...
        isequal(S.range_time_wrap,wrap_range) && S.n_bins_time_wrap==n_warp,'Time grid mismatch at recording %d',j);
    included(j) = true;
    role_cells = {S.all_behavior_psth_self,S.all_behavior_psth_other};
    for role = 1:2
        C = role_cells{role};
        for b = 1:16
            X = C{3,map(j,b)};
            if isempty(X), continue; end
            assert(size(X,2)==numel(time_wrap_time),'Time-warped PSTH width mismatch at recording %d, behavior %d',j,b);
            mu = mean(X(:,baseline_idx),2); sd = std(X(:,baseline_idx),0,2);
            valid = isfinite(mu) & isfinite(sd) & sd>0;
            X = (X(valid,analysis_idx)-mu(valid))./sd(valid);
            id = b+16*(role-1);
            Y{id} = [Y{id};X];
            sessions{id} = [sessions{id};repmat(animal_num,size(X,1),1)];
        end
    end
end
assert(any(included),'No first-probe recordings match original animal labels');
n_events = cellfun(@(x)size(x,1),Y);
n_groups = cellfun(@(x)numel(unique(x)),sessions);
disp(table(string(all_behaviors_2x(:)),n_events(:),n_groups(:),...
    'VariableNames',{'Behavior_role','N_events','N_animal_groups'}));

%% FIT ORIGINAL LME FOR EACH BEHAVIOR AND ROLE (NO GLOBAL FITS)
% Every completed behavior/role is saved separately, allowing safe resumption.
nTime = numel(time_analysis_time_wrapped);
checkpoint_folder = fullfile(saving_folder,'lme16_checkpoints');
if ~isfolder(checkpoint_folder), mkdir(checkpoint_folder); end
pinfo = dir(psth_file); ninfo = dir(names_file);
signature = struct('version',1,'psth_bytes',pinfo.bytes,'psth_date',pinfo.datenum,...
    'names_bytes',ninfo.bytes,'names_date',ninfo.datenum,'time',time_analysis_time_wrapped,...
    'labels',{all_behaviors_2x},'animal_label',{animal_label},'n_events',n_events,'n_groups',n_groups);
n_workers = 0;
if use_parallel && license('test','Distrib_Computing_Toolbox')
    try
        pool = gcp('nocreate');
        if isempty(pool), pool = parpool('Processes',max_workers); end
        n_workers = min(max_workers,pool.NumWorkers);
    catch ME
        warning('Parallel pool unavailable; using serial computation: %s',ME.message);
    end
end
fprintf('Fitting %d time bins x 32 behavior-role combinations; workers: %d (0 = serial).\n',nTime,n_workers);
results_time_wrapped = repmat(struct('beta',[],'beta_std',[],'p_beh',[],...
    'p_global',[],'behaviors',[],'n_fit',[],'n_fit_groups',[],...
    'fit_errors',[],'global_errors',[]),1,2);
for g = 1:2
    ids = [beh_groups{g},beh_groups{g}+16];
    beta = nan(numel(ids),nTime); beta_std = beta; p_beh = beta;
    n_fit = zeros(numel(ids),nTime); n_fit_groups = n_fit;
    fit_errors = zeros(numel(ids),1);
    for i = 1:numel(ids)
        id = ids(i); label = all_behaviors_2x{id};
        checkpoint_file = fullfile(checkpoint_folder,sprintf('role_%02d.mat',id));
        row = [];
        if resume_checkpoints && isfile(checkpoint_file)
            try
                C = load(checkpoint_file,'signature_saved','row');
                if isequaln(C.signature_saved,signature) && strcmp(C.row.label,label) && ...
                        numel(C.row.beta)==nTime
                    row = C.row;
                    fprintf('Reusing %s\n',label);
                end
            catch ME
                warning('Could not reuse %s: %s',label,ME.message);
            end
        end
        if isempty(row)
            fprintf('Fitting %s (%d/%d in group %d)\n',label,i,numel(ids),g);
            X = Y{id}; sess = sessions{id};
            bb = nan(1,nTime); tt = bb; pp = bb;
            nn = zeros(1,nTime); gg = nn; ee = false(1,nTime); msgs = cell(1,nTime);
            if n_workers>0
                parfor (t = 1:nTime,n_workers)
                    [bb(t),tt(t),pp(t),nn(t),gg(t),ee(t),msgs{t}] = fit_one_lme(X(:,t),sess);
                end
            else
                for t = 1:nTime
                    [bb(t),tt(t),pp(t),nn(t),gg(t),ee(t),msgs{t}] = fit_one_lme(X(:,t),sess);
                end
            end
            row = struct('label',label,'beta',bb,'beta_std',tt,'p_beh',pp,...
                'n_fit',nn,'n_fit_groups',gg,'fit_errors',nnz(ee));
            if any(ee), warning('%s: %d failed fits; first error: %s',label,nnz(ee),msgs{find(ee,1)}); end
            signature_saved = signature;
            tmp = [tempname(checkpoint_folder) '.mat'];
            save(tmp,'row','signature_saved');
            [ok,msg] = movefile(tmp,checkpoint_file,'f'); assert(ok,'%s',msg);
            fprintf('Saved %s | %d/%d finite estimates\n',label,nnz(isfinite(tt)),nTime);
        end
        beta(i,:) = row.beta; beta_std(i,:) = row.beta_std; p_beh(i,:) = row.p_beh;
        n_fit(i,:) = row.n_fit; n_fit_groups(i,:) = row.n_fit_groups;
        fit_errors(i) = row.fit_errors;
    end
    results_time_wrapped(g) = struct('beta',beta,'beta_std',beta_std,'p_beh',p_beh,...
        'p_global',nan(1,nTime),'behaviors',ids,'n_fit',n_fit,'n_fit_groups',n_fit_groups,...
        'fit_errors',fit_errors,'global_errors',0);
end
fprintf('Completed all 32 behavior-role combinations.\n');
assert(any(isfinite([results_time_wrapped(1).beta_std(:);results_time_wrapped(2).beta_std(:)])),...
    'No LME estimates could be obtained. Inspect event counts and fit warnings.');
save(result_file,'results_time_wrapped','all_behaviors','all_behaviors_2x','group1','group2',...
    'time_analysis_time_wrapped','analysis_window','n_events','n_groups','animal_label','included','-v7.3');
fprintf('Saved new 16-behavior LME results: %s\n',result_file);

%% LOAD CORRECT 16-BEHAVIOR LME RESULTS AND PLOT (INDEPENDENT SECTION)
saving_folder = fullfile(getenv('USERPROFILE'),'Documents','Delta_PSTH_16_behaviors');
result_file = fullfile(saving_folder,'results_full_lfp_per_behavior_time_warpped_16.mat');
load(result_file,'results_time_wrapped','all_behaviors_2x','time_analysis_time_wrapped');
fprintf('Loaded %d behavior-role labels from %s\n',numel(all_behaviors_2x),result_file);
alpha_level = 0.01;
min_fraction_significant = 0;
time_sel = time_analysis_time_wrapped(:)'>=0 & time_analysis_time_wrapped(:)'<=5;
assert(any(time_sel),'No selected time bins');
play_codes = ["CC","Pounce_A","Pounce_B","Evasion","Escape","CD","CB","Pin","Boxing"];
nonplay_codes = ["Pounce_Ai","Pounce_Bi","Rearing","Sniffing","Grooming","Scratch","Bite"];
play_names = {'Chase','P. Neck','P. Rear','Evasion','Escape (Run away)','Approach','Dart','Pin','Boxing'};
nonplay_names = {'P. Neck Imm','P. Rear Imm','Rearing','Sniffing','Grooming','Scratch','Bite'};
codes = [play_codes nonplay_codes]; behavior_names = [play_names nonplay_names];
assert(numel(all_behaviors_2x)==32,'Loaded LME file has %d labels, expected 32. Recalculate from 16-behavior PSTHs.',numel(all_behaviors_2x));
B = {results_time_wrapped(1).beta_std,results_time_wrapped(2).beta_std};
P = {results_time_wrapped(1).p_beh,results_time_wrapped(2).p_beh};
expected_n = [18 14]; row_labels = cell(1,2);
for g = 1:2
    ids = results_time_wrapped(g).behaviors;
    assert(numel(ids)==expected_n(g) && numel(unique(ids))==numel(ids) && all(ismember(ids,1:32)),...
        'Unexpected behavior-row IDs in group %d',g);
    assert(size(B{g},1)==numel(ids) && isequal(size(B{g}),size(P{g})) && size(B{g},2)==numel(time_sel),'Beta/p/time dimension mismatch');
    row_labels{g} = lower(strip(string(all_behaviors_2x(ids))));
    row_labels{g} = replace(row_labels{g},'scratching','scratch');
end
play_dark = [.55 0 .45]; play_light = [1 .7 .9];
nonplay_dark = [0 0 0]; nonplay_light = [.75 .75 .75];
values_all = nan(16,2); fractions_all = nan(16,2); n_valid_all = zeros(16,2); sig_all = false(16,2);
role_names = ["self","other"];
figure('Color','w','Position',[100 100 1400 500]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for role = 1:2
    nexttile; hold on
    [ok1,i1] = ismember(lower(play_codes+" "+role_names(role)),row_labels{1});
    [ok2,i2] = ismember(lower(nonplay_codes+" "+role_names(role)),row_labels{2});
    assert(all(ok1) && all(ok2),'Could not match all 16 behavior labels for %s',role_names(role));
    values = [mean(B{1}(i1,time_sel),2,'omitnan');mean(B{2}(i2,time_sel),2,'omitnan')];
    p = [P{1}(i1,time_sel);P{2}(i2,time_sel)];
    frac = mean(p<alpha_level,2); % original criterion/denominator
    n_valid = sum(isfinite(p),2);
    frac(n_valid==0) = NaN;
    sig = frac>min_fraction_significant;
    values_all(:,role) = values; fractions_all(:,role) = frac; n_valid_all(:,role) = n_valid; sig_all(:,role) = sig;
    colors = [repmat(play_light,9,1);repmat(nonplay_light,7,1)];
    colors(find(sig(1:9)),:) = repmat(play_dark,nnz(sig(1:9)),1);
    colors(9+find(sig(10:16)),:) = repmat(nonplay_dark,nnz(sig(10:16)),1);
    h = bar(1:16,values,'FaceColor','flat','EdgeColor','none'); h.CData = colors;
    xline(9.5,'k:'); yline(0,'k-'); xlim([0 17]); ylim([-4 4]);
    xticks(1:16); xticklabels(behavior_names); xtickangle(90);
    if role==1, title('Self'); else, title('Other'); end
    ylabel('Mean LME estimate / SE'); box off
    missing = find(~isfinite(values));
    if ~isempty(missing), fprintf('No estimable %s LME: %s\n',role_names(role),strjoin(codes(missing),', ')); end
end
sgtitle('Behavior-duration-averaged delta-power modulation (warped 0–5 s)');
delta_behavior_summary = table(codes(:),string(behavior_names(:)),values_all(:,1),values_all(:,2),...
    fractions_all(:,1),fractions_all(:,2),n_valid_all(:,1),n_valid_all(:,2),sig_all(:,1),sig_all(:,2),...
    'VariableNames',{'Code','Behavior','Self_beta_over_SE','Other_beta_over_SE','Self_fraction_sig','Other_fraction_sig',...
    'Self_valid_p_bins','Other_valid_p_bins','Self_sig','Other_sig'});
disp(delta_behavior_summary)

%% LOCAL LME FUNCTION
function [b,t,p,n,ng,failed,msg] = fit_one_lme(y,sess)
    b = NaN; t = NaN; p = NaN; failed = false; msg = '';
    valid = isfinite(y); n = nnz(valid); ng = numel(unique(sess(valid)));
    if ng<2 || n<3 || n<=ng, return; end
    tbl = table(y(valid),categorical(sess(valid)),'VariableNames',{'y','session'});
    try
        lme = fitlme(tbl,'y ~ 1 + (1|session)');
        b = lme.Coefficients.Estimate; p = lme.Coefficients.pValue;
        se = lme.Coefficients.SE;
        if isfinite(se) && se>0, t = b/se; end
    catch ME
        failed = true; msg = ME.message;
    end
end
