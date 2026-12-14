%% Animals, sessions, and delta lock class by region
% Loads the delta phase-coupling files used by Figure 3a-e.m and prints
% the region census. Classes follow section 13 of that script.

this_file = mfilename('fullpath');
if isempty(this_file)
    repo_root = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
        'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
        'play bout analysis behavior and physiology'];
else
    repo_root = fileparts(fileparts(this_file));
end
run(fullfile(repo_root, 'add_repo_paths.m'));

data_root = ['\\experimentfs.home.bccn-berlin.de\experiment\' ...
    'PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis\' ...
    'play bout analysis behavior and physiology\Data'];
saving_folder = fullfile(data_root, 'Analysis results', 'phase locking data');
load(fullfile(saving_folder, ...
    'delta_phase_couplig_structure_updated_with_non_playbouts.mat'), ...
    'phase_struct');
load(fullfile(saving_folder, ...
    'delta_phase_couplig_animal_names_updated_with_non_playbouts.mat'), ...
    'animal_names');

phase_names = {'PreferedAngle', 'MVL', 'MVLPval', 'PPC', 'PPCPval', ...
    'MeanRate', 'Id'};
all_neurons = [];
for ns = 1:numel(phase_struct)
    this_session = phase_struct(ns).cluster_info;
    values = phase_struct(ns).entire_recording_phase_stats(1, :, :);
    values = reshape(values, size(values, 2), size(values, 3));
    if size(values, 1) ~= size(this_session, 1)
        error('Print_region_lock_census:size', ...
            'Session %d has %d clusters and %d phase rows.', ...
            ns, size(this_session, 1), size(values, 1));
    end
    stats = array2table(values);
    stats.Properties.VariableNames = phase_names;
    this_session.EntireSession = stats;
    this_session.session = repmat({recording_name(animal_names, ns)}, ...
        size(this_session, 1), 1);
    if isempty(all_neurons)
        all_neurons = this_session;
    else
        all_neurons = [all_neurons; this_session]; %#ok<AGROW>
    end
end

summary = region_lock_census(all_neurons);
disp(summary)

fprintf('\n%-12s %8s %8s %8s %8s %8s %10s %13s\n', ...
    'Region', 'Animals', 'Sessions', 'Unit', 'Trough', 'Peak', ...
    'Unlocked', 'Unclassified');
for row_n = 1:height(summary)
    fprintf('%-12s %8d %8d %8d %8d %8d %10d %13d\n', ...
        summary.Region{row_n}, summary.Animals(row_n), ...
        summary.Sessions(row_n), summary.Unit(row_n), ...
        summary.Trough(row_n), summary.Peak(row_n), ...
        summary.Unlocked(row_n), summary.Unclassified(row_n));
end

function name = recording_name(animal_names, ns)
if iscell(animal_names)
    name = animal_names{ns, 1};
elseif isstring(animal_names)
    name = animal_names(ns, 1);
else
    name = animal_names(ns, :);
end
if iscell(name)
    name = name{1};
end
name = strtrim(char(string(name)));
end
