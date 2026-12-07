%% ESTIMATE CROSS-CHANNEL DELTA MUTUAL INFORMATION
% Run this script directly.
%
% It loops through the TWO ANIMALS session folders, calls
% GENERATE_cross_channel_delta_mi once per session, and saves one MAT file
% per session. Edit only the SETTINGS section when needed.

clear generation_log generator_options

%% SETTINGS

data_root = ['\\experimentfs.home.bccn-berlin.de\experiment' ...
    '\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis' ...
    '\play bout analysis behavior and physiology\Data'];

two_animals_folder = fullfile(data_root, 'TWO ANIMALS');
saving_folder = fullfile(data_root, 'Analysis results', ...
    'cross-channel delta MI', 'sessions');

% Empty means all sessions. To select sessions, use exact folder names:
% sessions_to_estimate = {'C1 C2 0620'; 'C1 PD1 0623'};
sessions_to_estimate = {};

% Figure 6 used 10,000 trial-order shuffles.
n_iterations = 10000;
random_seed = 1;

% Keep the all-channel delta-power PSTHs in each session MAT file.
save_power_psth = true;

% Skip session files that already exist.
skip_existing = true;

%% PATHS NEEDED BY THIS ANALYSIS ONLY

this_script = mfilename('fullpath');
analysis_folder = fileparts(this_script);
repo_root = fileparts(fileparts(analysis_folder));
custom_functions_folder = fullfile(repo_root, 'Custom functions');
addpath(analysis_folder);
if exist(custom_functions_folder, 'dir') == 7
    addpath(custom_functions_folder);
end

%% FIND SESSIONS

if exist(two_animals_folder, 'dir') ~= 7
    error('CrossChannelMI:TwoAnimalsFolder', ...
        'TWO ANIMALS folder not found: %s', two_animals_folder);
end
if exist(saving_folder, 'dir') ~= 7
    mkdir(saving_folder);
end

session_list = dir(two_animals_folder);
session_list = session_list([session_list.isdir] & ...
    ~ismember({session_list.name}, {'.', '..'}));
if ~isempty(sessions_to_estimate)
    session_list = session_list(ismember( ...
        {session_list.name}, sessions_to_estimate));
end
if isempty(session_list)
    error('CrossChannelMI:NoSessions', ...
        'No selected session folders were found in %s.', ...
        two_animals_folder);
end

%% ESTIMATE EACH SESSION

generator_options.n_iterations = n_iterations;
generator_options.random_seed = random_seed;
generator_options.save_power_psth = save_power_psth;

n_sessions = numel(session_list);
generation_log = table('Size', [n_sessions 5], ...
    'VariableTypes', {'string', 'string', 'string', 'double', 'double'}, ...
    'VariableNames', {'Session', 'OutputFile', 'Status', 'NPairs', 'NBouts'});

for session_n = 1:n_sessions
    session_name = session_list(session_n).name;
    session_directory = fullfile(two_animals_folder, session_name);
    output_file = fullfile(saving_folder, ...
        ['cross_channel_delta_mi_', session_name, '.mat']);

    generation_log.Session(session_n) = string(session_name);
    generation_log.OutputFile(session_n) = string(output_file);
    generation_log.NPairs(session_n) = NaN;
    generation_log.NBouts(session_n) = NaN;

    if skip_existing && exist(output_file, 'file') == 2
        generation_log.Status(session_n) = "skipped-existing";
        fprintf('[%d/%d] Existing result skipped: %s\n', ...
            session_n, n_sessions, session_name);
        continue
    end

    fprintf('[%d/%d] Estimating %s\n', ...
        session_n, n_sessions, session_name);
    session_result = GENERATE_cross_channel_delta_mi( ...
        session_directory, output_file, generator_options);

    generation_log.Status(session_n) = "generated";
    generation_log.NPairs(session_n) = ...
        height(session_result.pair_table);
    generation_log.NBouts(session_n) = ...
        size(session_result.play_bouts_table, 1);
    clear session_result

    writetable(generation_log(1:session_n, :), ...
        fullfile(saving_folder, 'generation_log.csv'));
end

writetable(generation_log, ...
    fullfile(saving_folder, 'generation_log.csv'));
save(fullfile(saving_folder, 'generation_log.mat'), 'generation_log');

disp(generation_log)
fprintf('Finished. Session results are in:\n%s\n', saving_folder);
