%% RUN cross-channel delta-power mutual-information estimation
% Edit only the SETTINGS section, then press Run in MATLAB.
%
% This script processes the selected TWO ANIMALS session folders and saves
% one cross_channel_delta_mi_*.mat result per session. The underlying
% Estimate_cross_channel_delta_mi function is called automatically.

clear options

this_script = mfilename('fullpath');
analysis_folder = fileparts(this_script);
repo_root = fileparts(fileparts(analysis_folder));
run(fullfile(repo_root, 'add_repo_paths.m'));

%% SETTINGS

data_root = ['\\experimentfs.home.bccn-berlin.de\experiment' ...
    '\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis' ...
    '\play bout analysis behavior and physiology\Data'];

two_animals_folder = fullfile(data_root, 'TWO ANIMALS');
output_folder = fullfile(data_root, 'Analysis results', ...
    'cross-channel delta MI', 'sessions');

% Leave empty to process every session folder. To run selected sessions:
% session_names = ["animal1 animal2 session1"; "animal3 animal4 session2"];
session_names = strings(0, 1);

% The published Figure 6 analysis used 10,000 shuffles. Use a smaller
% number such as 100 only for a quick pipeline check.
n_iterations = 10000;
random_seed = 1;

% Existing session MAT files are skipped, allowing an interrupted run to
% continue without recomputing completed sessions.
skip_existing = true;
continue_on_error = true;
save_power_psth = true;

%% RUN

options.skip_existing = skip_existing;
options.continue_on_error = continue_on_error;
options.session_names = session_names;
options.estimator_options.n_iterations = n_iterations;
options.estimator_options.random_seed = random_seed;
options.estimator_options.save_power_psth = save_power_psth;

generation_log = GENERATE_cross_channel_delta_mi( ...
    two_animals_folder, output_folder, options);

disp(generation_log)
fprintf('Finished. Session results are in:\n%s\n', output_folder);
