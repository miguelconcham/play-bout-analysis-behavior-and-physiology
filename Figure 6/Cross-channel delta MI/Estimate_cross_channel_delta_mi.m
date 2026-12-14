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

% Build chann_map_<animal>.mat from the session's settings*.xml before
% estimation. Two-probe XML files use positions [1 2]. Three-probe XML
% files use positions [2 3], matching these recordings. Use the table below
% only to override a session:
% probe_indices_by_session = {'animal1 animal2 date', [2 3]};
probe_indices_by_session = {};
%
% Optional global override using physical port numbers:
% probe_ports = [3 1];
extract_channel_maps_from_settings = true;
probe_ports = [];
overwrite_channel_maps = false;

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

    %% Extract channel maps before estimating this session
    session_tokens = regexp(strtrim(session_name), '\s+', 'split');
    if numel(session_tokens) < 2
        error('CrossChannelMI:SessionName', ...
            'Session folder must begin with two animal names: %s', ...
            session_name);
    end
    session_animals = session_tokens(1:2);
    if extract_channel_maps_from_settings
        if ~isempty(probe_ports)
            if ~isnumeric(probe_ports) || numel(probe_ports) ~= 2 || ...
                    any(~isfinite(probe_ports)) || ...
                    any(probe_ports ~= round(probe_ports)) || ...
                    numel(unique(probe_ports)) ~= 2
                error('CrossChannelMI:ProbePorts', ...
                    ['probe_ports must be empty for automatic XML order, ' ...
                     'or contain two distinct integer port numbers.']);
            end
        end
        map_files = { ...
            fullfile(session_directory, ...
                ['chann_map_', session_animals{1}, '.mat']); ...
            fullfile(session_directory, ...
                ['chann_map_', session_animals{2}, '.mat'])};
        maps_needed = overwrite_channel_maps | ...
            ~cellfun(@(file) exist(file, 'file') == 2, map_files);
        if any(maps_needed)
            settings_files = dir(fullfile( ...
                session_directory, 'settings*.xml'));
            if numel(settings_files) ~= 1
                error('CrossChannelMI:SettingsXML', ...
                    ['Expected one settings*.xml in %s to create channel ' ...
                     'maps, but found %d.'], ...
                    session_directory, numel(settings_files));
            end
            settings_file = fullfile( ...
                settings_files(1).folder, settings_files(1).name);
            if isempty(probe_ports)
                xml_text = fileread(settings_file);
                probe_headers = regexp(xml_text, ...
                    '<NP_PROBE(?=[\s>])[^>]*>', 'match');
                port_tokens = regexp(probe_headers, ...
                    '\sport\s*=\s*"(\d+)"', 'tokens', 'once');
                if isempty(port_tokens) || any(cellfun(@isempty, port_tokens))
                    error('CrossChannelMI:ProbePorts', ...
                        'No valid NP_PROBE port attributes were found in %s.', ...
                        settings_file);
                end
                available_probe_ports = cellfun( ...
                    @(token) str2double(token{1}), port_tokens);
                if any(~isfinite(available_probe_ports)) || ...
                        numel(unique(available_probe_ports)) ~= ...
                        numel(available_probe_ports)
                    error('CrossChannelMI:ProbePorts', ...
                        'The NP_PROBE ports in %s are invalid or duplicated.', ...
                        settings_file);
                end
                session_probe_indices = [];
                if ~isempty(probe_indices_by_session)
                    if size(probe_indices_by_session, 2) ~= 2
                        error('CrossChannelMI:ProbeIndices', ...
                            ['probe_indices_by_session must have session ' ...
                             'names in column 1 and two indices in column 2.']);
                    end
                    session_match = strcmp( ...
                        probe_indices_by_session(:, 1), session_name);
                    if sum(session_match) > 1
                        error('CrossChannelMI:ProbeIndices', ...
                            'Session %s is listed more than once.', session_name);
                    elseif any(session_match)
                        session_probe_indices = ...
                            probe_indices_by_session{session_match, 2};
                    end
                end
                if isempty(session_probe_indices)
                    if numel(available_probe_ports) == 2
                        session_probe_indices = [1 2];
                    elseif numel(available_probe_ports) == 3
                        session_probe_indices = [2 3];
                    else
                        error('CrossChannelMI:ProbeIndices', ...
                            ['%s contains %d probes. Add this session to ' ...
                             'probe_indices_by_session, for example ' ...
                             '{''%s'', [2 3]}.'], ...
                            settings_file, numel(available_probe_ports), ...
                            session_name);
                    end
                end
                session_probe_indices = double(session_probe_indices(:)');
                if numel(session_probe_indices) ~= 2 || ...
                        any(~isfinite(session_probe_indices)) || ...
                        any(session_probe_indices ~= ...
                        round(session_probe_indices)) || ...
                        any(session_probe_indices < 1) || ...
                        any(session_probe_indices > ...
                        numel(available_probe_ports)) || ...
                        numel(unique(session_probe_indices)) ~= 2
                    error('CrossChannelMI:ProbeIndices', ...
                        ['Probe indices for %s must be two distinct positions ' ...
                         'between 1 and %d.'], ...
                        session_name, numel(available_probe_ports));
                end
                session_probe_ports = ...
                    available_probe_ports(session_probe_indices);
            else
                session_probe_ports = probe_ports;
            end
            for animal_n = 1:2
                if ~maps_needed(animal_n)
                    continue
                end
                [chanMap, chanMap0ind, connected, name, shankInd, ...
                    xcoords, ycoords] = ExtractNPXChannelMap( ...
                    settings_file, session_animals{animal_n}, ...
                    session_probe_ports(animal_n));
                save(map_files{animal_n}, 'chanMap', 'chanMap0ind', ...
                    'connected', 'name', 'shankInd', 'xcoords', 'ycoords');
                fprintf('Created channel map: %s (port %d)\n', ...
                    map_files{animal_n}, session_probe_ports(animal_n));
            end
        end
    end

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
