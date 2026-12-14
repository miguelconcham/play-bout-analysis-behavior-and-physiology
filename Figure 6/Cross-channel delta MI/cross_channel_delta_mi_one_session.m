function result = cross_channel_delta_mi_one_session( ...
        session_directory, output_file, options)
%CROSS_CHANNEL_DELTA_MI_ONE_SESSION Delta-power MI for one session.
%
% Internal worker called by GENERATE_cross_channel_delta_mi.
%
% For a two-animal Figure 6 session, this function:
%   1. estimates 1-4 Hz spectrogram magnitude for every LFP channel;
%   2. extracts and baseline-z-scores every play-bout onset;
%   3. calculates MI for mid-LPAG(A) x every channel(B), and every
%      channel(A) x mid-LPAG(B); and
%   4. attaches signed channel distance from the varied animal's own
%      mid-LPAG reference (positive/higher y is dorsal).
%
% The mid-LPAG LFP rows are read from channel selection.txt, exactly as in
% GENERATE_STRUCUTRE_animal_synch. Channel geometry is used only for
% distance. One reference-reference row is retained, not duplicated.
%
% Inputs
%   session_directory - TWO ANIMALS session folder.
%   output_file        - destination MAT file. Empty means do not save.
%   options fields:
%     n_iterations       shuffle count (default 10000, matching Fig. 6)
%     random_seed        reproducible shuffle seed (default 1)
%     n_bins_global      MI histogram bins (default 50)
%     time_range         onset PSTH range, seconds (default [-5 10])
%     global_time_range  MI range, seconds (default [-2 4])
%     save_power_psth    retain all-channel raw/z-scored PSTHs (true)
%     channel_geometry   1x2 cell containing map paths, map structures, or
%                        channel tables. Auto-discovered when empty.
%     channel_map_zero_based  scalar or 1x2 logical override.
%
% Output pair_table contains raw MI, shuffle-normalized MI, upper-tail
% probability, percentile, and changes from the reference-reference pair.

if nargin < 1 || isempty(session_directory)
    error('CrossChannelMI:SessionDirectory', ...
        'A TWO ANIMALS session directory is required.');
end
if nargin < 2
    output_file = '';
end
if nargin < 3
    options = struct();
end
options = local_options(options);
session_directory = char(session_directory);
if exist(session_directory, 'dir') ~= 7
    error('CrossChannelMI:MissingSession', ...
        'Session directory not found: %s', session_directory);
end

[~, session_name] = fileparts(session_directory);
tokens = regexp(strtrim(session_name), '\s+', 'split');
if numel(tokens) < 2
    error('CrossChannelMI:SessionName', ...
        'Session folder must begin with the two animal names: %s', ...
        session_name);
end
animal_names = string(tokens(1:2));

fprintf('Cross-channel delta MI: %s\n', session_name);
[Behavior, play_bouts_table, play_session] = ...
    local_behavior_and_bouts(session_directory, animal_names(1), options);
[reference_rows, channel_selection] = ...
    local_reference_rows(session_directory, animal_names);

animals = repmat(struct( ...
    'name', "", ...
    'reference_lfp_row', NaN, ...
    'reference_y_um', NaN, ...
    'channel_table', table(), ...
    'psth_time', [], ...
    'delta_power_psth', [], ...
    'delta_power_psth_zscored', []), 2, 1);

for animal_n = 1:2
    fprintf('  Animal %s: loading all LFP channels\n', animal_names(animal_n));
    lfp = local_load_lfp(session_directory, animal_names(animal_n));
    n_lfp_rows = size(lfp, 1);
    reference_row = reference_rows(animal_n);
    if reference_row < 1 || reference_row > n_lfp_rows
        error('CrossChannelMI:ReferenceRow', ...
            'Reference row %d for %s is outside its %d-row LFP matrix.', ...
            reference_row, animal_names(animal_n), n_lfp_rows);
    end
    geometry_source = local_geometry_option(options, animal_n);
    channel_table = local_channel_table(session_directory, ...
        animal_names(animal_n), n_lfp_rows, geometry_source, ...
        local_zero_based_option(options, animal_n));
    reference_geometry = channel_table( ...
        channel_table.LFPRow == reference_row, :);
    if isempty(reference_geometry) || ~isfinite(reference_geometry.Yum(1))
        error('CrossChannelMI:ReferenceGeometry', ...
            ['No finite channel depth was found for the mid-LPAG reference ' ...
             'row %d of %s. Supply options.channel_geometry{%d}.'], ...
            reference_row, animal_names(animal_n), animal_n);
    end
    reference_y = reference_geometry.Yum(1);
    reference_x = reference_geometry.Xum(1);
    depth_difference = channel_table.Yum - reference_y;
    lateral_difference = channel_table.Xum - reference_x;
    euclidean_distance = hypot(lateral_difference, depth_difference);
    missing_lateral = ~isfinite(lateral_difference) & ...
        isfinite(depth_difference);
    euclidean_distance(missing_lateral) = ...
        abs(depth_difference(missing_lateral));
    signed_distance = sign(depth_difference) .* euclidean_distance;
    channel_table.DepthDifferenceUm = depth_difference;
    channel_table.LateralDifferenceUm = lateral_difference;
    channel_table.EuclideanDistanceUm = euclidean_distance;
    channel_table.DistanceFromMidLPAGUm = signed_distance;
    channel_table.AbsoluteDistanceUm = euclidean_distance;
    channel_table.IsReference = channel_table.LFPRow == reference_row;
    channel_table.Direction = local_direction( ...
        depth_difference, channel_table.IsReference);

    [raw_psth, z_psth, psth_time] = local_all_channel_delta_psth( ...
        lfp, play_bouts_table, play_session, options);
    clear lfp

    animals(animal_n).name = animal_names(animal_n);
    animals(animal_n).reference_lfp_row = reference_row;
    animals(animal_n).reference_y_um = reference_y;
    animals(animal_n).channel_table = channel_table;
    animals(animal_n).psth_time = psth_time;
    if options.save_power_psth
        animals(animal_n).delta_power_psth = single(raw_psth);
        animals(animal_n).delta_power_psth_zscored = single(z_psth);
    end
    animals(animal_n).analysis_psth_zscored = z_psth; %#ok<STRNU>
end

if ~isequal(animals(1).psth_time, animals(2).psth_time)
    error('CrossChannelMI:TimeMismatch', ...
        'The two animals produced different PSTH time axes.');
end
psth_time = animals(1).psth_time;
global_keep = psth_time > options.global_time_range(1) & ...
    psth_time < options.global_time_range(2);
if ~any(global_keep)
    error('CrossChannelMI:GlobalWindow', ...
        'No PSTH samples fall inside the requested global MI window.');
end
n_bouts = size(animals(1).analysis_psth_zscored, 2);
if n_bouts ~= size(animals(2).analysis_psth_zscored, 2) || n_bouts < 2
    error('CrossChannelMI:BoutCount', ...
        'Both animals must have the same set of at least two play bouts.');
end

previous_rng = rng;
cleanup_rng = onCleanup(@() rng(previous_rng)); %#ok<NASGU>
rng(options.random_seed, 'twister');
shuffle_order = zeros(options.n_iterations, n_bouts, 'uint32');
for iteration = 1:options.n_iterations
    shuffle_order(iteration, :) = randperm(n_bouts);
end

fprintf('  Estimating MI for %d + %d - 1 cross-arm pairs (%d shuffles each)\n', ...
    height(animals(1).channel_table), height(animals(2).channel_table), ...
    options.n_iterations);
pair_table = local_pair_table(animals, global_keep, shuffle_order, ...
    session_name, options);
reference_index = find(pair_table.IsReferencePair, 1);
if isempty(reference_index)
    error('CrossChannelMI:MissingReferencePair', ...
        'The reference-reference MI pair was not generated.');
end
pair_table.ReferenceMI = repmat(pair_table.MI(reference_index), ...
    height(pair_table), 1);
pair_table.ReferenceMIZScore = repmat( ...
    pair_table.MIZScore(reference_index), height(pair_table), 1);
pair_table.ReferenceMIPercentile = repmat( ...
    pair_table.MIPercentile(reference_index), height(pair_table), 1);
pair_table.DeltaMI = pair_table.MI - pair_table.ReferenceMI;
pair_table.DeltaMIZScore = pair_table.MIZScore - ...
    pair_table.ReferenceMIZScore;
pair_table.DeltaMIPercentile = pair_table.MIPercentile - ...
    pair_table.ReferenceMIPercentile;

animals = rmfield(animals, 'analysis_psth_zscored');

parameters = rmfield(options, {'channel_geometry'});
parameters.sampling_rate_hz = options.sampling_rate;
parameters.delta_frequency_hz = options.delta_frequency_range;
parameters.spectrogram_frequencies_hz = options.spectrogram_frequencies;
parameters.delta_measure = ...
    'mean abs(spectrogram coefficient), matching original Figure 6';
parameters.distance_sign = ...
    ['Euclidean channel-to-reference distance signed by y-depth ' ...
     'difference; positive/higher y is dorsal'];
parameters.mi_definition = ...
    'original image_mutual_info when available; equal-width histogram fallback';

result = struct();
result.schema_version = 1;
result.session_name = string(session_name);
result.session_directory = string(session_directory);
result.animal_names = animal_names;
result.reference_rows = reference_rows;
result.channel_selection = channel_selection;
result.behavior = Behavior;
result.play_bouts_table = play_bouts_table;
result.play_session = play_session;
result.parameters = parameters;
result.animals = animals;
result.pair_table = pair_table;
result.created = datetime('now');

if ~isempty(output_file)
    output_file = char(output_file);
    output_folder = fileparts(output_file);
    if ~isempty(output_folder) && exist(output_folder, 'dir') ~= 7
        mkdir(output_folder);
    end
    fprintf('  Saving session result: %s\n', output_file);
    save(output_file, 'result', '-v7.3');
end
end

function options = local_options(options)
defaults = struct( ...
    'n_iterations', 10000, ...
    'random_seed', 1, ...
    'n_bins_global', 50, ...
    'time_range', [-5 10], ...
    'global_time_range', [-2 4], ...
    'sampling_rate', 2500, ...
    'spectrogram_window_seconds', 1, ...
    'spectrogram_overlap_seconds', 0.990, ...
    'spectrogram_frequencies', 0.1:0.1:6, ...
    'delta_frequency_range', [1 4], ...
    'save_power_psth', true, ...
    'channel_geometry', {{}}, ...
    'channel_map_zero_based', [], ...
    'play_behaviors', {{'Pounce', 'CC', 'Boxing', 'Evasion', 'Pin', ...
        'Escape', 'CB', 'CD'}});
names = fieldnames(defaults);
for name_n = 1:numel(names)
    if ~isfield(options, names{name_n}) || isempty(options.(names{name_n}))
        options.(names{name_n}) = defaults.(names{name_n});
    end
end
if options.n_iterations < 1 || options.n_iterations ~= ...
        round(options.n_iterations)
    error('CrossChannelMI:Iterations', ...
        'options.n_iterations must be a positive integer.');
end
if options.n_bins_global < 2 || options.n_bins_global ~= ...
        round(options.n_bins_global)
    error('CrossChannelMI:Bins', ...
        'options.n_bins_global must be an integer greater than one.');
end
options.save_power_psth = logical(options.save_power_psth);
end

function [Behavior, play_bouts_table, play_session] = ...
        local_behavior_and_bouts(directory, repeated_animal, options)
synch_file = fullfile(directory, 'synch_model_video2NPX.mat');
if exist(synch_file, 'file') ~= 2
    error('CrossChannelMI:Synchronization', ...
        'Synchronization model not found: %s', synch_file);
end
load(synch_file, 'synch_model_video2NPX');
if ~exist('synch_model_video2NPX', 'var')
    error('CrossChannelMI:SynchronizationVariable', ...
        '%s lacks synch_model_video2NPX.', synch_file);
end

behavior_files = dir(fullfile(directory, 'ELAN*'));
if isempty(behavior_files)
    error('CrossChannelMI:Behavior', ...
        'No ELAN behavior file found in %s.', directory);
end
behavior_file = fullfile(directory, behavior_files(1).name);
Behavior = local_read_elan_behavior(behavior_file);
Behavior.Type2 = Behavior.Type;
Behavior.Type2(ismember(Behavior.Type2, ...
    {'Pounce_A', 'Pounce_B'})) = {'Pounce'};
Behavior.Type2(ismember(Behavior.Type2, ...
    {'Pounce_Ai', 'Pounce_Bi'})) = {'PounceI'};
Behavior.Type2(ismember(Behavior.Type2, '')) = {'Other'};
Behavior(ismember(Behavior.Animal, 'Reversal'), :) = [];
Behavior.Start = predict(synch_model_video2NPX, Behavior.Start);
Behavior.End = predict(synch_model_video2NPX, Behavior.End);

animal_types = unique(Behavior.Animal);
animal_types(ismember(animal_types, 'Session_structure')) = [];
config = struct();
config.Behavior = Behavior;
config.repeated_animal = char(repeated_animal);
config.animal_types = animal_types;
config.play_behaviors = options.play_behaviors;
config.beh_bin = 0.01;
config.conv_length = 1;
config.behavior_window = 0;

custom_folder = fullfile(local_repo_root(), 'Custom functions');
added_path = exist('play_bout', 'file') ~= 2 && exist(custom_folder, 'dir') == 7;
if added_path
    addpath(custom_folder);
end
path_cleanup = onCleanup(@() local_remove_path(custom_folder, added_path)); %#ok<NASGU>
if exist('play_bout', 'file') ~= 2
    error('CrossChannelMI:PlayBoutFunction', ...
        'The play_bout helper is not on the MATLAB path.');
end
play_bouts_table = play_bout(config);
if isempty(play_bouts_table)
    error('CrossChannelMI:NoPlayBouts', ...
        'No play bouts were found for %s.', directory);
end

play_session = Behavior{ismember(Behavior.Type, 'Partners session'), ...
    {'Start', 'End'}};
if isempty(play_session)
    play_session = [min(Behavior.Start) - 5, max(Behavior.End) + 5];
else
    play_session = [min(play_session(:, 1)), max(play_session(:, 2))];
end
end

function Behavior = local_read_elan_behavior(behavior_file)
% Prefer the repository's historical READTABLE path, but some MATLAB
% releases fail on these header labels with "Unrecognized field name
% 'text'". The fallback reads the six-column ELAN tab export directly.
try
    raw_table = readtable(behavior_file);
    if width(raw_table) ~= 6
        error('CrossChannelMI:BehaviorColumns', ...
            'Expected six ELAN columns but found %d.', width(raw_table));
    end
    raw_table(:, 2) = [];
    raw_table.Properties.VariableNames = ...
        {'Animal', 'Start', 'End', 'Length', 'Type'};
    Behavior = raw_table;
catch readtable_exception
    fprintf(['READTABLE could not import %s (%s).\n' ...
        'Using the direct ELAN text parser instead.\n'], ...
        behavior_file, readtable_exception.message);
    Behavior = local_read_elan_text(behavior_file);
end

Behavior.Animal = cellstr(string(Behavior.Animal));
Behavior.Type = cellstr(string(Behavior.Type));
Behavior.Start = local_numeric_column(Behavior.Start);
Behavior.End = local_numeric_column(Behavior.End);
Behavior.Length = local_numeric_column(Behavior.Length);
if any(~isfinite(Behavior.Start)) || any(~isfinite(Behavior.End))
    error('CrossChannelMI:BehaviorTimes', ...
        'ELAN Start and End columns must contain finite numeric seconds.');
end
end

function Behavior = local_read_elan_text(behavior_file)
file_id = fopen(behavior_file, 'r');
if file_id < 0
    error('CrossChannelMI:BehaviorOpen', ...
        'Could not open ELAN file: %s', behavior_file);
end
cleanup = onCleanup(@() fclose(file_id)); %#ok<NASGU>
first_line = fgetl(file_id);
if ~ischar(first_line)
    error('CrossChannelMI:BehaviorEmpty', ...
        'ELAN file is empty: %s', behavior_file);
end

delimiter = local_elan_delimiter(first_line);
first_fields = strsplit(first_line, delimiter, ...
    'CollapseDelimiters', false);
has_header = numel(first_fields) < 4 || ...
    ~isfinite(local_text_number(first_fields{3})) || ...
    ~isfinite(local_text_number(first_fields{4}));
frewind(file_id);
if has_header
    header_lines = 1;
else
    header_lines = 0;
end

columns = textscan(file_id, '%q%q%q%q%q%q', ...
    'Delimiter', delimiter, ...
    'HeaderLines', header_lines, ...
    'ReturnOnError', false, ...
    'EndOfLine', '\n');
if numel(columns) ~= 6 || isempty(columns{1})
    error('CrossChannelMI:BehaviorParse', ...
        'Could not parse six ELAN columns from %s.', behavior_file);
end
n_rows = cellfun(@numel, columns);
if any(n_rows ~= n_rows(1))
    error('CrossChannelMI:BehaviorParse', ...
        'ELAN columns have inconsistent row counts in %s.', behavior_file);
end

animal = strtrim(columns{1});
start_time = local_numeric_column(columns{3});
end_time = local_numeric_column(columns{4});
length_time = local_numeric_column(columns{5});
behavior_type = strtrim(columns{6});
Behavior = table(animal, start_time, end_time, length_time, behavior_type, ...
    'VariableNames', {'Animal', 'Start', 'End', 'Length', 'Type'});
end

function delimiter = local_elan_delimiter(first_line)
tab = sprintf('\t');
if sum(first_line == tab) >= 5
    delimiter = tab;
elseif sum(first_line == ';') >= 5
    delimiter = ';';
elseif sum(first_line == ',') >= 5
    delimiter = ',';
else
    error('CrossChannelMI:BehaviorDelimiter', ...
        'Could not identify the six-column ELAN delimiter.');
end
end

function value = local_text_number(value)
value = strtrim(char(value));
if numel(value) >= 2 && value(1) == '"' && value(end) == '"'
    value = value(2:end - 1);
end
value = strrep(value, ',', '.');
value = str2double(value);
end

function local_remove_path(folder, was_added)
if was_added
    rmpath(folder);
end
end

function [reference_rows, channel_selection] = ...
        local_reference_rows(directory, animal_names)
selection_file = fullfile(directory, 'channel selection.txt');
if exist(selection_file, 'file') ~= 2
    error('CrossChannelMI:ChannelSelection', ...
        'Reference-channel file not found: %s', selection_file);
end
try
    channel_selection = readtable(selection_file);
catch
    channel_selection = local_read_channel_selection(selection_file);
end
if width(channel_selection) < 2
    error('CrossChannelMI:ChannelSelectionColumns', ...
        'channel selection.txt must contain animal and channel columns.');
end
selection_animals = strtrim(string(channel_selection{:, 1}));
selection_rows = local_numeric_column(channel_selection{:, 2});
reference_rows = nan(1, 2);
for animal_n = 1:2
    match = strcmpi(selection_animals, animal_names(animal_n));
    rows = unique(selection_rows(match & isfinite(selection_rows)));
    if numel(rows) ~= 1
        error('CrossChannelMI:ReferenceSelection', ...
            'Expected one selected channel for %s; found %d.', ...
            animal_names(animal_n), numel(rows));
    end
    reference_rows(animal_n) = rows;
end
end

function channel_selection = local_read_channel_selection(selection_file)
file_id = fopen(selection_file, 'r');
if file_id < 0
    error('CrossChannelMI:ChannelSelectionOpen', ...
        'Could not open %s.', selection_file);
end
cleanup = onCleanup(@() fclose(file_id)); %#ok<NASGU>
first_line = fgetl(file_id);
if ~ischar(first_line)
    error('CrossChannelMI:ChannelSelectionEmpty', ...
        'Channel-selection file is empty: %s', selection_file);
end
tab = sprintf('\t');
if any(first_line == tab)
    delimiter = tab;
elseif any(first_line == ';')
    delimiter = ';';
elseif any(first_line == ',')
    delimiter = ',';
else
    delimiter = ' ';
end
first_fields = strsplit(strtrim(first_line), delimiter, ...
    'CollapseDelimiters', true);
has_header = numel(first_fields) < 2 || ...
    ~isfinite(local_text_number(first_fields{2}));
frewind(file_id);
columns = textscan(file_id, '%q%q', ...
    'Delimiter', delimiter, ...
    'MultipleDelimsAsOne', strcmp(delimiter, ' '), ...
    'HeaderLines', double(has_header), ...
    'ReturnOnError', false);
if numel(columns) ~= 2 || isempty(columns{1})
    error('CrossChannelMI:ChannelSelectionParse', ...
        'Could not parse animal/channel rows from %s.', selection_file);
end
channel_selection = table(strtrim(columns{1}), ...
    local_numeric_column(columns{2}), ...
    'VariableNames', {'Animal', 'Channel'});
end

function values = local_numeric_column(values)
if isnumeric(values)
    values = double(values);
else
    text_values = cellstr(string(values));
    values = cellfun(@local_text_number, text_values);
end
values = values(:);
end

function lfp = local_load_lfp(directory, animal_name)
mat_file = fullfile(directory, sprintf('LFP_%s.mat', animal_name));
dat_candidates = { ...
    fullfile(directory, sprintf('continuous_%s.dat', animal_name)), ...
    fullfile(directory, sprintf('LFP_%s.dat', animal_name))};
if exist(mat_file, 'file') == 2
    loaded = load(mat_file, 'LFP');
    if ~isfield(loaded, 'LFP')
        error('CrossChannelMI:LFPVariable', ...
            '%s does not contain LFP.', mat_file);
    end
    lfp = loaded.LFP;
else
    dat_file = '';
    for candidate_n = 1:numel(dat_candidates)
        if exist(dat_candidates{candidate_n}, 'file') == 2
            dat_file = dat_candidates{candidate_n};
            break
        end
    end
    if isempty(dat_file)
        error('CrossChannelMI:LFPFile', ...
            'No LFP MAT or DAT file found for %s in %s.', ...
            animal_name, directory);
    end
    file_id = fopen(dat_file, 'r');
    if file_id < 0
        error('CrossChannelMI:LFPOpen', 'Could not open %s.', dat_file);
    end
    cleaner = onCleanup(@() fclose(file_id)); %#ok<NASGU>
    values = fread(file_id, 'int16=>int16');
    if mod(numel(values), 384) ~= 0
        error('CrossChannelMI:LFPShape', ...
            '%s does not contain complete 384-channel samples.', dat_file);
    end
    lfp = reshape(values, 384, []);
end
if ~ismatrix(lfp) || size(lfp, 1) < 2
    error('CrossChannelMI:LFPShape', ...
        'LFP for %s must be channels by samples.', animal_name);
end
end

function source = local_geometry_option(options, animal_n)
source = [];
geometry = options.channel_geometry;
if isempty(geometry)
    return
end
if iscell(geometry)
    if numel(geometry) >= animal_n
        source = geometry{animal_n};
    end
elseif numel(geometry) >= animal_n
    source = geometry(animal_n);
else
    source = geometry;
end
end

function value = local_zero_based_option(options, animal_n)
value = [];
if isempty(options.channel_map_zero_based)
    return
end
if isscalar(options.channel_map_zero_based)
    value = logical(options.channel_map_zero_based);
elseif numel(options.channel_map_zero_based) >= animal_n
    value = logical(options.channel_map_zero_based(animal_n));
end
end

function channel_table = local_channel_table( ...
        directory, animal_name, n_lfp_rows, source, zero_based)
if isempty(source)
    source = local_find_geometry(directory, animal_name);
end
if isempty(source)
    error('CrossChannelMI:ChannelGeometry', ...
        ['No channel geometry was found for %s in %s. Add a per-animal ' ...
         'chann_map MAT file or supply options.channel_geometry.'], ...
        animal_name, directory);
end
if ischar(source) || (isstring(source) && isscalar(source))
    source_file = char(source);
    if exist(source_file, 'file') ~= 2
        error('CrossChannelMI:GeometryFile', ...
            'Channel geometry file not found: %s', source_file);
    end
    [~, ~, extension] = fileparts(source_file);
    if strcmpi(extension, '.mat')
        source = load(source_file);
    else
        source = readtable(source_file);
    end
end

if istable(source)
    channel_table = local_table_geometry(source, animal_name, n_lfp_rows);
elseif isstruct(source)
    if isfield(source, 'channel_table') && istable(source.channel_table)
        channel_table = local_table_geometry( ...
            source.channel_table, animal_name, n_lfp_rows);
    elseif all(isfield(source, {'xcoords', 'ycoords', 'chanMap'}))
        channel_table = local_map_geometry(source.xcoords, source.ycoords, ...
            source.chanMap, n_lfp_rows, zero_based);
    else
        error('CrossChannelMI:GeometryStructure', ...
            ['Geometry structure must contain xcoords, ycoords, chanMap, ' ...
             'or channel_table.']);
    end
else
    error('CrossChannelMI:GeometryType', ...
        'Unsupported channel geometry type for %s.', animal_name);
end

all_rows = table((1:n_lfp_rows)', nan(n_lfp_rows, 1), ...
    nan(n_lfp_rows, 1), nan(n_lfp_rows, 1), ...
    'VariableNames', {'LFPRow', 'Channel', 'Xum', 'Yum'});
valid = channel_table.LFPRow >= 1 & ...
    channel_table.LFPRow <= n_lfp_rows & ...
    channel_table.LFPRow == round(channel_table.LFPRow);
channel_table = channel_table(valid, :);
[~, unique_index] = unique(channel_table.LFPRow, 'stable');
channel_table = channel_table(unique_index, :);
for row_n = 1:height(channel_table)
    target = channel_table.LFPRow(row_n);
    all_rows.Channel(target) = channel_table.Channel(row_n);
    all_rows.Xum(target) = channel_table.Xum(row_n);
    all_rows.Yum(target) = channel_table.Yum(row_n);
end
channel_table = all_rows;
end

function source = local_find_geometry(directory, animal_name)
safe_name = char(animal_name);
candidates = { ...
    sprintf('chann_map_%s.mat', safe_name), ...
    sprintf('chan_map_%s.mat', safe_name), ...
    sprintf('channel_map_%s.mat', safe_name), ...
    sprintf('%s_chann_map.mat', safe_name), ...
    sprintf('%s_channel_map.mat', safe_name), ...
    sprintf('channel_locations_%s.mat', safe_name), ...
    sprintf('channel_locations_%s.csv', safe_name), ...
    sprintf('channel_locations_%s.txt', safe_name)};
source = [];
for candidate_n = 1:numel(candidates)
    candidate = fullfile(directory, candidates{candidate_n});
    if exist(candidate, 'file') == 2
        source = candidate;
        return
    end
end
shared_candidates = {'chann_map_PAG.mat', 'channel_locations.mat', ...
    'channel_locations.csv', 'channel locations.txt'};
for candidate_n = 1:numel(shared_candidates)
    candidate = fullfile(directory, shared_candidates{candidate_n});
    if exist(candidate, 'file') == 2
        source = candidate;
        return
    end
end

% Some extracted LFP MAT files retain their channel-map variables.
lfp_mat = fullfile(directory, sprintf('LFP_%s.mat', safe_name));
if exist(lfp_mat, 'file') == 2
    variables = whos('-file', lfp_mat);
    variable_names = {variables.name};
    if all(ismember({'xcoords', 'ycoords', 'chanMap'}, variable_names))
        source = lfp_mat;
        return
    end
end

% continuous_<animal>.dat recordings use the repository's standard NPX1
% map. This fallback matches the original Figure 6 384-row DAT loading.
continuous_file = fullfile(directory, ...
    sprintf('continuous_%s.dat', safe_name));
data_root = fileparts(fileparts(directory));
standard_npx1_map = fullfile(data_root, 'NPX data', ...
    'StarndarChannMap', 'neuropixPhase3A_kilosortChanMap.mat');
if exist(continuous_file, 'file') == 2 && ...
        exist(standard_npx1_map, 'file') == 2
    source = standard_npx1_map;
end
end

function channel_table = local_map_geometry( ...
        xcoords, ycoords, chan_map, n_lfp_rows, zero_based)
xcoords = double(xcoords(:));
ycoords = double(ycoords(:));
chan_map = double(chan_map(:));
if numel(xcoords) ~= numel(ycoords) || numel(xcoords) ~= numel(chan_map)
    error('CrossChannelMI:GeometryDimensions', ...
        'xcoords, ycoords, and chanMap must have equal lengths.');
end
[xcoords, ycoords, chan_map] = local_repair_missing_npx1_channel( ...
    xcoords, ycoords, chan_map, n_lfp_rows);
if isempty(zero_based)
    zero_based = any(chan_map == 0);
end
if zero_based
    lfp_rows = chan_map + 1;
else
    lfp_rows = chan_map;
end
channel = chan_map;
channel_table = table(lfp_rows, channel, xcoords, ycoords, ...
    'VariableNames', {'LFPRow', 'Channel', 'Xum', 'Yum'});
valid = isfinite(channel_table.LFPRow) & ...
    channel_table.LFPRow >= 1 & channel_table.LFPRow <= n_lfp_rows;
channel_table = channel_table(valid, :);
end

function [xcoords, ycoords, chan_map] = ...
        local_repair_missing_npx1_channel( ...
        xcoords, ycoords, chan_map, n_lfp_rows)
% Match the legacy NPX1 repair used by the Figure 2 geometry loaders.
if n_lfp_rows ~= 384 || any(chan_map == 192)
    return
end
position_191 = find(chan_map == 191, 1);
position_193 = find(chan_map == 193, 1);
if isempty(position_191) && isempty(position_193)
    return
end
if isempty(position_191) || isempty(position_193) || ...
        position_193 ~= position_191 + 1
    error('CrossChannelMI:NPX1ChannelMap', ...
        'Inconsistent NPX1 channel map around missing channel 192.');
end
xcoords = [xcoords; NaN];
xcoords(position_193 + 1:end) = xcoords(position_193:end - 1);
xcoords(position_193) = 43;
ycoords = [ycoords; NaN];
ycoords(position_193 + 1:end) = ycoords(position_193:end - 1);
ycoords(position_193) = 1900;
chan_map = [chan_map; NaN];
chan_map(position_193 + 1:end) = chan_map(position_193:end - 1);
chan_map(position_193) = 192;
end

function channel_table = local_table_geometry(source, animal_name, n_lfp_rows)
variables = source.Properties.VariableNames;
animal_variable = local_variable(variables, {'Animal', 'AnimalName'});
if ~isempty(animal_variable)
    source = source(strcmpi(strtrim(string(source.(animal_variable))), ...
        animal_name), :);
end
row_variable = local_variable(variables, ...
    {'LFPRow', 'LFP_Row', 'Row', 'Channel', 'channel'});
x_variable = local_variable(variables, {'Xum', 'X', 'xcoords', 'x'});
y_variable = local_variable(variables, ...
    {'Yum', 'Y', 'Depth', 'depth', 'ycoords', 'y'});
if isempty(row_variable) || isempty(y_variable)
    error('CrossChannelMI:GeometryTableColumns', ...
        'Geometry table needs an LFP-row/channel column and a depth/y column.');
end
lfp_rows = local_numeric_column(source.(row_variable));
if any(lfp_rows == 0) && all(lfp_rows >= 0 & lfp_rows < n_lfp_rows)
    lfp_rows = lfp_rows + 1;
end
if isempty(x_variable)
    xcoords = nan(height(source), 1);
else
    xcoords = local_numeric_column(source.(x_variable));
end
ycoords = local_numeric_column(source.(y_variable));
channel_table = table(lfp_rows, lfp_rows, xcoords, ycoords, ...
    'VariableNames', {'LFPRow', 'Channel', 'Xum', 'Yum'});
end

function variable = local_variable(variables, candidates)
variable = '';
for candidate_n = 1:numel(candidates)
    match = find(strcmpi(variables, candidates{candidate_n}), 1);
    if ~isempty(match)
        variable = variables{match};
        return
    end
end
end

function direction = local_direction(depth_difference, is_reference)
direction = repmat("unknown", numel(depth_difference), 1);
direction(depth_difference > 0) = "dorsal";
direction(depth_difference < 0) = "ventral";
direction(depth_difference == 0) = "lateral";
direction(is_reference) = "reference";
end

function [raw_psth, z_psth, psth_time] = local_all_channel_delta_psth( ...
        lfp, play_bouts, play_session, options)
sampling_rate = options.sampling_rate;
n_samples_total = size(lfp, 2);
first_sample = max(1, round((play_session(1) - 5) * sampling_rate));
last_sample = min(n_samples_total, ...
    round((play_session(2) + 5) * sampling_rate));
if last_sample <= first_sample
    error('CrossChannelMI:PlaySessionRange', ...
        'The play-session interval does not overlap the LFP recording.');
end
segment = lfp(:, first_sample:last_sample);
clear lfp

window_samples = round(options.spectrogram_window_seconds * sampling_rate);
overlap_samples = round(options.spectrogram_overlap_seconds * sampling_rate);
frequency = options.spectrogram_frequencies;
delta_keep = frequency >= options.delta_frequency_range(1) & ...
    frequency <= options.delta_frequency_range(2);
n_channels = size(segment, 1);
mean_delta = [];
spect_time = [];
for channel_n = 1:n_channels
    if channel_n == 1 || mod(channel_n, 32) == 0 || channel_n == n_channels
        fprintf('    Delta spectrogram channel %d/%d\n', ...
            channel_n, n_channels);
    end
    [coefficients, ~, this_time] = spectrogram( ...
        double(segment(channel_n, :)), window_samples, overlap_samples, ...
        frequency, sampling_rate);
    if channel_n == 1
        spect_time = this_time + first_sample / sampling_rate;
        mean_delta = nan(n_channels, numel(spect_time), 'single');
    end
    mean_delta(channel_n, :) = single(mean(abs( ...
        coefficients(delta_keep, :)), 1));
end
clear segment

spectrogram_rate = 1 / (options.spectrogram_window_seconds - ...
    options.spectrogram_overlap_seconds);
psth_time = (round(options.time_range(1) * spectrogram_rate): ...
    round(options.time_range(2) * spectrogram_rate)) / spectrogram_rate;
n_bouts = size(play_bouts, 1);
raw_psth = nan(n_channels, n_bouts, numel(psth_time), 'single');
for bout_n = 1:n_bouts
    [~, onset_index] = min(abs(spect_time - play_bouts(bout_n, 1)));
    source_index = onset_index + round(psth_time * spectrogram_rate);
    possible = source_index >= 1 & source_index <= numel(spect_time);
    raw_psth(:, bout_n, possible) = ...
        mean_delta(:, source_index(possible));
end
clear mean_delta

baseline = psth_time < -1;
if ~any(baseline)
    error('CrossChannelMI:Baseline', ...
        'The PSTH time range does not include samples before -1 s.');
end
baseline_values = raw_psth(:, :, baseline);
baseline_mean = mean(baseline_values, 3, 'omitnan');
baseline_sd = std(baseline_values, 0, 3, 'omitnan');
baseline_sd(~isfinite(baseline_sd) | baseline_sd == 0) = NaN;
z_psth = bsxfun(@rdivide, ...
    bsxfun(@minus, raw_psth, baseline_mean), baseline_sd);
end

function pair_table = local_pair_table( ...
        animals, global_keep, shuffle_order, session_name, options)
n_a = height(animals(1).channel_table);
n_b = height(animals(2).channel_table);
n_pairs = n_a + n_b - 1;
pair_table = table('Size', [n_pairs 24], ...
    'VariableTypes', { ...
        'string', 'string', 'string', 'string', 'string', ...
        'double', 'double', 'double', 'double', 'double', ...
        'double', 'double', 'string', 'logical', 'double', ...
        'double', 'double', 'double', 'double', 'double', ...
        'double', 'double', 'double', 'double'}, ...
    'VariableNames', { ...
        'Session', 'AnimalA', 'AnimalB', 'VariedAnimal', 'FixedAnimal', ...
        'ChannelA', 'ChannelB', 'LFPRowA', 'LFPRowB', 'VariedLFPRow', ...
        'VariedXum', 'VariedYum', 'Direction', 'IsReferencePair', ...
        'SignedDistanceUm', 'DistanceUm', 'MI', 'ShuffleMean', ...
        'ShuffleSD', 'MIZScore', 'MIUpperTailP', 'MIPercentile', ...
        'NFinitePixels', 'NShuffles'});

reference_a = animals(1).reference_lfp_row;
reference_b = animals(2).reference_lfp_row;
reference_image_a = squeeze(animals(1).analysis_psth_zscored( ...
    reference_a, :, global_keep));
reference_image_b = squeeze(animals(2).analysis_psth_zscored( ...
    reference_b, :, global_keep));
next_row = 1;

% Arm 1: fixed mid-LPAG A against every channel in B.
for varied_row = 1:n_b
    candidate_b = squeeze(animals(2).analysis_psth_zscored( ...
        varied_row, :, global_keep));
    pair_table(next_row, :) = local_pair_row( ...
        reference_image_a, candidate_b, shuffle_order, session_name, ...
        animals, 2, reference_a, varied_row, options);
    next_row = next_row + 1;
end

% Arm 2: every channel in A against fixed mid-LPAG B. Skip the duplicate
% reference-reference row already included above.
for varied_row = 1:n_a
    if varied_row == reference_a
        continue
    end
    candidate_a = squeeze(animals(1).analysis_psth_zscored( ...
        varied_row, :, global_keep));
    pair_table(next_row, :) = local_pair_row( ...
        candidate_a, reference_image_b, shuffle_order, session_name, ...
        animals, 1, varied_row, reference_b, options);
    next_row = next_row + 1;
end
end

function row = local_pair_row(first_image, second_image, shuffle_order, ...
        session_name, animals, varied_slot, row_a, row_b, options)
observed = cross_channel_image_mutual_info( ...
    first_image, second_image, options.n_bins_global);
n_iterations = size(shuffle_order, 1);
null = nan(n_iterations, 1);
for iteration = 1:n_iterations
    null(iteration) = cross_channel_image_mutual_info( ...
        first_image, second_image(shuffle_order(iteration, :), :), ...
        options.n_bins_global);
end
shuffle_mean = mean(null, 'omitnan');
shuffle_sd = std(null, 0, 'omitnan');
if isfinite(shuffle_sd) && shuffle_sd > 0
    zscore_value = (observed - shuffle_mean) / shuffle_sd;
else
    zscore_value = NaN;
end
finite_null = null(isfinite(null));
if isempty(finite_null) || ~isfinite(observed)
    upper_tail = NaN;
    percentile = NaN;
else
    upper_tail = mean(finite_null >= observed);
    percentile = 100 * mean(finite_null <= observed);
end

pair_rows = [row_a row_b];
varied_row = pair_rows(varied_slot);
geometry = animals(varied_slot).channel_table( ...
    animals(varied_slot).channel_table.LFPRow == varied_row, :);
is_reference = row_a == animals(1).reference_lfp_row && ...
    row_b == animals(2).reference_lfp_row;
if varied_slot == 1
    fixed_slot = 2;
else
    fixed_slot = 1;
end
row = table(string(session_name), animals(1).name, animals(2).name, ...
    animals(varied_slot).name, animals(fixed_slot).name, ...
    animals(1).channel_table.Channel(row_a), ...
    animals(2).channel_table.Channel(row_b), row_a, row_b, ...
    geometry.LFPRow, geometry.Xum, geometry.Yum, geometry.Direction, ...
    is_reference, geometry.DistanceFromMidLPAGUm, ...
    geometry.AbsoluteDistanceUm, observed, shuffle_mean, shuffle_sd, ...
    zscore_value, upper_tail, percentile, ...
    sum(isfinite(first_image(:)) & isfinite(second_image(:))), ...
    numel(finite_null), ...
    'VariableNames', { ...
        'Session', 'AnimalA', 'AnimalB', 'VariedAnimal', 'FixedAnimal', ...
        'ChannelA', 'ChannelB', 'LFPRowA', 'LFPRowB', 'VariedLFPRow', ...
        'VariedXum', 'VariedYum', 'Direction', 'IsReferencePair', ...
        'SignedDistanceUm', 'DistanceUm', 'MI', 'ShuffleMean', ...
        'ShuffleSD', 'MIZScore', 'MIUpperTailP', 'MIPercentile', ...
        'NFinitePixels', 'NShuffles'});
end

function root = local_repo_root()
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
