function generation_log = GENERATE_cross_channel_delta_mi( ...
        two_animals_folder, output_folder, options)
%GENERATE_CROSS_CHANNEL_DELTA_MI Estimate and save every session separately.
%
% generation_log = GENERATE_cross_channel_delta_mi()
%
% Each immediate subfolder of TWO ANIMALS is passed to
% Estimate_cross_channel_delta_mi. The resulting MAT file contains one
% session only. Existing files are skipped by default, so interrupted batch
% runs can be resumed safely.
%
% options fields:
%   skip_existing          true (default)
%   continue_on_error      true (default)
%   session_names          optional names to run
%   estimator_options      options passed to the estimator
%   channel_geometry_resolver
%       optional function handle called as resolver(session_path,
%       animal_names). It must return a 1x2 cell of geometry sources. This
%       is useful when per-animal channel maps are stored outside each
%       TWO ANIMALS folder.

data_root = ['\\experimentfs.home.bccn-berlin.de\experiment' ...
    '\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis' ...
    '\play bout analysis behavior and physiology\Data'];
if nargin < 1 || isempty(two_animals_folder)
    two_animals_folder = fullfile(data_root, 'TWO ANIMALS');
end
if nargin < 2 || isempty(output_folder)
    output_folder = fullfile(data_root, 'Analysis results', ...
        'cross-channel delta MI', 'sessions');
end
if nargin < 3
    options = struct();
end
options = local_options(options);
two_animals_folder = char(two_animals_folder);
output_folder = char(output_folder);

if exist(two_animals_folder, 'dir') ~= 7
    error('CrossChannelMI:TwoAnimalsFolder', ...
        'TWO ANIMALS folder not found: %s', two_animals_folder);
end
if exist(output_folder, 'dir') ~= 7
    mkdir(output_folder);
end

entries = dir(two_animals_folder);
entries = entries([entries.isdir] & ...
    ~ismember({entries.name}, {'.', '..'}));
if ~isempty(options.session_names)
    entries = entries(ismember(string({entries.name}), ...
        string(options.session_names)));
end
if isempty(entries)
    error('CrossChannelMI:NoSessions', ...
        'No selected session folders were found in %s.', ...
        two_animals_folder);
end

n_sessions = numel(entries);
generation_log = table('Size', [n_sessions 6], ...
    'VariableTypes', {'string', 'string', 'string', 'double', ...
        'double', 'string'}, ...
    'VariableNames', {'Session', 'OutputFile', 'Status', 'NPairs', ...
        'NBouts', 'Message'});

for session_n = 1:n_sessions
    session_name = entries(session_n).name;
    session_path = fullfile(two_animals_folder, session_name);
    output_file = fullfile(output_folder, ...
        ['cross_channel_delta_mi_', session_name, '.mat']);
    generation_log.Session(session_n) = string(session_name);
    generation_log.OutputFile(session_n) = string(output_file);
    generation_log.NPairs(session_n) = NaN;
    generation_log.NBouts(session_n) = NaN;

    if options.skip_existing && exist(output_file, 'file') == 2
        generation_log.Status(session_n) = "skipped-existing";
        generation_log.Message(session_n) = "";
        fprintf('[%d/%d] Existing result skipped: %s\n', ...
            session_n, n_sessions, session_name);
        continue
    end

    fprintf('[%d/%d] %s\n', session_n, n_sessions, session_name);
    try
        estimator_options = options.estimator_options;
        if ~isempty(options.channel_geometry_resolver)
            tokens = regexp(strtrim(session_name), '\s+', 'split');
            if numel(tokens) < 2
                error('CrossChannelMI:SessionName', ...
                    'Cannot resolve animal maps from folder name %s.', ...
                    session_name);
            end
            estimator_options.channel_geometry = ...
                options.channel_geometry_resolver( ...
                session_path, string(tokens(1:2)));
        end
        result = Estimate_cross_channel_delta_mi( ...
            session_path, output_file, estimator_options);
        generation_log.Status(session_n) = "generated";
        generation_log.NPairs(session_n) = height(result.pair_table);
        generation_log.NBouts(session_n) = ...
            size(result.play_bouts_table, 1);
        generation_log.Message(session_n) = "";
        clear result
    catch exception
        generation_log.Status(session_n) = "failed";
        generation_log.Message(session_n) = string(exception.message);
        warning('CrossChannelMI:SessionFailed', ...
            '%s failed: %s', session_name, exception.message);
        if ~options.continue_on_error
            rethrow(exception)
        end
    end

    writetable(generation_log(1:session_n, :), ...
        fullfile(output_folder, 'generation_log.csv'));
end

writetable(generation_log, ...
    fullfile(output_folder, 'generation_log.csv'));
save(fullfile(output_folder, 'generation_log.mat'), 'generation_log');
fprintf('Session results and generation log: %s\n', output_folder);
end

function options = local_options(options)
defaults = struct( ...
    'skip_existing', true, ...
    'continue_on_error', true, ...
    'session_names', strings(0, 1), ...
    'estimator_options', struct(), ...
    'channel_geometry_resolver', []);
names = fieldnames(defaults);
for name_n = 1:numel(names)
    if ~isfield(options, names{name_n}) || isempty(options.(names{name_n}))
        options.(names{name_n}) = defaults.(names{name_n});
    end
end
options.skip_existing = logical(options.skip_existing);
options.continue_on_error = logical(options.continue_on_error);
if ~isempty(options.channel_geometry_resolver) && ...
        ~isa(options.channel_geometry_resolver, 'function_handle')
    error('CrossChannelMI:GeometryResolver', ...
        'channel_geometry_resolver must be a function handle.');
end
end
