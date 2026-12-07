function [chanMap, chanMap0ind, connected, name, shankInd, ...
        xcoords, ycoords] = ExtractNPXChannelMap( ...
        path_2_settings, name, port_n)
%EXTRACTNPXCHANNELMAP Read one Neuropixels probe map from settings.xml.
%
% [chanMap, chanMap0ind, connected, name, shankInd, xcoords, ycoords] = ...
%     ExtractNPXChannelMap(settings_path, name, port_n)
%
% settings_path may be the XML file itself or a directory containing one
% settings*.xml file. port_n is the NP_PROBE port attribute (for example
% 1 or 3). Output rows are sorted by channel number, so row k describes
% acquisition channel k-1 and chanMap(k) is its one-based LFP row.
%
% Open Ephys stores NPX2 CHANNELS values as "bank:shank"; NPX1 stores a
% bank number only because it has one shank. ELECTRODE_XPOS and
% ELECTRODE_YPOS provide the actual site coordinates in micrometres.

if nargin < 1 || isempty(path_2_settings)
    error('ExtractNPXChannelMap:SettingsPath', ...
        'A settings.xml file or containing directory is required.');
end
if nargin < 2
    name = '';
end
if nargin < 3 || isempty(port_n)
    error('ExtractNPXChannelMap:Port', ...
        'Specify the NP_PROBE port number, for example 1 or 3.');
end

settings_file = local_settings_file(path_2_settings);
xml_text = fileread(settings_file);
probe_blocks = regexp(xml_text, ...
    '<NP_PROBE(?=[\s>])[^>]*>[\s\S]*?</NP_PROBE>', 'match');
if isempty(probe_blocks)
    error('ExtractNPXChannelMap:NoProbes', ...
        'No NP_PROBE elements were found in %s.', settings_file);
end

requested_port = char(string(port_n));
selected_block = '';
selected_header = '';
available_ports = cell(0, 1);
for probe_n = 1:numel(probe_blocks)
    header = regexp(probe_blocks{probe_n}, ...
        '^<NP_PROBE(?=[\s>])[^>]*>', 'match', 'once');
    port = local_xml_attribute(header, 'port');
    available_ports{end + 1, 1} = port; %#ok<AGROW>
    if strcmp(port, requested_port)
        if ~isempty(selected_block)
            error('ExtractNPXChannelMap:DuplicatePort', ...
                'More than one NP_PROBE uses port %s in %s.', ...
                requested_port, settings_file);
        end
        selected_block = probe_blocks{probe_n};
        selected_header = header;
    end
end
if isempty(selected_block)
    error('ExtractNPXChannelMap:PortNotFound', ...
        'Port %s was not found in %s. Available ports: %s.', ...
        requested_port, settings_file, strjoin(available_ports, ', '));
end

channels_tag = local_probe_tag(selected_block, 'CHANNELS');
x_tag = local_probe_tag(selected_block, 'ELECTRODE_XPOS');
y_tag = local_probe_tag(selected_block, 'ELECTRODE_YPOS');
[channel_ids, channel_values] = local_channel_attributes(channels_tag);
[x_ids, x_values] = local_channel_attributes(x_tag);
[y_ids, y_values] = local_channel_attributes(y_tag);

all_ids = intersect(intersect(channel_ids, x_ids), y_ids);
all_ids = sort(all_ids(:));
if isempty(all_ids)
    error('ExtractNPXChannelMap:NoChannels', ...
        'Port %s contains no channels with both X and Y coordinates.', ...
        requested_port);
end
if numel(unique(all_ids)) ~= numel(all_ids)
    error('ExtractNPXChannelMap:DuplicateChannels', ...
        'Port %s contains duplicate channel attributes.', requested_port);
end

% NPX1 settings omit the known bad acquisition channel CH191. Restore its
% geometry so the output still indexes all 384 rows of the continuous LFP,
% matching the established repository repair (one-based channel 192).
missing_ids = setdiff((0:383)', all_ids);
if numel(all_ids) == 383 && isequal(missing_ids, 191)
    channel_ids(end + 1, 1) = 191;
    channel_values{end + 1, 1} = local_repaired_channel_value( ...
        channel_ids, channel_values);
    x_ids(end + 1, 1) = 191;
    x_values{end + 1, 1} = '43';
    y_ids(end + 1, 1) = 191;
    y_values{end + 1, 1} = '1900';
    all_ids = (0:383)';
end

chanMap0ind = all_ids;
chanMap = chanMap0ind + 1;
connected = true(size(chanMap));
xcoords = local_values_for_ids(all_ids, x_ids, x_values, ...
    'ELECTRODE_XPOS');
ycoords = local_values_for_ids(all_ids, y_ids, y_values, ...
    'ELECTRODE_YPOS');

channel_config = local_text_for_ids( ...
    all_ids, channel_ids, channel_values, 'CHANNELS');
shankInd = nan(size(chanMap));
for channel_n = 1:numel(channel_config)
    values = regexp(channel_config{channel_n}, ...
        '^\s*(-?\d+)\s*:\s*(-?\d+)\s*$', 'tokens', 'once');
    if isempty(values)
        % NPX1 stores only the bank number and has a single shank.
        bank = str2double(strtrim(channel_config{channel_n}));
        if ~isfinite(bank)
            error('ExtractNPXChannelMap:ChannelConfiguration', ...
                'Invalid CHANNELS value "%s" for CH%d.', ...
                channel_config{channel_n}, all_ids(channel_n));
        end
        shankInd(channel_n) = 1;
    else
        shankInd(channel_n) = str2double(values{2}) + 1;
    end
end

expected_count = str2double(local_xml_attribute(selected_header, ...
    'channel_count'));
if ~isfinite(expected_count)
    expected_count = 384;
end
if numel(chanMap) ~= expected_count
    error('ExtractNPXChannelMap:ChannelCount', ...
        'Port %s declares %d channels but %d mapped channels were parsed.', ...
        requested_port, expected_count, numel(chanMap));
end
if ~isequal(chanMap0ind(:), (0:expected_count - 1)')
    error('ExtractNPXChannelMap:ChannelSequence', ...
        'Port %s does not contain every channel from 0 to %d.', ...
        requested_port, expected_count - 1);
end

if isempty(name)
    name = local_xml_attribute(selected_header, 'custom_probe_name');
    if isempty(name)
        name = sprintf('NPX_port_%s', requested_port);
    end
end
end

function value = local_repaired_channel_value(channel_ids, channel_values)
neighbor = find(channel_ids == 190, 1);
if isempty(neighbor)
    value = '0';
else
    value = channel_values{neighbor};
end
end

function settings_file = local_settings_file(path_2_settings)
path_2_settings = char(path_2_settings);
if exist(path_2_settings, 'file') == 2
    settings_file = path_2_settings;
    return
end
if exist(path_2_settings, 'dir') ~= 7
    error('ExtractNPXChannelMap:SettingsPath', ...
        'Settings path not found: %s', path_2_settings);
end
exact_file = fullfile(path_2_settings, 'settings.xml');
if exist(exact_file, 'file') == 2
    settings_file = exact_file;
    return
end
candidates = dir(fullfile(path_2_settings, 'settings*.xml'));
if numel(candidates) ~= 1
    error('ExtractNPXChannelMap:SettingsFile', ...
        ['Expected one settings*.xml file in %s but found %d. Pass the ' ...
         'full XML path when the directory contains multiple files.'], ...
        path_2_settings, numel(candidates));
end
settings_file = fullfile(candidates(1).folder, candidates(1).name);
end

function value = local_xml_attribute(tag_text, attribute_name)
expression = [regexptranslate('escape', attribute_name), ...
    '\s*=\s*"([^"]*)"'];
token = regexp(tag_text, expression, 'tokens', 'once');
if isempty(token)
    value = '';
else
    value = token{1};
end
end

function tag = local_probe_tag(probe_block, tag_name)
expression = ['<', tag_name, '(?=[\s>])[\s\S]*?/>'];
tag = regexp(probe_block, expression, 'match', 'once');
if isempty(tag)
    error('ExtractNPXChannelMap:MissingTag', ...
        'The selected NP_PROBE has no %s element.', tag_name);
end
end

function [ids, values] = local_channel_attributes(tag)
tokens = regexp(tag, 'CH(\d+)\s*=\s*"([^"]*)"', 'tokens');
ids = nan(numel(tokens), 1);
values = cell(numel(tokens), 1);
for token_n = 1:numel(tokens)
    ids(token_n) = str2double(tokens{token_n}{1});
    values{token_n} = tokens{token_n}{2};
end
if any(~isfinite(ids))
    error('ExtractNPXChannelMap:ChannelAttribute', ...
        'A channel attribute has an invalid channel number.');
end
end

function values = local_values_for_ids(ids, source_ids, source_values, label)
text_values = local_text_for_ids(ids, source_ids, source_values, label);
values = cellfun(@str2double, text_values);
if any(~isfinite(values))
    error('ExtractNPXChannelMap:Coordinate', ...
        '%s contains a nonnumeric coordinate.', label);
end
values = values(:);
end

function values = local_text_for_ids(ids, source_ids, source_values, label)
values = cell(numel(ids), 1);
for id_n = 1:numel(ids)
    match = find(source_ids == ids(id_n));
    if numel(match) ~= 1
        error('ExtractNPXChannelMap:ChannelLookup', ...
            '%s has %d values for CH%d.', label, numel(match), ids(id_n));
    end
    values{id_n} = source_values{match};
end
end
