function tests = test_cross_channel_delta_mi
%TEST_CROSS_CHANNEL_DELTA_MI Focused tests for MI and pooled distance fits.
tests = functiontests(localfunctions);
end

function test_mutual_information_detects_dependence(test_case)
rng(4);
first = randn(30, 40);
dependent = first + 0.15 * randn(size(first));
independent = dependent(randperm(size(dependent, 1)), :);
dependent_mi = cross_channel_image_mutual_info(first, dependent, 20);
independent_mi = cross_channel_image_mutual_info(first, independent, 20);
verifyGreaterThan(test_case, dependent_mi, independent_mi);
verifyGreaterThan(test_case, dependent_mi, 0);
end

function test_mutual_information_rejects_bad_inputs(test_case)
verifyError(test_case, @() cross_channel_image_mutual_info( ...
    ones(2), ones(3), 10), 'CrossChannelMI:ImageSize');
verifyTrue(test_case, isnan(cross_channel_image_mutual_info( ...
    ones(3), rand(3), 10)));
end

function test_extract_npx1_map_by_physical_port(test_case)
root = tempname;
mkdir(root);
cleanup = onCleanup(@() local_cleanup(root)); %#ok<NASGU>
settings_file = fullfile(root, 'settings.xml');
file_id = fopen(settings_file, 'w');
assert(file_id >= 0, 'Could not create the temporary settings.xml.');
fprintf(file_id, '<SETTINGS>\n');
local_write_npx1_probe(file_id, 2, 0);
local_write_npx1_probe(file_id, 4, 100);
fprintf(file_id, '</SETTINGS>\n');
fclose(file_id);

[chan_map, chan_map_zero, connected, map_name, shank, x, y] = ...
    ExtractNPXChannelMap(settings_file, 'animal B', 4);
verifyEqual(test_case, chan_map, (1:384)');
verifyEqual(test_case, chan_map_zero, (0:383)');
verifyTrue(test_case, all(connected));
verifyEqual(test_case, map_name, 'animal B');
verifyEqual(test_case, shank, ones(384, 1));
verifyEqual(test_case, x(1), 100);
verifyEqual(test_case, x(192), 43);
verifyEqual(test_case, y(192), 1900);
end

function test_analyzer_pools_sessions_and_recovers_trends(test_case)
root = tempname;
session_folder = fullfile(root, 'sessions');
output_folder = fullfile(root, 'analysis');
mkdir(session_folder);
cleanup = onCleanup(@() local_cleanup(root)); %#ok<NASGU>

for session_n = 1:2
    result = struct();
    result.pair_table = local_fake_pairs(session_n);
    save(fullfile(session_folder, sprintf( ...
        'cross_channel_delta_mi_session_%d.mat', session_n)), 'result');
end

options = struct('fit_models', false, 'make_figures', false);
analysis = Analyze_cross_channel_delta_mi_distance( ...
    session_folder, output_folder, options);
verifyEqual(test_case, height(analysis.pooled_pair_table), 20);
verifyEqual(test_case, height(analysis.fit_table), 16);
verifyEqual(test_case, numel(unique(analysis.fit_table.Session)), 2);

dorsal = analysis.simple_trends.Outcome == "DeltaMI" & ...
    analysis.simple_trends.Direction == "dorsal";
ventral = analysis.simple_trends.Outcome == "DeltaMI" & ...
    analysis.simple_trends.Direction == "ventral";
verifyEqual(test_case, analysis.simple_trends.SlopePer100um(dorsal), ...
    0.2, 'AbsTol', 1e-10);
verifyEqual(test_case, analysis.simple_trends.SlopePer100um(ventral), ...
    -0.1, 'AbsTol', 1e-10);
verifyTrue(test_case, exist(fullfile(output_folder, ...
    'cross_channel_mi_all_pairs.csv'), 'file') == 2);
end

function pairs = local_fake_pairs(session_n)
distance = [0; 50; 100; 150; 200; 50; 100; 150; 200; 0];
signed_distance = [0; 50; 100; 150; 200; -50; -100; -150; -200; 0];
direction = ["reference"; repmat("dorsal", 4, 1); ...
    repmat("ventral", 4, 1); "reference"];
is_reference = direction == "reference";
delta_mi = zeros(10, 1);
delta_mi(direction == "dorsal") = ...
    0.002 * distance(direction == "dorsal");
delta_mi(direction == "ventral") = ...
    -0.001 * distance(direction == "ventral");
delta_percentile = 25 * delta_mi;
baseline_mi = 0.5 + 0.01 * session_n;
baseline_percentile = 70 + session_n;

pairs = table( ...
    repmat("session_" + session_n, 10, 1), ...
    repmat("A" + session_n, 10, 1), ...
    repmat("B" + session_n, 10, 1), ...
    [repmat("B" + session_n, 5, 1); repmat("A" + session_n, 5, 1)], ...
    direction, is_reference, signed_distance, distance, ...
    baseline_mi + delta_mi, ...
    2 + delta_mi, ...
    baseline_percentile + delta_percentile, ...
    delta_mi, 3 * delta_mi, delta_percentile, ...
    'VariableNames', {'Session', 'AnimalA', 'AnimalB', 'VariedAnimal', ...
    'Direction', 'IsReferencePair', 'SignedDistanceUm', 'DistanceUm', ...
    'MI', 'MIZScore', 'MIPercentile', 'DeltaMI', 'DeltaMIZScore', ...
    'DeltaMIPercentile'});
end

function local_write_npx1_probe(file_id, port, x_offset)
fprintf(file_id, '<NP_PROBE port="%d" channel_count="384">\n', port);
tags = {'CHANNELS', 'ELECTRODE_XPOS', 'ELECTRODE_YPOS'};
for tag_n = 1:numel(tags)
    fprintf(file_id, '<%s', tags{tag_n});
    for channel = 0:383
        if channel == 191
            continue
        end
        switch tags{tag_n}
            case 'CHANNELS'
                value = 0;
            case 'ELECTRODE_XPOS'
                value = x_offset + mod(channel, 4);
            otherwise
                value = 20 * floor(channel / 2);
        end
        fprintf(file_id, ' CH%d="%d"', channel, value);
    end
    fprintf(file_id, '/>\n');
end
fprintf(file_id, '</NP_PROBE>\n');
end

function local_cleanup(folder)
if exist(folder, 'dir') == 7
    rmdir(folder, 's');
end
end
