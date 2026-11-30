function test_analyze_male_female_delta_playbout()
%TEST_ANALYZE_MALE_FEMALE_DELTA_PLAYBOUT Synthetic repeated-session check.

this_folder = fileparts(mfilename('fullpath'));
addpath(this_folder);

time = -2:0.1:2;
mi_structure = struct([]);
mi_structure(1) = local_recording( ...
    'C1 Single 0001', {'C1', 'Single'}, time, [1 3]);
mi_structure(2) = local_recording( ...
    'C1 Dual 0002', {'C1', 'Dual'}, time, [2 4]);
mi_structure(3) = local_recording( ...
    'PD1 Single 0003', {'PD1', 'Single'}, time, [1 5]);

options = struct('make_figure', false, 'write_outputs', false, ...
    'fit_models', false);
results = Analyze_male_female_delta_playbout( ...
    mi_structure, tempdir, options);

assert(height(results.session_animal_responses) == 6, ...
    'Each session did not retain both animal observations.');
assert(sum(results.session_animal_responses.Animal == "C1") == 2, ...
    'Repeated C1 sessions were pooled before the session table.');
slot_one = results.session_animal_responses.DeltaSignalSlot == 1;
slot_two = results.session_animal_responses.DeltaSignalSlot == 2;
assert(all(ismember(results.session_animal_responses.Animal(slot_one), ...
    ["C1", "PD1"])) && ...
    all(ismember(results.session_animal_responses.Animal(slot_two), ...
    ["Single", "Dual"])), ...
    'Delta slots were not assigned in first/second folder-token order.');
assert(height(results.animal_responses) == 4, ...
    'Repeated sessions were not pooled to four unique animals.');

c1 = results.animal_responses.Animal == "C1";
single = results.animal_responses.Animal == "Single";
assert(abs(results.animal_responses.PostMinusBaseline(c1) - 1.5) < 1e-12, ...
    'C1 sessions were not equally averaged at the animal level.');
assert(abs(results.animal_responses.PostMinusBaseline(single) - 4) < 1e-12, ...
    'Single sessions were not equally averaged at the animal level.');

female = results.group_summary.Sex == "female";
male = results.group_summary.Sex == "male";
assert(abs(results.group_summary.MeanResponse(female) - 1.25) < 1e-12, ...
    'Female mean does not give each animal equal weight.');
assert(abs(results.group_summary.MeanResponse(male) - 4) < 1e-12, ...
    'Male mean does not give each animal equal weight.');
assert(abs(results.group_summary.MaleMinusFemale(1) - 2.75) < 1e-12, ...
    'Male-female response difference is wrong.');

post = results.time >= 0 & results.time <= 1;
assert(all(abs(results.group_curves.female.mean(post) - 1.25) < 1e-12), ...
    'Female PSTH does not average animals rather than sessions.');
assert(all(abs(results.group_curves.male.mean(post) - 4) < 1e-12), ...
    'Male PSTH does not average animals rather than sessions.');
baseline = results.time >= -1 & results.time < 0;
assert(abs(mean(results.group_curves.female.mean(baseline))) < 1e-12, ...
    'Synthetic one-second baseline was not centered at zero.');

% Older MI arrays have no embedded identity fields. Their companion
% animal_names variable must restore first/second folder-token order.
legacy_structure = rmfield(mi_structure, {'session_name', 'animal_names'});
legacy_source = struct();
legacy_source.mi_structure = legacy_structure;
legacy_source.animal_names = { ...
    'C1 Single 0001', 1; ...
    'C1 Dual 0002', 1; ...
    'PD1 Single 0003', 1};
legacy_results = Analyze_male_female_delta_playbout( ...
    legacy_source, tempdir, options);
assert(isequal(legacy_results.session_animal_responses.Animal, ...
    results.session_animal_responses.Animal) && ...
    isequal(legacy_results.session_animal_responses.DeltaSignalSlot, ...
    results.session_animal_responses.DeltaSignalSlot), ...
    'Companion animal_names did not restore legacy signal identities.');

nested_outer = struct();
nested_outer.mi_structure = legacy_structure;
wrapped_names = struct();
wrapped_names.animal_names = legacy_source.animal_names;
nested_source = struct();
nested_source.mi_structure = nested_outer;
nested_source.animal_names = wrapped_names;
nested_results = Analyze_male_female_delta_playbout( ...
    nested_source, tempdir, options);
assert(isequal(nested_results.session_animal_responses.Animal, ...
    results.session_animal_responses.Animal), ...
    'Nested legacy mi_structure or wrapped animal_names was not flattened.');

% MATLAB expands this tempting one-line constructor because animal_names
% is a cell array. The analyzer should recover it despite the caller shape.
expanded_source = struct('mi_structure', nested_outer, ...
    'animal_names', legacy_source.animal_names);
expanded_results = Analyze_male_female_delta_playbout( ...
    expanded_source, tempdir, options);
assert(isequal(expanded_results.session_animal_responses.Animal, ...
    results.session_animal_responses.Animal), ...
    'Expanded one-line source struct was not recovered.');

grouped_outer = struct([]);
grouped_outer(1).mi_structure = legacy_structure(1:2);
grouped_outer(2).mi_structure = legacy_structure(3);
one_name_source = struct();
one_name_source.mi_structure = grouped_outer;
one_name_source.animal_names = {'C1'; 'PD1'};
one_name_results = Analyze_male_female_delta_playbout( ...
    one_name_source, tempdir, options);
assert(isequal(one_name_results.session_animal_responses.Animal, ...
    results.session_animal_responses.Animal), ...
    'One repeated-animal name per outer group did not recover slot 2.');

separate_behavior_source = struct();
separate_behavior_source.mi_structure = ...
    rmfield(legacy_structure, 'Behavior');
separate_behavior_source.animal_names = {'C1'; 'C1'; 'PD1'};
behavior_records = struct([]);
for recording_n = 1:numel(legacy_structure)
    behavior_records(recording_n).Behavior = ...
        legacy_structure(recording_n).Behavior;
end
separate_behavior_source.behavior_structure = behavior_records;
separate_behavior_results = Analyze_male_female_delta_playbout( ...
    separate_behavior_source, tempdir, options);
assert(isequal(separate_behavior_results.session_animal_responses.Animal, ...
    results.session_animal_responses.Animal), ...
    'Separate legacy behavior_structure did not recover slot 2.');

folder_root = tempname;
mkdir(folder_root);
folder_cleanup = onCleanup(@() local_remove_folder(folder_root)); %#ok<NASGU>
mkdir(fullfile(folder_root, 'C1 Single 0001'));
mkdir(fullfile(folder_root, 'C1 Dual 0002'));
mkdir(fullfile(folder_root, 'PD1 Single 0003'));
folder_options = options;
folder_options.two_animals_folder = folder_root;
folder_results = Analyze_male_female_delta_playbout( ...
    legacy_structure([2 1 3]), tempdir, folder_options);
expected_folder_order = results.session_animal_responses.Animal([3 4 1 2 5 6]);
assert(isequal(folder_results.session_animal_responses.Animal, ...
    expected_folder_order), ...
    'Ordered TWO ANIMALS folders did not restore legacy identities.');

group_label_source = struct();
group_label_source.mi_structure = legacy_structure([2 1 3]);
group_label_source.animal_names = {'C1'; 'C1'; 'PD1'};
group_label_results = Analyze_male_female_delta_playbout( ...
    group_label_source, tempdir, folder_options);
assert(isequal(group_label_results.session_animal_responses.Animal, ...
    expected_folder_order), ...
    'Outer-group labels incorrectly overrode raw session-folder names.');

fprintf('test_analyze_male_female_delta_playbout passed.\n');
end

function recording = local_recording(session_name, animal_names, time, response)
n_bouts = 2;
psth = zeros(2, n_bouts, numel(time));
post = time >= 0;
baseline = time >= -1 & time < 0;
baseline_trace = linspace(-1, 1, sum(baseline));
baseline_trace = (baseline_trace - mean(baseline_trace)) / ...
    std(baseline_trace, 0);
for animal_n = 1:2
    for bout_n = 1:n_bouts
        psth(animal_n, bout_n, baseline) = ...
            reshape(baseline_trace, 1, 1, []);
    end
    psth(animal_n, :, post) = response(animal_n);
end
recording = struct();
recording.session_name = session_name;
recording.animal_names = animal_names;
recording.psth_time = time;
recording.psth_zscored = psth;
recording.Behavior = table( ...
    [string(animal_names(:)); "Session_structure"], ...
    [0; 0; 0], [1; 1; 1], [1; 1; 1], ...
    ["Pounce"; "Pounce"; "Partners session"], ...
    'VariableNames', {'Animal', 'Start', 'End', 'Length', 'Type'});
end

function local_remove_folder(folder)
if exist(folder, 'dir') == 7
    rmdir(folder, 's');
end
end
