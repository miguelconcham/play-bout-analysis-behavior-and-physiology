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
assert(all(results.group_curves.female.mean(results.time < 0) == 0), ...
    'Synthetic baseline changed during aggregation.');

fprintf('test_analyze_male_female_delta_playbout passed.\n');
end

function recording = local_recording(session_name, animal_names, time, response)
n_bouts = 2;
psth = zeros(2, n_bouts, numel(time));
post = time >= 0;
for animal_n = 1:2
    psth(animal_n, :, post) = response(animal_n);
end
recording = struct();
recording.session_name = session_name;
recording.animal_names = animal_names;
recording.psth_time = time;
recording.psth_zscored = psth;
end
