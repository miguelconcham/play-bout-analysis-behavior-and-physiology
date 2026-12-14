function groups = lpag_center_mixture_splits(bump_table)
%LPAG_CENTER_MIXTURE_SPLITS  Per-animal and leave-one-animal-out samples.
%
% per_animal pools every mid-LPAG bump from every recording day and shank
% of one area-table animal. leave_one_animal_out drops that animal and
% keeps the others. pooled keeps every bump. An animal with too few
% centers is still returned; the mixture fit reports that sample as
% skipped.

animals = unique(bump_table.Animal, 'stable');
if isstring(animals)
    animals = cellstr(animals);
end
animals = animals(:);
n_animals = numel(animals);
per_animal = repmat(empty_lpag_split(), n_animals, 1);
leave_one_animal_out = repmat(empty_lpag_split(), n_animals, 1);
in_animal = cell(n_animals, 1);
for animal_n = 1:n_animals
    in_animal{animal_n} = strcmp(bump_table.Animal, animals{animal_n});
    per_animal(animal_n) = split_from_rows(bump_table, ...
        in_animal{animal_n}, animals{animal_n}, 'per_animal', '', ...
        animals(animal_n));
end
for animal_n = 1:n_animals
    kept = ~in_animal{animal_n};
    if n_animals == 1
        kept = false(height(bump_table), 1);
    end
    leave_one_animal_out(animal_n) = split_from_rows(bump_table, kept, ...
        sprintf('without %s', animals{animal_n}), 'leave_one_out', ...
        animals{animal_n}, animals(kept_animal_index(n_animals, animal_n)));
end

groups = struct();
groups.animals = animals;
groups.per_animal = per_animal;
groups.leave_one_animal_out = leave_one_animal_out;
groups.pooled = split_from_rows(bump_table, true(height(bump_table), 1), ...
    'all animals', 'pooled', '', animals);
end

function index = kept_animal_index(n_animals, held_out)
index = true(n_animals, 1);
index(held_out) = false;
end

function split = split_from_rows(bump_table, row_index, name, kind, ...
        held_out, included_animals)
split = empty_lpag_split();
split.name = char(string(name));
split.kind = kind;
split.held_out = char(string(held_out));
if isempty(included_animals)
    split.included_animals = cell(0, 1);
else
    split.included_animals = cellstr(string(included_animals(:)));
end
if isempty(bump_table) || isempty(row_index) || ~any(row_index)
    return
end
subset = bump_table(row_index, :);
split.centers = subset.CenterFrequency(:);
split.amplitudes = subset.Amplitude(:);
split.gaussian_sds = subset.GaussianSD(:);
split.n_peaks = numel(split.centers);
split.n_recordings = numel(unique(subset.Recording));
split.n_sessions = count_unique_pairs( ...
    subset.Recording, subset.SessionIndex);
split.n_channels = count_unique_pairs( ...
    subset.Recording, subset.LPAGChannel);
end

function count = count_unique_pairs(labels, numbers)
labels = cellstr(string(labels(:)));
numbers = double(numbers(:));
if isempty(labels)
    count = 0;
    return
end
keys = strcat(labels, '#', arrayfun(@(value) sprintf('%.12g', value), ...
    numbers, 'UniformOutput', false));
count = numel(unique(keys));
end

function split = empty_lpag_split()
split = struct( ...
    'name', '', ...
    'kind', '', ...
    'held_out', '', ...
    'included_animals', {cell(0, 1)}, ...
    'centers', zeros(0, 1), ...
    'amplitudes', zeros(0, 1), ...
    'gaussian_sds', zeros(0, 1), ...
    'n_peaks', 0, ...
    'n_recordings', 0, ...
    'n_sessions', 0, ...
    'n_channels', 0, ...
    'fit', []);
end
