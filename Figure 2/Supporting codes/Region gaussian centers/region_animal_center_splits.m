function animals = region_animal_center_splits( ...
        peak_table, regions, method_names)
%REGION_ANIMAL_CENTER_SPLITS  One regional bump sample per animal.
%
% Days and shanks of one area-table animal stay together. A Neuropixels
% folder such as "B1D1 1007 Dual" is grouped with "B1D1 1012 Dual".
% Each requested region and spectral method is returned even when that
% animal has no bumps there. centers keeps the peak-table order.

regions = cellstr(string(regions(:).'));
method_names = cellstr(string(method_names(:).'));
animals = empty_animal();
animals = animals([]);
if ~istable(peak_table) || height(peak_table) == 0
    return
end
required = {'Region', 'Animal', 'RecordingIndex', 'SessionIndex', ...
    'Method', 'Channel', 'ProbeNumber', 'CenterFrequency', 'Height'};
if ~all(ismember(required, peak_table.Properties.VariableNames))
    error('regionAnimalGaussianCenters:table', ...
        'The peak table is missing a column needed to split by animal.');
end

folders = cellstr(string(peak_table.Animal));
animal_ids = cell(numel(folders), 1);
for row_n = 1:numel(folders)
    animal_ids{row_n} = recording_animal_id(folders{row_n});
end
[unique_ids, ~, group_id] = unique(animal_ids, 'stable');
methods = cellstr(string(peak_table.Method));
region_labels = cellstr(string(peak_table.Region));
animals = repmat(empty_animal(), numel(unique_ids), 1);
for animal_n = 1:numel(unique_ids)
    in_animal = group_id == animal_n;
    animals(animal_n).animal_id = unique_ids{animal_n};
    animals(animal_n).recordings = unique(folders(in_animal), 'stable');
    animals(animal_n).methods = struct();
    for method_n = 1:numel(method_names)
        method_name = method_names{method_n};
        by_region = repmat(empty_animal_region(), numel(regions), 1);
        for region_n = 1:numel(regions)
            mask = in_animal & strcmp(region_labels, regions{region_n}) & ...
                strcmp(methods, method_name);
            by_region(region_n) = region_from_rows( ...
                peak_table(mask, :), regions{region_n});
        end
        method_result = struct();
        method_result.by_region = by_region;
        method_result.complete = false;
        method_result.summary = table();
        animals(animal_n).methods.(method_name) = method_result;
    end
end
end

function animal_id = recording_animal_id(name)
name = strtrim(char(string(name)));
if isempty(name)
    error('regionAnimalGaussianCenters:animal', ...
        'A peak row has no recording name.');
end
if isempty(regexp(name, '\s', 'once'))
    animal_id = name;
    return
end
animal_id = lpag_animal_name(name);
end

function region = region_from_rows(rows, region_name)
region = empty_animal_region();
region.name = region_name;
if isempty(rows) || height(rows) == 0
    return
end
centers = double(rows.CenterFrequency(:));
heights = double(rows.Height(:));
keep = isfinite(centers);
region.centers = centers(keep);
region.bump_height = heights(keep);
region.n_peaks = numel(region.centers);
if region.n_peaks == 0
    return
end
region.n_channels = size(unique([ ...
    double(rows.RecordingIndex(keep)), ...
    double(rows.ProbeNumber(keep)), ...
    double(rows.Channel(keep))], 'rows'), 1);
region.n_sessions = size(unique([ ...
    double(rows.RecordingIndex(keep)), ...
    double(rows.SessionIndex(keep))], 'rows'), 1);
end

function animal = empty_animal()
animal = struct( ...
    'animal_id', '', ...
    'recordings', {cell(0, 1)}, ...
    'methods', struct());
end

function region = empty_animal_region()
region = struct( ...
    'name', '', ...
    'n_peaks', 0, ...
    'n_channels', 0, ...
    'n_sessions', 0, ...
    'centers', zeros(0, 1), ...
    'bump_height', zeros(0, 1), ...
    'fit', []);
end
