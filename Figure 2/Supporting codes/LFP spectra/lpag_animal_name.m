function animal_id = lpag_animal_name(recording)
%LPAG_ANIMAL_NAME  Area-table animal id for one mid-LPAG recording.
%
% Recordings of the same animal on different days share this id.
% animal_area_table_name is used when GENERATE stored it. Otherwise the
% Neuropixels folder is parsed the same way as
% GENERATE_PLAY_SESSION_LPAG_SPECTRA: "B1D1 1007 Dual" is Batch1Dual1, and
% a Single2 folder does not use the fourth batch character.

if isstruct(recording)
    if isfield(recording, 'animal_area_table_name') && ...
            ~isempty(strtrim(char(string(recording.animal_area_table_name))))
        animal_id = strtrim(char(string(recording.animal_area_table_name)));
        return
    end
    if ~isfield(recording, 'animal_name') || isempty(recording.animal_name)
        error('lpagAnimalGaussianCenters:animal', ...
            'A recording needs animal_area_table_name or animal_name.');
    end
    folder_name = recording.animal_name;
else
    folder_name = recording;
end

folder_name = strtrim(char(string(folder_name)));
parts = regexp(folder_name, '\s+', 'split');
if numel(parts) < 3 || isempty(parts{1}) || isempty(parts{3})
    error('lpagAnimalGaussianCenters:animal', ...
        'Unexpected Neuropixels folder name: %s.', folder_name);
end
animal_batch = parts{1};
repeated_animal = parts{3};
if strcmp(repeated_animal, 'Single2')
    if numel(animal_batch) < 2
        error('lpagAnimalGaussianCenters:animal', ...
            'Cannot read the batch digit from "%s".', animal_batch);
    end
    animal_id = ['Batch', animal_batch(2), repeated_animal];
    return
end
if numel(animal_batch) < 4
    error('lpagAnimalGaussianCenters:animal', ...
        'Cannot derive the area-table animal name from %s.', folder_name);
end
animal_id = ['Batch', animal_batch(2), repeated_animal, animal_batch(4)];
end
