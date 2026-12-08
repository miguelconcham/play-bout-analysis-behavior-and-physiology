function summary = region_lock_census(all_neurons)
%REGION_LOCK_CENSUS  Animals, sessions, and delta lock class by region.
%
% The class rules are the ones in Figure 3a-e.m, section 13. A unit is a
% cluster with a finite entire-session preferred angle. Locked units have
% entire-session PPC p < 0.01. A locked angle outside +/- pi/2 is trough;
% every other locked angle is peak, including angles on +/- pi/2. Unlocked
% units have PPC p >= 0.1. Every remaining unit is unclassified.
%
% all_neurons.session is the recording-folder name. The animal is the first
% word of that name, so two recordings of one animal stay one animal. The
% Total row counts each animal and each session once. SupCol is labeled SC.

area_stored = {'SupCol', 'DLPAG', 'LPAG', 'VLPAG', 'DR'};
area_label = {'SC', 'DLPAG', 'LPAG', 'VLPAG', 'DR'};
alpha = 0.01;
unlocked_p = 0.1;

area = column_text(all_neurons.area);
session = column_text(all_neurons.session);
animal = animal_token(session);
angle = all_neurons.EntireSession.PreferedAngle(:);
pval = all_neurons.EntireSession.PPCPval(:);
n = numel(area);
if numel(session) ~= n || numel(angle) ~= n || numel(pval) ~= n
    error('region_lock_census:size', ...
        'Area, session, preferred angle, and PPC p need one row per unit.');
end

has_angle = ~isnan(angle);
locked = has_angle & pval < alpha;
trough = locked & (angle > pi / 2 | angle < -pi / 2);
peak = locked & ~trough;
unlocked = has_angle & pval >= unlocked_p;

n_areas = numel(area_stored);
n_animals = zeros(n_areas, 1);
n_sessions = zeros(n_areas, 1);
n_units = zeros(n_areas, 1);
n_trough = zeros(n_areas, 1);
n_peak = zeros(n_areas, 1);
n_unlocked = zeros(n_areas, 1);
n_unclassified = zeros(n_areas, 1);
included = false(n, 1);
for area_n = 1:n_areas
    in_area = strcmp(area, area_stored{area_n}) & has_angle;
    included = included | in_area;
    n_animals(area_n) = numel(unique(animal(in_area)));
    n_sessions(area_n) = numel(unique(session(in_area)));
    n_units(area_n) = sum(in_area);
    n_trough(area_n) = sum(in_area & trough);
    n_peak(area_n) = sum(in_area & peak);
    n_unlocked(area_n) = sum(in_area & unlocked);
    n_unclassified(area_n) = n_units(area_n) - n_trough(area_n) ...
        - n_peak(area_n) - n_unlocked(area_n);
end

summary = table([area_label, {'Total'}]', ...
    [n_animals; numel(unique(animal(included)))], ...
    [n_sessions; numel(unique(session(included)))], ...
    [n_units; sum(n_units)], ...
    [n_trough; sum(n_trough)], ...
    [n_peak; sum(n_peak)], ...
    [n_unlocked; sum(n_unlocked)], ...
    [n_unclassified; sum(n_unclassified)], ...
    'VariableNames', {'Region', 'Animals', 'Sessions', 'Unit', ...
    'Trough', 'Peak', 'Unlocked', 'Unclassified'});
end

function names = column_text(values)
if ischar(values)
    names = cellstr(values);
elseif isstring(values)
    names = cellstr(values);
elseif iscell(values)
    names = cell(numel(values), 1);
    for row_n = 1:numel(values)
        item = values{row_n};
        if iscell(item)
            if isempty(item)
                item = '';
            else
                item = item{1};
            end
        end
        names{row_n} = char(strtrim(string(item)));
    end
else
    names = cellstr(string(values));
end
names = names(:);
end

function animal = animal_token(session)
animal = cell(numel(session), 1);
for row_n = 1:numel(session)
    parts = regexp(strtrim(session{row_n}), '\s+', 'split');
    if isempty(parts) || isempty(parts{1})
        animal{row_n} = '';
    else
        animal{row_n} = parts{1};
    end
end
end
