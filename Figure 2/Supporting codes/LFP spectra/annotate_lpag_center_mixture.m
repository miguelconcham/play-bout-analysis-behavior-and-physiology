function result = annotate_lpag_center_mixture(result, options)
%ANNOTATE_LPAG_CENTER_MIXTURE  Delta band and below-threshold cluster.
%
% BIC has already chosen the mixture. This records whether a selected
% component mean lies in the delta band, and whether a component centered
% below threshold_hz meets the distinct-cluster rule from
% Analyse_play_session_lpag_spectra.m: more than one component, BIC at
% least minimum_bic_improvement better than one Gaussian, weight at least
% minimum_component_weight, and Ashman's D at least minimum_ashman_d from
% the nearest component centered at or above the threshold.
%
% Bumps assigned to a component also contribute their FOOOF amplitude and
% Gaussian SD. Those are the bump height and width, not the mixture SD.

if nargin < 2 || isempty(options)
    options = struct();
end
options = lpag_center_mixture_options(options);
result.delta_band = options.delta_band;
result.threshold_hz = options.threshold_hz;
result.minimum_component_weight = options.minimum_component_weight;
result.minimum_ashman_d = options.minimum_ashman_d;
result.minimum_bic_improvement = options.minimum_bic_improvement;
result.has_delta_component = false;
result.delta_component_mean_hz = NaN;
result.has_component_center_below_threshold = false;
result.has_distinct_below_threshold_cluster = false;
result.bic_improvement_over_one = NaN;
result.selected_bic = NaN;

if ~isfield(result, 'status') || ~strcmp(result.status, 'fitted') || ...
        ~isfield(result, 'best_component_table') || ...
        ~istable(result.best_component_table) || ...
        height(result.best_component_table) == 0
    result.conclusion = unfinished_conclusion(result);
    return
end

component_table = result.best_component_table;
means = component_table.MeanHz(:);
sds = component_table.SDHz(:);
weights = component_table.Weight(:);
n_components = numel(means);
below_threshold = means < options.threshold_hz;
in_delta = means >= options.delta_band(1) & means <= options.delta_band(2);
entirely_below = means + 1.96 .* sds < options.threshold_hz;
ashman_d = nan(n_components, 1);
high_components = find(~below_threshold);
for component_n = find(below_threshold).'
    if isempty(high_components)
        continue
    end
    [~, nearest_index] = min(abs( ...
        means(component_n) - means(high_components)));
    neighbor = high_components(nearest_index);
    ashman_d(component_n) = sqrt(2) * abs( ...
        means(component_n) - means(neighbor)) / sqrt( ...
        sds(component_n).^2 + sds(neighbor).^2);
end
eligible_low = below_threshold & ...
    weights >= options.minimum_component_weight & ...
    ashman_d >= options.minimum_ashman_d;
[mean_amplitude, sd_amplitude, mean_gaussian_sd, sd_gaussian_sd] = ...
    assigned_bump_summaries(result, component_table);

component_table.InDeltaBand = in_delta;
component_table.CenterBelowThresholdHz = below_threshold;
component_table.Entire95PctBelowThresholdHz = entirely_below;
component_table.AshmanDToNearestHighComponent = ashman_d;
component_table.EligibleDistinctLowComponent = eligible_low;
component_table.MeanAmplitude = mean_amplitude;
component_table.SDAmplitude = sd_amplitude;
component_table.MeanGaussianSD = mean_gaussian_sd;
component_table.SDGaussianSD = sd_gaussian_sd;
result.best_component_table = component_table;

result.bic_improvement_over_one = bic_improvement_over_one(result);
result.selected_bic = criterion_at_count(result, result.best_n_components);
result.has_delta_component = any(in_delta);
result.has_component_center_below_threshold = any(below_threshold);
result.has_distinct_below_threshold_cluster = ...
    result.best_n_components > 1 && ...
    result.bic_improvement_over_one >= options.minimum_bic_improvement && ...
    any(eligible_low);
if result.has_delta_component
    delta_rows = find(in_delta);
    [~, best_delta] = max(weights(delta_rows));
    result.delta_component_mean_hz = means(delta_rows(best_delta));
end
result.conclusion = mixture_conclusion(result, options);
end

function text = unfinished_conclusion(result)
if isfield(result, 'status') && ~isempty(result.status)
    text = char(string(result.status));
else
    text = 'not fitted';
end
end

function [mean_amplitude, sd_amplitude, mean_gaussian_sd, sd_gaussian_sd] = ...
        assigned_bump_summaries(result, component_table)
n_components = height(component_table);
mean_amplitude = nan(n_components, 1);
sd_amplitude = nan(n_components, 1);
mean_gaussian_sd = nan(n_components, 1);
sd_gaussian_sd = nan(n_components, 1);
if ~isfield(result, 'center_frequencies') || ...
        ~isfield(result, 'bump_amplitude') || ...
        ~isfield(result, 'bump_gaussian_sd')
    return
end
centers = double(result.center_frequencies(:));
amplitudes = double(result.bump_amplitude(:));
gaussian_sds = double(result.bump_gaussian_sd(:));
if numel(amplitudes) ~= numel(centers) || ...
        numel(gaussian_sds) ~= numel(centers) || isempty(centers)
    return
end
assignment = assign_bump_centers_to_mixture( ...
    centers, component_table, 1e-12);
for component_n = 1:n_components
    [mean_amplitude(component_n), sd_amplitude(component_n)] = ...
        mean_and_sd(amplitudes(assignment == component_n));
    [mean_gaussian_sd(component_n), sd_gaussian_sd(component_n)] = ...
        mean_and_sd(gaussian_sds(assignment == component_n));
end
end

function [center, spread] = mean_and_sd(values)
values = values(isfinite(values));
center = NaN;
spread = NaN;
if isempty(values)
    return
end
center = mean(values);
if numel(values) == 1
    spread = 0;
else
    spread = std(values);
end
end

function improvement = bic_improvement_over_one(result)
improvement = NaN;
one_bic = eligible_bic_at_count(result, 1);
best_bic = eligible_bic_at_count(result, result.best_n_components);
if isfinite(one_bic) && isfinite(best_bic)
    improvement = one_bic - best_bic;
end
end

function value = criterion_at_count(result, component_count)
value = bic_at_count(result, component_count, false);
end

function value = eligible_bic_at_count(result, component_count)
value = bic_at_count(result, component_count, true);
end

function value = bic_at_count(result, component_count, eligible_only)
value = NaN;
if ~isfield(result, 'model_selection') || ~istable(result.model_selection)
    return
end
model_table = result.model_selection;
required = {'NComponents', 'BIC'};
if eligible_only
    required{end + 1} = 'Eligible'; %#ok<AGROW>
end
if ~all(ismember(required, model_table.Properties.VariableNames))
    return
end
if ~isfinite(component_count)
    return
end
row = model_table.NComponents == component_count;
if eligible_only
    row = row & logical(model_table.Eligible);
end
if ~any(row)
    return
end
value = model_table.BIC(find(row, 1, 'first'));
end

function text = mixture_conclusion(result, options)
if result.has_delta_component
    delta_text = sprintf(['A selected component is centered in the ' ...
        'delta band (%g-%g Hz) at %.2f Hz.'], ...
        options.delta_band(1), options.delta_band(2), ...
        result.delta_component_mean_hz);
else
    delta_text = sprintf(['No selected component is centered in the ' ...
        'delta band (%g-%g Hz).'], ...
        options.delta_band(1), options.delta_band(2));
end
if result.has_distinct_below_threshold_cluster
    cluster_text = sprintf(['BIC and component separation support a ' ...
        'distinct Gaussian cluster centered below %g Hz.'], ...
        options.threshold_hz);
elseif result.has_component_center_below_threshold
    cluster_text = sprintf(['The selected model has a component ' ...
        'centered below %g Hz, but it does not meet all ' ...
        'distinct-cluster criteria.'], options.threshold_hz);
else
    cluster_text = sprintf(['The selected model has no component ' ...
        'centered below %g Hz.'], options.threshold_hz);
end
text = [delta_text, ' ', cluster_text];
end
