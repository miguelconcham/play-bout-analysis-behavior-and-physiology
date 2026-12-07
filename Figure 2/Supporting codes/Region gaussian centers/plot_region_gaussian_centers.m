function figure_handle = plot_region_gaussian_centers( ...
        region_results, frequency_limits, selection_criterion, ...
        threshold_hz, histogram_bin_hz, spectral_method, ...
        minimum_assignment_posterior, amplitude_confidence_level, ...
        display_options)
%PLOT_REGION_GAUSSIAN_CENTERS  Centers, BIC/AIC, mixture, and bump height.
%
% One row per region. The left panel is the information criterion for
% every fitted component count. The middle panel is the distribution of
% Gaussian centers and, when a model was eligible, the selected mixture.
% The right panel scatters each bump's stored FOOOF height against its
% center frequency. A bump takes the color of the selected component with
% the highest posterior when that posterior clears
% minimum_assignment_posterior and exceeds the other components. The same
% panel draws the median height in each frequency bin and its confidence
% interval. histogram_bin_hz is that bin width.
%
% display_options is optional. row_label replaces "region" in the title.
% figure_name sets the window title. delta_band, a [low high] pair in Hz,
% draws a band behind the center histogram. A row may set histogram_color,
% and n_counted with count_label, without changing the default titles.

if nargin < 4
    threshold_hz = [];
end
if nargin < 5 || isempty(histogram_bin_hz)
    histogram_bin_hz = 1;
end
if nargin < 6 || isempty(spectral_method)
    spectral_method = '';
end
if nargin < 7 || isempty(minimum_assignment_posterior)
    minimum_assignment_posterior = 0.5;
end
if nargin < 8 || isempty(amplitude_confidence_level)
    amplitude_confidence_level = 0.95;
end
if nargin < 9 || isempty(display_options)
    display_options = struct();
end
display_options = fill_display_options(display_options);

n_regions = numel(region_results);
height_limits = shared_bump_height_limits(region_results);
criterion = strtrim(char(string(selection_criterion)));
if strcmpi(criterion, 'AIC')
    criterion = 'AIC';
elseif strcmpi(criterion, 'BIC')
    criterion = 'BIC';
end
figure_name = mixture_figure_name(display_options, spectral_method);
figure_handle = figure('Name', figure_name, 'Color', 'w', ...
    'Position', [40 40 1560 max(280, 230 * n_regions)]);

for region_n = 1:n_regions
    this_region = region_results(region_n);
    label_x = region_n == n_regions;
    subplot(n_regions, 3, (region_n - 1) * 3 + 1)
    plot_criterion(this_region, criterion, label_x)

    subplot(n_regions, 3, (region_n - 1) * 3 + 2)
    plot_distribution(this_region, frequency_limits, threshold_hz, ...
        histogram_bin_hz, label_x, display_options)

    subplot(n_regions, 3, (region_n - 1) * 3 + 3)
    plot_amplitudes(this_region, frequency_limits, label_x, ...
        minimum_assignment_posterior, height_limits, histogram_bin_hz, ...
        amplitude_confidence_level)
end

row_label = char(string(display_options.row_label));
if isempty(spectral_method)
    title_text = sprintf( ...
        ['Gaussian bump centers and heights by %s | ' ...
        '%s selects the mixture'], row_label, criterion);
else
    title_text = sprintf( ...
        ['%s Gaussian bump centers and heights by %s | ' ...
        '%s selects the mixture'], spectral_method, row_label, criterion);
end
sgtitle(title_text)
end

function plot_criterion(this_region, criterion, label_x)
model_table = this_region.fit.model_selection;
if isempty(model_table) || height(model_table) == 0
    axis off
    text(0.5, 0.5, this_region.fit.status, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'Interpreter', 'none');
    title(this_region.name)
    return
end

hold on
plot(model_table.NComponents, model_table.BIC, '-', ...
    'Color', [0.15 0.15 0.15], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');
plot(model_table.NComponents, model_table.AIC, '-', ...
    'Color', [0.55 0.55 0.55], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');
eligible = model_table.Eligible;
legend_handles = gobjects(0, 1);
legend_labels = {};
if any(eligible)
    legend_handles(end + 1, 1) = plot(model_table.NComponents(eligible), ...
        model_table.BIC(eligible), 'o', 'Color', [0.15 0.15 0.15], ...
        'MarkerFaceColor', [0.15 0.15 0.15], 'MarkerSize', 6);
    legend_labels{end + 1} = 'BIC'; %#ok<AGROW>
    legend_handles(end + 1, 1) = plot(model_table.NComponents(eligible), ...
        model_table.AIC(eligible), 'o', 'Color', [0.55 0.55 0.55], ...
        'MarkerFaceColor', [0.55 0.55 0.55], 'MarkerSize', 6);
    legend_labels{end + 1} = 'AIC'; %#ok<AGROW>
end
ineligible = ~eligible & (isfinite(model_table.BIC) | ...
    isfinite(model_table.AIC));
if any(ineligible)
    plot(model_table.NComponents(ineligible), ...
        model_table.BIC(ineligible), 'o', 'Color', [0.15 0.15 0.15], ...
        'MarkerSize', 6, 'HandleVisibility', 'off');
    plot(model_table.NComponents(ineligible), ...
        model_table.AIC(ineligible), 'o', 'Color', [0.55 0.55 0.55], ...
        'MarkerSize', 6, 'HandleVisibility', 'off');
end

best_n = this_region.fit.best_n_components;
best_index = find(model_table.NComponents == best_n, 1, 'first');
if isfinite(best_n) && ~isempty(best_index)
    if strcmp(criterion, 'AIC') && ...
            ismember('AIC', model_table.Properties.VariableNames)
        selected_value = model_table.AIC(best_index);
    elseif ismember('BIC', model_table.Properties.VariableNames)
        selected_value = model_table.BIC(best_index);
    else
        selected_value = NaN;
    end
    if isfinite(selected_value)
        legend_handles(end + 1, 1) = plot(best_n, selected_value, 'o', ...
            'Color', [0.75 0.15 0.55], 'MarkerSize', 11, 'LineWidth', 1.8);
        legend_labels{end + 1} = sprintf('Selected %s', criterion); %#ok<AGROW>
    end
end

xlabel_if(label_x, 'Number of Gaussian components')
ylabel('Information criterion')
if isfinite(best_n)
    title(sprintf('%s | %s selects %d', this_region.name, ...
        criterion, best_n))
else
    title(sprintf('%s | %s', this_region.name, this_region.fit.status), ...
        'Interpreter', 'none')
end
xticks(model_table.NComponents)
if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 7)
end
grid on
box off
end

function plot_distribution(this_region, frequency_limits, threshold_hz, ...
        histogram_bin_hz, label_x, display_options)
centers = this_region.fit.center_frequencies(:);
centers = centers(isfinite(centers));
hold on
if ~isempty(centers)
    histogram(centers, 'Normalization', 'pdf', ...
        'BinWidth', histogram_bin_hz, ...
        'FaceColor', histogram_face_color(this_region), ...
        'EdgeColor', 'none', 'FaceAlpha', 0.45, ...
        'HandleVisibility', 'off');
end

fitted = strcmp(this_region.fit.status, 'fitted');
component_handles = gobjects(0);
mixture_handle = gobjects(0);
if fitted
    component_table = this_region.fit.best_component_table;
    component_colors = mixture_component_colors(height(component_table));
    component_handles = gobjects(height(component_table), 1);
    for component_n = 1:height(component_table)
        component_handles(component_n) = plot( ...
            this_region.fit.density_frequency, ...
            this_region.fit.component_density(:, component_n), ':', ...
            'Color', component_colors(component_n, :), 'LineWidth', 1.5);
    end
    mixture_handle = plot(this_region.fit.density_frequency, ...
        this_region.fit.mixture_density, 'k', 'LineWidth', 2.2);
end

threshold_handle = gobjects(0);
if ~isempty(threshold_hz) && isfinite(threshold_hz)
    xline(threshold_hz, '--', 'Color', [0.75 0.2 0.2], ...
        'LineWidth', 1.1, 'HandleVisibility', 'off');
    threshold_handle = plot(nan, nan, '--', ...
        'Color', [0.75 0.2 0.2], 'LineWidth', 1.1);
end

if ~fitted
    message = this_region.fit.status;
    if isempty(centers)
        message = sprintf('No bumps\n%s', message);
    end
    text(mean(frequency_limits), 0, message, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'Interpreter', 'none', 'FontSize', 8);
end

[unit_count, unit_label] = distribution_count(this_region);
xlabel_if(label_x, 'Gaussian center frequency (Hz)')
ylabel('Probability density')
title(sprintf('%s | %d centers, %d %s', this_region.name, ...
    this_region.n_peaks, unit_count, unit_label))
xlim(frequency_limits(:).')
shade_delta_band(display_options)

if fitted
    component_labels = arrayfun(@(component_n) sprintf( ...
        'C%d: %.1f Hz', component_n, ...
        component_table.MeanHz(component_n)), ...
        component_table.Component, 'UniformOutput', false);
    if numel(component_labels) > 4
        legend_handles = mixture_handle;
        legend_labels = {'Mixture'};
    else
        legend_handles = [component_handles; mixture_handle];
        legend_labels = [component_labels; {'Mixture'}];
    end
    if ~isempty(threshold_handle) && all(isgraphics(threshold_handle))
        legend_handles = [legend_handles; threshold_handle];
        legend_labels = [legend_labels; ...
            {sprintf('%g Hz reference', threshold_hz)}];
    end
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 7)
end
box off
end

function plot_amplitudes(this_region, frequency_limits, label_x, ...
        minimum_posterior, height_limits, bin_hz, confidence)
centers = stored_centers(this_region);
heights = stored_heights(this_region);
if numel(heights) ~= numel(centers)
    show_amplitude_note(this_region, 'Bump height was not stored');
    return
end
finite = isfinite(centers) & isfinite(heights);
if ~any(finite)
    if isempty(centers)
        show_amplitude_note(this_region, 'No bumps');
    else
        show_amplitude_note(this_region, 'No finite bump heights');
    end
    return
end

fitted = isfield(this_region, 'fit') && isstruct(this_region.fit) && ...
    isfield(this_region.fit, 'status') && ...
    strcmp(this_region.fit.status, 'fitted') && ...
    isfield(this_region.fit, 'best_component_table') && ...
    istable(this_region.fit.best_component_table) && ...
    height(this_region.fit.best_component_table) > 0;
assignment = zeros(numel(centers), 1);
component_table = table();
if fitted
    component_table = this_region.fit.best_component_table;
    assignment = assign_bump_centers_to_mixture( ...
        centers, component_table, minimum_posterior);
end

hold on
legend_handles = gobjects(0, 1);
legend_labels = {};
if fitted
    component_colors = mixture_component_colors(height(component_table));
    for component_n = 1:height(component_table)
        keep = assignment == component_n & finite;
        component_color = component_colors(component_n, :);
        if any(keep)
            legend_handles(end + 1, 1) = scatter( ...
                centers(keep), heights(keep), 16, component_color, ...
                'filled', 'MarkerFaceAlpha', 0.18, ...
                'MarkerEdgeColor', 'none'); %#ok<AGROW>
        else
            legend_handles(end + 1, 1) = plot(nan, nan, 'o', ...
                'MarkerFaceColor', component_color, ...
                'MarkerEdgeColor', 'none'); %#ok<AGROW>
        end
        legend_labels{end + 1} = sprintf('%.1f Hz', ...
            component_table.MeanHz(component_n)); %#ok<AGROW>
    end
end
unassigned = assignment == 0 & finite;
if any(unassigned)
    legend_handles(end + 1, 1) = scatter( ...
        centers(unassigned), heights(unassigned), 16, ...
        [0.45 0.45 0.45], 'filled', 'MarkerFaceAlpha', 0.18, ...
        'MarkerEdgeColor', 'none');
    if fitted
        legend_labels{end + 1} = 'Unassigned'; %#ok<AGROW>
    else
        legend_labels{end + 1} = 'Mixture not fitted'; %#ok<AGROW>
    end
end

[bin_center, median_height, lower_ci, upper_ci] = ...
    frequency_bin_median_interval( ...
    centers(finite), heights(finite), frequency_limits, bin_hz, confidence);
if ~isempty(bin_center)
    [line_frequency, line_height] = median_line_with_gaps( ...
        bin_center, median_height, bin_hz);
    plot(line_frequency, line_height, 'k-', 'LineWidth', 1.4, ...
        'HandleVisibility', 'off');
    legend_handles(end + 1, 1) = plot(bin_center, median_height, 'ko', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 4.5, 'LineStyle', 'none', ...
        'DisplayName', 'Median');
    legend_labels{end + 1} = sprintf('Median (%g Hz)', bin_hz); %#ok<AGROW>
    finite_ci = isfinite(lower_ci) & isfinite(upper_ci);
    if any(finite_ci)
        legend_handles(end + 1, 1) = errorbar( ...
            bin_center(finite_ci), median_height(finite_ci), ...
            median_height(finite_ci) - lower_ci(finite_ci), ...
            upper_ci(finite_ci) - median_height(finite_ci), ...
            'k', 'LineStyle', 'none', 'Marker', 'none', ...
            'LineWidth', 1.15, 'CapSize', 5);
        legend_labels{end + 1} = sprintf('%g%% CI', 100 * confidence); %#ok<AGROW>
    end
end

xlabel_if(label_x, 'Gaussian center frequency (Hz)')
ylabel('Bump height (log10 power)')
n_assigned = nnz(assignment > 0 & finite);
if fitted
    title(sprintf('%s | %d of %d assigned', this_region.name, ...
        n_assigned, nnz(finite)))
else
    title(sprintf('%s | mixture not fitted', this_region.name), ...
        'Interpreter', 'none')
end
xlim(frequency_limits(:).')
if ~isempty(height_limits)
    ylim(height_limits)
end
if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 7)
end
grid on
box off
end

function [line_frequency, line_height] = median_line_with_gaps( ...
        bin_center, median_height, bin_hz)
line_frequency = bin_center(1);
line_height = median_height(1);
for bin_n = 2:numel(bin_center)
    if bin_center(bin_n) - bin_center(bin_n - 1) > bin_hz * 1.01
        line_frequency(end + 1, 1) = NaN; %#ok<AGROW>
        line_height(end + 1, 1) = NaN; %#ok<AGROW>
    end
    line_frequency(end + 1, 1) = bin_center(bin_n); %#ok<AGROW>
    line_height(end + 1, 1) = median_height(bin_n); %#ok<AGROW>
end
end

function show_amplitude_note(this_region, fallback)
message = fallback;
if isfield(this_region, 'bump_height_note') && ...
        ~isempty(this_region.bump_height_note)
    message = char(string(this_region.bump_height_note));
end
axis off
text(0.5, 0.5, message, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'Interpreter', 'none');
title(this_region.name)
end

function centers = stored_centers(this_region)
centers = zeros(0, 1);
if isfield(this_region, 'fit') && isstruct(this_region.fit) && ...
        isfield(this_region.fit, 'center_frequencies')
    centers = double(this_region.fit.center_frequencies(:));
end
end

function heights = stored_heights(this_region)
heights = zeros(0, 1);
if isfield(this_region, 'bump_height') && ~isempty(this_region.bump_height)
    heights = double(this_region.bump_height(:));
end
end

function limits = shared_bump_height_limits(region_results)
values = zeros(0, 1);
for region_n = 1:numel(region_results)
    centers = stored_centers(region_results(region_n));
    heights = stored_heights(region_results(region_n));
    if numel(heights) ~= numel(centers)
        continue
    end
    values = [values; heights(isfinite(heights) & isfinite(centers))]; %#ok<AGROW>
end
if isempty(values)
    limits = [];
    return
end
pad = 0.05 * (max(values) - min(values));
if ~isfinite(pad) || pad == 0
    pad = 0.1;
end
limits = [min(values) - pad, max(values) + pad];
end

function colors = mixture_component_colors(n_components)
if n_components < 1
    colors = zeros(0, 3);
    return
end
colors = lines(n_components);
end

function xlabel_if(label_x, label)
if label_x
    xlabel(label)
end
end

function display_options = fill_display_options(display_options)
if ~isstruct(display_options)
    error('regionGaussianCenters:display', ...
        'display_options must be a struct.');
end
if ~isfield(display_options, 'row_label') || isempty(display_options.row_label)
    display_options.row_label = 'region';
end
if ~isfield(display_options, 'figure_name')
    display_options.figure_name = '';
end
if ~isfield(display_options, 'delta_band')
    display_options.delta_band = [];
end
end

function figure_name = mixture_figure_name(display_options, spectral_method)
if ~isempty(display_options.figure_name)
    figure_name = char(string(display_options.figure_name));
    return
end
if strcmp(char(string(display_options.row_label)), 'region')
    figure_name = 'Regional Gaussian-center mixtures';
else
    figure_name = sprintf('Gaussian-center mixtures by %s', ...
        char(string(display_options.row_label)));
end
if ~isempty(spectral_method)
    figure_name = sprintf('%s | %s', figure_name, spectral_method);
end
end

function face_color = histogram_face_color(this_region)
if isfield(this_region, 'histogram_color') && ...
        numel(this_region.histogram_color) == 3 && ...
        all(isfinite(this_region.histogram_color))
    face_color = double(this_region.histogram_color(:).');
    return
end
face_color = region_mixture_color(this_region.name);
end

function [unit_count, unit_label] = distribution_count(this_region)
unit_count = this_region.n_channels;
unit_label = 'channels';
if isfield(this_region, 'n_counted') && ~isempty(this_region.n_counted)
    unit_count = this_region.n_counted;
end
if isfield(this_region, 'count_label') && ~isempty(this_region.count_label)
    unit_label = char(string(this_region.count_label));
end
end

function shade_delta_band(display_options)
band = display_options.delta_band;
if isempty(band) || numel(band) ~= 2 || ~all(isfinite(band))
    return
end
band = double(band(:).');
band_limits = ylim;
band_patch = patch([band(1) band(2) band(2) band(1)], ...
    [band_limits(1) band_limits(1) band_limits(2) band_limits(2)], ...
    [0.75 0.85 0.95], 'EdgeColor', 'none', 'FaceAlpha', 0.35, ...
    'HandleVisibility', 'off');
uistack(band_patch, 'bottom');
end

function color = region_mixture_color(name)
switch name
    case 'SupCol'
        color = [0.90 0.45 0.05];
    case 'DLPAG'
        color = [0.16 0.42 0.78];
    case 'LPAG'
        color = [0.13 0.55 0.36];
    case 'VLPAG'
        color = [0.55 0.72 0.16];
    case 'DR'
        color = [0.45 0.28 0.72];
    case 'DMPAG'
        color = [0.05 0.55 0.58];
    case 'PAG'
        color = [0.20 0.38 0.30];
    otherwise
        color = [0.45 0.45 0.45];
end
end
