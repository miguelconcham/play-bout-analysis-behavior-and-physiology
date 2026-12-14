function analysis = Analyze_cross_channel_delta_mi_distance( ...
        session_results_folder, output_folder, options)
%ANALYZE_CROSS_CHANNEL_DELTA_MI_DISTANCE Pool sessions and plot MI distance.
%
% analysis = Analyze_cross_channel_delta_mi_distance()
%
% Loads every cross_channel_delta_mi_*.mat session result, pools pair rows,
% and relates MI to distance from the varied animal's own mid-LPAG channel.
% Dorsal and ventral observations are displayed and fit separately.
%
% Simple fits are ordinary linear models within each direction:
%   outcome ~ DistanceUm
%
% Pooled repeated-measures fits, when FITLME is available, are:
%   outcome ~ DistanceUm*Direction + (1|Session) + (1|VariedAnimal)
%             + (1|Dyad) + (DistanceUm|TraceID)
%
% TraceID is one session-by-varied-animal channel series. The random
% intercepts acknowledge that hundreds of channels from one probe are not
% independent animals. These are exploratory linear trends, not evidence
% that adjacent channels provide independent biological replicates.
%
% Figures remain open and visible after this function returns.

data_root = ['\\experimentfs.home.bccn-berlin.de\experiment' ...
    '\PlayNeuralData\NPX-OPTO PLAY NMM\PlayBout Analysis' ...
    '\play bout analysis behavior and physiology\Data'];
default_root = fullfile(data_root, 'Analysis results', ...
    'cross-channel delta MI');
if nargin < 1 || isempty(session_results_folder)
    session_results_folder = fullfile(default_root, 'sessions');
end
if nargin < 2 || isempty(output_folder)
    output_folder = fullfile(default_root, 'pooled analysis');
end
if nargin < 3
    options = struct();
end
options = local_options(options);
session_results_folder = char(session_results_folder);
output_folder = char(output_folder);

if exist(session_results_folder, 'dir') ~= 7
    error('CrossChannelMI:ResultsFolder', ...
        'Session-results folder not found: %s', session_results_folder);
end
files = dir(fullfile(session_results_folder, ...
    'cross_channel_delta_mi_*.mat'));
if isempty(files)
    error('CrossChannelMI:NoResultFiles', ...
        'No cross-channel session MAT files found in %s.', ...
        session_results_folder);
end

pooled = table();
source_files = strings(numel(files), 1);
for file_n = 1:numel(files)
    file_name = fullfile(files(file_n).folder, files(file_n).name);
    loaded = load(file_name, 'result');
    if ~isfield(loaded, 'result') || ...
            ~isfield(loaded.result, 'pair_table')
        warning('CrossChannelMI:InvalidResult', ...
            '%s has no result.pair_table and was skipped.', file_name);
        continue
    end
    this_table = loaded.result.pair_table;
    this_table.SourceFile = repmat(string(file_name), height(this_table), 1);
    if isempty(pooled)
        pooled = this_table;
    else
        pooled = [pooled; this_table]; %#ok<AGROW>
    end
    source_files(file_n) = string(file_name);
end
source_files = source_files(source_files ~= "");
if isempty(pooled)
    error('CrossChannelMI:NoValidResults', ...
        'None of the session MAT files contained a usable pair table.');
end

required = {'Session', 'AnimalA', 'AnimalB', 'VariedAnimal', ...
    'Direction', 'DistanceUm', ...
    'SignedDistanceUm', 'MI', 'MIZScore', 'MIPercentile', ...
    'DeltaMI', 'DeltaMIZScore', 'DeltaMIPercentile'};
missing = setdiff(required, pooled.Properties.VariableNames);
if ~isempty(missing)
    error('CrossChannelMI:ResultSchema', ...
        'Pooled tables are missing: %s', strjoin(missing, ', '));
end
pooled.TraceID = pooled.Session + "__" + pooled.VariedAnimal;
pooled.Dyad = local_dyad_ids(pooled.AnimalA, pooled.AnimalB);
pooled.Direction = lower(string(pooled.Direction));
pooled.IsDistanceFitRow = ...
    ismember(pooled.Direction, ["dorsal", "ventral"]) & ...
    isfinite(pooled.DistanceUm) & pooled.DistanceUm > 0;
fit_data = pooled(pooled.IsDistanceFitRow, :);
if isempty(fit_data)
    error('CrossChannelMI:NoDistanceRows', ...
        'No finite non-reference dorsal or ventral channel distances exist.');
end

outcomes = ["MI", "MIZScore", "MIPercentile", ...
    "DeltaMI", "DeltaMIZScore", "DeltaMIPercentile"];
simple_trends = local_simple_trends(fit_data, outcomes);
[mixed_models, mixed_coefficients, mixed_status] = ...
    local_mixed_models(fit_data, outcomes, options.fit_models);

analysis = struct();
analysis.schema_version = 1;
analysis.source_folder = string(session_results_folder);
analysis.source_files = source_files;
analysis.pooled_pair_table = pooled;
analysis.fit_table = fit_data;
analysis.simple_trends = simple_trends;
analysis.mixed_models = mixed_models;
analysis.mixed_model_coefficients = mixed_coefficients;
analysis.mixed_model_status = mixed_status;
analysis.model_formula = ...
    "Outcome ~ DistanceUm*Direction + (1|Session) + (1|VariedAnimal) + " + ...
    "(1|Dyad) + (DistanceUm|TraceID)";
analysis.distance_definition = ...
    "Euclidean channel-to-reference distance, signed by depth: positive is dorsal";
analysis.created = datetime('now');

if exist(output_folder, 'dir') ~= 7
    mkdir(output_folder);
end
writetable(pooled, fullfile(output_folder, ...
    'cross_channel_mi_all_pairs.csv'));
writetable(fit_data, fullfile(output_folder, ...
    'cross_channel_mi_distance_fit_rows.csv'));
writetable(simple_trends, fullfile(output_folder, ...
    'cross_channel_mi_simple_linear_trends.csv'));
writetable(mixed_status, fullfile(output_folder, ...
    'cross_channel_mi_mixed_model_status.csv'));
for outcome_n = 1:numel(outcomes)
    outcome = char(outcomes(outcome_n));
    coefficients = mixed_coefficients.(outcome);
    if ~isempty(coefficients)
        writetable(coefficients, fullfile(output_folder, ...
            sprintf('cross_channel_mi_lme_%s_coefficients.csv', ...
            lower(outcome))), 'WriteRowNames', true);
    end
end

if options.make_figures
    summary_figure = local_summary_figure(pooled, fit_data, simple_trends);
    set(summary_figure, 'Visible', 'on');
    figure(summary_figure);
    drawnow;
    savefig(summary_figure, fullfile(output_folder, ...
        'cross_channel_mi_distance_summary.fig'));
    if exist('exportgraphics', 'file') == 2
        exportgraphics(summary_figure, fullfile(output_folder, ...
            'cross_channel_mi_distance_summary.png'), 'Resolution', 300);
        exportgraphics(summary_figure, fullfile(output_folder, ...
            'cross_channel_mi_distance_summary.svg'), ...
            'ContentType', 'vector');
    else
        print(summary_figure, fullfile(output_folder, ...
            'cross_channel_mi_distance_summary.png'), '-dpng', '-r300');
        print(summary_figure, '-painters', '-dsvg', fullfile(output_folder, ...
            'cross_channel_mi_distance_summary.svg'));
    end
    analysis.summary_figure = summary_figure;
end

save(fullfile(output_folder, ...
    'cross_channel_mi_distance_analysis.mat'), 'analysis', '-v7.3');
local_write_summary(fullfile(output_folder, 'analysis_summary.txt'), ...
    analysis);

fprintf('Pooled %d channel pairs from %d sessions.\n', ...
    height(pooled), numel(unique(pooled.Session)));
fprintf('Distance-fit rows: %d (%d dorsal, %d ventral).\n', ...
    height(fit_data), sum(fit_data.Direction == "dorsal"), ...
    sum(fit_data.Direction == "ventral"));
disp(simple_trends(ismember(simple_trends.Outcome, ...
    ["DeltaMI", "DeltaMIPercentile"]), :));
fprintf('Results: %s\n', output_folder);
if options.make_figures
    fprintf('Summary figure remains open in MATLAB.\n');
end
end

function options = local_options(options)
defaults = struct('fit_models', true, 'make_figures', true);
names = fieldnames(defaults);
for name_n = 1:numel(names)
    if ~isfield(options, names{name_n}) || isempty(options.(names{name_n}))
        options.(names{name_n}) = defaults.(names{name_n});
    end
end
options.fit_models = logical(options.fit_models);
options.make_figures = logical(options.make_figures);
end

function dyad = local_dyad_ids(animal_a, animal_b)
animal_a = string(animal_a);
animal_b = string(animal_b);
dyad = strings(numel(animal_a), 1);
for row_n = 1:numel(animal_a)
    names = sort([animal_a(row_n), animal_b(row_n)]);
    dyad(row_n) = names(1) + "__" + names(2);
end
end

function trends = local_simple_trends(data, outcomes)
directions = ["dorsal", "ventral"];
trends = table('Size', [numel(outcomes) * numel(directions), 11], ...
    'VariableTypes', {'string', 'string', 'double', 'double', ...
        'double', 'double', 'double', 'double', 'double', 'double', ...
        'string'}, ...
    'VariableNames', {'Outcome', 'Direction', 'NRows', 'NTraces', ...
        'NSessions', 'Intercept', 'SlopePer100um', 'SlopeCILower', ...
        'SlopeCIUpper', 'PValue', 'ModelStatus'});
trends{:, {'Intercept', 'SlopePer100um', 'SlopeCILower', ...
    'SlopeCIUpper', 'PValue'}} = nan(height(trends), 5);
next_row = 1;
for outcome_n = 1:numel(outcomes)
    outcome = outcomes(outcome_n);
    for direction_n = 1:numel(directions)
        direction = directions(direction_n);
        use = data.Direction == direction & ...
            isfinite(data.(outcome)) & isfinite(data.DistanceUm);
        model_data = data(use, :);
        trends.Outcome(next_row) = outcome;
        trends.Direction(next_row) = direction;
        trends.NRows(next_row) = height(model_data);
        trends.NTraces(next_row) = numel(unique(model_data.TraceID));
        trends.NSessions(next_row) = numel(unique(model_data.Session));
        if height(model_data) < 3 || ...
                numel(unique(model_data.DistanceUm)) < 2
            trends.ModelStatus(next_row) = "insufficient data";
            next_row = next_row + 1;
            continue
        end
        if exist('fitlm', 'file') == 2
            model_data.Distance100um = model_data.DistanceUm / 100;
            model = fitlm(model_data, ...
                sprintf('%s ~ Distance100um', outcome));
            coefficients = model.Coefficients;
            trends.Intercept(next_row) = coefficients.Estimate(1);
            trends.SlopePer100um(next_row) = coefficients.Estimate(2);
            if all(ismember({'Lower', 'Upper'}, ...
                    coefficients.Properties.VariableNames))
                trends.SlopeCILower(next_row) = coefficients.Lower(2);
                trends.SlopeCIUpper(next_row) = coefficients.Upper(2);
            else
                interval = coefCI(model);
                trends.SlopeCILower(next_row) = interval(2, 1);
                trends.SlopeCIUpper(next_row) = interval(2, 2);
            end
            trends.PValue(next_row) = coefficients.pValue(2);
            trends.ModelStatus(next_row) = "fitlm";
        else
            x = model_data.DistanceUm / 100;
            y = model_data.(outcome);
            coefficients = polyfit(x, y, 1);
            trends.Intercept(next_row) = coefficients(2);
            trends.SlopePer100um(next_row) = coefficients(1);
            trends.PValue(next_row) = NaN;
            trends.ModelStatus(next_row) = ...
                "polyfit; inference unavailable without fitlm";
        end
        next_row = next_row + 1;
    end
end
end

function [models, coefficient_tables, status] = ...
        local_mixed_models(data, outcomes, fit_models)
models = struct();
coefficient_tables = struct();
status = table('Size', [numel(outcomes) 6], ...
    'VariableTypes', {'string', 'string', 'double', 'double', ...
        'double', 'string'}, ...
    'VariableNames', {'Outcome', 'Status', 'NRows', 'NTraces', ...
        'NSessions', 'Formula'});
full_formula_tail = [ ...
    ' ~ Distance100um*Direction + (1|Session) + ' ...
    '(1|VariedAnimal) + (1|Dyad) + (Distance100um|TraceID)'];
fallback_formula_tail = [ ...
    ' ~ Distance100um*Direction + (1|Session) + ' ...
    '(1|VariedAnimal) + (1|TraceID)'];
for outcome_n = 1:numel(outcomes)
    outcome = char(outcomes(outcome_n));
    use = isfinite(data.(outcome)) & isfinite(data.DistanceUm);
    model_data = data(use, :);
    model_data.Distance100um = model_data.DistanceUm / 100;
    model_data.Direction = categorical(model_data.Direction, ...
        {'ventral', 'dorsal'});
    model_data.Session = categorical(model_data.Session);
    model_data.TraceID = categorical(model_data.TraceID);
    model_data.VariedAnimal = categorical(model_data.VariedAnimal);
    model_data.Dyad = categorical(model_data.Dyad);
    formula = [outcome full_formula_tail];
    status.Outcome(outcome_n) = string(outcome);
    status.NRows(outcome_n) = height(model_data);
    status.NTraces(outcome_n) = numel(unique(model_data.TraceID));
    status.NSessions(outcome_n) = numel(unique(model_data.Session));
    status.Formula(outcome_n) = string(formula);
    models.(outcome) = [];
    coefficient_tables.(outcome) = table();

    if ~fit_models
        status.Status(outcome_n) = "disabled";
    elseif exist('fitlme', 'file') ~= 2
        status.Status(outcome_n) = ...
            "fitlme unavailable; simple fits only";
    elseif height(model_data) < 6 || ...
            numel(unique(model_data.Session)) < 2 || ...
            numel(unique(model_data.Direction)) < 2
        status.Status(outcome_n) = "insufficient grouped data";
    else
        try
            model = fitlme(model_data, formula, 'FitMethod', 'REML');
            models.(outcome) = model;
            coefficient_tables.(outcome) = model.Coefficients;
            status.Status(outcome_n) = "fit: full grouped model";
        catch exception
            fallback_formula = [outcome fallback_formula_tail];
            try
                model = fitlme(model_data, fallback_formula, ...
                    'FitMethod', 'REML');
                models.(outcome) = model;
                coefficient_tables.(outcome) = model.Coefficients;
                status.Formula(outcome_n) = string(fallback_formula);
                status.Status(outcome_n) = ...
                    "fit: random-intercept fallback";
                warning('CrossChannelMI:MixedModelFallback', ...
                    ['Full LME for %s failed (%s). Used the ' ...
                     'random-intercept fallback.'], ...
                    outcome, exception.message);
            catch fallback_exception
                status.Status(outcome_n) = "failed: " + ...
                    string(fallback_exception.message);
                warning('CrossChannelMI:MixedModel', ...
                    ['LME for %s failed. Full model: %s; ' ...
                     'fallback: %s'], outcome, exception.message, ...
                    fallback_exception.message);
            end
        end
    end
end
end

function figure_handle = local_summary_figure(pooled, fit_data, trends)
figure_handle = figure('Color', 'w', 'Visible', 'on', ...
    'Name', 'Cross-channel delta MI versus mid-LPAG distance', ...
    'Units', 'normalized', 'OuterPosition', [0.03 0.06 0.94 0.86]);
if exist('tiledlayout', 'file') == 2
    layout = tiledlayout(2, 2, 'TileSpacing', 'compact', ...
        'Padding', 'compact');
    axes_handles = [nexttile(layout), nexttile(layout), ...
        nexttile(layout), nexttile(layout)];
else
    layout = [];
    axes_handles = [subplot(2, 2, 1), subplot(2, 2, 2), ...
        subplot(2, 2, 3), subplot(2, 2, 4)];
end
local_scatter_panel(axes_handles(1), pooled, fit_data, trends, ...
    'MI', 'Mutual information (bits)', false);
local_scatter_panel(axes_handles(2), pooled, fit_data, trends, ...
    'MIPercentile', 'MI shuffle percentile', false);
local_scatter_panel(axes_handles(3), pooled, fit_data, trends, ...
    'DeltaMI', '\DeltaMI from reference pair (bits)', true);
local_scatter_panel(axes_handles(4), pooled, fit_data, trends, ...
    'DeltaMIPercentile', ...
    '\DeltaMI percentile from reference pair', true);
overall_title = ['Cross-animal MI versus distance from the varied animal''s ' ...
    'mid-LPAG channel'];
if ~isempty(layout)
    title(layout, overall_title);
elseif exist('sgtitle', 'file') == 2
    sgtitle(overall_title);
end
end

function local_scatter_panel(ax, pooled, fit_data, trends, ...
        outcome, y_label, show_zero)
hold(ax, 'on');
directions = ["ventral", "dorsal"];
colors = [0.00 0.45 0.74; 0.85 0.33 0.10];
for direction_n = 1:2
    direction = directions(direction_n);
    use = fit_data.Direction == direction & ...
        isfinite(fit_data.(outcome));
    outcome_values = fit_data.(outcome);
    scatter(ax, fit_data.SignedDistanceUm(use), ...
        outcome_values(use), 13, colors(direction_n, :), ...
        'filled', 'MarkerFaceAlpha', 0.28, ...
        'DisplayName', local_title_case(direction));

    trend_row = trends.Outcome == string(outcome) & ...
        trends.Direction == direction;
    if any(trend_row) && ...
            isfinite(trends.SlopePer100um(trend_row))
        distance = fit_data.DistanceUm(use);
        if ~isempty(distance)
            x_absolute = linspace(min(distance), max(distance), 100);
            y_fit = trends.Intercept(trend_row) + ...
                trends.SlopePer100um(trend_row) .* x_absolute / 100;
            if direction == "ventral"
                x_plot = -x_absolute;
            else
                x_plot = x_absolute;
            end
            plot(ax, x_plot, y_fit, '-', ...
                'Color', colors(direction_n, :), 'LineWidth', 2, ...
                'HandleVisibility', 'off');
        end
    end
end

reference_use = pooled.IsReferencePair & isfinite(pooled.(outcome));
if any(reference_use)
    pooled_outcome = pooled.(outcome);
    scatter(ax, zeros(sum(reference_use), 1), ...
        pooled_outcome(reference_use), 28, [0.1 0.1 0.1], ...
        'd', 'filled', 'DisplayName', 'Reference pair');
end
local_x_reference(ax);
if show_zero
    local_y_reference(ax);
end
xlabel(ax, ['Signed distance from own mid-LPAG (\mum)' newline ...
    'ventral \leftarrow 0 \rightarrow dorsal']);
ylabel(ax, y_label);
title(ax, local_outcome_title(outcome));
legend(ax, 'Location', 'best', 'Box', 'off');
box(ax, 'off');
end

function local_x_reference(ax)
if exist('xline', 'file') == 2
    xline(ax, 0, ':', 'mid-LPAG', 'Color', [0.25 0.25 0.25], ...
        'HandleVisibility', 'off');
else
    limits = ylim(ax);
    plot(ax, [0 0], limits, ':', 'Color', [0.25 0.25 0.25], ...
        'HandleVisibility', 'off');
end
end

function local_y_reference(ax)
if exist('yline', 'file') == 2
    yline(ax, 0, ':', 'Color', [0.35 0.35 0.35], ...
        'HandleVisibility', 'off');
else
    limits = xlim(ax);
    plot(ax, limits, [0 0], ':', 'Color', [0.35 0.35 0.35], ...
        'HandleVisibility', 'off');
end
end

function value = local_title_case(value)
value = char(value);
value(1) = upper(value(1));
end

function title_text = local_outcome_title(outcome)
switch outcome
    case 'MI'
        title_text = 'Raw MI';
    case 'MIPercentile'
        title_text = 'Shuffle percentile';
    case 'DeltaMI'
        title_text = 'MI change from reference-reference';
    case 'DeltaMIPercentile'
        title_text = 'Percentile change from reference-reference';
    otherwise
        title_text = outcome;
end
end

function local_write_summary(file_name, analysis)
file_id = fopen(file_name, 'w');
if file_id < 0
    error('CrossChannelMI:SummaryFile', ...
        'Could not write %s.', file_name);
end
cleanup = onCleanup(@() fclose(file_id)); %#ok<NASGU>
fprintf(file_id, 'Cross-channel delta mutual-information distance analysis\n');
fprintf(file_id, 'Session files: %d\n', numel(analysis.source_files));
fprintf(file_id, 'Pooled pair rows: %d\n', ...
    height(analysis.pooled_pair_table));
fprintf(file_id, 'Distance-fit rows: %d\n', height(analysis.fit_table));
fprintf(file_id, 'Distance: %s\n', char(analysis.distance_definition));
fprintf(file_id, 'Mixed-model formula: %s\n\n', ...
    char(analysis.model_formula));
for row_n = 1:height(analysis.simple_trends)
    row = analysis.simple_trends(row_n, :);
    fprintf(file_id, ...
        ['%s, %s: n=%d rows, %d traces, %d sessions; ' ...
         'slope/100um=%.6g, 95%% CI [%.6g, %.6g], p=%.6g; %s\n'], ...
        char(row.Outcome), char(row.Direction), row.NRows, row.NTraces, ...
        row.NSessions, row.SlopePer100um, row.SlopeCILower, ...
        row.SlopeCIUpper, row.PValue, char(row.ModelStatus));
end
fprintf(file_id, '\nMixed models:\n');
for row_n = 1:height(analysis.mixed_model_status)
    row = analysis.mixed_model_status(row_n, :);
    fprintf(file_id, '%s: %s\n', ...
        char(row.Outcome), char(row.Status));
end
fprintf(file_id, ['\nInterpretation note: channel rows are repeated spatial ' ...
    'measurements within a probe, not independent animals. Use the mixed ' ...
    'model rather than the simple channel-level p value for pooled ' ...
    'inference.\n']);
end
