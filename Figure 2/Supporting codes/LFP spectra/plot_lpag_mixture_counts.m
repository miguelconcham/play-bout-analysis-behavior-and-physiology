function figure_handle = plot_lpag_mixture_counts(summary, group_noun)
%PLOT_LPAG_MIXTURE_COUNTS  Selected Gaussian count for each split.
%
% Blue bars have a selected component whose mean is in the delta band.
% Gray bars were fit and have no delta component. Red bars were not fit.

if nargin < 2 || isempty(group_noun)
    group_noun = 'animal';
end
group_noun = char(string(group_noun));
figure_handle = figure('Name', ...
    'Mid-LPAG Gaussian-center mixture counts', 'Color', 'w', ...
    'Position', [80 80 1100 420]);
if isempty(summary) || height(summary) == 0
    axis off
    text(0.5, 0.5, 'No mixture summary to plot.', ...
        'HorizontalAlignment', 'center');
    return
end
per_group = strcmp(summary.Kind, 'per_animal') | ...
    strcmp(summary.Kind, 'per_recording');
left_out = strcmp(summary.Kind, 'leave_one_out');
subplot(1, 2, 1)
draw_count_bars(summary(per_group, :), sprintf('Per %s', group_noun));
subplot(1, 2, 2)
draw_count_bars(summary(left_out, :), ...
    sprintf('Leave one %s out', group_noun));
end

function draw_count_bars(block, panel_title)
if isempty(block) || height(block) == 0
    axis off
    text(0.5, 0.5, ['No ', panel_title, ' fits.'], ...
        'HorizontalAlignment', 'center', 'Interpreter', 'none');
    title(panel_title, 'Interpreter', 'none')
    return
end
hold on
legend_handles = gobjects(0, 1);
legend_labels = {};
seen = struct('delta', false, 'other', false, 'skipped', false);
for row_n = 1:height(block)
    [bar_value, face_color, legend_name] = bar_style(block(row_n, :));
    bar_handle = bar(row_n, bar_value, 0.7, ...
        'FaceColor', face_color, 'EdgeColor', 'none');
    if ~seen.(legend_name)
        legend_handles(end + 1, 1) = bar_handle; %#ok<AGROW>
        legend_labels{end + 1} = legend_text(legend_name); %#ok<AGROW>
        seen.(legend_name) = true;
    end
end
xlim([0.4, height(block) + 0.6])
ylabel('Gaussians selected by BIC')
title(panel_title, 'Interpreter', 'none')
xticks(1:height(block))
xticklabels(block.Split)
xtickangle(30)
grid on
box off
if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best')
end
end

function [bar_value, face_color, legend_name] = bar_style(row)
best_n = row.BestNComponents;
fitted = strcmp(char(string(row.Status)), 'fitted') && isfinite(best_n);
if ~fitted
    bar_value = 0;
    face_color = [0.75 0.25 0.25];
    legend_name = 'skipped';
    return
end
bar_value = best_n;
if islogical(row.HasDeltaComponent) && row.HasDeltaComponent
    face_color = [0.16 0.42 0.75];
    legend_name = 'delta';
else
    face_color = [0.65 0.65 0.65];
    legend_name = 'other';
end
end

function label = legend_text(legend_name)
switch legend_name
    case 'delta'
        label = 'Delta component';
    case 'other'
        label = 'No delta component';
    otherwise
        label = 'Not fitted';
end
end
