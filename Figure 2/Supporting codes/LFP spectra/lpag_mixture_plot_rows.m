function rows = lpag_mixture_plot_rows(splits)
%LPAG_MIXTURE_PLOT_ROWS  Plot rows for the mid-LPAG center mixtures.
%
% The row fields are the ones plot_region_gaussian_centers reads. Count
% labels say sessions, and bump_height is the FOOOF amplitude stored with
% each center.

if nargin < 1 || isempty(splits)
    rows = struct([]);
    return
end
n_splits = numel(splits);
colors = lines(n_splits);
rows = repmat(empty_plot_row(), n_splits, 1);
for split_n = 1:n_splits
    split = splits(split_n);
    rows(split_n).name = char(string(split.name));
    rows(split_n).n_peaks = split.n_peaks;
    rows(split_n).n_channels = split.n_channels;
    rows(split_n).n_sessions = split.n_sessions;
    rows(split_n).n_counted = split.n_sessions;
    rows(split_n).count_label = 'sessions';
    rows(split_n).histogram_color = colors(split_n, :);
    if isfield(split, 'fit') && isstruct(split.fit)
        rows(split_n).fit = split.fit;
        if isfield(split.fit, 'bump_amplitude') && ...
                numel(split.fit.bump_amplitude) == ...
                numel(split.fit.center_frequencies)
            rows(split_n).bump_height = double(split.fit.bump_amplitude(:));
        else
            rows(split_n).bump_height_note = ...
                'Bump amplitude was not stored with the centers';
        end
    else
        rows(split_n).fit = struct( ...
            'status', 'not fitted', ...
            'center_frequencies', double(split.centers(:)), ...
            'model_selection', table(), ...
            'best_n_components', NaN);
        rows(split_n).bump_height = double(split.amplitudes(:));
        rows(split_n).bump_height_note = '';
    end
end
end

function row = empty_plot_row()
row = struct( ...
    'name', '', ...
    'n_peaks', 0, ...
    'n_channels', 0, ...
    'n_sessions', 0, ...
    'n_counted', 0, ...
    'count_label', 'sessions', ...
    'fit', struct(), ...
    'bump_height', zeros(0, 1), ...
    'bump_height_note', '', ...
    'histogram_color', [0.45 0.45 0.45]);
end
