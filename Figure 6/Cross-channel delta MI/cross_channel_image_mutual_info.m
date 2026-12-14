function value = cross_channel_image_mutual_info(first_image, second_image, n_bins)
%CROSS_CHANNEL_IMAGE_MUTUAL_INFO Histogram mutual information in bits.
%
% The two inputs are treated as paired images: corresponding finite pixels
% are pooled, discretized into equal-width bins independently for each
% image, and used to estimate
%
%   sum(p(x,y) * log2(p(x,y) / (p(x) * p(y)))).
%
% This local implementation makes the cross-channel analysis independent of
% the image_mutual_info helper used by the original Figure 6 scripts.

if nargin < 3 || isempty(n_bins)
    n_bins = 50;
end
if ~isequal(size(first_image), size(second_image))
    error('CrossChannelMI:ImageSize', ...
        'The two MI inputs must have identical dimensions.');
end
if ~isscalar(n_bins) || ~isfinite(n_bins) || n_bins < 2 || ...
        n_bins ~= round(n_bins)
    error('CrossChannelMI:BinCount', ...
        'n_bins must be an integer greater than one.');
end

% Prefer the original Figure 6 helper when it is available on the user's
% MATLAB path. The implementation below is the self-contained equivalent
% used by tests and by installations that do not carry that helper.
if exist('image_mutual_info', 'file') == 2
    value = image_mutual_info(first_image, second_image, n_bins);
    return
end

x = double(first_image(:));
y = double(second_image(:));
keep = isfinite(x) & isfinite(y);
x = x(keep);
y = y(keep);
if numel(x) < 2 || max(x) == min(x) || max(y) == min(y)
    value = NaN;
    return
end

x_edges = local_edges(x, n_bins);
y_edges = local_edges(y, n_bins);
x_bin = discretize(x, x_edges);
y_bin = discretize(y, y_edges);
keep = isfinite(x_bin) & isfinite(y_bin);
if ~any(keep)
    value = NaN;
    return
end

joint_count = accumarray([x_bin(keep), y_bin(keep)], 1, ...
    [n_bins, n_bins], @sum, 0);
joint_probability = joint_count ./ sum(joint_count(:));
x_probability = sum(joint_probability, 2);
y_probability = sum(joint_probability, 1);
independent_probability = x_probability * y_probability;
occupied = joint_probability > 0 & independent_probability > 0;
value = sum(joint_probability(occupied) .* ...
    log2(joint_probability(occupied) ./ ...
    independent_probability(occupied)));
end

function edges = local_edges(values, n_bins)
lower = min(values);
upper = max(values);
edges = linspace(lower, upper, n_bins + 1);
% DISCRETIZE includes the right edge of the final bin. Expanding by a tiny
% amount also protects older MATLAB releases from round-off at the limits.
padding = max(eps(max(abs([lower upper]))), realmin('double'));
edges(1) = edges(1) - padding;
edges(end) = edges(end) + padding;
end
