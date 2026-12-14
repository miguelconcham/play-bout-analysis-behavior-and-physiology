function result = fit_lpag_center_mixture( ...
        centers, amplitudes, gaussian_sds, frequency_limits, options)
%FIT_LPAG_CENTER_MIXTURE  BIC mixture on mid-LPAG bump means.
%
% centers, amplitudes, and gaussian_sds describe the same FOOOF bumps.
% The mixture is fit to the center frequencies only, using the mid-LPAG
% search in lpag_center_mixture_options. Amplitude and Gaussian SD are
% kept so each selected component can be described by the bumps assigned
% to it as well as by the mixture mean and standard deviation.

if nargin < 5 || isempty(options)
    options = struct();
end
options = lpag_center_mixture_options(options);
centers = double(centers(:));
amplitudes = double(amplitudes(:));
gaussian_sds = double(gaussian_sds(:));
if numel(amplitudes) ~= numel(centers) || ...
        numel(gaussian_sds) ~= numel(centers)
    error('lpagAnimalGaussianCenters:bumps', ...
        ['Each bump needs a center frequency, an amplitude, and a ' ...
        'Gaussian SD.']);
end
finite_center = isfinite(centers);
centers = centers(finite_center);
amplitudes = amplitudes(finite_center);
gaussian_sds = gaussian_sds(finite_center);

mixture_options = options.mixture;
mixture_options.progress_label = char(string(options.progress_label));
result = fit_gaussian_center_mixture( ...
    centers, frequency_limits, mixture_options);
result.bump_amplitude = amplitudes;
result.bump_gaussian_sd = gaussian_sds;
result = annotate_lpag_center_mixture(result, options);
end
