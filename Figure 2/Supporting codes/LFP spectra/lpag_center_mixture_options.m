function options = lpag_center_mixture_options(options)
%LPAG_CENTER_MIXTURE_OPTIONS  Settings for the mid-LPAG center mixture.
%
% The mixture search matches Analyse_play_session_lpag_spectra.m.
% BIC chooses among at most 10 Gaussians, with 50 restarts, a covariance
% ridge of 1e-4, and the same effective-membership rule. The cap stays
% at 10 so a per-animal or leave-one-out fit searches the same counts as
% the pooled mid-LPAG result. delta_band is the 1-4 Hz band used for the
% delta summaries in that script. threshold_hz is the 8 Hz cutoff used
% there for a distinct low-frequency cluster.

if nargin < 1 || isempty(options)
    options = struct();
end
options = fill_lpag_option(options, 'delta_band', [1 4]);
options = fill_lpag_option(options, 'threshold_hz', 8);
options = fill_lpag_option(options, 'minimum_component_weight', 0.05);
options = fill_lpag_option(options, 'minimum_ashman_d', 2);
options = fill_lpag_option(options, 'minimum_bic_improvement', 10);
options = fill_lpag_option(options, 'progress_label', '');
if ~isfield(options, 'mixture') || isempty(options.mixture)
    options.mixture = struct();
end
mixture = options.mixture;
mixture = fill_lpag_option(mixture, 'selection_criterion', 'BIC');
mixture = fill_lpag_option(mixture, 'max_components', 10);
mixture = fill_lpag_option(mixture, 'replicates', 50);
mixture = fill_lpag_option(mixture, 'large_sample_centers', inf);
mixture = fill_lpag_option(mixture, 'large_sample_replicates', ...
    mixture.replicates);
mixture = fill_lpag_option(mixture, 'max_iter', 2000);
mixture = fill_lpag_option(mixture, 'regularization', 1e-4);
mixture = fill_lpag_option(mixture, ...
    'minimum_observations_per_component', 5);
mixture = fill_lpag_option(mixture, 'minimum_effective_membership', 3);
mixture = fill_lpag_option(mixture, 'random_seed', 1);
mixture = fill_lpag_option(mixture, 'slow_run_seconds', 10 * 3600);
options.mixture = mixture;

delta_band = double(options.delta_band(:).');
if numel(delta_band) ~= 2 || ~all(isfinite(delta_band)) || ...
        delta_band(2) < delta_band(1)
    error('lpagAnimalGaussianCenters:delta', ...
        'delta_band must be [low high] in Hz.');
end
options.delta_band = delta_band;
if ~isscalar(options.threshold_hz) || ~isfinite(options.threshold_hz)
    error('lpagAnimalGaussianCenters:threshold', ...
        'threshold_hz must be a finite frequency in Hz.');
end
if options.minimum_component_weight <= 0 || ...
        options.minimum_component_weight > 1 || ...
        ~isfinite(options.minimum_component_weight)
    error('lpagAnimalGaussianCenters:weight', ...
        'minimum_component_weight must lie in (0, 1].');
end
if ~isfinite(options.minimum_ashman_d) || options.minimum_ashman_d < 0 || ...
        ~isfinite(options.minimum_bic_improvement)
    error('lpagAnimalGaussianCenters:separation', ...
        ['minimum_ashman_d must be non-negative and ' ...
        'minimum_bic_improvement must be finite.']);
end
end

function options = fill_lpag_option(options, name, default_value)
if ~isfield(options, name) || isempty(options.(name))
    options.(name) = default_value;
end
end
