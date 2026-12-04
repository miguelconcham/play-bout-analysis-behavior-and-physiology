function bump_table = lpag_periodic_bump_table( ...
        play_session_lpag_spectra, spectral_method)
%LPAG_PERIODIC_BUMP_TABLE  FOOOF bumps on the mid-LPAG channel.
%
% Each finite Gaussian center is one periodic bump. The columns are the
% bump mean (center frequency, Hz), its amplitude (height in log10
% power), and its standard deviation (Hz). Those are the FOOOF
% gaussian_params. A saved fit that has only peak_params is converted
% with SD = bandwidth / 2, which is the FOOOF definition of bandwidth.
% The center frequencies are the values used by the pooled Fourier
% mixture in Analyse_play_session_lpag_spectra.m.
%
% Animal is the area-table animal, so recording days of one animal stay
% together. Recording is the Neuropixels folder. spectral_method is
% Fourier unless Welch is requested. SupCol and the other probe regions
% are not in this table: the saved spectra are already the mid-LPAG site.

if nargin < 2 || isempty(spectral_method)
    spectral_method = 'Fourier';
end
method_name = canonical_method_name(spectral_method);
bump_table = empty_bump_table();
if isempty(play_session_lpag_spectra)
    return
end

pieces = cell(numel(play_session_lpag_spectra), 1);
for recording_n = 1:numel(play_session_lpag_spectra)
    pieces{recording_n} = bumps_for_recording( ...
        play_session_lpag_spectra(recording_n), recording_n, method_name);
end
pieces = pieces(~cellfun(@isempty, pieces));
if ~isempty(pieces)
    bump_table = vertcat(pieces{:});
end
end

function peak_table = bumps_for_recording(recording, recording_index, method_name)
peak_table = empty_bump_table();
if ~isfield(recording, 'sessions') || isempty(recording.sessions)
    return
end
animal_id = lpag_animal_name(recording);
if isfield(recording, 'animal_name') && ~isempty(recording.animal_name)
    recording_name = strtrim(char(string(recording.animal_name)));
else
    recording_name = animal_id;
end
channel = field_or_nan(recording, 'lpag_channel');
probe_number = field_or_nan(recording, 'lpag_probe_number');

pieces = cell(numel(recording.sessions), 1);
for session_n = 1:numel(recording.sessions)
    parameters = session_gaussians(recording.sessions(session_n), ...
        method_name, recording_name, session_n);
    if isempty(parameters)
        continue
    end
    n_peaks = size(parameters, 1);
    pieces{session_n} = table( ...
        repmat({animal_id}, n_peaks, 1), ...
        repmat({recording_name}, n_peaks, 1), ...
        repmat(recording_index, n_peaks, 1), ...
        repmat(session_n, n_peaks, 1), ...
        repmat(channel, n_peaks, 1), ...
        repmat(probe_number, n_peaks, 1), ...
        repmat({method_name}, n_peaks, 1), ...
        parameters(:, 1), parameters(:, 2), parameters(:, 3), ...
        'VariableNames', {'Animal', 'Recording', 'RecordingIndex', ...
        'SessionIndex', 'LPAGChannel', 'ProbeNumber', 'Method', ...
        'CenterFrequency', 'Amplitude', 'GaussianSD'});
end
pieces = pieces(~cellfun(@isempty, pieces));
if ~isempty(pieces)
    peak_table = vertcat(pieces{:});
end
end

function parameters = session_gaussians(session, method_name, ...
        recording_name, session_n)
field_name = method_field_name(method_name);
if ~isfield(session, field_name) || ~isstruct(session.(field_name)) || ...
        ~isfield(session.(field_name), 'fooof')
    error('lpagAnimalGaussianCenters:fooof', ...
        '%s session %d has no %s FOOOF fit.', ...
        recording_name, session_n, method_name);
end
fooof_fit = session.(field_name).fooof;
if isfield(fooof_fit, 'gaussian_params') && ...
        ~isempty(fooof_fit.gaussian_params)
    parameters = finite_center_rows(fooof_fit.gaussian_params);
    return
end
if isfield(fooof_fit, 'peak_params') && ~isempty(fooof_fit.peak_params)
    parameters = finite_center_rows(fooof_fit.peak_params);
    parameters(:, 3) = parameters(:, 3) / 2;
    return
end
parameters = zeros(0, 3);
end

function parameters = finite_center_rows(parameters)
if size(parameters, 2) < 3
    error('lpagAnimalGaussianCenters:gaussians', ...
        ['FOOOF periodic parameters need center, amplitude, and ' ...
        'width columns.']);
end
parameters = double(parameters(:, 1:3));
parameters = parameters(isfinite(parameters(:, 1)), :);
end

function name = canonical_method_name(token)
token = strtrim(char(string(token)));
if strcmpi(token, 'Fourier')
    name = 'Fourier';
elseif strcmpi(token, 'Welch')
    name = 'Welch';
else
    error('lpagAnimalGaussianCenters:method', ...
        'spectral_method must be Fourier or Welch.');
end
end

function field_name = method_field_name(method_name)
if strcmp(method_name, 'Fourier')
    field_name = 'fourier';
else
    field_name = 'welch';
end
end

function value = field_or_nan(recording, field_name)
value = NaN;
if isfield(recording, field_name) && ~isempty(recording.(field_name))
    value = double(recording.(field_name));
end
end

function bump_table = empty_bump_table()
bump_table = table(cell(0, 1), cell(0, 1), zeros(0, 1), zeros(0, 1), ...
    zeros(0, 1), zeros(0, 1), cell(0, 1), zeros(0, 1), zeros(0, 1), ...
    zeros(0, 1), ...
    'VariableNames', {'Animal', 'Recording', 'RecordingIndex', ...
    'SessionIndex', 'LPAGChannel', 'ProbeNumber', 'Method', ...
    'CenterFrequency', 'Amplitude', 'GaussianSD'});
end
