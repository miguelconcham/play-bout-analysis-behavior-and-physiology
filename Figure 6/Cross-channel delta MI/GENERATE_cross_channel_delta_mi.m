function result = GENERATE_cross_channel_delta_mi( ...
        session_directory, output_file, options)
%GENERATE_CROSS_CHANNEL_DELTA_MI Estimate one two-animal session.
%
% This is the per-session generator called by
% Estimate_cross_channel_delta_mi.m. It estimates delta power in every LFP
% channel, computes both mid-LPAG cross arms, and saves the session result.

if nargin < 2
    output_file = '';
end
if nargin < 3
    options = struct();
end

result = cross_channel_delta_mi_one_session( ...
    session_directory, output_file, options);
end
