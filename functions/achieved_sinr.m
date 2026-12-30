function sinr = achieved_sinr(H, W)
% Compute the signal-to-interference-plus-noise ratio (SINR) of each user.
%
%   sinr = achieved_sinr(H, W)
%
% Inputs
%   H - Noise-normalized channel matrix with one column per user.
%   W - Transmit precoder with the same dimensions as H, one column per stream.
%
% Outputs
%   sinr - K x 1 vector of SINRs on a linear scale.

% Entry (k,j) is the power user k receives from stream j.
gains = abs(H' * W).^2;
signal = diag(gains);
% Remove the desired power before summing the interference in each row.
% Channel normalization sets the noise power in Equation (33) to one.
gains(1:size(gains,1)+1:end) = 0;
sinr = signal ./ (1 + sum(gains,2));
end
