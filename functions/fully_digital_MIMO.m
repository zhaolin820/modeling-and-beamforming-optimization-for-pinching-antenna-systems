function result = fully_digital_MIMO(p,users)
% Evaluate conventional MIMO with one antenna per RF chain.
%
%   result = fully_digital_MIMO(p, users)
%
% Inputs
%   p     - System and algorithm parameters from para_init.
%   users - 3 x K matrix of user coordinates in metres, one user per column.
%
% Outputs
%   result - Design for an N-element array with its channel, digital precoder,
%            total power (mW) and per-user SINRs (dB).
%
% Author - Zhaolin Wang

% The conventional array in Equation (69) uses N fully digital transmit ports.
H = calculate_channel_MIMO(p,users,p.N);
W = optimization_MIMO(p,H);
result = evaluate_design(p,H,W);
result.converged = true;
end
