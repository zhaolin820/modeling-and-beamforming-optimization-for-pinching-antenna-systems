function H = calculate_channel_MIMO(p,users,ports)
% Generate the channel of a fixed uniform linear array for the MIMO benchmarks.
%
%   H = calculate_channel_MIMO(p, users, ports)
%
% Inputs
%   p     - System and algorithm parameters from para_init.
%   users - 3 x K matrix of user coordinates in metres, one user per column.
%   ports - Number of antenna elements, N for conventional MIMO or N times M for
%           massive MIMO.
%
% Outputs
%   H - ports x K noise-normalized channel matrix, one column per user.
%
% Author - Zhaolin Wang

[eta,beta0] = propagation_constants(p);
% Center the array at (0, 0, p.height) and space its elements by half
% a wavelength along the y-axis.
y = ((0:ports-1).' - (ports-1)/2) * p.c/(2*p.fc);
r = sqrt(users(1,:).^2 + (y-users(2,:)).^2 + (p.height-users(3,:)).^2);
H = (eta./r).*exp(1i*beta0*r);
end
