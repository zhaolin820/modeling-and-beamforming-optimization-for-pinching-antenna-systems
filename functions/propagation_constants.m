function [eta, beta0, betaG] = propagation_constants(p)
% Compute the noise-normalized channel scale and propagation constants.
%
%   [eta, beta0, betaG] = propagation_constants(p)
%
% Inputs
%   p - System and algorithm parameters from para_init.
%
% Outputs
%   eta   - Free-space amplitude factor divided by the noise standard deviation.
%   beta0 - Free-space wavenumber (rad/m).
%   betaG - Propagation constant inside the waveguide (rad/m).

% Use noise power in mW so the normalized noise variance is one
% and the squared precoder norm gives transmit power in mW.
eta = p.c/(4*pi*p.fc) / sqrt(10^(p.noise_dBm/10));
beta0 = 2*pi*p.fc/p.c;
betaG = 2*pi*p.fc*p.nEff/p.c;
end
