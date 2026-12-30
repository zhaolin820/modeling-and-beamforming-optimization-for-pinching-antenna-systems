function [H, Lambda] = calculate_channel_PASS(p, users, theta, alpha)
% Calculate the effective channel of the pinching-antenna system.
%
%   [H, Lambda] = calculate_channel_PASS(p, users, theta, alpha)
%
% Inputs
%   p     - System and algorithm parameters from para_init.
%   users - 3 x K matrix of user coordinates in metres, one user per column.
%   theta - M x N matrix of antenna positions (m). Entry (m,n) is the x-coordinate
%           of antenna m on waveguide n.
%   alpha - M x 1 vector of radiated amplitude coefficients in antenna order.
%
% Outputs
%   H      - N x K noise-normalized effective channel. H' * W is the K x K matrix
%            of gains from data streams to users.
%   Lambda - N x K x M array. Lambda(:,:,m) is the normalized contribution
%            Phi_m(X) in Equation (40).
%
% Author - Zhaolin Wang

[eta,beta0,betaG] = propagation_constants(p);
% Only y is used here. The antenna amplitudes come from the input alpha.
[~,y] = waveguide_model(p,'equal');
alpha = alpha(:);
assert(isequal(size(theta),[p.M p.N]) && numel(alpha)==p.M, 'Invalid antenna dimensions.');
lateral = (y.'-users(2,:)).^2 + (p.height-users(3,:)).^2;
Lambda = complex(zeros(p.N,p.K,p.M));
for m = 1:p.M
    x = theta(m,:).';
    % Distance from antenna m on each waveguide to every user, Equation (30).
    r = sqrt((x-users(1,:)).^2 + lateral);
    % Combine the free-space and in-waveguide phases in Equation (40).
    Lambda(:,:,m) = (eta*alpha(m)./r) .* exp(1i*(beta0*r + betaG*x));
end
% Sum the M contributions on each waveguide as in Equation (39).
H = sum(Lambda,3);
end
