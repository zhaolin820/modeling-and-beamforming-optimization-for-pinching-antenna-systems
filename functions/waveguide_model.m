function [alpha, y] = waveguide_model(p, powerModel)
% Calculate the radiation amplitudes and waveguide locations.
%
%   [alpha, y] = waveguide_model(p, powerModel)
%
% Inputs
%   p          - System and algorithm parameters from para_init.
%   powerModel - 'equal' for equal radiated power or 'proportional' for a fixed
%                fraction of the remaining guided power.
%
% Outputs
%   alpha - M x 1 vector of radiated amplitude coefficients in antenna order.
%   y     - 1 x N vector of waveguide coordinates along the y-axis (m).
%
% The sum of alpha(m)^2 over a waveguide equals p.radiatedFraction.
%
% Author - Zhaolin Wang

assert(p.radiatedFraction > 0 && p.radiatedFraction <= 1, 'Invalid radiated power fraction.');
switch lower(powerModel)
    case 'equal'
        % Each antenna radiates the same fraction of the input power.
        alpha = sqrt(p.radiatedFraction/p.M) * ones(p.M,1);
    case 'proportional'
        % remaining is the fraction of incident power left after one antenna.
        % Its square root gives the corresponding amplitude ratio.
        remaining = (1-p.radiatedFraction)^(1/p.M);
        alpha = sqrt(1-remaining) * sqrt(remaining).^(0:p.M-1).';
    otherwise
        error('Unknown power model: %s.', powerModel);
end
% Space the guides uniformly across the width and leave a gap at each edge.
y = (1:p.N)*(p.width/(p.N+1)) - p.width/2;
end
