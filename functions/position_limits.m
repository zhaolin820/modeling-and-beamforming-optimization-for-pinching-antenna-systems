function [lo,hi] = position_limits(p, grid, q, m, n)
% Find the feasible grid interval for one pinching antenna.
%
%   [lo, hi] = position_limits(p, grid, q, m, n)
%
% Inputs
%   p    - System and algorithm parameters from para_init.
%   grid - Candidate x-coordinates in metres, including both waveguide endpoints.
%   q    - M x N matrix of current grid indices.
%   m    - Antenna index on the selected waveguide.
%   n    - Waveguide index.
%
% Outputs
%   lo - First feasible grid index, inclusive.
%   hi - Last feasible grid index, inclusive.

last = numel(grid);
step = p.length/(last-1);
% Convert the minimum spacing to whole grid steps. The 1e-12 m tolerance
% matches the initial placement check at a grid boundary.
minSteps = max(1,ceil((p.minSpacing-1e-12)/step));
lo = 1;
hi = last;
% Each existing neighbor limits one end of the search interval.
if m > 1
    lo = q(m-1,n) + minSteps;
end
if m < p.M
    hi = q(m+1,n) - minSteps;
end
if lo > hi
    error('PASS:NoCandidate','No feasible candidate on guide %d at antenna %d.',n,m);
end
end
