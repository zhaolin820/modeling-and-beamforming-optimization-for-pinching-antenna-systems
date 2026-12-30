function model = prepare_pass(p, users, scheme)
% Prepare the antenna grid and cache candidate channels for one layout.
%
%   model = prepare_pass(p, users, scheme)
%
% Inputs
%   p      - System and algorithm parameters from para_init.
%   users  - 3 x K matrix of user coordinates in metres, one user per column.
%   scheme - PASS scheme ('CE', 'CP', 'DE' or 'DP').
%
% Outputs
%   model - PASS model with the grid, amplitude coefficients, initial indices and
%           a K x Q response matrix for each waveguide.
%
% 'CE' - Continuous activation with the equal power model
% 'CP' - Continuous activation with the proportional power model
% 'DE' - Discrete activation with the equal power model
% 'DP' - Discrete activation with the proportional power model
%
% Author - Zhaolin Wang

assert(any(strcmp(scheme,{'CE','CP','DE','DP'})), 'Unknown PASS scheme.');
assert(p.N >= p.K && isequal(size(users),[3 p.K]), 'Check the number of users and guides.');
assert(p.height>0 && p.minSpacing>0 && p.depth>0 && p.width>0, 'Invalid geometry.');
assert(p.d0>=0 && p.d0+p.depth<=p.length, 'Initial placement is outside the waveguide.');

%% Candidate positions and power model
% Q is the number of search points for continuous activation or the
% number of available antenna locations for discrete activation.
Q = p.continuousPoints;
if scheme(1)=='D', Q = p.discretePoints; end
assert(Q>=2 && Q==fix(Q), 'At least two grid points are required.');
names = {'equal','proportional'};
[alpha, y] = waveguide_model(p,names{1+(scheme(2)=='P')});
[eta,beta0,betaG] = propagation_constants(p);
grid = (0:Q-1)*p.length/(Q-1);

%% Initial antenna positions
% Snap uniformly spaced positions in [p.d0, p.d0 + p.depth] to the grid.
start = linspace(p.d0,p.d0+p.depth,p.M);
if p.M==1, start = p.d0+p.depth/2; end
q = zeros(p.M,1);
for m = 1:p.M
    [~,q(m)] = min(abs(grid-start(m)));
end
assert(all(diff(grid(q))>=p.minSpacing-1e-12), 'Grid cannot support the initial placement.');
model.scheme = scheme;
model.users = users;
model.grid = grid;
model.alpha = alpha;
% Use the same M starting indices on all N waveguides.
model.initial = repmat(q,1,p.N);
model.response = cell(1,p.N);

%% Candidate channels for Algorithm 1 and Algorithm 3
% Bound the channel magnitude over blocks of grid points to accelerate
% the position search in Algorithm 1.
model.blockSize = 256;
first = 1:model.blockSize:Q;
last = min(first+model.blockSize-1,Q);
for n = 1:p.N
    cross = (y(n)-users(2,:)).^2 + (p.height-users(3,:)).^2;
    dx1 = grid(first)-users(1,:).';
    dx2 = grid(last)-users(1,:).';
    % The farthest endpoint gives the lower bound. The closest point
    % in the block gives the upper bound.
    model.minMag{n} = eta./sqrt(max(dx1.^2,dx2.^2) + cross.');
    model.maxMag{n} = eta./sqrt(max(0,max(dx1,-dx2)).^2 + cross.');
    r = sqrt((grid-users(1,:).').^2 + cross.');
    % Column q contains all K user responses before applying alpha(m).
    model.response{n} = (eta./r) .* exp(1i*(beta0*r + betaG*grid));
end
end
