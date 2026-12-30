function users = generate_user_location(p, ids, offset)
% Generate random user positions in the service area.
%
%   users = generate_user_location(p)
%   users = generate_user_location(p, ids, offset)
%
% Inputs
%   p      - System and algorithm parameters from para_init.
%   ids    - Optional layout indices. Omit or use [] for all layouts.
%   offset - Near edge of the user region along x (m). The default is p.d0.
%
% Outputs
%   users - 3 x K x number of layouts array of x, y and z coordinates (m).
%
% Author - Zhaolin Wang

if nargin < 3, offset = p.d0; end

validateattributes(p.numSamples,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(p.minUserSpacing,{'numeric'},{'scalar','real','nonnegative','finite'});
span = (p.K-1)*p.minUserSpacing;
assert(p.width > span, ...
    'Random layouts require width > (K-1)*minUserSpacing.');

if ~isempty(p.sampleSeed)
    validateattributes(p.sampleSeed,{'numeric'},{'scalar','integer','>=',0,'<',2^32});
    state = rng;
    restore = onCleanup(@() rng(state)); %#ok<NASGU>
    rng(double(p.sampleSeed),'twister');
end

users = zeros(3,p.K,p.numSamples);
if p.minUserSpacing == 0
    % Draw user positions independently when no minimum spacing is required.
    u = rand(2,p.K,p.numSamples);
    users(1,:,:) = offset + p.depth*u(1,:,:);
    users(2,:,:) = p.width*(u(2,:,:)-0.5);
else
    for j = 1:p.numSamples
        % Redraw the entire layout if any two users are too close along y.
        for attempt = 1:1000
            y = p.width*rand(1,p.K) - p.width/2;
            x = offset + p.depth*rand(1,p.K);
            separated = all(diff(sort(y)) >= p.minUserSpacing);
            if separated, break; end
        end
        if ~separated
            % For tightly packed users, sample the same conditional
            % distribution by reserving one gap between adjacent ranks.
            [v,order] = sort(rand(1,p.K));
            y(order) = (p.width-span)*v - p.width/2 + (0:p.K-1)*p.minUserSpacing;
        end
        users(1,:,j) = x;
        users(2,:,j) = y;
    end
end

if nargin >= 2 && ~isempty(ids)
    validateattributes(ids,{'numeric'},{'vector','integer','positive','<=',size(users,3)});
    users = users(:,:,ids);
end
end
