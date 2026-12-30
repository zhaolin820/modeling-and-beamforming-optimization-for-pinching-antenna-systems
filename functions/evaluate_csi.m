function values = evaluate_csi(p,design,errors,id,bounds)
% Evaluate a fixed beamforming design under channel estimation errors.
%
%   values = evaluate_csi(p, design, errors, id, bounds)
%
% Inputs
%   p      - System and algorithm parameters from para_init.
%   design - Beamforming design computed on the estimated channel.
%   errors - Error directions from generate_channel_error, indexed by
%            antenna port, user and layout.
%   id     - Index of the user layout.
%   bounds - Per-user error bounds in Equation (71) after noise normalization.
%
% Outputs
%   values - Column vector of mean linear SINRs over the K users, one value per
%            error bound.
%
% Author - Zhaolin Wang

%% Free-space channel errors
% PASS has M antenna ports per waveguide before the in-waveguide mapping.
isPass = isfield(design,'theta');
ports = size(design.H,1);
if isPass, ports = p.M*p.N; end
assert(ports<=size(errors,1) && p.K==size(errors,2), ...
    'Channel error dimensions do not match the antenna ports and users.');
E = errors(1:ports,:,id);
% Scale all columns by the largest user norm to preserve their relative
% magnitudes. A unit bound then holds for every user.
scale = max(sqrt(sum(abs(E).^2,1)));
assert(isfinite(scale) && scale>0, 'Invalid channel error directions.');
E = E/scale;

%% Map the PASS errors to the effective channel
if isPass
    [~,~,betaG] = propagation_constants(p);
    phase = exp(1i*betaG*design.theta);
    % Group the M ports on each waveguide within each user column.
    % Apply the in-waveguide amplitudes and phases in G' to obtain
    % one effective error per waveguide and user.
    alpha = design.alpha(:);
    columnNorms = sqrt(sum(abs(E).^2,1));
    E = reshape(E,p.M,p.N,p.K);
    E = reshape(sum((alpha.*phase).*E,1),p.N,p.K);
    % The mapping cannot amplify a user error by more than norm(alpha).
    assert(all(sqrt(sum(abs(E).^2,1)) <= norm(alpha)*columnNorms + 1e-12), ...
        'The effective error exceeds the waveguide gain bound.');
end

%% Average the linear SINRs for each error bound
% Keep the estimated-channel precoder fixed on every perturbed channel.
values = zeros(numel(bounds),1);
for i = 1:numel(bounds)
    actual = design.H + bounds(i)*E;
    values(i) = mean(achieved_sinr(actual,design.W));
end
end
