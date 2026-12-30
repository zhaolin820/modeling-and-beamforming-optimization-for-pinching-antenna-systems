function [result,zf] = joint_optimization(p,users,scheme,targets_dB)
% Solve the joint beamforming problem for one or more common SINR targets.
%
%   [result, zf] = joint_optimization(p, users, scheme, targets_dB)
%
% Inputs
%   p          - System and algorithm parameters from para_init.
%   users      - 3 x K matrix of user coordinates in metres, one user per column.
%   scheme     - PASS scheme ('CE', 'CP', 'DE' or 'DP').
%   targets_dB - Common SINR targets in dB. The default is p.target_dB.
%
% Outputs
%   result - One penalty solution per target, including the antenna positions,
%            precoder, power in mW and SINRs in dB.
%   zf     - Corresponding zero-forcing (ZF) solutions used to initialize
%            Algorithm 2.
%
% 'CE' - Continuous activation with the equal power model
% 'CP' - Continuous activation with the proportional power model
% 'DE' - Discrete activation with the equal power model
% 'DP' - Discrete activation with the proportional power model
%
% Author - Zhaolin Wang

if nargin<4, targets_dB = p.target_dB; end
model = prepare_pass(p,users,scheme);

%% Initial antenna positions from Algorithm 3
p.target_dB = targets_dB(1);
start = optimization_PASS_ZF(p,model);

%% Joint beamforming for each target
% All users share one target, so changing it scales the ZF objective in
% Equation (64a) without changing the ranking of antenna positions.
for i = 1:numel(targets_dB)
    p.target_dB = targets_dB(i);
    scale = 10^((p.target_dB-targets_dB(1))/10);
    zf(i) = start; %#ok<AGROW>
    if i>1
        % Scale the ZF power by the ratio of linear targets and W by its square root.
        zf(i).W = sqrt(scale)*start.W;
        zf(i).power_mW = scale*start.power_mW;
        zf(i).history_mW = scale*start.history_mW;
        zf(i).sinr_dB = 10*log10(achieved_sinr(start.H,zf(i).W));
        zf(i).margin_dB = min(zf(i).sinr_dB)-p.target_dB;
        assert(zf(i).margin_dB>=-p.sinrTolerance_dB,'Infeasible ZF scaling.');
    end
    % Start each penalty optimization from the same set of ZF positions.
    design = optimization_PASS(p,model,start.indices);
    design.scheme = scheme;
    design.alpha = model.alpha;
    design.converged = design.converged && start.converged;
    result(i) = design; %#ok<AGROW>
end
end
