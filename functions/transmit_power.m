function [power, margin, converged] = transmit_power(para, users, id, schemes, targets_dB)
% Compare transmit power and SINR feasibility for a single user layout.
%
%   [power, margin, converged] = transmit_power(para, users, id, schemes, targets_dB)
%
% Inputs
%   para       - System and algorithm parameters from para_init.
%   users      - 3 x K matrix of user coordinates in metres, one user per column.
%   id         - Layout index used to seed the hybrid MIMO initialization.
%   schemes    - Cell array of scheme codes as defined in beamforming.
%   targets_dB - Common SINR targets in dB. The default is para.target_dB.
%
% Outputs
%   power     - Total transmit power (mW).
%   margin    - Minimum achieved SINR minus the target (dB).
%   converged - Logical convergence flag for each design.
%
% All outputs have one row per SINR target and one column per scheme.

if nargin < 5, targets_dB = para.target_dB; end
power = nan(numel(targets_dB), numel(schemes));
margin = nan(size(power));
converged = false(size(power));
for k = 1:numel(schemes)
    a = beamforming(para, users, id, schemes{k}, targets_dB);
    power(:,k) = [a.power_mW].';
    margin(:,k) = [a.margin_dB].';
    converged(:,k) = [a.converged].';
end
end
