function design = beamforming(para, users, id, scheme, targets_dB)
% Select a PASS or MIMO design for one user layout.
%
%   design = beamforming(para, users, id, scheme, targets_dB)
%
% Inputs
%   para       - System and algorithm parameters from para_init.
%   users      - 3 x K matrix of user coordinates in metres, one user per column.
%   id         - Layout index used for the hybrid MIMO initialization.
%   scheme     - One of the six scheme codes listed below.
%   targets_dB - Common SINR targets in dB. The default is para.target_dB.
%
% Outputs
%   design - One structure per target with the channel H, precoder W, power in mW,
%            SINRs in dB and scheme-specific variables.
%
% PASS schemes
% 'CE' - Continuous activation with the equal power model
% 'CP' - Continuous activation with the proportional power model
% 'DE' - Discrete activation with the equal power model
% 'DP' - Discrete activation with the proportional power model
%
% Benchmarks
% 'HY' - Massive MIMO with sub-connected hybrid beamforming
% 'FD' - Conventional MIMO with fully digital beamforming
%
% Author - Zhaolin Wang

if nargin < 5, targets_dB = para.target_dB; end
if any(strcmp(scheme, {'CE','CP','DE','DP'}))
    % PASS uses a common initial placement for the requested targets.
    design = joint_optimization(para, users, scheme, targets_dB);
    return
end
% Design the appropriate fixed-array precoder for each target.
for k = 1:numel(targets_dB)
    para.target_dB = targets_dB(k);
    switch scheme
        case 'HY'
            design(k) = optimization_mMIMO(para, users, id); %#ok<AGROW>
        case 'FD'
            design(k) = fully_digital_MIMO(para, users); %#ok<AGROW>
        otherwise
            error('Unknown scheme %s.', scheme);
    end
end
end
