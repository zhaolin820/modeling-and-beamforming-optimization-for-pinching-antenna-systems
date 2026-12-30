% Fig. 8. Transmit power versus the common SINR target.

%% Simulation parameters
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
para = para_init();
SINR_dB = 5:5:25;                 % Common SINR targets for all users (dB)

% PASS schemes
% 'CE' - Continuous activation with the equal power model
% 'CP' - Continuous activation with the proportional power model
% 'DE' - Discrete activation with the equal power model
% 'DP' - Discrete activation with the proportional power model
%
% Benchmarks
% 'HY' - Massive MIMO with sub-connected hybrid beamforming
% 'FD' - Conventional MIMO with fully digital beamforming
schemes = {'CE','CP','DE','DP','HY','FD'};

%% Common user layouts and power samples
users = generate_user_location(para);
num = size(users,3);
% Rows index the sweep values, columns index the schemes, and pages index layouts.
power = nan(numel(SINR_dB), numel(schemes), num);
margin = nan(size(power));
converged = false(size(power));

%% Evaluate all SINR targets for each layout
for j = 1:num
    [power(:,:,j), margin(:,:,j), converged(:,:,j)] = ...
        transmit_power(para, users(:,:,j), j, schemes, SINR_dB);
    fprintf('Fig. 8   Layout %d/%d\n', j, num);
end

%% Average transmit power over user layouts
result = power_results(8, para, SINR_dB, 'SINR target (dB)', ...
    schemes, power, margin, converged);
save_figure(result);
