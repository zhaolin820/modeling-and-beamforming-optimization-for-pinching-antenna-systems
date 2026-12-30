% Fig. 7. Transmit power of the penalty and zero-forcing (ZF) algorithms.

%% Simulation parameters
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
para = para_init();
SINR_dB = 5:5:25;                 % Common SINR targets for all users (dB)
antenna_count = [10 50];          % Total number of pinching antennas (M times N)

% PASS schemes
% 'CE' - Continuous activation with the equal power model
% 'CP' - Continuous activation with the proportional power model
% 'DE' - Discrete activation with the equal power model
% 'DP' - Discrete activation with the proportional power model
schemes = {'CE','CP','DE','DP'};

%% Common user layouts and power samples
users = generate_user_location(para);
num = size(users,3);
n = numel(schemes);
% Store one power matrix per layout, with a row for each SINR target.
power = nan(numel(SINR_dB), 2*n*numel(antenna_count), num);
margin = nan(size(power));
converged = false(size(power));
series = cell(1, size(power,2));

%% Compare Algorithms 2 and 3 for each antenna count
for i = 1:numel(antenna_count)
    p = para;
    p.M = antenna_count(i)/p.N;
    assert(p.M == fix(p.M), 'Use a multiple of the number of waveguides.');
    for k = 1:n
        % Group the n penalty curves and n ZF curves by antenna count.
        % For example, N10_CE and N10_ZCE use 10 antennas and the CE scheme.
        c = 2*n*(i-1) + k;
        series{c}   = sprintf('N%d_%s', antenna_count(i), schemes{k});
        series{c+n} = sprintf('N%d_Z%s', antenna_count(i), schemes{k});
        for j = 1:num
            [design, initial] = joint_optimization(p, users(:,:,j), schemes{k}, SINR_dB);
            power(:,c,j)       = [design.power_mW].';
            power(:,c+n,j)     = [initial.power_mW].';
            margin(:,c,j)      = [design.margin_dB].';
            margin(:,c+n,j)    = [initial.margin_dB].';
            converged(:,c,j)   = [design.converged].';
            converged(:,c+n,j) = [initial.converged].';
            if mod(j,10)==0 || j==num
                fprintf('Fig. 7   %d antennas   %s   Layout %d/%d\n', ...
                    antenna_count(i), schemes{k}, j, num);
            end
        end
    end
end

%% Average transmit power over user layouts
result = power_results(7, para, SINR_dB, 'SINR target (dB)', ...
    series, power, margin, converged);
result.totalAntennas = antenna_count;
save_figure(result);
