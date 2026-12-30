% Fig. 10. Transmit power versus the total number of antennas.

%% Simulation parameters
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
para = para_init();
antenna_count = 10:10:50;         % Total number of antennas (M times N)

% PASS schemes
% 'CE' - Continuous activation with the equal power model
% 'CP' - Continuous activation with the proportional power model
% 'DE' - Discrete activation with the equal power model
% 'DP' - Discrete activation with the proportional power model
%
% Benchmark
% 'HY' - Massive MIMO with sub-connected hybrid beamforming
schemes = {'CE','CP','DE','DP','HY'};

%% Common user layouts and power samples
users = generate_user_location(para);
num = size(users,3);
power = nan(numel(antenna_count), numel(schemes), num);
margin = nan(size(power));
converged = false(size(power));

%% Vary the antenna count with N RF chains
for i = 1:numel(antenna_count)
    p = para;
    % M is the number of pinching antennas per waveguide in PASS
    % and the number of antennas per subarray in massive MIMO.
    p.M = antenna_count(i)/p.N;
    assert(p.M == fix(p.M), 'Use a multiple of the number of waveguides.');
    for j = 1:num
        [power(i,:,j), margin(i,:,j), converged(i,:,j)] = ...
            transmit_power(p, users(:,:,j), j, schemes);
        if mod(j,10)==0 || j==num
            fprintf('Fig. 10   %d antennas   Layout %d/%d\n', antenna_count(i), j, num);
        end
    end
end

%% Average transmit power over user layouts
result = power_results(10, para, antenna_count, 'Total number of antennas', ...
    schemes, power, margin, converged);
save_figure(result);
