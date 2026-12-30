% Fig. 9. Transmit power versus the distance to the user region.

%% Simulation parameters
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
para = para_init();
distance = 5:5:30;                % Distance d0 from x = 0 to the near edge (m)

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

%% Power samples for each distance, scheme and layout
relativeUsers = generate_user_location(para, [], 0);
num = size(relativeUsers,3);
power = nan(numel(distance), numel(schemes), num);
margin = nan(size(power));
converged = false(size(power));

%% Move the user region along the waveguides
for i = 1:numel(distance)
    p = para;
    p.d0 = distance(i);
    % Translate the same user layouts so the near edge is at x = d0.
    users = relativeUsers;
    users(1,:,:) = p.d0 + relativeUsers(1,:,:);
    for j = 1:num
        [power(i,:,j), margin(i,:,j), converged(i,:,j)] = ...
            transmit_power(p, users(:,:,j), j, schemes);
        if mod(j,10)==0 || j==num
            fprintf('Fig. 9   d0 = %g m   Layout %d/%d\n', p.d0, j, num);
        end
    end
end

%% Average transmit power over user layouts
result = power_results(9, para, distance, 'Distance d_0 (m)', ...
    schemes, power, margin, converged);
save_figure(result);
