% Fig. 11. Transmit power versus the density of discrete antenna positions.

%% Simulation parameters
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
para = para_init();
density = 2.5*2.^(0:7);           % Available discrete positions per metre

% PASS schemes
% 'CE' - Continuous activation with the equal power model
% 'CP' - Continuous activation with the proportional power model
% 'DE' - Discrete activation with the equal power model
% 'DP' - Discrete activation with the proportional power model
schemes = {'CE','CP','DE','DP'};

%% Common user layouts and power samples
users = generate_user_location(para);
num = size(users,3);
power = nan(numel(density), numel(schemes), num);
margin = nan(size(power));
converged = false(size(power));

%% Compare continuous and discrete activation
for j = 1:num
    % Solve CE and CP once per layout and reuse them at every density.
    [P, gap, ok] = transmit_power(para, users(:,:,j), j, schemes(1:2));
    power(:,1:2,j) = repmat(P, numel(density), 1);
    margin(:,1:2,j) = repmat(gap, numel(density), 1);
    converged(:,1:2,j) = repmat(ok, numel(density), 1);
    % Recompute DE and DP each time the set of available positions changes.
    for i = 1:numel(density)
        p = para;
        % Include both endpoints of the waveguide.
        p.discretePoints = 1 + round(density(i)*p.length);
        [power(i,3:4,j), margin(i,3:4,j), converged(i,3:4,j)] = ...
            transmit_power(p, users(:,:,j), j, schemes(3:4));
    end
    fprintf('Fig. 11   Layout %d/%d\n', j, num);
end

%% Average transmit power over user layouts
result = power_results(11, para, density, 'Discrete positions per metre', ...
    schemes, power, margin, converged);
save_figure(result);
