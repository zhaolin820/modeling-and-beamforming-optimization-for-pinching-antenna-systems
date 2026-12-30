% Fig. 12. Average SINR under channel estimation errors.

%% Simulation parameters
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
para = para_init();
error_bound = 10.^(-2:0.5:1);     % Bound on the noise-normalized error norm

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

%% User layouts and channel estimation errors
users = generate_user_location(para);
num = size(users,3);
errors = generate_channel_error(para);
assert(size(errors,3)==num, 'Each user layout needs a matching channel error sample.');
sinr = nan(numel(error_bound), numel(schemes), num);
margin = nan(numel(schemes), num);
converged = false(size(margin));

%% Evaluate the designs under imperfect channel state information (CSI)
for j = 1:num
    for k = 1:numel(schemes)
        % Design on the estimated channel. Keep the positions and precoder
        % fixed while varying the error bound for this layout.
        design = beamforming(para, users(:,:,j), j, schemes{k});
        sinr(:,k,j) = evaluate_csi(para, design, errors, j, error_bound);
        margin(k,j) = design.margin_dB;
        converged(k,j) = design.converged;
    end
    fprintf('Fig. 12   Layout %d/%d\n', j, num);
end

%% Average SINR over layouts
result = struct();
result.number = 12;
result.para = para;
result.x = error_bound;
result.xLabel = 'Noise-normalized channel error bound';
result.yLabel = 'Average SINR (dB)';
result.series = schemes;
result.unit = 'dB';
result.samples = sinr;
% Each sample is already a mean over users. Convert to dB after averaging.
result.y = 10*log10(mean(sinr,3));
result.margin_dB = margin;
result.converged = converged;
save_figure(result);
