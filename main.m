% Joint transmit and pinching beamforming for a pinching-antenna system (PASS).

%% System setup
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
% N waveguides serve K users, with M pinching antennas per waveguide.
para = para_init();

layout = 1;                       % Use the first set of user positions

% 'CE' - Continuous activation with the equal power model
% 'CP' - Continuous activation with the proportional power model
% 'DE' - Discrete activation with the equal power model
% 'DP' - Discrete activation with the proportional power model
%
% Equal power gives every antenna on a guide the same radiated power.
% Proportional power gives each antenna a fixed fraction of the power
% remaining in the waveguide.
scheme = 'DE';                    % Activation scheme and power model

% Generate the user coordinates and precompute the candidate antenna channels.
users = generate_user_location(para, layout);
model = prepare_pass(para, users, scheme);

%% Joint transmit and pinching beamforming
% Initialize the antenna positions by zero forcing (ZF) in Algorithm 3.
initial = optimization_PASS_ZF(para, model);
% Use these positions to start the penalty method in Algorithm 2.
design = optimization_PASS(para, model, initial.indices);

%% Optimized results
Theta = design.theta;             % M x N antenna positions along the waveguides (m)
W = design.W;                     % N x K transmit beamforming matrix
P = design.power_mW;              % Total transmit power (mW)
SINR_dB = design.sinr_dB;         % Achieved SINR of each user (dB)

fprintf('Transmit power (dBm)  %.6f\n', 10*log10(P));
fprintf('User SINRs (dB)      ');
fprintf(' %.6f', SINR_dB);
fprintf('\n');
