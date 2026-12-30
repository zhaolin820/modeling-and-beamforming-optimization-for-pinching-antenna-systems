% Fig. 6. Convergence of the penalty and zero-forcing (ZF) algorithms.

%% Simulation parameters
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
para = para_init();
layout = min(20,para.numSamples); % Use the 20th sample or the last if fewer are available
% Only the user region starts at x = 0. The initial antenna grid still
% spans [para.d0, para.d0 + para.depth] before snapping to candidate positions.
offset = 0;
decay = [0.1, 0.3, 0.5];          % Reduction factors for the penalty parameter rho
para.continuousPoints = 10000;    % Search points per waveguide
para.rho = 10;                    % Initial penalty parameter
para.innerTolerance = 1e-3;       % Relative objective change for inner convergence
para.initialPerturbation = 0;     % Start with the physical channel

%% Common initialization
% Use continuous activation with the equal power model (CE).
% Algorithm 3 provides the same starting positions for all three runs.
users = generate_user_location(para, layout, offset);
model = prepare_pass(para, users, 'CE');
initial = optimization_PASS_ZF(para, model);

%% Convergence histories
result = struct();
result.number = 6;
result.layout = layout;
result.offset = offset;
result.decay = decay;
% Fig. 6(c) includes the initial ZF power and the power after each sweep.
result.zf_dBm = 10*log10(initial.history_mW);
result.para = para;

% Run Algorithm 2 once for each reduction factor.
for i = 1:numel(decay)
    p = para;
    p.decay = decay(i);
    design = optimization_PASS(p, model, initial.indices);
    % Fig. 6(a) tracks the power of W on U at each inner iteration.
    result.power_dBm{i} = 10*log10(design.history.power_mW);
    % Fig. 6(b) records the violation in Equation (57) once per outer iteration.
    result.violation{i} = design.history.violation;
    result.history{i} = design.history;
    % Store the final power and SINR margin for the physical channel.
    result.final_mW(i) = design.power_mW;
    result.margin_dB(i) = design.margin_dB;
    result.converged(i) = initial.converged && design.converged;
end
save_figure(result);
