function p = para_init()
% Set the system geometry, power model and optimization parameters.
%
%   p = para_init()
%
% Inputs
%   None
%
% Outputs
%   p - System parameters and solver settings shared by the scripts.
%
% Author - Zhaolin Wang

%% System parameters
p.fc = 15e9;                       % Carrier frequency (Hz)
p.c = 3e8;                         % Speed of light (m/s)
p.nEff = 1.4;                      % Effective refractive index of the waveguide
p.noise_dBm = -80;                 % Noise power per user before normalization (dBm)
p.K = 4;                           % Number of users
p.N = 5;                           % Number of waveguides, one per RF chain
p.M = 6;                           % Number of pinching antennas per waveguide
p.target_dB = 20;                  % Minimum SINR required by each user (dB)
p.radiatedFraction = 0.9;          % Fraction of input power radiated per waveguide

%% Deployment geometry
% Waveguides run along x. The y-axis spans the user region, and z is height.
p.length = 50;                     % Length of each waveguide (m)
p.width = 30;                      % Extent of the user region along y (m)
p.height = 3;                      % Waveguide height above ground (m)
p.d0 = 15;                         % Near edge of the user region along x (m)
p.depth = 10;                      % Extent of the user region along x (m)

%% Pinching antenna activation
% Both grids include x = 0 and x = p.length.
p.minSpacing = 0.1;                % Minimum separation on the same waveguide (m)
p.continuousPoints = 100001;       % Grid points per guide for continuous activation
p.discretePoints = 501;            % Available positions per guide for discrete activation

%% Simulation samples
p.numSamples = 100;                % Number of user position sets to generate
p.sampleSeed = 1;                  % Set to [] to use the current random stream
p.minUserSpacing = 5;              % Minimum y-separation of scheduled users (m)

%% Solver settings
p.seed = 1;                        % Base seed for random initializations
p.solver = 'native';               % 'native' for direct solvers or 'cvx' for CVX
p.cvxSolver = '';                  % Empty selects the default solver in CVX

%% Algorithm parameters
% The penalty in Equation (43a) is weighted by 1/rho. The stopping
% thresholds apply to relative changes or absolute errors as indicated.
p.maxIterations = 100;             % Iteration limit for each main optimization loop
p.zfTolerance = 1e-3;              % Relative power change in Algorithm 3
p.positionTolerance = 1e-3;        % Relative mismatch change in Algorithm 1
p.rho = 1;                         % Initial penalty parameter in Algorithm 2
p.decay = 0.5;                     % Factor multiplying rho after each outer update
p.innerTolerance = 1e-4;           % Relative objective change for the inner loop
p.outerTolerance = 1e-3;           % Absolute threshold for the violation in (57)
p.sinrTolerance_dB = 1e-5;         % Allowed numerical SINR shortfall (dB)
% A positive value scales the real and imaginary parts of the initial perturbation.
p.initialPerturbation = 0;         % Zero starts U at the physical channel
end
