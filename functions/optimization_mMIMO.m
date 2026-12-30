function result = optimization_mMIMO(p,users,id)
% Design the sub-connected hybrid precoder for the massive MIMO benchmark.
%
%   result = optimization_mMIMO(p, users, id)
%
% Inputs
%   p     - System and algorithm parameters from para_init.
%   users - 3 x K matrix of user coordinates in metres, one user per column.
%   id    - Layout index used to seed the random initialization.
%
% Outputs
%   result - Hybrid design with RF and BB precoders, power (mW), user SINRs (dB)
%            and the final penalty residual. The convergence flag requires
%            every inner loop to settle and the final residual to be below 1e-3.
%
% Author - Zhaolin Wang

%% Array channel and initialization
% Each of the N RF chains drives a separate subarray of M antennas.
H = calculate_channel_MIMO(p,users,p.N*p.M);
% Use a reproducible start for each layout and restore the caller's random state.
state = rng;
restore = onCleanup(@() rng(state)); %#ok<NASGU>
rng(p.seed+id-1,'twister');
phase = angle(randn(p.M,p.N)+1i*randn(p.M,p.N));
% RF contains the analog phase shifts. BB is the digital baseband precoder.
RF = kron(eye(p.N),ones(p.M,1)) .* exp(1i*phase(:));
BB = randn(p.N,p.K)+1i*randn(p.N,p.K);
W = RF*BB;
rho = 100;
innerCap = false;
multipliers = zeros(p.K,1);

%% Alternating updates of the auxiliary, analog and baseband precoders
for outer = 1:p.maxIterations
    for inner = 1:p.maxIterations
        % Completing the square in W gives the target for the convex update.
        target = RF*BB/(1+rho);
        if strcmpi(p.solver,'cvx')
            W = cvx_hybrid_step(p,H,W,target);
        else
            [W,multipliers] = hybrid_step(p,H,W,target,multipliers);
        end
        % Align the phases of the M active elements in each column of RF.
        for n = 1:p.N
            block = (n-1)*p.M+(1:p.M);
            RF(block,n) = exp(1i*angle(W(block,:)*BB(n,:)'));
        end
        % The subarrays are disjoint, so RF' * RF = M * I.
        BB = (RF'*W)/p.M;
        objective = norm(W,'fro')^2+norm(W-RF*BB,'fro')^2/rho;
        % The objective changes with rho. Compare only within this outer iteration.
        settled = inner>1 && abs(previous-objective)<1e-3*previous;
        if settled, break; end
        previous = objective;
    end
    innerCap = innerCap || ~settled;
    % Measure the mismatch between W and the realizable hybrid precoder.
    residual = norm(W-RF*BB,inf);
    if residual<1e-3, break; end
    rho = rho/10;
end

%% Final baseband precoder
% For fixed RF, solve on RF' * H and evaluate the full precoder RF * BB
% on the array channel in Equation (70).
BB = optimization_MIMO(p,RF'*H);
result = evaluate_design(p,H,RF*BB);
result.RF = RF;
result.BB = BB;
result.residual = residual;
result.outer = outer;
result.converged = residual<1e-3 && ~innerCap;
if ~result.converged, warning('PASS:HybridCap','Hybrid iteration limit reached.'); end
end

function W = cvx_hybrid_step(p,H,W0,target)
% Solve the linearized hybrid precoder update in CVX.
%
%   W = cvx_hybrid_step(p, H, W0, target)
%
% Inputs
%   p      - System and algorithm parameters from para_init.
%   H      - (M*N) x K noise-normalized array channel.
%   W0     - Current fully digital precoder used to linearize the SINR
%            constraints.
%   target - Scaled hybrid precoder RF*BB/(1+rho).
%
% Outputs
%   W - Updated (M*N) x K auxiliary precoder.

check_cvx();
N = size(H,1);
K = size(H,2);
gamma = 10^(p.target_dB/10);
s = diag(H'*W0);
cvx_begin quiet
    if ~isempty(p.cvxSolver), cvx_solver(p.cvxSolver); end
    variable W(N,K) complex
    delta = W-target;
    minimize(sum_square_abs(delta(:)))
    subject to
        for k = 1:K
            others = [1:k-1 k+1:K];
            (2*real(conj(s(k))*H(:,k)'*W(:,k))-abs(s(k))^2)/gamma >= ...
                sum_square_abs(H(:,k)'*W(:,others))+1;
        end
cvx_end
check_cvx(cvx_status);
end
