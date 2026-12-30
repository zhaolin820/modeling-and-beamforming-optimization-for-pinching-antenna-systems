function [U,T,P] = update_auxiliary(p,U0,V,Lambda,rho,initialPower)
% Update the auxiliary channels and power for fixed V and antenna positions.
%
%   [U, T, P] = update_auxiliary(p, U0, V, Lambda, rho, initialPower)
%
% Inputs
%   p            - System and algorithm parameters from para_init.
%   U0           - N x K auxiliary channel at the current linearization point.
%   V            - N x K transmit beamforming matrix with unit Frobenius norm.
%   Lambda       - N x K x M array of physical channel contributions Phi_m(X).
%   rho          - Positive penalty parameter in Equation (43a).
%   initialPower - Power in mW used to initialize the dual multipliers.
%
% Outputs
%   U - Updated N x K auxiliary channel matrix.
%   T - N x K x M array with T(:,:,m) representing U_m.
%   P - Updated auxiliary transmit power (mW).
%
% Author - Zhaolin Wang

gamma = 10^(p.target_dB/10);
if strcmpi(p.solver,'cvx')
    [U,T,P] = cvx_update(p,U0,V,Lambda,rho,gamma);
    return
end

%% Eliminate the individual auxiliary channels
% We combine the U and U_m updates in Algorithm 2 into a joint update
% of U, U_m and P. The native solver substitutes (51) into (43a), while
% CVX keeps the U_m matrices as explicit variables.
% For fixed U, the M optimal matrices T(:,:,m) share the same correction.
% Substitution into Equation (43a) gives a penalty of ||U-H||_F^2 / mu.
H = sum(Lambda,3);
mu = rho*(p.M+1);
% Linearize each desired signal term around U0 as in problem (48).
s = diag(V'*U0);
lambda = zeros(p.N,p.K);
b = zeros(p.K,1);
proj = complex(zeros(p.N,p.K));
basis = cell(1,p.K);

%% Separate the user constraints
% Diagonalize each interference covariance so that each user update
% depends on a scalar multiplier.
for k = 1:p.K
    J = V;
    J(:,k) = [];
    C = J*J';
    f = V(:,k)*s(k)/gamma;
    h = H(:,k);
    [R,D] = eig((C+C')/2);
    basis{k} = R;
    lambda(:,k) = max(0,real(diag(D)));
    proj(:,k) = R'*(f-C*h);
    b(k) = abs(s(k))^2/gamma + real(h'*(C*h-2*f));
end

%% Recover the transmit power and auxiliary channels
tau = solve_multipliers(b,lambda,abs(proj).^2,mu,initialPower);
P = sqrt(sum(tau)/mu);
U = H;
for k = 1:p.K
    step = proj(:,k).*tau(k)./(1+lambda(:,k)*tau(k));
    U(:,k) = H(:,k) + basis{k}*step;
end
% Distribute the mismatch U-H equally across the M+1 residuals.
T = Lambda + (U-H)/(p.M+1);
end

function t = solve_multipliers(b,lambda,w,mu,p0)
% Solve for the nonnegative SINR multipliers by projected Newton steps.
%
%   t = solve_multipliers(b, lambda, w, mu, p0)
%
% Inputs
%   b      - Constant term of each shifted quadratic constraint.
%   lambda - Interference eigenvalues for each user.
%   w      - Squared magnitudes of the projected linear terms.
%   mu     - Penalty scale rho times (M+1).
%   p0     - Initial transmit power (mW).
%
% Outputs
%   t - K x 1 vector of nonnegative multipliers.

K = numel(b);
t = ones(K,1)*(mu*p0^2/K);
for it = 1:160
    total = sum(t);
    invP = sqrt(mu/total);
    r = 1./(1+lambda.*t.');
    g = b-t.*sum(w.*(1+r).*r,1).';
    residual = g+invP;
    % At a zero multiplier only a positive constraint residual matters.
    residual(t==0) = max(0,residual(t==0));
    if norm(residual,inf)<2e-11*(1+invP), return; end
    slope = max(1e-28,2*sum(w.*r.^3,1).');
    intercept = g+t.*slope;
    ratio = invP/(2*total);
    % The shared 1/P term adds a rank-one coupling. Solve the Newton
    % system on the active set and drop negative multipliers.
    active = true(K,1);
    next = zeros(K,1);
    for j = 1:K+1
        z = 1./slope(active);
        offset = (1.5*invP-ratio*sum(intercept(active).*z))/(1+ratio*sum(z));
        next(active) = (intercept(active)+offset).*z;
        if all(next(active)>0), break; end
        active = next>0;
        next(~active) = 0;
    end
    if sum(next)<0.1*total
        t = t/4;
    else
        t = next;
    end
end
error('PASS:Auxiliary','Auxiliary channel update failed to converge.');
end

function [U,T,P] = cvx_update(p,U0,V,Lambda,rho,gamma)
% Solve the convex channel update in CVX with explicit U_m variables.
%
%   [U, T, P] = cvx_update(p, U0, V, Lambda, rho, gamma)
%
% Inputs
%   p      - System and algorithm parameters from para_init.
%   U0     - N x K auxiliary channel at the current linearization point.
%   V      - N x K transmit beamforming matrix with unit Frobenius norm.
%   Lambda - N x K x M array of physical channel contributions Phi_m(X).
%   rho    - Positive penalty parameter in Equation (43a).
%   gamma  - Common SINR requirement on a linear scale.
%
% Outputs
%   U - Updated N x K auxiliary channel matrix.
%   T - N x K x M array with T(:,:,m) representing U_m.
%   P - Updated auxiliary transmit power (mW).

check_cvx();
N = p.N; K = p.K; M = p.M;
cvx_begin quiet
    if ~isempty(p.cvxSolver), cvx_solver(p.cvxSolver); end
    variable U(N,K) complex
    variable T(N,K,M) complex
    variable P
    delta = T-Lambda;
    mismatch = U-sum(T,3);
    minimize(P+(sum_square_abs(delta(:))+sum_square_abs(mismatch(:)))/rho)
    subject to
        for k = 1:K
            others = [1:k-1 k+1:K];
            s = U0(:,k)'*V(:,k);
            (2*real(s*V(:,k)'*U(:,k))-abs(s)^2)/gamma >= ...
                sum_square_abs(U(:,k)'*V(:,others)) + inv_pos(P);
        end
cvx_end
check_cvx(cvx_status);
end
