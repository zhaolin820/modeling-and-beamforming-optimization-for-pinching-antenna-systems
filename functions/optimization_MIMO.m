function [W, power] = optimization_MIMO(p,H)
% Find the minimum transmit power for a fixed channel and common SINR target.
%
%   [W, power] = optimization_MIMO(p, H)
%
% Inputs
%   p - System and algorithm parameters from para_init.
%   H - N x K noise-normalized channel, one column per user.
%
% Outputs
%   W     - N x K transmit beamforming matrix.
%   power - Total transmit power in mW for the normalized channel.
%
% Author - Zhaolin Wang

gamma = 10^(p.target_dB/10);
if strcmpi(p.solver,'cvx')
    W = cvx_digital(p,H,gamma);
else
    assert(strcmpi(p.solver,'native'), 'Unknown solver.');
    W = solve_dual(H,gamma);
end
power = norm(W,'fro')^2;
end

function W = solve_dual(H,gamma)
% Compute the least-power precoder from the dual SINR constraints.
%
%   W = solve_dual(H, gamma)
%
% Inputs
%   H     - N x K noise-normalized channel, one column per user.
%   gamma - Common SINR requirement on a linear scale.
%
% Outputs
%   W - N x K precoder satisfying the user SINR targets.

K = size(H,2);
% For a fixed gain matrix D = H' * W, the minimum-norm precoder is
% pinv(H') * D. Normalize the columns of pinv(H') for the dual iteration.
Z = pinv(H');
g = sum(abs(Z).^2,1).';
Z = Z ./ sqrt(g.');
B = Z'*Z;
t = ones(K,1);
I = eye(K);
% Update the scaled dual variables until the fixed point stabilizes.
for it = 1:2000
    A = (B + gamma*diag(t)) \ I;
    d = real(diag(A));
    next = 1./d - gamma*t;
    settled = norm(next-t,inf)<1e-12;
    if settled, break; end
    t = next;
end
if ~settled || any(next<=0)
    error('PASS:DigitalDual','The digital dual iteration did not converge.');
end
% Recover the precoding directions and solve the coupled power equations
% with each user operating at its SINR target.
R = A ./ d.';
interference = abs(R.*(1-I)).^2;
powers = (I-gamma*interference) \ (gamma*g);
if any(powers<=0), error('PASS:DigitalPower','Nonpositive user power.'); end
W = (Z*R) .* sqrt(powers.');
% Compare the recovered transmit power with the dual objective.
dualPower = gamma*(g.'*next);
if abs(norm(W,'fro')^2/dualPower-1)>1e-7
    error('PASS:DigitalGap','The digital primal-dual gap is too large.');
end
end

function W = cvx_digital(p,H,gamma)
% Solve the second-order cone formulation of the precoding problem in CVX.
%
%   W = cvx_digital(p, H, gamma)
%
% Inputs
%   p     - System and algorithm parameters from para_init.
%   H     - N x K noise-normalized channel, one column per user.
%   gamma - Common SINR requirement on a linear scale.
%
% Outputs
%   W - N x K minimum-power precoder.

check_cvx();
N = size(H,1);
K = size(H,2);
cvx_begin quiet
    if ~isempty(p.cvxSolver), cvx_solver(p.cvxSolver); end
    variable W(N,K) complex
    minimize(sum_square_abs(W(:)))
    subject to
        for k = 1:K
            % Fix the desired gain phase and include unit noise in the cone.
            others = [1:k-1 k+1:K];
            norm([H(:,k)'*W(:,others), 1]) <= real(H(:,k)'*W(:,k))/sqrt(gamma);
        end
cvx_end
check_cvx(cvx_status);
end
