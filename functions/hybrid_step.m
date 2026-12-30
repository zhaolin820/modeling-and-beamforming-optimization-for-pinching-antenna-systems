function [W,t] = hybrid_step(p,H,W0,target,t)
% Update the auxiliary precoder for the sub-connected massive MIMO array.
%
%   [W, t] = hybrid_step(p, H, W0, target, t)
%
% Inputs
%   p      - System and algorithm parameters from para_init.
%   H      - (M*N) x K noise-normalized array channel.
%   W0     - Current fully digital precoder used to linearize the SINR
%            constraints.
%   target - Scaled hybrid precoder RF*BB/(1+rho).
%   t      - Initial K x 1 vector of nonnegative SINR multipliers.
%
% Outputs
%   W - Updated (M*N) x K auxiliary precoder.
%   t - Updated multipliers for the next inner iteration.
%
% Author - Zhaolin Wang

gamma = 10^(p.target_dB/10);

%% Project onto the user channel subspace
% Only the component of W in the span of H affects the SINRs. Retain
% the orthogonal component of the target when reconstructing W.
[Q,R] = qr(H,0);
C = Q'*target;
s = diag(H'*W0);
b = s/gamma;
offset = 1+abs(s).^2/gamma;

%% Projected Newton iteration for the dual variables
[X,g,D] = dual_step(R,C,b,offset,t);
for it = 1:120
    % Use positive multipliers and those with a positive gradient
    % to form the active set for the Newton step.
    active = (t>0 | g>0);
    if ~any(active) || max(abs(g(active))./offset(active))<1e-8
        W = target+Q*(X-C);
        return
    end
    direction = zeros(p.K,1);
    direction(active) = D(active,active) \ g(active);
    delta = max(t+direction,0)-t;
    if g.'*delta<=0
        % Use a scaled gradient step if the Newton step fails to give ascent.
        delta = max(t+g./diag(D),0)-t;
    end
    step = 1;
    for trial = 1:45
        proposed = max(0,t+step*delta);
        [Y,h,E] = dual_step(R,C,b,offset,proposed);
        % Accept a step with a nonnegative final slope or sufficient dual ascent.
        if (proposed-t).'*h >= -1e-13 || ...
                norm(Y-C,'fro')^2+proposed.'*h >= ...
                norm(X-C,'fro')^2+t.'*g+1e-4*step*(delta.'*g)-1e-13
            break
        end
        step = step/2;
    end
    t = proposed;
    X = Y;
    g = h;
    D = E;
end
error('PASS:HybridDual','Hybrid subproblem failed to converge.');
end

function [X,g,D] = dual_step(R,C,b,offset,t)
% Evaluate the projected precoder, dual gradient and curvature.
%
%   [X, g, D] = dual_step(R, C, b, offset, t)
%
% Inputs
%   R      - Upper triangular factor of the channel matrix.
%   C      - Target precoder in the channel subspace.
%   b      - Linearized desired signal coefficients.
%   offset - Constant terms of the linearized SINR constraints.
%   t      - Current dual multipliers.
%
% Outputs
%   X - Precoder coefficients in the channel subspace.
%   g - Dual gradient, one constraint residual per user.
%   D - Negative Hessian of the dual objective.

K = numel(t);
I = eye(K);
X = complex(zeros(K));
g = offset;
D = zeros(K);
% For fixed multipliers each stream requires one K x K linear solve.
for j = 1:K
    weights = t;
    weights(j) = 0;
    A = I + (R.*weights.')*R';
    X(:,j) = A \ (C(:,j)+t(j)*R(:,j)*b(j));
    u = R'*X(:,j);
    g(j) = g(j)-2*real(conj(b(j))*u(j));
    u(j) = 0;
    g = g + abs(u).^2;
    u(j) = -b(j);
    J = R.*u.';
    D = D + 2*real(J'*(A \ J));
end
end
