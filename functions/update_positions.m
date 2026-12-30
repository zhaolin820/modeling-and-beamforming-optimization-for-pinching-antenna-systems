function [q,Lambda,converged] = update_positions(p,model,q,T)
% Update the pinching antenna positions by the coordinate search in Algorithm 1.
%
%   [q, Lambda, converged] = update_positions(p, model, q, T)
%
% Inputs
%   p     - System and algorithm parameters from para_init.
%   model - Grid, user locations and channel responses from prepare_pass.
%   q     - M x N matrix of current grid indices.
%   T     - N x K x M array of auxiliary channels, with T(:,:,m) equal to U_m.
%
% Outputs
%   q      - Updated grid indices. The positions in metres are model.grid(q).
%   Lambda - N x K x M channel contributions at the updated positions.
%   converged - True if the positions or mismatch settled within the sweep limit.
%
% Author - Zhaolin Wang

converged = false;
for it = 1:p.maxIterations
    before = q;
    for n = 1:p.N
        A = model.response{n};
        for m = 1:p.M
            % Apply the spacing limits in Equation (56) to antenna m on guide n.
            [lo,hi] = position_limits(p,model.grid,q,m,n);
            u = T(n,:,m).';
            a = model.alpha(m);
            if hi-lo > 2048
                % Use the current feasible cost as an upper bound. Skip a block
                % only if its smallest possible magnitude mismatch already
                % exceeds that bound.
                k = min(hi,max(lo,q(m,n)));
                bound = sum(abs(u-a*A(:,k)).^2);
                gap = max(0,max(a*model.minMag{n}-abs(u),abs(u)-a*model.maxMag{n}));
                blocks = find(sum(gap.^2,1) <= bound+1e-12);
                indices = (0:model.blockSize-1).' + 1 + (blocks(:).'-1)*model.blockSize;
                indices = indices(:).';
                indices = indices(indices>=lo & indices<=hi);
            else
                indices = lo:hi;
            end
            % Solve problem (55) over the remaining feasible grid points.
            cost = sum(abs(u-a*A(:,indices)).^2,1);
            [~,winner] = min(cost);
            q(m,n) = indices(winner);
        end
    end
    % An unchanged placement can stop the first sweep. Comparing the
    % objective in (52) requires two completed sweeps with the same T.
    [~,Lambda] = calculate_channel_PASS(p,model.users,model.grid(q),model.alpha);
    objective = sum(abs(T(:)-Lambda(:)).^2);
    if isequal(q,before) || (it>1 && abs(previous-objective)<p.positionTolerance*previous)
        converged = true;
        return
    end
    previous = objective;
end
warning('PASS:PositionCap','The position update reached its sweep limit.');
end
