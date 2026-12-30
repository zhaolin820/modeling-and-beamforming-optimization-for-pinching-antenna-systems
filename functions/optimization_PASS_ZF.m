function zf = optimization_PASS_ZF(p, model)
% Optimize the antenna positions by zero forcing (ZF) using Algorithm 3.
%
%   zf = optimization_PASS_ZF(p, model)
%
% Inputs
%   p     - System and algorithm parameters from para_init.
%   model - Grid, user locations and channel responses from prepare_pass.
%
% Outputs
%   zf - ZF design with positions in metres, grid indices, precoder, SINRs and
%        power in mW. history_mW starts with the initial power.
%
% Author - Zhaolin Wang

%% Initial ZF power
q = model.initial;
a = model.alpha;
gamma = 10^(p.target_dB/10);
H = calculate_channel_PASS(p,model.users,model.grid(q),a);
power = zeros(1,p.maxIterations+1);
% For a common target gamma and unit noise, Equation (60) reduces
% to gamma times the sum of the inverse squared singular values of H.
power(1) = gamma*sum(1./svd(H).^2);

%% Search one antenna position at a time
for it = 1:p.maxIterations
    for n = 1:p.N
        % Hold all other waveguides fixed. Moving an antenna on guide n
        % changes only row n of the effective channel.
        other = H;
        other(n,:) = [];
        [rotation,num,den,d0] = rank_one_score(other');
        response = model.response{n};
        column = response(:,q(:,n)) * a;
        for m = 1:p.M
            [lo,hi] = position_limits(p,model.grid,q,m,n);
            % Remove the current antenna contribution before testing replacements.
            fixed = column - a(m)*response(:,q(m,n));
            candidates = fixed + a(m)*response(:,lo:hi);
            % Rank the candidates by the trace in Equation (64a). The common
            % factor gamma does not affect the minimizing position.
            z = abs(rotation * conj(candidates)).^2;
            score = (sum(den) + num*z) ./ (d0 + den*z);
            [~,j] = min(score);
            q(m,n) = lo+j-1;
            column = fixed + a(m)*response(:,q(m,n));
        end
        H(n,:) = column.';
    end
    % Record the power after a complete sweep over all antennas.
    power(it+1) = gamma*sum(1./svd(H).^2);
    if abs(power(it+1)-power(it)) < p.zfTolerance*power(it)
        break
    end
end

%% ZF precoder at the optimized positions
theta = model.grid(q);
H = calculate_channel_PASS(p,model.users,theta,a);
% With equal targets, Equation (58) gives W = sqrt(gamma) * pinv(H').
zf = evaluate_design(p,H,sqrt(gamma)*pinv(H'));
zf.theta = theta;
zf.indices = q;
zf.history_mW = power(1:it+1);
zf.converged = abs(power(it+1)-power(it)) < p.zfTolerance*power(it);
if ~zf.converged, warning('PASS:ZFCap','ZF reached the sweep limit.'); end
end

function [rotation,num,den,d0] = rank_one_score(B)
% Precompute the coefficients of the rank-one update for one waveguide.
%
%   [rotation, num, den, d0] = rank_one_score(B)
%
% Inputs
%   B - K x (N-1) channel matrix with the selected waveguide removed.
%
% Outputs
%   rotation - Projects a candidate channel onto the left singular vectors of B.
%   num      - Numerator weights in the trace ratio.
%   den      - Denominator weights in the trace ratio.
%   d0       - Smallest eigenvalue of B times its conjugate transpose.

[U,S,~] = svd(B);
% Order the singular values from smallest to largest. Isolating d0
% keeps the ratio well defined when B has rank K-1 and the new
% waveguide restores full rank.
s = zeros(size(B,1),1);
values = diag(S(1:min(size(S)),1:min(size(S))));
s(1:numel(values)) = values.^2;
s = flipud(s);
rotation = fliplr(U)';
d0 = s(1);
if any(s(2:end)<=0), error('PASS:Rank','ZF requires a full-rank user channel.'); end
v = 1./s(2:end).';
den = [1, d0*v];
num = [sum(v), v.*(1+d0*(sum(v)-v))];
end
