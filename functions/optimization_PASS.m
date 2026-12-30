function result = optimization_PASS(p,model,initialIndices)
% Jointly optimize the transmit precoder and antenna positions using Algorithm 2.
%
%   result = optimization_PASS(p, model, initialIndices)
%
% Inputs
%   p              - System and algorithm parameters from para_init.
%   model          - Grid, user locations and channel responses from prepare_pass.
%   initialIndices - M x N grid indices for the starting positions, such as the ZF
%                    solution or model.initial.
%
% Outputs
%   result - Design on the final physical channel, including theta (m), W,
%            power_mW, sinr_dB and iteration history. The convergence flag
%            covers the position sweeps, inner loops and final violation.
%
% The position matrix X in the paper is model.grid(q). The auxiliary
% matrices U and T(:,:,m) represent U and U_m in Equation (41b).
% Lambda(:,:,m) is the physical contribution Phi_m(X) in Equation (40).
%
% Author - Zhaolin Wang

%% Initialization
assert(p.rho>0 && p.decay>0 && p.decay<1, 'Invalid penalty schedule.');
q = initialIndices;
assert(isequal(size(q),[p.M p.N]) && all(all(diff(model.grid(q),1,1)>=p.minSpacing-1e-12)), ...
    'Initial antenna placement violates the spacing constraints.');
% Initialize U from the physical channel at the selected positions.
[U,Lambda] = calculate_channel_PASS(p,model.users,model.grid(q),model.alpha);
if p.initialPerturbation>0
    oldState = rng;
    restore = onCleanup(@() rng(oldState)); %#ok<NASGU>
    rng(p.seed,'twister');
    U = U + p.initialPerturbation*(randn(p.N,p.K)+1i*randn(p.N,p.K));
end
rho = p.rho;
history = zeros(p.maxIterations^2,4);
violation = zeros(1,p.maxIterations);
count = 0;
moved = false;
innerCap = false;
positionsConverged = true;

%% Penalty-based alternating optimization
% Hold rho fixed during each inner loop.
for outer = 1:p.maxIterations
    for inner = 1:p.maxIterations
        % Solve problem (44) for W and normalize it to obtain V.
        [W,inputPower] = optimization_MIMO(p,U);
        V = W/sqrt(inputPower);
        % Update the auxiliary channels U and U_m and the power variable P.
        [U,T,P] = update_auxiliary(p,U,V,Lambda,rho,inputPower);
        % Update the antenna positions using Algorithm 1.
        [q,Lambda,positionOK] = update_positions(p,model,q,T);
        positionsConverged = positionsConverged && positionOK;
        moved = moved || ~isequal(q,initialIndices);
        % Residuals of the two equality constraints in Equation (41b).
        e1 = U-sum(T,3);
        e2 = T-Lambda;
        % Penalized objective in Equation (43a).
        objective = P + (norm(e1,'fro')^2+sum(abs(e2(:)).^2))/rho;
        count = count+1;
        history(count,:) = [outer,inputPower,P,objective];
        % Compare consecutive objectives only at the same penalty weight.
        settled = inner>1 && abs(previous-objective)<p.innerTolerance*previous;
        if settled, break; end
        previous = objective;
    end
    innerCap = innerCap || ~settled;
    % Equation (57) takes the largest matrix infinity norm over e1 and
    % all e2(:,:,m). Each norm is the largest absolute row sum.
    rowSums = sum(abs(e2),2);
    violation(outer) = max(norm(e1,inf),max(rowSums(:)));
    if violation(outer)<p.outerTolerance, break; end
    % Decreasing rho increases the weight on both residuals.
    rho = p.decay*rho;
end

%% Final transmit beamforming
% The last inner precoder was optimized for U. Recompute W on the physical
% channel at the final antenna positions to evaluate the power and SINRs.
theta = model.grid(q);
H = calculate_channel_PASS(p,model.users,theta,model.alpha);
W = optimization_MIMO(p,H);
result = evaluate_design(p,H,W);
result.theta = theta;
result.indices = q;
result.moved = moved;
result.auxiliary_mW = P;
% Each inner iteration records its outer index, the power of W on U,
% the auxiliary power P and the objective. Store one violation per outer loop.
result.history.outer = history(1:count,1);
result.history.power_mW = history(1:count,2);
result.history.auxiliary_mW = history(1:count,3);
result.history.objective = history(1:count,4);
result.history.violation = violation(1:outer);
% Keep a failed position sweep visible even if the final residual is small.
penaltyOK = violation(outer)<p.outerTolerance && ~innerCap;
result.converged = penaltyOK && positionsConverged;
if ~penaltyOK
    warning('PASS:PenaltyCap','Penalty iteration limit reached. Inspect the residuals.');
end
end
