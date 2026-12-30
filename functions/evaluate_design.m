function r = evaluate_design(p, H, W)
% Evaluate the transmit power and SINR constraints of a beamforming design.
%
%   r = evaluate_design(p, H, W)
%
% Inputs
%   p - System and algorithm parameters from para_init.
%   H - Noise-normalized channel matrix with one column per user.
%   W - Transmit precoder with the same dimensions as H, one column per stream.
%
% Outputs
%   r - Channel and precoder with total power (mW), user SINRs (dB) and the
%       smallest SINR margin (dB).

r.H = H;
r.W = W;
r.power_mW = norm(W,'fro')^2;
r.sinr_dB = 10*log10(achieved_sinr(H,W));
% A negative margin indicates how far the weakest user falls below the target.
r.margin_dB = min(r.sinr_dB) - p.target_dB;
if ~isfinite(r.power_mW) || any(~isfinite(r.sinr_dB)) || r.margin_dB < -p.sinrTolerance_dB
    error('PASS:Infeasible','Invalid design. Minimum SINR margin is %.6g dB.',r.margin_dB);
end
end
