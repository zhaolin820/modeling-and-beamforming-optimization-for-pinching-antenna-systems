function r = power_results(number, para, x, label, schemes, power, margin, converged)
% Average transmit power over the layouts for Figs. 7 to 11.
%
%   r = power_results(number, para, x, label, schemes, power, margin, converged)
%
% Inputs
%   number    - Figure number.
%   para      - System parameters for the simulation.
%   x         - Values swept along the horizontal axis.
%   label     - Horizontal axis label, including units where applicable.
%   schemes   - Names of the curves in column order.
%   power     - Power samples in mW, indexed by sweep value, curve and layout.
%   margin    - Minimum SINR margins in dB with the same dimensions as power.
%   converged - Convergence flags with the same dimensions as power.
%
% Outputs
%   r - Samples, mean power curves, feasibility data and labels for save_figure.

r.number = number;
r.para = para;
r.x = x;
r.xLabel = label;
r.yLabel = 'Transmit power (dBm)';
r.series = schemes;
r.unit = 'dBm';
r.samples = power;
% Average in mW over the third dimension before converting to dBm.
r.y = 10*log10(mean(power,3));
r.margin_dB = margin;
r.converged = converged;
end
