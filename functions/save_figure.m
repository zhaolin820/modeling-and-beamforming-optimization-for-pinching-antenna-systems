function save_figure(result)
% Save the figure data, plotted values and image in the results directory.
%
%   save_figure(result)
%
% Inputs
%   result - Simulation output for one figure, including its number and
%            convergence flags.
%
% Outputs
%   None
%
% The MAT file contains the full result. The CSV file contains the plotted
% values, and the PNG file contains the rendered figure.

if result.number~=6
    assert(isreal(result.samples) && all(isfinite(result.samples(:))) && ...
        all(result.samples(:)>0), 'Invalid simulation sample.');
end
if ~all(result.converged(:))
    warning('PASS:Convergence','At least one optimization reached its iteration limit.');
end

root = fileparts(fileparts(mfilename('fullpath')));
folder = fullfile(root, 'results');
if ~exist(folder,'dir'), mkdir(folder); end
base = fullfile(folder, sprintf('Fig_%d', result.number));
save([base '.mat'], 'result', '-v7');
write_summary([base '.csv'], result);
fig = plot_result(result);
set(fig, 'PaperPositionMode', 'auto');
print(fig, [base '.png'], '-dpng', '-r180');
end

function write_summary(filename,r)
% Export the convergence histories or the averaged curves to a CSV file.
%
%   write_summary(filename, r)
%
% Inputs
%   filename - Path of the output CSV file.
%   r        - Simulation result for one figure.
%
% Outputs
%   None

fid = fopen(filename,'w');
assert(fid>=0,'Could not create %s.',filename);
guard = onCleanup(@() fclose(fid)); %#ok<NASGU>
if r.number==6
    % The three panels use different iteration counters. Only the two
    % penalty panels have a reduction factor.
    fprintf(fid,'panel,decay,iteration,value,unit\n');
    for k = 1:numel(r.decay)
        for i = 1:numel(r.power_dBm{k})
            fprintf(fid,'6a,%.1f,%d,%.15g,dBm\n',r.decay(k),i,r.power_dBm{k}(i));
        end
        for i = 1:numel(r.violation{k})
            fprintf(fid,'6b,%.1f,%d,%.15g,absolute\n',r.decay(k),i,r.violation{k}(i));
        end
    end
    for i = 1:numel(r.zf_dBm)
        fprintf(fid,'6c,,%d,%.15g,dBm\n',i,r.zf_dBm(i));
    end
else
    % Write one column per plotted curve, with its unit in the heading.
    fprintf(fid,'x');
    for c = 1:numel(r.series)
        fprintf(fid,',%s_%s',r.series{c},r.unit);
    end
    fprintf(fid,'\n');
    for i = 1:numel(r.x)
        fprintf(fid,'%.15g',r.x(i));
        fprintf(fid,',%.15g',r.y(i,:));
        fprintf(fid,'\n');
    end
end
end
