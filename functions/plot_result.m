function fig = plot_result(r)
% Plot the simulated curves using the layout and line styles of Figs. 6-12.
%
%   fig = plot_result(r)
%
% Inputs
%   r - Result structure from a figure script.
%
% Outputs
%   fig - Handle to the MATLAB figure.

% In Figs. 7-12, blue and green distinguish continuous and discrete activation.
blue = [0 0 1];
green = [0 0.498 0];
orange = [1 0.62 0];
colors = [blue; blue; green; green; orange; 0 0 0];
sizePt = [620 438];
if r.number==6, sizePt = [1420 365]; end
fig = figure('Color','w','Name',sprintf('Figure %d',r.number), ...
    'NumberTitle','off','Units','points','Position',[32 95 sizePt]);
if r.number==6
    convergence_panels(fig,r,[blue; green; orange]);
    return
end

ax = paper_axes(fig,[0.137 0.145 0.826 0.814],15);
if r.number==7
    compare_algorithms(ax,r,colors);
else
    compare_schemes(ax,r,colors);
end
end

function ax = paper_axes(fig,position,fontSize)
% Set the axes locally so other MATLAB figures retain their own defaults.
ax = axes('Parent',fig,'Units','normalized','Position',position, ...
    'FontName','Times New Roman','FontSize',fontSize,'LineWidth',1, ...
    'Box','on','TickDir','in','TickLength',[0.012 0.025], ...
    'Color','w','XColor','k','YColor','k','XGrid','off','YGrid','off');
hold(ax,'on');
end

function compare_algorithms(ax,r,colors)
% Fig. 7. Show both antenna counts on the same axes. Each group contains
% four penalty curves (Algorithm 2) and four ZF marker sets (Algorithm 3).
labels = {'Continuous, Equal power, Algorithm 2', ...
    'Continuous, Proportional power, Algorithm 2', ...
    'Discrete, Equal power, Algorithm 2', ...
    'Discrete, Proportional power, Algorithm 2','Algorithm 3'};
styles = {'-','--','-.',':'};
h = cell(1,5);
for k = 1:numel(r.totalAntennas)
    first = 8*(k-1);
    for j = 1:4
        h{j} = plot(ax,r.x,r.y(:,first+j),styles{j}, ...
            'Color',colors(j,:),'LineWidth',1.5);
        h{5} = plot(ax,r.x,r.y(:,first+4+j),'o','Color',[0.87 0.49 0], ...
            'MarkerSize',6,'LineWidth',1.5);
    end
end
set(ax,'XTick',r.x,'XLim',[min(r.x) max(r.x)]);
power_limits(ax,r.y,[-15 20],5);
xlabel(ax,'SINR (dB)');
ylabel(ax,'Transmit Power (dBm)');
for k = 1:numel(r.totalAntennas)
    M = r.totalAntennas(k)/r.para.N;
    mark_group(ax,r,8*(k-1)+(1:4),0.32,[0.04 0.13*(-1)^(k+1)], ...
        sprintf('M = %d',M));
end
legend(ax,[h{:}],labels,'Location','northwest', ...
    'FontName','Times New Roman','FontSize',14,'Box','off');
end

function compare_schemes(ax,r,colors)
% Figs. 8-12. Solid and dotted lines denote equal and proportional power.
labels = {'PASS, Continuous, Equal power','PASS, Continuous, Proportional power', ...
    'PASS, Discrete, Equal power','PASS, Discrete, Proportional power', ...
    'Massive MIMO','MIMO'};
styles = {'-o',':o','-s',':s','-d','->'};
if r.number==11
    % The continuous schemes do not depend on the density of discrete positions.
    styles(1:2) = {'-',':'};
end
h = cell(1,numel(r.series));
for j = 1:numel(h)
    h{j} = plot(ax,r.x,r.y(:,j),styles{j},'Color',colors(j,:), ...
        'MarkerSize',6,'LineWidth',1.5);
end
set(ax,'XLim',[min(r.x) max(r.x)]);
ylabel(ax,'Transmit Power (dBm)');
border = 'off';
switch r.number
    case 8
        xlabel(ax,'SINR (dB)');
        set(ax,'XTick',r.x);
        power_limits(ax,r.y,[-15 40],5);
        location = 'northwest';
        mark_group(ax,r,1:4,0.575,[0.055 -0.105],'Pinching antennas');
    case 9
        xlabel(ax,'Distance (m)');
        set(ax,'XTick',r.x);
        power_limits(ax,r.y,[0 45],5);
        location = 'north';
        mark_group(ax,r,1:4,0.25,[0.055 0.11],'Pinching antennas');
    case 10
        xlabel(ax,'Number of Antennas');
        set(ax,'XTick',10:5:50);
        power_limits(ax,r.y,[0 25],5);
        location = 'west';
        mark_group(ax,r,1:4,0.60,[0.07 0.12],'Pinching antennas');
    case 11
        xlabel(ax,'Number of Discrete Positions per meter');
        set(ax,'XTick',50:50:300);
        power_limits(ax,r.y,[4.5 8.5],0.5);
        location = 'northeast';
        border = 'on';
        mark_group(ax,r,3:4,0.07,[0.09 0.06],'Discrete');
        mark_group(ax,r,1:2,0.06,[0.08 0],'Continuous');
    case 12
        xlabel(ax,'Channel Error Bound');
        ylabel(ax,'Average SINR (dB)');
        set(ax,'XScale','log');
        power_limits(ax,r.y,[-5 25],5);
        location = 'southwest';
        border = 'on';
        mark_group(ax,r,1:4,0.79,[0.04 0.10],'Pinching antennas');
end
lg = legend(ax,[h{:}],labels(1:numel(h)),'Location',location, ...
    'FontName','Times New Roman','FontSize',14,'Box',border);
if r.number==10
    % Keep the legend between the massive MIMO and PASS curves.
    set(lg,'Units','normalized');
    pos = get(lg,'Position');
    pos(2) = 0.638-pos(4)/2;
    set(lg,'Position',pos);
end
end

function power_limits(ax,values,limits,step)
% Use the paper's range, extending it when new samples fall outside it.
lo = min(limits(1),step*floor(min(values(:))/step));
hi = max(limits(2),step*ceil(max(values(:))/step));
set(ax,'YLim',[lo hi]);
if (hi-lo)/step<=12, set(ax,'YTick',lo:step:hi); end
end

function mark_group(ax,r,columns,x,offset,label)
% Center the callout on the simulated curves, interpolating in log x for Fig. 12.
xx = r.x;
logScale = strcmp(get(ax,'XScale'),'log');
if logScale, xx = log10(xx); end
span = xx(end)-xx(1);
yl = get(ax,'YLim');
cut = (interp1((xx-xx(1))/span,r.y(:,columns),x)-yl(1))/diff(yl);
y = (max(cut)+min(cut))/2;
rx = 0.011;
ry = (max(cut)-min(cut))/2+0.025;
if r.number==11 && columns(1)==3, rx = 0.05; ry = 0.019; end

% Work in fractions of the axes and convert back to data coordinates.
toX = @(v) xx(1)+span*v;
if logScale, toX = @(v) 10.^(xx(1)+span*v); end
toY = @(v) yl(1)+diff(yl)*v;
t = linspace(0,2*pi,80);
line(ax,toX(x+rx*cos(t)),toY(y+ry*sin(t)),'Color','k', ...
    'LineWidth',1,'HandleVisibility','off');
tip = [x y]+offset;
u = offset/norm(offset);
v = [-u(2) u(1)];
base = tip-0.017*u;
head = [tip; base+0.007*v; base-0.007*v];
line(ax,toX([x tip(1)]),toY([y tip(2)]),'Color','k', ...
    'LineWidth',1,'HandleVisibility','off');
patch('Parent',ax,'XData',toX(head(:,1)),'YData',toY(head(:,2)), ...
    'FaceColor','k','EdgeColor','k','HandleVisibility','off');
align = 'center';
if offset(2)==0, align = 'left'; end
text(ax,toX(tip(1)+0.012*u(1)),toY(tip(2)+0.047*u(2)),label, ...
    'FontName','Times New Roman','FontSize',14,'Color','k', ...
    'HorizontalAlignment',align,'VerticalAlignment','middle');
end

function convergence_panels(fig,r,colors)
% Fig. 6. Each curve ends at its own last recorded iteration.
styles = {'-','-.','--'};
names = arrayfun(@(d) sprintf('\\epsilon = %.1f',d),r.decay,'UniformOutput',false);
captions = {'(a) Transmit power in Algorithm 2.', ...
    '(b) Constraint violation (57) in Algorithm 2.', ...
    '(c) Transmit power in Algorithm 3.'};
for panel = 1:3
    ax = paper_axes(fig,[0.054+0.331*(panel-1) 0.22 0.262 0.735],12);
    if panel==1
        for k = 1:numel(r.decay)
            plot(ax,r.power_dBm{k},styles{k},'Color',colors(k,:),'LineWidth',1.5);
        end
        set(ax,'XLim',[1 max(cellfun(@numel,r.power_dBm))]);
        power_limits(ax,vertcat(r.power_dBm{:}),[3 10],1);
        xlabel(ax,'Number of Cumulative Iterations');
        ylabel(ax,'Transmit Power (dBm)');
    elseif panel==2
        for k = 1:numel(r.decay)
            plot(ax,r.violation{k},[styles{k} 'o'],'Color',colors(k,:), ...
                'LineWidth',1.5,'MarkerSize',5);
        end
        n = max(cellfun(@numel,r.violation));
        set(ax,'XLim',[1 n],'XTick',1:n,'YScale','log');
        xlabel(ax,'Number of Outer-loop Iterations');
        ylabel(ax,'Constraint Violation');
    else
        % The first ZF point is the initial design, before any position sweep.
        plot(ax,r.zf_dBm,'-o','Color',colors(1,:),'LineWidth',1.5,'MarkerSize',5);
        set(ax,'XLim',[1 numel(r.zf_dBm)]);
        if numel(r.zf_dBm)<=6, set(ax,'XTick',1:0.5:numel(r.zf_dBm)); end
        power_limits(ax,r.zf_dBm,[5 30],5);
        xlabel(ax,'Number of Iterations');
        ylabel(ax,'Transmit Power (dBm)');
    end
    if panel<3
        legend(ax,names,'Location','northeast','FontName','Times New Roman', ...
            'FontSize',11,'Interpreter','tex');
    end
    text(ax,0,0,captions{panel},'Units','normalized','Position',[0.5 -0.24 0], ...
        'HorizontalAlignment','center','FontName','Times New Roman', ...
        'FontSize',15,'Color','k');
end
end
