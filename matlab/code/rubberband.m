function varargout = rubberband(mode,call,firstArg)
%
%   This is a utility function for creating rubber bands on plots and then
%   running a function with the limits.
%   
%   First Call:
%       rubberband('init','function',firstArg)
%           Initializes the current axis with rubberband.  Sets 
%       the axis buttondwnfcn and uses the axis userdata
%       
%   Second Call:  The mouse is pressed down in the axis.  Stores the
%   location, plots a rectangle starting and ending at that point, and sets
%   the figure windowbuttonmotionfcn and windowbuttonupfcn.
%
%   Third Call: Called from mouse motion, rescales the rectangle
%
%   Fourth Call: Called from releasing the mouse button.  Finds the point
%   where the button was released and calls function(firstArg,position)
%   where function is the function name used in the init call, same with
%   firstArg, and the position is [Xi,Yi;Xf,Yf] in the units of the map.
%   Logrythmic scale is correctly handled.
%
%   Written by Charlie Sievers

if strcmp(lower(mode),'init')
    if nargin < 3
        firstArg = '';
    end
    if nargin < 2
        call = '';
    end
    set(gca,'ButtonDownFcn','rubberband(''down'')');
    
    xtype = strcmp(get(gca,'xscale'),'linear');
    ytype = strcmp(get(gca,'yscale'),'linear');
    
    set(gfa,'userdata', struct('call',call,'firstArg',firstArg));
    set(gcf,'WindowButtonUpFcn','rubberband(''up'')');
    set(get(gca,'children'),'ButtonDownFcn','rubberband(''down'')')
    hold on
elseif strcmp(lower(mode),'down')
    %    disp('Down')
    pointOne = getPoint;
    pointTwo = pointOne;
    set(gcf,'WindowButtonMotionFcn','rubberband(''motion'')');
    h = plot([pointOne(1),pointOne(1),pointTwo(1),pointTwo(1),pointOne(1)],...
        [pointOne(2),pointTwo(2),pointTwo(2),pointOne(2),pointOne(2)],'w');
    set(h,'linewidth',4);
    c = get(gca,'color');
    if (mean(c) < 0.5)
        set(h,'color',[1 1 1])
    end
    ud = struct('pointOne',pointOne,'h',h,'callback',get(gfa,'userdata'),'axes',gca);
    set(gfa,'userdata',ud);
elseif strcmp(lower(mode),'motion')
    %   disp('Motion')
    ud = get(gfa,'userdata');
    if isempty(ud) || ~isfield(ud,'callback')
        return
    end
    xLim = get(gca,'xlim');
    yLim = get(gca,'ylim');
    pointTwo = getPoint;
    pointOne = ud.pointOne;
    set(ud.h,'xdata',[pointOne(1),pointOne(1),pointTwo(1),pointTwo(1),pointOne(1)],...
        'ydata',[pointOne(2),pointTwo(2),pointTwo(2),pointOne(2),pointOne(2)]);
    set(gca,'xLim',xLim,'ylim',yLim')
elseif strcmp(lower(mode),'up')
    %   disp('Up');
    ud = get(gfa,'userdata');
    if isempty(ud) || ~isfield(ud,'callback')
        return
    end
    set(gca,'ButtonDownFcn','');
    set(get(gca,'children'),'ButtonDownFcn','');
    set(gcf,'WindowButtonMotionFcn','');
    set(gcf,'WindowButtonUpFcn','');
    set(gfa,'userdata',ud.callback);
    pointTwo = getPoint;
    pointOne = ud.pointOne;
    delete(ud.h)
    band = [pointOne;pointTwo];
    band = [sort(band(:,1)),sort(band(:,2))];
    if ~isempty(ud.callback) && (sum(diff(band,1)) > 0)
        feval(ud.callback.call,ud.callback.firstArg,band);
    end
elseif strcmp(lower(mode),'stop')
    set(gca,'ButtonDownFcn','');
    set(get(gca,'children'),'ButtonDownFcn','');
    set(gcf,'WindowButtonMotionFcn','');
    set(gcf,'WindowButtonUpFcn','');
elseif strcmp(lower(mode),'point');
    [varargout{1},varargout{2}] = getPoint;
end

return

function [point,pointerInAxes] = getPoint
monitorSize = get(0,'MonitorPositions');
pointerLocation = get(0,'pointerLocation');
figurePosition  = get(gcf,'position');
axesPosition    = get(gca,'position');
if (strcmpi(get(gcf,'units'),'normalized'))
    figurePosition  = figurePosition .* monitorSize([3,4,3,4]);
end

xlim = get(gca,'xlim');
ylim = get(gca,'ylim');

xtype = strcmp(get(gca,'xscale'),'linear');
ytype = strcmp(get(gca,'yscale'),'linear');


pointerInFigure = (pointerLocation - figurePosition(1:2)) ./ figurePosition(3:4);
pointerInAxes =   (pointerInFigure - axesPosition(1:2)) ./ axesPosition(3:4);


point = [0,0];
if (xtype == 1) % Linear
    point(1) = xlim(1) + pointerInAxes(1) * diff(xlim);
else
    point(1) = exp(log(xlim(1)) + pointerInAxes(1) * diff(log(xlim)));
end
if (ytype == 1) % Linear
    point(2) = ylim(1) + pointerInAxes(2) * diff(ylim);
else
    point(2) = exp(log(ylim(1)) + pointerInAxes(2) * diff(log(ylim)));
end

return

function h = gfa
h = findobj(gcf,'tag','FirstAxes');
if isempty(h)
    h = gca;
    set(gca,'tag','FirstAxes');
end
return

