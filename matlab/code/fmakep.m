function fmakep(hFig)
%
%  This function cleans up a plot to make it more aesthetically pleasing
%
if nargin < 1
    hFig = gcf;
end

set(hFig,'color',[.0,.0,.3]);

hAxis = findobj(hFig,'type','axes');

set(hAxis,'color',[0 0 0],'box','on','xcolor',[1 0 0],'ycolor',[1 0 0],...
    'zcolor',[1 0 0],'fontsize',16,'fontweight','bold','linewidth',3);


labels = [get(hAxis,'xlabel');get(hAxis,'ylabel');get(hAxis,'title')];
if iscell(labels)
    labels = [labels{:}];
end

set(labels,'color',[1 1 1],'fontsize',18,'fontweight','bold');




for jj = 1:length(hFig)
    hLine = findobj(hFig(jj),'type','line');
    
    
    pointRange = [0     5 16 ;...
        5    20 12 ;...
        20  100 08 ;...
        100 1e3 06 ;...
        1e3 Inf 04];
    
    markerRange = [0    5 16 ;...
        5    10 12 ;...
        10   20 08 ;...
        20  100 04 ;...
        100 1e3 04 ;...
        1e3 Inf 02];
    
    lineRange = [   0   1   5 ;...
        1   2   3 ;...
        3   10  2 ;...
        10  Inf 1 ] ;
    
    
    
    for ii = 1:length(hLine)
        M = get(hLine(ii),'marker');
        LS = get(hLine(ii),'linestyle');
        x = get(hLine(ii),'xdata');
        y = get(hLine(ii),'ydata');
        N = length(x);
        xLen = diff(get(get(hLine(ii),'parent'),'xlim'));
        yLen = diff(get(get(hLine(ii),'parent'),'ylim'));
        
        if N==1
            dist = 1e-5;
        else
            dist = sum(((x(2:end)-x(1:(end-1)))./xLen).^2 + ...
                ((y(2:end)-y(1:(end-1)))./yLen).^2);
        end
        if isnan(dist) || isinf(dist)
            dist = 5;
        end
        
        if ~strcmpi(M,'none')
            if strcmpi(M,'.')
                ind = find((pointRange(:,1) <= N) + (pointRange(:,2) > N) == 2);
                set(hLine(ii),'markersize',pointRange(ind,3));
            else
                ind = find((markerRange(:,1) <= N) + (markerRange(:,2) > N) == 2);
                set(hLine(ii),'markersize',markerRange(ind,3));
            end
        end
        
        if ~strcmpi(LS,'none')
            ind = find((lineRange(:,1) <= dist) + (lineRange(:,2) > dist) == 2);
            set(hLine(ii),'markersize',lineRange(ind,3));
        end
    end
end