function spotl(name,lat,long,height)
% spotl   Creates a GUI for generating and analyzing tidal loading.
% 
%   This is the front end gui for the spotl MATLAB package, designed to
%   build the inputs for and run NLOADF, display the outputs, as well as
%   use those outputs to run hartid.
% 
%   nloadf computes the static tidal loading for an harmonic 
%   hartid combines multiple harmonic tidal loading data to create a time 
%       series of either the tides themselves or the tidal loading
% 
%   The function spotl can be called a variety of ways:
% 
%   spotl(name,lat,long,height):  Lat,long, and height must
%       be row vectors of the same length, see createStation.
% 
%   spotl(station)  Where station is a valid station, see createStation
% 
%   spotl(loadData) Where loadData is the output structure of nloadf.  The
%       gui will load the station data contained in loadData for future
%       nloadf calls, but won't update the nloadf gui parameters to match. 
%       
% 
%   The gui is roughly divided into three main parts: the left column is
%   used to run nloadf, the bottom row is used to create and time series,
%   and the tab/axis section is for display.  
% 
% 
%   If you need to extract the loads data you manually:
% 
%   hFig = get(gcf,'userdata');
%   loadOut = get(hFig.currentLoadDataHandle,'userdata');
% 
%   To manually extract the station data:
% 
%   hFig = get(gcf,'userdata')
%   Station =  get(hFig.StationInfoH,'userdata');
% 
%   Tabs:  There are currently 6 tabs, Stations, Load, X-Y, Tides, Hartid
%       each one of these has it's own axis, but only one of which is
%       visible at any given time.  Furthermore, with the exception of the
%       time on time series, each is automatically updated only when it
%       needs to be.
% 
%           Each tab has a uicontextmenu option called, "Print To Figure."
%       This option copies the current axis to a new figure and removes all
%       callback.  This is recommend if you want to save, export, or work
%       with any plots.  Furthermore, some, but not all, of the tabs have a
%       "Write to Workspace" option which puts the current plot data into
%       the workspace.
% 
%   Tab: Stations
%        This plots the current station information.  The stations
%   are plotted as red circles on a map.  If some stations are selected (it
%   defaults to no selection) then those stations are plotted with
%   different colors and shapes.  If a polygon file is selected, the
%   boundary of that polygon is plotted in black.  If a separate tidal
%   model is selected for inside the polygon, the boundaries of that model
%   are plotted in pink.  If pointSource, the locations of the source are
%   also plotted.
%   
%   Tab: Load
%       This plots mini histograms of the load data on a map.  This tab 
%   takes the field selected in "Hartid Select-X" and "Az-X" and plots a 
%   histogram of the absolute value of the load data for that field for the
%   various harmonics.  You can change the size of the histograms by
%   changing the values of delX and delY in the subfunction plotLoad.  The
%   Station Selection is unused.
% 
%   Tab: X-Y
%       This tab will plot a vector field on a map.  The vector will have        
%   the x component found in "Hartid Select-X" and the y component found in
%   in "Hartid Select Y."  Furthermore, only one darwin constituent will be  
%   plotted at a time and one phase selection.  If Hartid Select is set to
%   Angle, the Phase Angle selection is ignored and the magnitude of the
%   vector is the abs("Hartid Select-X") and the direction of the angle is
%   phase(Hartid Select-X) with zero phase pointing north and increasing
%   counter-clockwise.  If "Hartid Select-Y" is not Angle, the X component
%   of the vector is real("Hartid Select-X" * exp(-i*"Phase Angle")) unless
%   "Phase Angle" is "abs" in which it's abs("Hartid Select-X").  Likewise
%   The Y component is real("Hartid Select-Y" * exp(-i*"Phase Angle"))
% 
%       The scale length for the vectors (dValue/dLong) is set in the 
%   subfunction plotVectorField with the variable scale length.  The value
%   is the length of the largest arrow in units of the diagonal of the
%   axis.
%   
%   Tab: Strain    
%       Strain will plot the strain ellipse for each station for a 
%   particular phase for one Darwin harmonic.  The white circle shows the 
%   zero strain value.  The red ellipse is the strain ellipse, with radii
%   less than the the white circle showing compressive stress and greater
%   being tensile stress.  The variable "radiusFactor" in plotStrain sets
%   the zero radius while the variable "scalingStrainFactor" sets the 
%   relative scaling from zero. 
%
%   Tab: Tides and Hartid
%       These two tab are similar in that they both call Hartid to create
%   timeseries.  The Tides tab plots the earth tides using the tidal models
%   selected in Tide Model Selection: World, and Tide Model Selection:
%   Polygon using the current polygon.  The Hartid tab uses the current
%   NLoadF data and Hartid-X and Az-X to plot the time series selected.
%   Both tab uses the 6 part timestamp to set t0 and the duration and step
%   size variables for setting up the timeseries.  
%       Unlike the other tabs, Tides and Hartid only plot the selected
%   stations.  If no stations are selected, then the timeline for all    
%   stations are plotted.  The stations are labeled based on their index
%   number which is displayed in Stations.  The time series can be
%   displayed either in absolute value, or by right clicking and selecting
%   Baseline, relative.  In the case of relative, the reference time series
%   is not displayed.  Furthermore, the data plotted can be accessed by
%   right clicking and selecting "Write to Workspace" which will place a
%   structure containing all the data into the base workspace.
%       These two tabs only run Hartid if it is needed.  If you change
%   the NLOADF data or the tidal models, then it will always rerun, but
%   changing the time will not.  Instead, a label is displayed in the lower
%   right corner of the plot saying, "Plot Not Current" until the "Update
%   Plot" is selected, which replots with the new time.  If you update the
%   time while Hartid is selected and then change the Hartid Select-X to a
%   value not selected before, it will be plotted with the new time,
%   however switch to the previously selected will redisplay the old
%   timeseries without replotting until Update plot is selected.
%
%   The function Hartid can throw a warning when a doodson set is give that
%   it doesn't recognize.  In this case, that doodson set is ignored.  If
%   you wish to turn of the warning, run the command:
%
%   warning off SPOTL:IncompleteDoodsonSet
%       
%   Movies:
%
%       Spotl can make two different type of movies.  The first one, X-Y,  
%   plots a vector field in the same way as the "X-Y" tab, except the total
%   value is plotted, not broken down to phase and components.  The second
%   one, Strain, plots the total strain ellipse time series in the same
%   manner as the "Strain" tab.  Both movie types use Hartid and the
%   current time to generate the timeseries and both are always generated
%   on demand.  
%
%   The variables xyScaling, radius, and radiusScaling variables in the 
%   function makeMovie sets the scaling size for the two movie types.  
%   The variable pixelWidth sets the width of the movie while pixelHeight
%   is set internally to keep the scaling consistent.  The objects 
%   aviObj.FrameRate and aviObj.Quality set the video parameters.  See 
%   VideoWriter for details on these parameters.
%
%   It can sometimes take a while for a movie to be generated.  The figure
%   is automatically deleted when the movie is finished, but if you delete
%   the figure early or resize it, then the movie making process is
%   interpreted and no movie will be made.  
%
%   Written 3/2012 by Charlie Sievers at UNAVCO.  sievers@unavco.org
;
% This handles all callbacks
if (nargin == 2) && ischar(name) && ...
        ((length(lat) == 1 && isnumeric(lat) && ishandle(lat)) || ...
        strncmpi(name,'rubber',6))
    processCallback(name,lat);
    return
end


% This looks at the inputs and construct the gui, either
% from a station input or tidalLoad structure.
if (nargin ~= 2)
    loadFile = [];
    if (nargin == 1)
        if isfield(name,'Lat')
            station = makeStation(name);
        else
            station = name(1).Station;
            loadFile = name;
        end
        
    else
        station = makeStation(name,lat,long,height);
    end
    hFig = constructBaseGUI(station);
    if ~isempty(loadFile)
        hFig = updateTidalStructure(hFig,loadFile);
    end
    set(hFig.fig,'userdata',hFig);
    return
end

% In effect, you should never get here.  But if you do, do nothing.

return

function processCallback(command,handle)
% This directs all callbacks to the appropriate
% function.  Command says what function to call.  Handle
% normally give the handle of the calling object EXCEPT
% if the command starts with "rubber", which handles
% rubberbanding.

if isempty(gcbf)
    error(['NLoadf callbacks should only be called as ',...
        'callbacks, not from the command line.']);
end

% Start Process Control Section -- I'm skipping it for now.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% if strcmp(command,'clearQueue')
%     set(gcbf,'tag','clear');
%     pause(1);  % Flush out callbacks.
%     set(gcbf,'tag','open');
%     return
% end

% This effectively queues all callback and only
% processes one at a time.  This prevents
% synchronization issues by effectively creating a lock
% (thought MATLAB doesn't support such things)
% while (strcmp(get(gcbf,'tag'),'running'))
%     fprintf('Queueing Callback: %s.\n',command);
%     waitfor(gcbf,'tag');
%     fprintf('Running Queued Callack: %s.\n',command);
% end
% 
% if (strcmp(get(gcbf,'tag'),'clear'))
%     fprintf('Bailing Queued Callback: %s.\n', command);
%     return;  % Allows for resets.
% end

% The tag is open, so, continue.
%  set(gcbf,'tag','running');

% End Process Control Section 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

hFig = get(gcbf,'userdata');
if strcmp(command,'freeze')
    hFig = toggleFreezeFigure(hFig);
    set(hFig.fig,'userdata',hFig);
    return
end


if (hFig.isFrozen)
    fprintf('Attempt to handle callback while frozen ignored.');
    return
end


set(hFig.status,'string','Starting Callback');
switch command
    case 'checkWriteName'
        hFig = enableLoadWriteToWorkspaceIfPass(hFig);
    case 'darwinAll'
        set(findobj(hFig.darwinCheckBox,'enable','on'),...
            'value',1);
        hFig = setIsLoadDataStale(hFig);
    case 'darwinNone'
        set(hFig.darwinCheckBox,'value',0);
        hFig = setIsLoadDataStale(hFig);
    case 'darwinSymbol'
        set(hFig.loadDataCurrentText,'visible','on');
        hFig = setIsLoadDataStale(hFig);
    case 'importLoadFile'
        hFig = importLoadFileFromBaseWorkspace(hFig);
    case 'incrementHartidX',
        hFig.currentHartidX = hFig.currentHartidX + 1;
    case 'incrementHartidY'
        hFig.currentHartidY = hFig.currentHartidY + 1;
    case 'legendBaselineSelect'
        hFig = legendBaselineSelect(hFig,handle);
    case 'lineBaselineSelet'
        hFig = lineBaselineSelect(hFig,handle);
    case 'lineDelete'
        hFig = lineDelete(hFig,handle);
    case 'makeMovie'
        hFig = toggleFreezeFigure(hFig);
        hFig = makeMovie(hFig);
        hFig = toggleFreezeFigure(hFig);
    case 'notCurrentCheck'
        hFig = notCurrentCheck(hFig,handle);
    case 'plotTides'
        hFig = selectTab(hFig,'Tides');
    case 'pointSourceData'
        hFig = selectPointSourceVariable(hFig);
    case 'pointSourceCB'
        hFig = togglePointSource(hFig);
    case 'polygonSelect'
        hFig = polySelectConsistencyCheck(hFig,handle);
    case 'ptf'
        hFig = printToFigure(hFig);
    case 'overridePolygonDarwin'
        hFig = notCurrentCheck(hFig,handle);
        hFig = darwinCheck(hFig,0);
    case 'rubberbandStation'
        hFig = stationSelectBanded(hFig,handle);
    case 'rubberbandZoom'
        hFig = rubberbandZoom(hFig,handle);
    case 'rubberbandPanInit'
        hFig = panInit(hFig);
    case 'rubberbandPanMove'
        hFig = panMotion(hFig);
    case 'rubberbandPanStop'
        hFig = panStop(hFig);
    case 'runNLoadF'
        hFig = toggleFreezeFigure(hFig);
        hFig = runNLoadF(hFig);
        hFig = toggleFreezeFigure(hFig);
    case 'stationSelect'
        hFig = stationSelect(hFig);
    case 'tabs'
        hFig = selectTab(hFig,handle);
    case 'tideTypeChkBox'
        if (get(hFig.tabText(1),'userdata') == ...
                find(strcmpi(hFig.tabNames,'Hartid')))
            set(hFig.chboxType,'value',0);
            set(handle,'value',1);
        end
    case {'tideSelectWorld','tideSelectPoly'}
        hFig = notCurrentCheck(hFig,handle);
        hFig = darwinCheck(hFig,0);
        hFig.currentStation = hFig.currentStation + 1;
    case 'timeChange'
        hFig = doTimechange(hFig,handle);
    case 'uimenuZoom'
        indexZoom = find(ismember(hFig.zoomString,get(handle,'label')));
        set(hFig.zoom,'value',indexZoom);
        hFig = initZoom(hFig);
    case 'updatePlots'
        hFig = updateTabIfNeeded(hFig,1);
    case 'writeLoadData'
        hFig = writeLoadData(hFig);
    case 'writePlotDataToWorkspace'
        hFig = writePlotDataToWorkspace(hFig);
    case 'zoomBack'
        hFig = zoomBack(hFig);
    case 'zoomset'
        hFig = initZoom(hFig);
    otherwise
        disp(['Unknown Key: ',command]);
end
% Checks to see if the plots need to be updated

hFig = updateTabIfNeeded(hFig,0);

string = get(hFig.status,'string');
set(hFig.status,'string',['Finished: ',string]);
hFig = statusKerning(hFig);
set(hFig.fig,'UserData',hFig);
%  set(gcbf,'tag','open');

return

function hFig = updateTabIfNeeded(hFig,force)
% This function checks to see if a plot needs to be replotted.  The
% force flag forces additions checks (ie. Time) to match.

currentInd = get(hFig.tabText(1),'userdata');
currentTab = hFig.tabNames{currentInd};

% Make sure gca gets hFig.axes(currentInd).  This should already be the
% case but there are some exceptions, of course.
if (gca ~= hFig.axes(currentInd))
    hFig = selectTab(hFig,currentTab);
end


tideTypeHash = getTideTypeSelection(hFig);
if (~sum(strcmp({'Stations','Tides'},currentTab)) && tideTypeHash==0)
    hFig = deleteCurrentAxisContent(hFig);
    % Force it to replot next time.
    hFig.lastUpdated{currentInd}(1) = hFig.lastUpdated{currentInd}(1) - 1;
    return
end


set(hFig.notCurrent,'visible','off');
% See constructBaseGui for information about hFig.lastUpdated and the
% logic used in this function.
switch (currentTab)
    case 'Stations'
        if (hFig.currentStation > hFig.lastUpdated{currentInd}(1) ...
                || hFig.currentStationSelect > ...
                hFig.lastUpdated{currentInd}(2))
            hFig.lastUpdated{currentInd}(1) = hFig.currentStation;
            hFig.lastUpdated{currentInd}(2) = hFig.currentStationSelect;
            hFig = plotStations(hFig);
        end
    case 'Tides'
        if (hFig.currentStation > hFig.lastUpdated{currentInd}(1) ...
                || hFig.currentStationSelect > ...
                hFig.lastUpdated{currentInd}(2)) || (force && ...
                hFig.currentTime > hFig.lastUpdated{currentInd}(3))
            hFig.lastUpdated{currentInd} = [hFig.currentStation,...
                hFig.currentStationSelect,hFig.currentTime];
            hFig = plotTides(hFig);
        elseif (hFig.currentTime ~= hFig.lastUpdated{currentInd}(3))
            set(hFig.notCurrent,'visible','on');
        end
    case 'Hartid'
        pChange = ((hFig.currentStationSelect > hFig.lastUpdated{ ...
            currentInd}(1)) || (hFig.currentNLoadF > ...
            hFig.lastUpdated{currentInd}(2)) || tideTypeHash ~= ...
            hFig.lastUpdated{currentInd}(5));
        hChange = hFig.currentHartidX > hFig.lastUpdated{currentInd}(3);
        tChange = hFig.currentTime > hFig.lastUpdated{currentInd}(4);
        if (pChange || (tChange && force))
            hFig = plotHartid(hFig,1);
            hFig.lastUpdated{currentInd} = [...
                hFig.currentStationSelect, hFig.currentNLoadF,...
                hFig.currentHartidX,hFig.currentTime,tideTypeHash];
        elseif (~pChange && hChange)
            [hFig,isUpdated] = plotHartid(hFig,0);
            hFig.lastUpdated{currentInd}(3) = hFig.currentHartidX;
            if (isUpdated)
                hFig.lastUpdated{currentInd}(4) = hFig.currentTime;
            elseif (tChange)
                set(hFig.notCurrent,'visible','on');
            end
        elseif (~pChange && ~hChange && tChange)
            set(hFig.notCurrent,'visible','on');
        end
    case 'Load'
        if (hFig.currentStationSelect > hFig.lastUpdated{ ...
                currentInd}(1) || hFig.currentNLoadF > ...
                hFig.lastUpdated{currentInd}(2) || ...
                hFig.currentHartidX > hFig.lastUpdated{currentInd}(3)...
                || hFig.lastUpdated{currentInd}(4) ~= tideTypeHash)
            hFig.lastUpdated{currentInd} = [...
                hFig.currentStationSelect,...
                hFig.currentNLoadF,hFig.currentHartidX,tideTypeHash];
            hFig = plotLoad(hFig);
        end
    case 'X-Y'
        if (hFig.currentNLoadF > hFig.lastUpdated{currentInd}(1) ...
                || hFig.currentHartidX > hFig.lastUpdated{currentInd}(2) ...
                || hFig.currentHartidY> hFig.lastUpdated{currentInd}(3) ...
                || tideTypeHash ~= hFig.lastUpdated{currentInd}(4));
            hFig.lastUpdated{currentInd} = [hFig.currentNLoadF,...
                hFig.currentHartidX,hFig.currentHartidY,tideTypeHash];
            hFig = plotXYTab(hFig);
        end
    case 'Strain'
        if (hFig.currentNLoadF > hFig.lastUpdated{currentInd}(1) ...
            || hFig.currentHartidY > hFig.lastUpdated{currentInd}(2) ...
            || tideTypeHash ~= hFig.lastUpdated{currentInd}(3))
            hFig.lastUpdated{currentInd} = [hFig.currentNLoadF,...
                hFig.currentHartidY,tideTypeHash];
            hFig = plotStrain(hFig);
        end
    otherwise
        disp('Unimplemented Tab')
end
return

function hFig = selectTab(hFig,object)
% Figures out which tab is selected and makes only that plot
% and its children visible.
if ischar(object)
    index = find(ismember(get(hFig.tab,'tag'),object));
elseif (object == round(object))
    index = object;  % The index was given
else
    indexTab = find(hFig.tab == object);
    indexText = find(hFig.tabText == object);
    index = union(indexTab,indexText);
end

if (length(index) ~= 1) || index > length(hFig.tab)
    error('Bad Tab Selection: Ignoring');
end

% Reset Zoom before changing
% set(hFig.zoom,'value',4);
% hFig = initZoom(hFig);

% Colormap is a figure property, but I want it effectively to be
% an axis property.
oldIndex = get(hFig.tabText(1),'userdata');
if (oldIndex == index)  % No Change.
    return;
end

if ~isempty(oldIndex)
    set(hFig.axes(oldIndex),'userdata',colormap);
    colormap(get(hFig.axes(index),'userdata'));
    children = get(hFig.axes(oldIndex),'children');
    hFig.plotHandlesEnable(oldIndex).visible = ...
        findobj(children,'visible','on');
    hFig.plotHandlesEnable(oldIndex).hidden = ...
        findobj(children,'visible','off');
    set(children,'visible','off');
end

notIndex = find(1:length(hFig.tab) ~= index);
set(hFig.tabText(index),'color',[1 1 1]);
set(hFig.tabText(notIndex),'color',[ .4 .4 .4]);
set(hFig.axes(index),'visible','on');
set(hFig.axes(notIndex),'visible','off');

h = hFig.plotHandlesEnable(index).visible;
for ii = 1:length(h)
    if ishandle(h(ii))
        set(h(ii),'visible','on');
    end
end

if (ishandle(hFig.legend(index)))
    legend(hFig.axes(index),'show');
end
for ii = notIndex
    if ishandle(hFig.legend(ii))
        legend(hFig.axes(ii),'hide');
    end
end

set(hFig.fig,'currentAxes',hFig.axes(index));
set(hFig.tabText(1),'userdata',index);  % For quick access to tabs

return

function hFig = toggleFreezeFigure(hFig)
% Freezes the gui by disabling all uicontrols
% and overriding all callbacks. This is useful to allow MATLAB
% time to finish long program calls.
if (~hFig.isFrozen) % Freeze it
    objects = findobj(hFig.fig,'type','uicontrol');
    origValue = get(objects,'enable');
    hFig.unfreezeList = objects(strcmpi(origValue,'on'));
    hFig.isFrozen = 1;
    set(objects,'enable','off');
    % I need this here because even though the uicontrols
    % are stopped, buttondown function are still active
    % unless hFig declares the figure is frozen.
    set(hFig.fig,'userdata',hFig);
else % Unfreeze
    hFig.isFrozen = 0;
    set(hFig.unfreezeList,'enable','on');
    hFig.unfreezeList = [];
end


return

function hFig = statusKerning(hFig)
% Adds and remove new line characters to keep
% the status message box text visible.
nCharLine = 14;
string = get(hFig.status,'string');
nl = sprintf('\n');
if sum(string==nl)
    string(string==nl)= ' ';
end
space = find(string==' ');
iStart = 0;
for ii=1:length(space)
    if (ii==length(space))
        last = length(string);
    else
        last = space(ii+1)-1;
    end
    if ((last - iStart) > nCharLine)
        string(space(ii)) = nl;
        iStart = space(ii)+1;
    end
end
set(hFig.status,'string',string);
return

function hFig = notCurrentCheck(hFig,obj)
% Checks if the current loadTide data is current
v = get(obj,'value');
u = get(obj,'userdata');
if (v ~= u)
    set(obj,'userdata',v);
    hFig = setIsLoadDataStale(hFig);
end
return


function hFig = setIsLoadDataStale(hFig)
% Set the load data not current on.
if ~isempty(get(hFig.currentLoadDataHandle))
    set(hFig.loadDataCurrentText,'visible','on');
end
return

function hFig = initZoom(hFig)
%  The normal MATLAB zoom won't work because the entire
%  figure is an axis.  Hence I need to implement my own.

currentInd = get(hFig.tabText(1),'userdata');
hFig = panStop(hFig);

currentAxis = hFig.axes(currentInd);
fullAxis = get(hFig.tab(currentInd),'userdata');
if (isempty(fullAxis))
    fullAxis.xlim = get(currentAxis,'xlim');
    fullAxis.ylim = get(currentAxis,'ylim');
    fullAxis.xlimC = fullAxis.xlim;
    fullAxis.ylimC = fullAxis.ylim;
    set(hFig.tab(currentInd),'userdata',fullAxis);
end

value = get(hFig.zoom,'value');
switch (value)
    case 1 % Zoom Off
        rubberband('stop');
    case {2,5,6} % Zoom On, Zoom X, Zoom Y
        rubberband('stop');
        rubberband('init','spotl','rubberbandZoom');
    case 3 % Zoom Back
        callback = 'spotl(''zoomBack'',gcbo);';
        set(gca,'buttondownfcn',callback);
        set(get(currentAxis,'children'),'buttondownfcn',callback);
    case 4 % Zoom Reset
        set(hFig.zoom,'value',1);
        rubberband('stop');
        set(currentAxis,'xlim',fullAxis.xlim,'ylim',fullAxis.ylim);
    case 7 % Init Pan
        callback = 'spotl(''rubberbandPanInit'',gcbo);';
        set(currentAxis,'buttondownfcn',callback);
        set(get(currentAxis,'children'),'buttondownfcn',callback);
    otherwise
        fprintf('Unknown Zoom Value %d.\n',value);
end

return

function hFig = panInit(hFig)
% Initializes panning. Along with panStop and panMotion, it
% controls the panning manually (not with the built in MATLAB
% function)  It uses buttondownfcn and buttonmotionfcn
[~,pan.inAxis] = rubberband('point');
pan.xlim = get(gca,'xlim');
pan.ylim = get(gca,'ylim');
set(hFig.zoom,'userdata',pan);
set(gcf,'WindowButtonMotionFcn','spotl(''rubberbandPanMove'',gcbo);');
set(gcf,'WindowButtonUpFcn','spotl(''rubberbandPanStop'',gcbo);');
return

function hFig = panMotion(hFig)
% Move the axis

pan =   get(hFig.zoom,'userdata');
[~,inAxis] = rubberband('point');
motion = pan.inAxis - inAxis;

currentInd = get(hFig.tabText(1),'userdata');
fullAxis = get(hFig.tab(currentInd),'userdata');

xlim = pan.xlim + motion(1) * diff(pan.xlim);
ylim = pan.ylim + motion(2) * diff(pan.ylim);

% Coerse inside outer limits
if (xlim(1) < fullAxis.xlim(1))
    xlim = xlim + (fullAxis.xlim(1)-xlim(1));
end
if (xlim(2) > fullAxis.xlim(2))
    xlim = xlim + (fullAxis.xlim(2)-xlim(2));
end
if (ylim(1) < fullAxis.ylim(1))
    ylim = ylim + (fullAxis.ylim(1)-ylim(1));
end
if (ylim(2) > fullAxis.xlim(2))
    ylim = ylim + (fullAxis.ylim(2)-ylim(2));
end

fullAxis.xlimC = xlim;
fullAxis.ylimC = ylim;
set(hFig.tab(currentInd),'userdata',fullAxis);

set(gca,'ylim',ylim,'xlim',xlim);

return

function hFig = panStop(hFig)
set(gcf,'WindowButtonUpFcn','','WindowButtonMotionFcn','');
set(hFig.zoom,'userdata',[]);
return

function hFig = zoomBack(hFig)
currentInd = get(hFig.tabText(1),'userdata');
fullAxis = get(hFig.tab(currentInd),'userdata');
xlim = get(gca,'xlim');
ylim = get(gca,'ylim');
xlim = xlim + diff(xlim) * [-.25,.25];
ylim = ylim + diff(ylim) * [-.25,.25];

xlim = [max(fullAxis.xlim(1),xlim(1)),min(fullAxis.xlim(2),xlim(2))];
ylim = [max(fullAxis.ylim(1),ylim(1)),min(fullAxis.ylim(2),ylim(2))];
set(gca,'xlim',xlim,'ylim',ylim);

fullAxis.xlimC = xlim;
fullAxis.ylimC = ylim;

% Turn zoom out off if done
if sum([fullAxis.xlim,fullAxis.ylim]==[xlim,ylim])==4
    set(hFig.zoom,'value',1);
    hFig = initZoom(hFig);
end

return

function hFig = rubberbandZoom(hFig,limits)
% Zooms into and out of an axis.
value = get(hFig.zoom,'value');
switch (value)
    case 2
        set(gca,'xlim',limits(1:2,1),'ylim',limits(1:2,2));
    case 5
        set(gca,'xlim',limits(1:2,1));
    case 6
        set(gca,'ylim',limits(1:2,2));
end
currentInd = get(hFig.tabText(1),'userdata');
fullAxis = get(hFig.tab(currentInd),'userdata');
fullAxis.xlimC = get(gca,'xlim');
fullAxis.ylimC = get(gca,'ylim');
set(hFig.tab(currentInd),'userdata',fullAxis);
hFig = initZoom(hFig);
return


function hFig = writeLoadData(hFig)
% Puts the current loadData into the base workspace
name  = get(hFig.saveDataNameEdit,'String');
value = get(hFig.currentLoadDataHandle,'userdata');
assignin('base',name,value);
fprintf('LoadData written to workspace: %s\n',name);
return

function hFig = stationSelect(hFig)
% Initializes the station selections.
hFig = selectTab(hFig,'Stations');
rubberband('init','spotl','rubberbandStation');
return

function hFig = stationSelectBanded(hFig,LLH)
% Finishes the station selections
station =  get(hFig.StationInfoH,'userdata');
lat = station.Lat;
long = mod(station.Long+180,360)-180;
sel = find((long >= LLH(1,1)) + (long <= LLH(2,1)) + ...
    (lat >= LLH(1,2)) + (lat <= LLH(2,2)) == 4);
set(hFig.stationSelection,'userdata',sel);
if length(sel)
    set(hFig.stationSelectionText,'string',...
        sprintf('Stations: %d',length(sel)));
else
    set(hFig.stationSelectionText,'string','Stations: All');
end
hFig.currentStationSelect = hFig.currentStationSelect + 1;
return


function hFig = polySelectConsistencyCheck(hFig,obj)
% Looks to see if polygon changed values
% and make appropriate consistency changes.
hFig = notCurrentCheck(hFig,obj);
polyValue = getStringMenuSelection(hFig.polygonSelectH);
if ~strcmp(polyValue,get(hFig.polygonSelectH,'tag'))
    set(hFig.polygonSelectH,'tag',polyValue);
    hFig.currentStation = hFig.currentStation + 1;
    darwinCheck(hFig);
end
isEnabled = get(hFig.tideModelSelectPolyH,'enable');
if strcmpi(polyValue,'None') && strcmpi(isEnabled,'on')
    set(hFig.tideModelSelectPolyH,'enable','off');
    set(hFig.polygonOverrideDarwin,'enable','off');
elseif ~strcmp(polyValue,'None') && strcmpi(isEnabled,'off')
    set(hFig.tideModelSelectPolyH,'enable','on');
    set(hFig.polygonOverrideDarwin,'enable','on');
end
return

function hFig = darwinCheck(hFig,dumbyArg)
% Correctly sets the enabled/disabled Darwin harmonic objects
% when the tidal models change
tideWorld = getStringMenuSelection(hFig.tideModelSelectWorldH);
tidePoly  = getStringMenuSelection(hFig.tideModelSelectPolyH);

isEnabled = get(hFig.tideModelSelectPolyH,'enable');
allowOverride = get(hFig.polygonOverrideDarwin,'value');

darwinInd = hFig.tideNameMap{strcmp(tideWorld,...
    hFig.tideName)};

if (strcmpi(isEnabled,'on')) && ~allowOverride
    darwinInd = intersect(darwinInd,...
        hFig.tideNameMap{strcmp(tidePoly,...
        hFig.tideName)});
end

hDarwinOn  = hFig.darwinCheckBox(darwinInd);
hDarwinOff = hFig.darwinCheckBox(~ismember(1:length(...
    hFig.darwinCheckBox),darwinInd));

set(hDarwinOn,'enable','on');
set(hDarwinOff,'enable','off','value',0);

return


function hFig = lineBaselineSelect(hFig,handle)
hLine = get(handle,'userdata');
menu = findobj(get(gca,'uicontextmenu'),'label','BaseLine');
ud = get(menu,'userdata');
hFig = legendBaselineSelect(hFig,ud.hMenu(hLine==ud.hLine));
return

function hFig = legendBaselineSelect(hFig,object)
% This function switches time plots from absolute to relative
hParent = get(object,'parent');
data    = get(hParent,'userdata');
hMenu = data.hMenu(2:end);
hLines = data.hLine;

indexOld = find(strcmp(get(hMenu,'tag'),'on'));
set(hMenu(indexOld),'tag','off');

if ~isempty(indexOld);
    lab = get(hMenu(indexOld),'Label');
    lab(1) = ' ';
    set(hMenu(indexOld),'label',lab);
    ydata = get(hLines(indexOld),'ydata');
    for ii = 1:length(hLines)
        if (ii==indexOld)
            set(hLines(ii),'visible','on');
        else
            set(hLines(ii),'ydata',get(hLines(ii),'ydata')+ydata);
        end
    end
end

if ~sum(hMenu==object)
    return % Remove old offset only
end

indexNew = find(hMenu==object);
lab = get(hMenu(indexNew),'label');
lab(1) = 'x';
set(hMenu(indexNew),'tag','on','label',lab);
ydata = get(hLines(indexNew),'ydata');
set(hLines(indexNew),'visible','off');
for ii = 1:length(hLines)
    if (ii ~= indexNew)
        set(hLines(ii),'ydata',get(hLines(ii),'ydata')-ydata);
    end
end

return

function string = getStringMenuSelection(handle)
% Returns the currently selected string from a listbox or popupmenu

if ~(ishandle(handle) && strcmpi(get(handle,'type'),'uicontrol') ...
        && sum(strcmpi({'popupmenu','listbox'},get(handle,'style'))))
    error(['Attempting to get a uicontrol string selection ',...
        'from a bad object.']);
end
stringCell = get(handle,'string');
value = get(handle,'value');
if isempty(value)
    string = '';
elseif length(value) == 1
    string = stringCell{value};
else
    string = stringCell(value);
end
return


function hFig = doTimechange(hFig,handle)
% Callback for changes in time/duration/NStep.  It
% doesn't replot, but does a consistency check.
value = str2num(get(handle,'String'));
oldValue = get(handle,'userdata');
if isempty(value)
    set(handle,'String','','userdata',-1);
    return
end
if (value ~= oldValue)
    hFig.currentTime = hFig.currentTime + 1;
    set(handle,'userdata',value);
end

return

function hFig = runNLoadF(hFig)
% This function calls nloadf.  Most of the function involve
% getting the run information from the gui object.  Furthermore,
% this function effectually freezes the gui during execution preventing
% synchronization errors.  (Well, not really synchronization errors,
% but you get the idea.)

set(hFig.status,'string','Running NLoadF');

green = getStringMenuSelection(hFig.greenModelSelectH);
tideModelWorld = getStringMenuSelection(hFig.tideModelSelectWorldH);
tideModelPoly  = getStringMenuSelection(hFig.tideModelSelectPolyH);
checkboxDarwin = get(hFig.darwinCheckBox,'value');
checkboxDarwin = logical([checkboxDarwin{:}]);

station = get(hFig.StationInfoH,'userdata'); %#ok<NASGU>

darwin = hFig.DarwinS(checkboxDarwin);
polygon = getStringMenuSelection(hFig.polygonSelectH);
usePolygon = ~strcmpi(polygon,'None');
polyOverride = get(hFig.polygonOverrideDarwin,'value'); %#ok<NASGU>

usePointSource  = get(hFig.usePointSource,'value');
pointSourceData = get(hFig.pointSourceData,'userdata'); %#ok<NASGU>

overrideLndSea = get(hFig.overrideLndSea,'value');
overrideCourse = get(hFig.overrideCourse,'value');

gridFactorWorld = getStringMenuSelection(hFig.worldGridFactorPU);
gridFactorPoly = getStringMenuSelection(hFig.polyGridFactorPU);


NRuns = length(darwin) * (1+usePolygon);
if (NRuns == 0)
    msgbox('No darwin modes were seleclected, bailing NLoadF');
    return;
end

if ~strcmpi(polygon,'None')
    polygon = readPolygonFile(polygon); %#ok<NASGU>
else
    polygon = readPolygonFile; %#ok<NASGU>
end


argString='';
if (overrideLndSea);
    argString = [argString,',''overrideLndsea'''];
end
if (overrideCourse)
    argString = [argString,',''overrideCourse'''];
end
if (usePointSource)
    argString = [argString,',''PointSource'',pointSourceData'];
end

polyArgString  = argString;
noPolyArgString = [argString,',''gridFactor'',',gridFactorWorld];
worldArgString = noPolyArgString;
if (usePolygon)
    worldArgString = [worldArgString,',''polygonExclude'',',...
        'polygon.file'];
    polyArgString = [polyArgString,',''polygonInclude'',',...
        'polygon.file'];
    polyArgString = [polyArgString,',''gridFactor'',',gridFactorPoly];
    if (str2num(gridFactorPoly) > 3)
        polyArgString = [polyArgString,',''seekpolygon'''];
    end
    
end


green = readGreensFunctionFile(green); %#ok<NASGU>
iCountCall = 0;
iModel = 0;
hWait = waitbar(0,'Calling NLoadf','name','Running NLoadf');

while (iCountCall < NRuns)
    iCountCall = iCountCall + 1;
    iModel = iModel + 1;
    modelStr = [darwin{iModel},'.',tideModelWorld];
    waitbar(iCountCall/NRuns,hWait,sprintf(['%d nloadf calls of %d\n',...
        'Current Model: %s'],iCountCall-1,NRuns,modelStr));
    model = readTideModelFile(modelStr); %#ok<NASGU>
    if (usePolygon)
        
        % A complicated check to see if the Darwin symbol exists
        % for this polygon model.
        useTide = sum(hFig.tideNameMap{find(strcmp(hFig.tideName,...
            tideModelPoly))} == find(strcmp(hFig.DarwinS,...
            darwin{iModel}))); %#ok<FNDSB>
        
        if (useTide)  % Call the world model with a polygon
            eval(['out(iCountCall) = nloadf(station,model,green,',...
                '''g''',worldArgString,');']);
        else  % Call the world model, but ignore the polygon
            % Because this mode doesn't have a polygon tidal model
            eval(['out(iCountCall) = nloadf(station,model,green,',...
                '''g''',noPolyArgString,');']);
            NRuns = NRuns - 1;
            continue;
        end
        
        
        iCountCall = iCountCall + 1;
        polyModelStr = [darwin{iModel},'.',tideModelPoly];
        polyModel = readTideModelFile(polyModelStr); %#ok<NASGU>
        
        waitbar(iCountCall/NRuns,hWait,sprintf(['%d nloadf calls of %d\n',...
            'Current Model: %s'],iCountCall-1,NRuns,polyModelStr));
        
        eval(['out(iCountCall) = nloadf(station,polyModel,green,''g''',...
            polyArgString,');']);
        
    else
        eval(['out(iCountCall) = nloadf(station,model,green,''g''',...
            noPolyArgString,');']);
    end
end  % End NLoaf Loop
delete(hWait);


% Combine the polygon and world structures.
out = combineTideStruct(out); %#ok<NODEF>

% Add Earth Tide
out = computeEarthTide(out,'add');

hFig = updateTidalStructure(hFig,out);

set(hFig.loadDataCurrentText,'visible','off');

return


function hFig = togglePointSource(hFig)
hFig = setIsLoadDataStale(hFig);
value = get(hFig.usePointSource,'value');
if (value == 0)
    set(hFig.pointSourceData,'enable','off');
else
    set(hFig.pointSourceData,'enable','on');
    if isempty(get(hFig.pointSourceData,'userdata'))
        hFig=selectPointSourceVariable(hFig);
        if isempty(get(hFig.pointSourceData,'userdata'))
            set(hFig.pointSourceData,'enable','off');
            set(hFig.usePointSource,'value',0);
        end
    end
end
hFig.currentStation = hFig.currentStation + 1;
return

function hFig = selectPointSourceVariable(hFig)
% Creates a figure for dialog for selecting a variable from the base
% workspace to be the point source data.
hFig = setIsLoadDataStale(hFig);
varListPass = getMatchingStructuresFromWorkspace({'Station','Area'});
if isempty(varListPass)
    hFig = toggleFreezeFigure(hFig);
    h = msgbox(sprintf(['No Point Source structures found in the ',...
        'MATLAB \nworkspace.  Please create such a \nstructure and ',...
        'retry loading point source data.']),'No Point Source');
    set(findobj(h,'type','text'),'fontsize',16);
    p = get(h,'position');
    set(h,'position',[p(1:2),p(3:4) .* [1.5 1.5]])
    uiwait(h)
    hFig = toggleFreezeFigure(hFig);
    return
end
[hFig,varname,wasCancelled] = getNameFromListGui(hFig,varListPass,...
    'Select Point Source','Select a variable for Point Source.');

if (wasCancelled)
    return;
end
var = evalin('base',[varname,';']);
set(hFig.pointSourceData,'userdata',var,'string',varname);

% Only call plot Station if this function wasn't
% called by togglePointSource.  TogglePointSource
% calls plotStation independently.
x = dbstack;
if ~strcmp(x(2).name,'togglePointSource')
    hFig = plotStation(hFig);
end
hFig.currentStation = hFig.currentStation + 1;
return

function hFig = importLoadFileFromBaseWorkspace(hFig)
list = getMatchingStructuresFromWorkspace({'Station','Info', ...
    'Darwin','DoodsonNum','gravLoadTide',...
    'potentialHeight','displacement','tilt','strain'});

if isempty(list)
    hFig = toggleFreezeFigure(hFig);
    h=msgbox('No load structures found in base workspace.',...
        'Load Structures Not Found');
    set(find(h,'type','text'),'fontsize',16,'fontname',hFig.fontname);
    uiwait(h)
    hFig = toggleFreezeFigure(hFig);
    return
end

[hFig,name,wasCancelled] = getNameFromListGui(hFig,list,...
    'Load Structure Import','Which load structure do you want to load?');

if (wasCancelled)
    return;
end

out = evalin('base',[name,';']);
out = combineTideStruct(out);
hFig = updateTidalStructure(hFig,out);

station = out(1).Station;
str = sprintf(['Number Stations:    %d\nRange Long: %.2f     %.2f\n',...
    'Range Lat:     %.2f     %.2f\t'],length(station.Lat),...
    min(station.Long),max(station.Long),min(station.Lat),max(station.Lat));
set(hFig.StationInfoH,'String',str,'userdata',station);

set(hFig.loadDataCurrentText,'visible','on');

return

function list = getMatchingStructuresFromWorkspace(fieldsMatch)
% Finds a list of variables from the base workspace that
% are structures whos fields include, but not exclusively,
% fieldsMatch.
vars = evalin('base','whos;');
vars = vars(strcmp({vars.class},'struct'));
list = {};
for ii = 1:length(vars)
    fields = evalin('base',['fieldnames(',vars(ii).name,');']);
    if ~sum(~ismember(fieldsMatch,fields))
        list{end+1} = vars(ii).name; %#ok<AGROW>
    end
end
return

function [hFig,name,wasCancelled] = getNameFromListGui(hFig,list,figName,...
    hdrName)
%  Constructs a figure for selecting a value from a list with both
% a cancel and OK button.

set(hFig.status,'string','Waiting for Input');

fig = figure('menubar','none','name',figName,...
    'color',hFig.figColor);
p = get(fig,'position');
set(fig,'position',[p(1:2),260,400],'numberTitle','off');
hList = uicontrol('units','normalized','position',[.1 .35 .8 .4],...
    'string',list,'style','listbox','fontsize',18,...
    'fontname',hFig.fontname);
uicontrol('units','normalized','style','text','String',hdrName,...
    'fontsize',18,'fontname',...
    hFig.fontname,'position',[.1 .8 .8 .15],'backgroundcolor',...
    hFig.figColor,'foregroundcolor',hFig.fontColor);
hOK = uicontrol('units','normalized','position',[.55 .1 .35 .2],...
    'callback','delete(gcbo);','tag','OK','fontsize',18,...
    'fontname',hFig.fontname,'String','OK');
hCancel = uicontrol('units','normalized','position',[.1 .1 .35 .2],...
    'callback',['set(gcbo,''userdata'',1);delete(findobj(gcbf',...
    ',''tag'',''OK''));'],'userdata',0,'fontsize',18,...
    'fontname',hFig.fontname,'String','Cancel');
hFig = toggleFreezeFigure(hFig);
waitfor(hOK);
hFig = toggleFreezeFigure(hFig);
if (~ishandle(fig))
    wasCancelled = 1;
    name = '';
else
    wasCancelled = get(hCancel,'userdata');
    name = getStringMenuSelection(hList);
    delete(fig);
end
return


function [rLong,rLat] = setMap(hFig,axis)
% Places a map on the input axis.
hMap = findobj(hFig.giantAxes,'tag','map');
if ~isempty(hMap) % The map already Existed
    ud = get(hMap,'userdata');
    rLong = ud.rLong;
    rLat  = ud.rLat;
else  % Create it.
    [hMap,rLong,rLat] = makeMap(hFig);
end

% Copy the axis over and set the various parameters
set(axis,'clim',[1,2],'climmode','manual');
colormap(axis,[0 .8 0 ; 0 0 1]);
hMap = copyobj(hMap,axis);

set(hMap,'tag','','userdata','','visible','on');
set(axis,'ydir','normal','xlim',rLong,'ylim',rLat);
hold(axis,'on');

return

function [hMap,rLong,rLat] = makeMap(hFig)
% Makes an invisible map and places on the giant axes.  This
% allows me to use copyobj to place it where needed.

axisPosition = get(hFig.axes(1),'position');
figurePosition = get(hFig.fig,'position');
figurePositionNorm = get(hFig.fig,'units');
if (strcmpi(figurePositionNorm,'normalized'))
    monitor = get(0,'monitorPositions');
    figurePosition = figurePosition .* monitor;
end
pixels = axisPosition([3,4]) .* figurePosition([3,4]);
ratioAxis = pixels(2) / pixels(1);  % Aspect Ratio

station = get(hFig.StationInfoH,'userdata');
lat = station.Lat;
long = mod(station.Long+180,360)-180;

latRange = [min(lat),  max(lat)];
longRange = [min(long),max(long)];

deltaLat  = max(diff(latRange)*1.2,1.5);
deltaLong = max(diff(longRange)*1.2,1.5);
ratioLL = deltaLat / deltaLong;
if (ratioLL <= ratioAxis)
    deltaLat = deltaLong * ratioAxis;
else
    deltaLong = deltaLat / ratioAxis;
end

rLat = deltaLat * [-.5, .5] + sum(latRange)/2;
rLong = deltaLong * [-.5,.5] + sum(longRange)/2;

iLat = linspace(rLat(1),rLat(2),250);
iLong = linspace(rLong(1),rLong(2),250);


hold(hFig.giantAxes,'on');
isLand = lndsea(repmat(iLat,250,1),repmat(iLong',1,250));
hMap   = imagesc(iLong,iLat,transpose(isLand),'parent',hFig.giantAxes);
set(hMap,'tag','map','visible','off','userdata',...
    struct('rLong',rLong,'rLat',rLat));
set(hFig.giantAxes,'ydir','normal','xlim',[0,1],'ylim',[0,1],...
    'visible','off');
return

function hFig = plotStations(hFig)

% It is the CALLING functions responsibility that plotStations
% is called on the right tab. This is needed to prevent a recursion loop

% This function plots the station information, including tidal model
% boundaries, point sources, a land sea map of the region, etc.

set(hFig.status,'string','Plotting Stations');

tabIndex = find(strcmpi(hFig.tabNames,'Stations'));
if ishandle(hFig.legend(tabIndex))
    delete(tabhFig.legend(tabIndex));
end
hAxis = hFig.axes(tabIndex);

% Reset the Zoom
rubberband('stop');
set(hFig.zoom,'value',1);
set(hFig.tab(tabIndex),'userdata',[]);

station = get(hFig.StationInfoH,'userdata');
lat = station.Lat;
long = mod(station.Long+180,360)-180;

% This section finds the lat/long dimensions of the map
latRange =  [min(lat), max(lat)];
longRange = [min(long),max(long)];

polygon     = getStringMenuSelection(hFig.polygonSelectH);
usePolygon  = ~strcmpi(polygon,'None');
if (usePolygon)
    polygon = readPolygonFile(['poly.',polygon]);
    latPoly = polygon.points(:,2);
    longPoly = mod(polygon.points(:,1)+180,360)-180;
    latRange(1) = min(latRange(1),min(latPoly));
    latRange(2) = max(latRange(2),max(latPoly));
    longRange(1) = min(longRange(1),min(longPoly));
    longRange(2) = max(longRange(2),max(longPoly));
    polyTideModel = getStringMenuSelection(hFig.tideModelSelectPolyH);
    index = hFig.tideNameMap{strcmp(hFig.tideName,...
        polyTideModel)};
    polyTideModel = readTideModelFile([hFig.DarwinS{index(1)},...
        '.',polyTideModel]);
    NSEW = polyTideModel.NSEWBoundry;
    if (diff(NSEW([4,3])) > 270)  % World Model, ignore.
        NSEW = [];
    else
        NSEW(3:4) = mod(NSEW(3:4)+180,360)-180;
        latRange(1) = min(latRange(1),NSEW(2));
        latRange(2) = max(latRange(2),NSEW(1));
        longRange(1) = min(longRange(1),NSEW(4));
        longRange(2) = max(longRange(2),NSEW(3));
    end
end

pointSource = get(hFig.pointSourceData,'userdata');
usePointSource = get(hFig.usePointSource,'value');
if ~isempty(pointSource) && usePointSource
    latPS = pointSource.Station.Lat;
    longPS = mod(pointSource.Station.Long+180,360)-180;
    latRange(1) = min(latRange(1),min(latPS));
    latRange(2) = max(latRange(2),max(latPS));
    longRange(1) = min(longRange(1),min(longPS));
    longRange(2) = max(longRange(2),max(longPS));
end

deltaLat  = max(diff(latRange)*1.2,3);
deltaLong = max(diff(longRange)*1.2,3);

axisPosition = get(hFig.axes(1),'position');
figurePosition = get(hFig.fig,'position');
figurePositionNorm = get(hFig.fig,'units');
if (strcmpi(figurePositionNorm,'normalized'))
    monitor = get(0,'monitorPositions');
    figurePosition = figurePosition .* monitor;
end
pixels = axisPosition([3,4]) .* figurePosition([3,4]);
ratioAxis = pixels(2) / pixels(1);  % Aspect Ratio

if (deltaLat/deltaLong) > ratioAxis
    deltaLong = deltaLat/ratioAxis;
else
    deltaLat = ratioAxis * deltaLong;
end

rLat = deltaLat * [-.5, .5] + sum(latRange)/2;
rLong = deltaLong * [-.5,.5] + sum(longRange)/2;

iLat = linspace(rLat(1),rLat(2),250);
iLong = linspace(rLong(1),rLong(2),250);
% End find dimensions of the map

isLand = lndsea(repmat(iLat,250,1),repmat(iLong',1,250));

hFig = deleteCurrentAxisContent(hFig);
caxis([1,2]);
colormap([0 .8 0 ; 0 0 1]);
% Make the map
imagesc(iLong,iLat,transpose(isLand),'parent',hAxis);
set(gca,'ydir','normal');

sel = get(hFig.stationSelection,'userdata');
if isempty(sel)
    sel = 1:length(lat);
end
% Plot the stations
if ~isempty(sel)
    for ii = 1:length(sel)
        set(plot(hAxis,long(sel(ii)),lat(sel(ii))),'markersize',16,...
            'linestyle','none','marker',hFig.symbols{1+mod(ii-1,...
            length(hFig.symbols))},'color',hFig.colors(1+mod(ii-1,size(...
            hFig.colors,1)),:));
        set(text(long(sel(ii)),lat(sel(ii)),hFig.indName{sel(ii)}),...
            'fontname',hFig.fontname,'fontsize',hFig.fontsize,...
            'color',[1 1 1],'fontweight','bold','parent',hAxis);
    end
end
notSel = find(~ismember(1:length(lat),sel));
if ~isempty(notSel)
    set(plot(hAxis,long(notSel),lat(notSel),'ro'),'markersize',16);
end
% Plot the polygon
if (usePolygon)
    set(plot(hAxis,longPoly([1:end,1]),latPoly([1:end,1]),'k'),...
        'linewidth',6);
    if ~isempty(NSEW)
        set(plot(hAxis,NSEW([4,3,3,4,4]),NSEW([2,2,1,1,2]),'m')...
            ,'linewidth',6)
    end
end
% Plot the point source info.
if ~isempty(pointSource) && usePointSource
    set(plot(hAxis,longPS,latPS,'w*'),'markersize',16);
end

set(hAxis,'xlim',rLong);
set(hAxis,'ylim',rLat);
set(xlabel('Long (Deg)'),'fontsize',18);
set(ylabel('Lat (Deg)'),'fontsize',18);
set(title('Sensor and Polygon Plot'),'fontsize',18);

hFig = addUimenuSetToAxis(hFig,hAxis,0);
set(hFig.notCurrent,'visible','off');

return

function hFig = makeMovie(hFig)

set(hFig.status,'String','Making Movie');

loadData = get(hFig.currentLoadDataHandle,'userdata');
if isempty(loadData)
    return;
end

[~,typeSel] = getTideTypeSelection(hFig);
if length(typeSel) ~= 1
    msgbox(['You must have one and only one of Load, ',...
        'Earth, or Combined Tide selected to make a movie.']);
    return
end

loadData = loadData(strcmp({loadData.Type},hFig.tideTypes{typeSel}));

id{1} = getStringMenuSelection(hFig.hartidSelectX);
id{2} = getStringMenuSelection(hFig.hartidSelectY);

azimuth(1) = protectedGetEditNumber(hFig.azX,0);
azimuth(2) = protectedGetEditNumber(hFig.azX,0);

movieType = getStringMenuSelection(hFig.movieType);

if (strcmp(id{2},'Angle') && strcmp(movieType,'X-Y'))
    fprintf(['The Second Hartid was Angle: This option is',...
        ' not applicable for a time series. Bailing\n']);
    return
end

[filename,path] = uiputfile('*.avi','Save: AVI Movie File');
if (isnumeric(filename)) % It was canceled.
    return;
end
file = fullfile(path,filename);

ymdhms = readTimeStamp(hFig);
duration = str2num(get(hFig.durationEdit,'string'));
stepSize = 60 * str2num(get(hFig.nStepEdit,'string'));

NStations = numel(loadData(1).Station.Lat);
stationSelect = get(hFig.stationSelection,'userdata');
if ~isempty(stationSelect)
    NStations = length(stationSelect);
    Stations = makeStation(loadData(1).Station,stationSelect);
    fn = {'gravLoadTide','potentialHeight','displacement','tilt','strain'};
    for ii = 1:length(loadData)
        loadData(ii).Station = Stations;
        for jj = 1:length(fn)
            loadData(ii).(fn{jj})=loadData(ii).(fn{jj})(stationSelect,:);
        end
    end
end


figPosition = get(hFig.fig,'position');
pixelSize = get(0,'MonitorPosition') .* figPosition .* ...
    get(hFig.axes(1),'position');

pixelWidth = 1200;
pixelHeight = ceil(pixelWidth*0.775*pixelSize(4)/(0.815 * pixelSize(3)));

fig = figure('name',get(hFig.fig,'name'),...
    'position',[100,100,pixelWidth,pixelHeight],'color',...
    [0 0 0],'menubar','none');
hAxis = axes('fontsize',18,'fontname','Helvetica','color',[0 0 0],...
    'XColor',[1 0 0],'YColor',[1 0 0],'box','on');
hold(hAxis,'on');

[rLong,rLat] = setMap(hFig,hAxis);
lat  = loadData(1).Station.Lat;
long = loadData(1).Station.Long;

% These are the three scaling variables
xyScaling = 0.1;
radius = 3;
radiusScaling = 0.8;

switch (movieType)
    case 'X-Y'
        index1 = find(strcmp(hFig.loadOutNames,id{1}));
        index2 = find(strcmp(hFig.loadOutNames,id{2}));
        
        [loadData,fieldX] = harprp(loadData,hFig.loadOutFields{...
            index1},azimuth(1)); 
        if ~isempty(index2)
            [loadData,fieldY] = harprp(loadData,hFig.loadOutFields{...
                index2},azimuth(2));
        else
            fieldY='Angle';
        end       
        % Compute the timeline
        [time,xVal{1}] = ...
            hartid(loadData,fieldX,...
            86400*duration/stepSize,stepSize,'ymdhms',ymdhms);
        if ~(strcmp(id{1},id{2}));
            xVal{2} = hartid(loadData,fieldY,...
                86400*duration/stepSize,stepSize,'ymdhms',ymdhms);
        else
            xVal{2} = xVal{1};
        end
        
        idFull = id;
        
        scaleLength = max([max(abs(xVal{1}(:))),max(abs(xVal{2}(:)))]);
        scaling = xyScaling * sqrt(diff(rLong)*diff(rLat)) / scaleLength;
        units = hFig.loadOutUnits{index1};
        titleStr = [idFull{1},' vs. ',idFull{2}];
    case 'Strain Ellipse'
        [time,strain] = hartid(loadData,'strain',86400*duration/...
            stepSize,stepSize,'ymdhms',ymdhms);
        [M,N] = size(strain); 
        
        sL = transpose(reshape(transpose(strain),3,N*M/3));
        
        % Linearized finding the eigenvalues.
        p1 = 0.5 * (sL(:,1) + sL(:,2));
        p2 = 0.5 * sqrt((sL(:,1) - sL(:,2)).^2 + 4 * sL(:,3).^2);
        largest = max([max(abs(p1-p2)),max(abs(p1+p2))]);
        r = radius / sqrt(diff(rLong).^2 + diff(rLat).^2);
        scaling = r * radiusScaling / largest;
        scaleLength = 9 * largest;
        units = 'nStrain';
        titleStr = 'Strain Ellipse';
    otherwise
        fpritf('Unknown movie type: %s\n.',movieType);
        return
end

h = [];

hTime = text(sum(rLong .*[.95 .05]), sum(rLat .* [.97 .03]),'');
hTitle = title([hFig.setname,': ',titleStr]);
hX = xlabel('Longitude');
hY = ylabel('Latitude');
set([hTime,hTitle,hX,hY],'fontsize',24,'color',[1 0 0],'fontname',...
    'Helvetica','fontweight','bold');

time = time/86400 + datenum(ymdhms);

for ii = 1:length(lat)
    set(text(long(ii)+diff(get(hAxis,'xlim'))*.008...
        ,lat(ii),hFig.indName{ii}),'fontname',...
        hFig.fontname,'fontsize',hFig.fontsize,'color',...
        [1 1 1],'fontweight','bold','parent',hAxis);
end

aviObj = VideoWriter(file,'Motion JPEG AVI');
aviObj.FrameRate = 60;
aviObj.Quality = 90;
open(aviObj);
set(plot(hAxis,long,lat,'k^'),'markersize',14,'linewidth',2);
for ii = 1:length(time)
    set(hTime,'String',datestr(time(ii)))
    switch (movieType)
        case 'X-Y'
            h = plotVectorField(hAxis,long,lat,xVal{1}(ii,:)',...
                xVal{2}(ii,:)',0,h,scaling);
        case 'Strain Ellipse'
            h = plotStrainEllipse(hAxis,long,lat,reshape(strain(...
                ii,:)',3,NStations)',r,scaling,h);
    end
    if(ii==1)
        placeScaleBar(hAxis,scaling,scaleLength,units);
    end 
    %
    % If you wish to change something in the plot each time it's replotted,
    % do so here.
    
    % End Change
    %
    refresh(fig);
    pause(.01)
    writeVideo(aviObj,getframe(hAxis));
end
close(aviObj);
close(fig);

return

function hFig = plotTides(hFig)

set(hFig.status,'string','Plotting Tides');

tabIndex = find(strcmpi(hFig.tabNames,'Tides'));
hAxis = hFig.axes(tabIndex);

% Reset the Zoom
rubberband('stop');
set(hFig.zoom,'value',1);
set(hFig.tab(tabIndex),'userdata',[]);


ymdhms = readTimeStamp(hFig);
duration = str2num(get(hFig.durationEdit,'string'));
if isempty(duration)
    errordlg('The duration couldn''t be converted to a string',...
        'Bad Duration');
end
stepSize = str2num(get(hFig.nStepEdit,'string'));
if (isempty(stepSize))
    errordlg('The variable NStep couldn''t be converted to a string',...
        'Bad NStep');
end
stepSize = stepSize * 60;

stAll = get(hFig.StationInfoH,'userdata');
selection = get(hFig.stationSelection,'userdata');
if isempty(selection)
    selection = 1:length(stAll.Lat);
end
stAll = makeStation(stAll,selection);

polygon     = getStringMenuSelection(hFig.polygonSelectH);

worldModel  = getStringMenuSelection(hFig.tideModelSelectWorldH);
polyModel   = getStringMenuSelection(hFig.tideModelSelectPolyH);

selPoly = [];
selWorld = (1:length(stAll.Lat))';

usePoly = ~strcmpi('None',polygon);
if (usePoly)
    polygon = readPolygonFile(polygon);
    perimeter = polygon.points;
    perimeter(:,2) = mod(perimeter(:,2)+180,360)-180;
    isEnclosed = isPointInclosed([stAll.Lat,stAll.Long],perimeter);
    
    selPoly  = find(isEnclosed);
    selWorld = find(~isEnclosed);
    stPoly.Name = stAll.Name;
    stPoly.Lat    = stAll.Lat(selPoly);
    stPoly.Long   = stAll.Long(selPoly);
    stPoly.Height = stAll.Height(selPoly);
    stWorld.Name = stAll.Name;
    stWorld.Lat  = stAll.Lat(selWorld);
    stWorld.Long = stAll.Long(selWorld);
    stWorld.Height = stAll.Height(selWorld);
    
else
    stWorld = stAll;
    stPoly.Lat = [];
end

tidesWorld = [];
tidesPoly  = [];
if ~isempty(stWorld.Lat)
    worldAmp = oclook(stWorld,worldModel);
    [time,tidesWorld] = hartid(worldAmp,'oceanTide',duration*86400/stepSize,...
        stepSize,'ymdhms',ymdhms);
end
if ~isempty(stPoly.Lat);
    polyAmp  = oclook(stPoly,polyModel);
    [time,tidesPoly] = hartid(polyAmp,'oceanTide',duration*86400/stepSize,...
        stepSize,'ymdhms',ymdhms);
end

switch (~isempty(tidesWorld)) + 2*(~isempty(tidesPoly))
    case 0
        return % Nothing to plot;
    case 1
        tides = tidesWorld;
    case 2
        tides = tidesPoly;
    case 3 % Interleave them;
        tides = zeros(length(time),length(stAll.Lat));
        tides(selWorld,:) = tidesWorld;
        tides(selPoly,:)  = tidesPoly;
end

% This is the tide structure that can be written to the workspace
tideInfo.Type = 'Ocean Tide Timeseries';
tideInfo.Station = stAll;
tideInfo.t0AsDatenum = datenum(ymdhms);
tideInfo.polygon = getStringMenuSelection(hFig.polygonSelectH);
tideInfo.worldModel  = getStringMenuSelection(hFig.tideModelSelectWorldH);
tideInfo.polyModel   = getStringMenuSelection(hFig.tideModelSelectPolyH);
tideInfo.timeInSecFromT0 = time;
tideInfo.earthTides = tides;

hFig = deleteCurrentAxisContent(hFig);
set(hFig.plotTides,'userdata',tideInfo);

ylabel('Tide Height [m]')
xlabel('Time [Days]')
title(['Earth Tides: ',datestr(datenum(ymdhms))]);

legStr = cell(length(selection),1);
time = time/86400;
h = zeros(size(selection));
for ii = 1:length(selection)
    h(ii) = plot(hAxis,time,tides(:,ii));
    set(h(ii),'marker',hFig.symbols{1+mod(ii-1,length(hFig.symbols))},...
        'color',hFig.colors(1+mod(ii-1,length(hFig.colors)),:),...
        'tag',hFig.indName{ii});
    legStr{ii} = hFig.indName{ii};
end

leg = legend(hAxis,h,legStr);
set(leg,'edgecolor',[1 0 0],'textcolor',[1 1 1]);
hFig.legend(tabIndex) = leg;
hFig = contstructBaselineUimenu(hFig,h,legStr);
set(hFig.notCurrent,'visible','off');

hFig = addUimenuSetToAxis(hFig,hAxis,1);

return

function [hFig,ranHartid] = plotHartid(hFig,force)
set(hFig.status,'string','Hartid');

tabIndex = find(strcmpi(hFig.tabNames,'Hartid'));
hAxis = hFig.axes(tabIndex);


% Reset the Zoom
rubberband('stop');
set(hFig.zoom,'value',1);
set(hFig.tab(tabIndex),'userdata',[]);


[~,typeSel] = getTideTypeSelection(hFig);
if length(typeSel) ~= 1
    msgbox(['To Run Hartid, you must select one and only one of ',...
        'Load Tide, Earth Tide, or Combined Tide.'])
    hFig = deleteCurrentAxisContent(hFig);
    hFig.currentHartid = hFig.currentHartid+1;
    return
end

loadIndex = get(hFig.hartidSelectX,'value');
userData  = get(hFig.hartidSelectX,'userdata');
N = length(hFig.loadOutNames);
if isempty(userData)
    for ii = 1:N
        userData(ii).nloadEnum = 0;
        userData(ii).time = 0;
        userData(ii).stationSelect = 0;
        userData(ii).tideType = 0;
        userData(ii).xVal = [];
        userData(ii).yVal = [];
    end
end


ymdhms = readTimeStamp(hFig);
duration = str2num(get(hFig.durationEdit,'string'));
stepSize = 60 * str2num(get(hFig.nStepEdit,'string'));
stationSelect = get(hFig.stationSelection,'userdata');

if isempty(stationSelect)
    sta = get(hFig.StationInfoH,'userdata');
    stationSelect = 1:length(sta.Lat);
end
if isempty(duration)
    errordlg('Bad Duration',['The duration text could ',...
        'not be converted to a number.'])
end
if isempty(stepSize)
    errordlg('Bad stepSize',['The stepSize text could ',...
        'not be converted to a number.'])
end

ranHartid=0;

timeCurrent = userData(loadIndex).time == hFig.currentTime;
inputCurrent = (userData(loadIndex).nloadEnum == ...
    hFig.currentNLoadF) && (userData(loadIndex).stationSelect == ...
    hFig.currentStationSelect) && (userData(loadIndex).tideType ...
    ==typeSel);

% Only run Hartid if it is needed.
if ((~inputCurrent) || (~timeCurrent && force))
    set(hFig.status,'string','Running Hartid');
    ranHartid=1;
    
    userData(loadIndex).time =         hFig.currentTime;
    userData(loadIndex).nloadEnum =     hFig.currentNLoadF;
    userData(loadIndex).stationSelect = hFig.currentStationSelect;
    userData(loadIndex).tideType = typeSel;
    
    loadOut = get(hFig.currentLoadDataHandle,'userdata');
    if isempty(loadOut)
        return;
    end
   
    loadOut = loadOut(strcmp({loadOut.Type},hFig.tideTypes{typeSel}));
    
    fn = hFig.loadOutFields;
    fn = fn(isfield(loadOut,fn));
    for ii = 1:length(loadOut)
        for jField = 1:length(fn)
            loadOut(ii).(fn{jField})=loadOut(ii).( ...
                fn{jField})(stationSelect,:);
        end
    end
    
    stations = makeStation(loadOut(1).Station,stationSelect);
    [loadOut.Station] = deal(stations);
    
    [loadOut,fieldName] = harprp(loadOut,hFig.loadOutFields{loadIndex},...
        protectedGetEditNumber(hFig.azX));
    
    [userData(loadIndex).xVal,userData(loadIndex).yVal] = ...
        hartid(loadOut,fieldName,...
        ceil(duration*86400/stepSize),stepSize,'ymdhms',ymdhms);
    
else
    stations = makeStation(get(hFig.StationInfoH,...
        'userdata'),stationSelect);
    loadOut = get(hFig.currentLoadDataHandle,'userdata');
end


% This is the tide structure that can be written to the workspace
hartidInfo.Type = 'Hartid Timeseries';
hartidInfo.Station  = stations;
hartidInfo.Field    = hFig.loadOutNames{loadIndex};
hartidInfo.Units    = hFig.loadOutUnits{loadIndex};
hartidInfo.LoadInfo = loadOut(1).Info;
hartidInfo.t0AsDatenum = datenum(ymdhms);
hartidInfo.timeInSecFromT0 = userData(loadIndex).xVal;
hartidInfo.data = userData(loadIndex).yVal;

hFig = deleteCurrentAxisContent(hFig);

set(hFig.plotTides,'userdata',hartidInfo);

titleStr = ['Hartid-',hFig.tideTypes{typeSel}(1:end-4),' Tide: ',...
    hFig.loadOutNames{loadIndex}];

% Plot the results
N = length(stationSelect);
time = userData(loadIndex).xVal/86400;
amp  = userData(loadIndex).yVal;

indexUse = 1:N;


h = zeros(N,1);
legStr = cell(N,1);
for ii = 1:N
    h(ii) = plot(hAxis,time,amp(:,indexUse(ii)));
    set(h(ii),'marker',hFig.symbols{1+mod(ii-1,length(hFig.symbols))},...
        'color',hFig.colors(1+mod(ii-1,length(hFig.colors)),:),...
        'tag',num2str(stationSelect(ii)));
    legStr{ii} = hFig.indName{stationSelect(ii)};
end

leg = legend(hAxis,h,legStr);
set(leg,'edgecolor',[1 0 0],'textcolor',[1 1 1]);
hFig.legend(tabIndex) = leg;
hFig = contstructBaselineUimenu(hFig,h,legStr);

xlabel('Time [Days]');
ylabel(hFig.loadOutUnits{loadIndex})
title([titleStr,': ',datestr(datenum(ymdhms))]);
set(hFig.notCurrent,'visible','off');
set(hFig.hartidSelectX,'userdata',userData);

hFig = addUimenuSetToAxis(hFig,hAxis,1);

return

function hFig = plotLoad(hFig)
% 
set(hFig.status,'String','Plotting Load');

tabIndex = find(strcmpi(hFig.tabNames,'Load'));
hAxis = hFig.axes(tabIndex);

% Reset the Zoom
rubberband('stop');
set(hFig.zoom,'value',1);
set(hFig.tab(tabIndex),'userdata',[]);

[~,typeSel] = getTideTypeSelection(hFig);

currentTab = get(hFig.tabText(1),'userdata');
if (tabIndex ~= currentTab) || (gca ~= hFig.axes(tabIndex))
    hFig = selectTab(hFig,hFig.tab(tabIndex));
end

loadOut = get(hFig.currentLoadDataHandle,'userdata');
if isempty(loadOut)
    return;
end

set(hFig.fig,'currentAxes',hFig.axes(tabIndex));

station = loadOut(1).Station;
lat = station.Lat;
long = mod(station.Long+180,360)-180;

hFig = deleteCurrentAxisContent(hFig);

[rLong,rLat] = setMap(hFig,hAxis);

indexField = get(hFig.hartidSelectX,'value');
azimuth = protectedGetEditNumber(hFig.azX,0);
NStation = length(loadOut(1).Station.Lat);
NLoad = length(loadOut);
value = zeros(NStation,NLoad);
[loadOut,fieldName] = harprp(loadOut,hFig.loadOutFields{indexField},azimuth); 
for ii = 1:NLoad
    value(:,ii) = loadOut(ii).(fieldName);
end

% delX and delY sets the size of the histogram
delX = .012;
delY = .05;


N = length(typeSel);
ind = cell(N,1);
for ii = 1:N
    ind{ii} = find(strcmp({loadOut.Type},hFig.tideTypes{typeSel(ii)}));
end

indAll = cat(2,ind{:});

dY = 1.2 * delY*diff(get(hAxis,'ylim'));
sY = delY * diff(get(hAxis,'ylim')) / max(max(abs(value(:,indAll))));
sX = delX * diff(get(hAxis,'xlim'));

colors = hsv(length(indAll));
Nc = size(colors,1);
colors(indAll,:) = colors((reshape(repmat(1:(Nc/N),1,N),Nc,1)-1)*N + ...
    reshape(repmat(1:N,Nc/N,1),Nc,1),:);


if (N == 1)
    dY = 0;
elseif (N==2)
    dY = [dY,-dY]/2;
else
    dY = [dY,0,-dY];
end
    
h = cell(N,1);
h{1} = plotHistagramAtLocation(hAxis,long,lat+dY(1),...
    value(:,ind{1}),colors(ind{1},:),delX,delY,hFig.loadOutUnits{indexField});

for ii = 2:N
    h{ii} = plotHistagramAtLocation(hAxis,long,lat+dY(ii),...
        value(:,ind{ii}),colors(ind{ii},:),delX,delY,[],sX,sY);
end

for ii = 1:length(lat)
    set(text(long(ii),lat(ii),hFig.indName{ii}),'fontname',...
        hFig.fontname,'fontsize',hFig.fontsize,'color',...
        [0 0 0],'fontweight','bold','parent',hAxis);
end

hList = [];
hName = {};
for ii = 1:N
    hInd = length(hList) + (1:size(h{ii},2));
    hList(hInd) = h{ii}(1,:); %#ok<AGROW>
    for jj = 1:length(hInd)
        hName{hInd(jj)} = [loadOut(hInd(jj)).Darwin,': ',...
            hFig.tideTypes{typeSel(ii)}(1:end-4)]; %#ok<AGROW>
    end
end

hP = zeros(length(hList),1);
for ii = 1:length(hList)
    hP(ii) = plot(hAxis,rLong(1),rLat(1),'.');
    set(hP(ii),'color',get(hList(ii),'facecolor'));
end

hFig.legend(tabIndex) = legend(hAxis,hP,hName);
set(hFig.legend(tabIndex),'edgecolor',[1 0 0],'textcolor',[1 1 1]);

hFig = addUimenuSetToAxis(hFig,hAxis,0);
title(['Load Data Histogram: ',hFig.loadOutNames{indexField}]);
xlabel('Longitude')
ylabel('Latitude');


return





function hFig = plotXYTab(hFig)
% Plots the tab X-Y.  Creates a map and places a vector field on it.
set(hFig.status,'String','Plotting XY');

tabIndex = find(strcmpi(hFig.tabNames,'X-Y'));
hAxis = hFig.axes(tabIndex);
currentTab = get(hFig.tabText(1),'userdata');
if (tabIndex ~= currentTab) || (gca ~= hFig.axes(tabIndex))
    hFig = selectTab(hFig,hFig.tab(tabIndex));
end

tideStruct= get(hFig.currentLoadDataHandle,'userdata');
if isempty(tideStruct)
    return;
end

set(gcbf,'currentAxes',hFig.axes(tabIndex));

% Reset the Zoom
rubberband('stop');
set(hFig.zoom,'value',1);
set(hFig.tab(tabIndex),'userdata',[]);


hFig = deleteCurrentAxisContent(hFig);
setMap(hFig,hAxis);

station = tideStruct(1).Station;

lat = station.Lat;
long = mod(station.Long+180,360)-180;

tideStruct= get(hFig.currentLoadDataHandle,'userdata');

index(2) = get(hFig.hartidSelectY,'value')-1;
index(1) = get(hFig.hartidSelectX,'value');
az{2} = str2num(get(hFig.azY,'string'));
az{1} = str2num(get(hFig.azX,'string'));
if isempty(az{1}); az{1}=0; end
if isempty(az{2}); az{2}=0; end
az = cat(1,az{:});

darwin = getStringMenuSelection(hFig.darwinSP);

if (index(2) ~= 0)
    doAngle = 0;
    name = hFig.loadOutNames(index);
else
    doAngle = 1;
    name = hFig.loadOutNames(index(1));
end

[~,tideType] = getTideTypeSelection(hFig);

% Grab the data
maxLen = -1;
value = cell(2,1);
xyLoad = cell(length(tideType),1);
for iType = 1:length(tideType)
    loadOut = tideStruct((strcmp({tideStruct.Type},hFig.tideTypes{...
        tideType(iType)})+strcmp({tideStruct.Darwin},darwin))==2);
    for ii = 1:2
        if ~((ii==2) && doAngle)
            [loadOut,fieldName] = harprp(loadOut,hFig.loadOutFields{...
                index(ii)},az(ii));
            value{ii} = loadOut.(fieldName);
        end
    end
    
    if (doAngle);
        value{2} = imag(value{1});
        value{1} = real(value{1});
    else
        phase = getStringMenuSelection(hFig.angle);
        if (strcmpi(phase,'Abs'))
            value{1} = abs(value{1});
            value{2} = abs(value{2});
        else % Dot product to get the component in the phase direction
            ang = exp(1i * str2num(phase(1:end-1)) * pi / 180);
            value{1} = real(ang) * real(value{1}) + ...
                imag(ang) * imag(value{1});
            value{2} = real(ang) * real(value{2}) + ...
                imag(ang) * imag(value{2});
        end
    end
    xyLoad{iType} = value;
    maxLen = max(maxLen,max(sqrt(value{1}.^2 + value{2}.^2)));
end
units = hFig.loadOutUnits{index(1)};

scaling = .08 * sqrt(diff(get(hAxis,'xlim'))^2+diff(...
    get(hAxis,'ylim')).^2)/maxLen;
colors = [ 1 0 0; 0 1 1;1 1 1];
hLeg = zeros(length(tideType),1);
hVF = cell(length(tideType),1);
for iType = 1:length(tideType)
    hVF{iType}=plotVectorField(hAxis,long,lat,xyLoad{iType}{1},...
        xyLoad{iType}{2},1,[],scaling);
    set(hVF{iType},'color',colors(iType,:));
    hLeg(iType) = hVF{iType}(1);
end

for ii = 1:length(lat)
    set(text(long(ii)+diff(get(hAxis,'xlim'))*.008...
        ,lat(ii),hFig.indName{ii}),'fontname',...
        hFig.fontname,'fontsize',hFig.fontsize,'color',...
        [1 1 1],'fontweight','bold','parent',hAxis);
end

set(plot(hAxis,long,lat,'k^'),'markersize',16,'linewidth',2);
placeScaleBar(hAxis,scaling,maxLen,units);

hFig.legend(tabIndex) = legend(hLeg,hFig.tideTypes(tideType));
set(hFig.legend(tabIndex),'edgecolor',[1 0 0],'textcolor',[1 1 1]);

hFig = addUimenuSetToAxis(hFig,hAxis,0);
if (doAngle)
    title(sprintf('%s Phase: Darwin %s',name{1},darwin));
else
    title(sprintf('%s vs. %s: Darwin %s: Phase %s',name{1},name{2},darwin,phase));    
end

xlabel('Longitude');
ylabel('Latitude');

return


function hFig = plotStrain(hFig)
% Plots the Strain tab.
set(hFig.status,'String','Plotting Strain');

tabIndex = find(strcmpi(hFig.tabNames,'Strain'));
hAxis = hFig.axes(tabIndex);

currentTab = get(hFig.tabText(1),'userdata');
if (tabIndex ~= currentTab) || (gca ~= hFig.axes(tabIndex))
    hFig = selectTab(hFig,hFig.tab(tabIndex));
end

loadOutAll = get(hFig.currentLoadDataHandle,'userdata');
if isempty(loadOutAll)
    return;
end

[~,typeSel] = getTideTypeSelection(hFig);
indexLoadType  = cell(length(typeSel),1);
for ii = 1:length(typeSel)
    indexLoadType{ii} = find(strcmp({loadOutAll.Type},...
        hFig.tideTypes{typeSel(ii)}));
end

set(hFig.fig,'currentAxes',hFig.axes(tabIndex));

% Reset the Zoom
rubberband('stop');
set(hFig.zoom,'value',1);
set(hFig.tab(tabIndex),'userdata',[]);

type = repmat(struct('lam',[],'ang',[],'strain',[]),length(typeSel),1);
for iType = 1:length(typeSel)
    loadOut = loadOutAll(indexLoadType{iType});
    
    darwin  = getStringMenuSelection(hFig.darwinSP);
    loadOut = loadOut(ismember({loadOut.Darwin},darwin));
    strain  = loadOut.strain;
    
    phase = getStringMenuSelection(hFig.angle);
    if (strcmpi(phase,'Abs'))
        type(iType).strain = abs(strain);
    else % Dot product to get the component in the phase direction
        ang = exp(1i * str2num(phase(1:end-1)) * pi / 180);
        type(iType).strain = real(ang) * real(strain) + ...
            imag(ang) * imag(strain);
    end
    
    % Takes the loadOut strain, converts it into a matrix and
    % finds the two principle axes
    N = size(strain,1);
    type(iType).lam = zeros(N,2);
    type(iType).ang = zeros(N,2);
    for ii = 1:N
        m = [type(iType).strain(ii,1),type(iType).strain(ii,3);...
            type(iType).strain(ii,3),type(iType).strain(ii,2)];
        [V,D] = eigs(m);
        type(iType).lam(ii,:) = [D(1,1),D(2,2)];
        type(iType).ang(ii,:) = atan2(V(2,:),V(1,:));
    end
    
end

hFig = deleteCurrentAxisContent(hFig);
[rLong,rLat] = setMap(hFig,hAxis);

lat  = loadOut.Station.Lat;
long = loadOut.Station.Long;

largest = max(max(abs(cat(1,type.lam))));

% These two variable set the size of the ellipse.
radiusFactor = .035;
scalingStrainFactor = 0.8;

r = radiusFactor * sqrt(diff(rLong).^2 + diff(rLat).^2);
dR = r * scalingStrainFactor / largest;

set(plot(hAxis,long,lat,'k^'),'markersize',14,'linewidth',2);
h = cell(length(type),1);
for ii = 1:length(type)
    h{ii} = plotStrainEllipse(hAxis,long,lat,type(ii).strain,r,dR);
end
colors = [1 0 0; 1 1 0; 1 1 1];
if length(type) > 1
    hLeg = zeros(length(type),1);
    for ii = 1:length(type)
        delete(h{ii}(:,3:end));
        hLeg(ii) = h{ii}(1,1);
    end
    for ii = 2:length(type)
        delete(h{ii}(:,2));
        set(h{ii}(:,1),'color',colors(ii,:));
    end
    hFig.legend(tabIndex) = legend(hAxis,hLeg,hFig.tideTypes(typeSel));
    set(hFig.legend(tabIndex),'edgecolor',[1 0 0],'textcolor',[1 1 1]);
end

placeScaleBar(hAxis,dR,6*largest,'nStrain');
hFig = addUimenuSetToAxis(hFig,hAxis,0);
title(sprintf('Strain Ellipse: Darwin %s: Phase %s',darwin,phase));
xlabel('Longitude');
ylabel('Latitude');

return



function h = plotStrainEllipse(axis,X,Y,strain,r,dR,h)

N = size(X,1);
update = 1;
if (nargin < 7) || isempty(h)
    h = zeros(N,6);
    update = 0;
end

theta = linspace(0,2*pi,201);
cirX = r * cos(theta);
cirY = r * sin(theta);
fourInd = [1,51,101,151];

for ii = 1:N
    m = [strain(ii,1),strain(ii,3);strain(ii,3),strain(ii,2)];
    [V,D] = eigs(m);
    semiMajor = [D(1,1),D(2,2)];
    ang = atan2(V(2,:),V(1,:));
    
    elipsedX = cirX + dR * semiMajor(1) * cos(theta);
    elipsedY = cirY + dR * semiMajor(2) * sin(theta);
    rotMatrix = [cos(ang(1)),-sin(ang(1));...
                 sin(ang(1)), cos(ang(1))];
    tmp = rotMatrix * [elipsedX;elipsedY];
    elipsedX = tmp(1,:);
    elipsedY = tmp(2,:);
    
    [xArrow,yArrow] = makeArrow((rotMatrix * [cirX(fourInd); ...
        cirY(fourInd)])',[elipsedX(fourInd)',elipsedY(fourInd)']);
    
    if (update)
        set(h(ii,1),'xdata',elipsedX+X(ii),'ydata',elipsedY+Y(ii));
        set(h(ii,2),'xdata', cirX + X(ii), 'ydata', cirY + Y(ii));
        for jj = 1:4
            set(h(ii,jj+2),'xdata',xArrow(jj,:)+X(ii),'ydata',...
                yArrow(jj,:)+Y(ii));
        end
    else % Plot
        h(ii,2) = plot(axis,cirX+X(ii),cirY+Y(ii),'k');
        h(ii,1) = plot(axis,elipsedX+X(ii),elipsedY+Y(ii),'r');
        for jj = 1:4
            h(ii,jj+2) = plot(xArrow(jj,:)+X(ii),yArrow(jj,:)+Y(ii),'k');
        end
        set(h(ii,:),'linewidth',2);
    end
end

return




function [h,scaling] = plotVectorField(axis,X,Y,vecX,vecY,arrowCenter,...
    h,scaling)
% Utility Plotting Function
%
% Plots a vector field onto the axis 'axis'  The vectors are located
% at the points (X,Y) with the length (vecX,vecY).  Arrow Center is a
% boolean, if 0 the point(X,Y) is the tail of the arrow, if 1 then it's the
% center.  If units are not empty, then a scalebar is places.

N = length(X);

len = sqrt(vecX.^2 + vecY.^2);
maxLen = max(len);

lengthscale = .1;

if (nargin < 5)
    arrowCenter = 1;
end

xlim = get(gca,'xlim');
ylim = get(gca,'ylim');

if (nargin < 8)
    scaling = lengthscale * sqrt(diff(xlim)^2+diff(ylim)^2) / maxLen;
end

tail = zeros(N,2);
head = zeros(N,2);
% Set the tail
if (arrowCenter)
    tail(:,1) = X - vecX * scaling / 2;
    tail(:,2) = Y - vecY * scaling / 2;
else
    tail(:,1) = X;
    tail(:,2) = Y;
end

% Move to the head
head(:,1) = tail(:,1) + vecX * scaling;
head(:,2) = tail(:,2) + vecY * scaling;

[dataX,dataY] = makeArrow(tail,head);

if (nargin < 7) || isempty(h)
    h = zeros(N,1);  % Plot the arrows
    for ii = 1:N
        h(ii) = plot(axis,dataX(ii,:),dataY(ii,:),'r');
    end
    set(h,'linewidth',2);
else
    for ii = 1:N  % The arrows are already plotted, but need to be moved.
        set(h(ii),'xdata',dataX(ii,:),'ydata',dataY(ii,:));
    end
end

return

function [dataX,dataY] = makeArrow(pTail,pHead)
%
% Creates a Nx5 array for both X and Y that contains
% the information to plot arrows.  This assumes the axis
% is scaled to be square and each row needs to be plotted
% independently.
%
arrowAngle  = 18;
arrowRelative = .25;

N = size(pTail,1);

dataX = zeros(N,5);
dataY = zeros(N,5);

dataX(:,1) = pTail(:,1);
dataY(:,1) = pTail(:,2);

dataX(:,2) = pHead(:,1);
dataY(:,2) = pHead(:,2);

dataX(:,4) = pHead(:,1);
dataY(:,4) = pHead(:,2);

vecLen = pHead-pTail;
wingLength = arrowRelative * sqrt(sum(vecLen.^2,2));
angle = atan2(vecLen(:,2),vecLen(:,1));

angle1 = angle + pi + arrowAngle * pi/180;
angle2 = angle + pi - arrowAngle * pi/180;

dataX(:,3) = dataX(:,2) + wingLength .* cos(angle1);
dataY(:,3) = dataY(:,2) + wingLength .* sin(angle1);

dataX(:,5) = dataX(:,2) + wingLength .* cos(angle2);
dataY(:,5) = dataY(:,2) + wingLength .* sin(angle2);

return


function [h,spacingX,spacingY] = plotHistagramAtLocation(hAxis,x,y,...
    value,colors,extX,extY,units,spacingX,spacingY)
% Utility Plotting Function
%  Places small histograms containing the data in value at the points
% (x,y). Colors is the colorscheme for the histogram, extX and extY say
% how big to make it.

xlim = get(gca,'xlim');
ylim = get(gca,'ylim');

[N,M] = size(value);

mag = abs(value);
if (nargin < 10)
    spacingX = extX * diff(xlim);
    spacingY = extY * diff(ylim) / max(max(mag));
end
    
h = zeros(N,M);
for ii = 1:N
    for jj =  1:M
        h(ii,jj) = rectangle('position',[x(ii)+spacingX*(jj-1),...
            y(ii),spacingX,mag(ii,jj)*spacingY],...
            'curvature',[0 0],'FaceColor',colors(jj,:),...
            'edgecolor',[1 1 1],'parent',hAxis);
     end
end

% Place a label
if ~isempty(units)
    scalebar = getOrder125(value);
    hR = rectangle('position',[xlim(1)*.05 + xlim(2)*.95, ylim(1)*.95+ylim(2)*.05,...
        spacingX,scalebar*spacingY],'facecolor',[0 0 0],'edgecolor',[1 0 0]);
    hT = text(xlim(1)*.065+xlim(2)*.935,ylim(1)*.95+ylim(2)*.05,[num2str(scalebar),...
        ' ', units]);
    set(hT,'rotation',90,'color',[0 0 0],'fontsize',18,'fontweight','bold',...
        'parent',hAxis);
    set(hR,'parent',hAxis);
end
return

function y = getOrder125(x)
% Finds the largest number that starts with 1 2 or 5 that is lower
% than the current value

y = max(max(abs(x)));
one = 10.^(floor(log(y)/log(10)));
two = 2 * 10.^(floor(log(y/2)/log(10)));
five= 5 * 10.^(floor(log(y/5)/log(10)));
y = max([one,two,five]);
return

function h = placeScaleBar(hAxis,scaling, value, units)
% Places a scalebar for length on the lower-right corner of a map
% Scaling is d(Arrow)/d(Map), value is length of the scalebar
% (rounded down).

len = getOrder125(value);

xlim = get(hAxis,'xlim');
ylim = get(hAxis,'ylim');

yVal = .95 * ylim(1) + .05 * ylim(2);
yValUD = [.965 * ylim(1) + .035 * ylim(2),.935 * ylim(1) + .065 * ylim(2)];
xVal = .05 * xlim(1) + .95 * xlim(2);
xVal = [xVal-len*scaling,xVal];
yValText = .925 * ylim(1) + .075 * ylim(2);
h(1) = plot(hAxis,xVal,[yVal,yVal]);
h(2) = plot(hAxis,xVal([1,1]),yValUD);
h(3) = plot(hAxis,xVal([2,2]),yValUD);

set(h,'color',[1 0 0],'linewidth',4);

h(4) = text(mean(xVal),yValText,sprintf('%1.2f %s',len,units));
set(h(4),'color',[1 1 1],'fontsize',18,'fontweight','bold',...
    'horizontalalignment','center','parent',hAxis);

return

function hFig = addUimenuSetToAxis(hFig,hAxis,useWTW)
    % Adds some uimenus to the uicontextmenus for the given
    % axis.  If the contextmenus don't exist, then it creates them.

    children = get(hAxis,'children');
    hMenu = get(get(hFig.fig,'uicontextmenu'),'children');
    labels = get(hMenu,'Label');
    if ischar(labels)
        labels = {labels};
    end
    uiAxisContext = get(hAxis,'uicontextmenu');
    if (isempty(uiAxisContext))
        uiAxisContext = uicontextmenu;
        set(hAxis,'uicontextmenu',uiAxisContext);
    end
    hCopy = zeros(size(hMenu));
    hStart = get(uiAxisContext,'children');
    if ~isempty(hStart)
        labelStart = get(hStart,'label');
    else
        labelStart = {};
    end
    if ischar(labelStart) ; labelStart = {labelStart} ; end
    for ii = 1:length(hMenu)
        if ismember(labels{ii},labelStart);
            hCopy(ii) = hStart(ismember(labelStart,labels{ii}));
        else
            hCopy(ii) = copyobj(hMenu(ii),uiAxisContext);
        end
    end
    
    hStart = get(uiAxisContext,'children');
    labelStart = get(hStart,'label');
    if ischar(labelStart) ; labelStart = {labelStart} ; end
    
    
    wtwLabel = 'Write To Workspace';
    if (useWTW)
        if ismember(wtwLabel,labelStart)
            hCopy(end+1) = hStart(ismember(labelStart,wtwLabel));
        else
            hCopy(end+1) = uimenu(uiAxisContext,'Label',wtwLabel,...
            'callback','spotl(''writePlotDataToWorkspace'',gcbo);');
        end
    end
    
    if ~ismember('Zoom',labelStart)
        hZoom = uimenu('Parent',uiAxisContext,'Label','Zoom');
        hCopy(end+1) = hZoom;
        for ii = 1:length(hFig.zoomString)
            uimenu('Parent',hZoom,'Label',hFig.zoomString{ii},...
                'callback','spotl(''uimenuZoom'',gcbo)');
        end
    else
        hCopy(end+1) = hStart(ismember(labelStart,'Zoom'));
    end
    
    hCopyLabel = get(hCopy,'label');
    for ii = 1:length(children);
        uiChildContext = get(children(ii),'uicontextmenu');
        if (isempty(uiChildContext))
            uiChildContext = uicontextmenu;
            set(children(ii),'uicontextmenu',uiChildContext);
        end
        hChildMenu = get(uiChildContext,'children');
        childLabel = get(hChildMenu,'Label');
        for jj = 1:length(hCopy)
            if ~ismember(hCopyLabel{jj},childLabel)
                copyobj(hCopy(jj),uiChildContext);
            end
        end
    end   
return

function hFig = printToFigure(hFig)
axesIndex = get(hFig.tabText(1),'userdata');
fig = figure('color',[0 0 0]);
hAxis = copyobj(hFig.axes(axesIndex),fig);
set(hAxis,'position',[ 0.1300    0.1100    0.7750    0.8150])
set(fig,'colormap',get(hFig.fig,'colormap'));
if ishandle(hFig.legend(axesIndex))
    ud = get(hFig.legend(axesIndex),'userdata');
    [~,LOC] = ismember(ud.handles,get(hFig.axes(axesIndex),'children'));
    h = get(hAxis,'children');
    leg = legend(hAxis,h(LOC),ud.lstrings);
    set(leg,'edgecolor',[1 0 0],'textcolor',[1 1 1]);
end

return

function hFig = writePlotDataToWorkspace(hFig)
    data = get(hFig.plotTides,'userdata');
    if (isempty(data))
        fprintf('No data to copy to workspace.\n');
        return;
    end
    name = inputdlg('What do you want to call the data?',[data.Type,...
        ': Name'],1,{'data'});
    if isempty(name) || isempty(name{1})
        return
    end
    name = name{1};
    if isempty(name) || ~isvarname(name)
        fprintf('Name request invalid or cancelled.\n');
        return;
    end
    assignin('base',name,data);
    fprintf('%s written to workspace as %s\n',data.Type,name);
return


function hFig = deleteCurrentAxisContent(hFig)
% This deletes everything in an axis for replotting without
% deleting the axis itself.
axesIndex = get(hFig.tabText(1),'userdata');
if ishandle(hFig.legend(axesIndex))
    delete(hFig.legend(axesIndex));
    hFig.legend(axesIndex) = -1;
end
children = get(hFig.axes(axesIndex),'children');

context = get(children,'uicontextmenu');
if iscell(context)
    context = [context{:}];
end
for ii = 1:length(context)
    menuChildren = findobj(context,'type','uimenu');
    if ~isempty(menuChildren)
        delete(menuChildren);
    end
end
delete(context);
delete(children);
set(hFig.plotTides,'userdata',[]);
title('');
xlabel('');
ylabel('');
return

function hFig = contstructBaselineUimenu(hFig,h,legStr)

hMenu = uimenu('Label','BaseLine');
hMenuSub = zeros(length(legStr)+1,1);
hMenuSub(1) = uimenu(hMenu,'label','None','callback',...
    'spotl(''legendBaselineSelect'',gcbo)');
for ii = 1:length(legStr)
    hMenuSub(ii+1) = uimenu(hMenu,'Label',['  ',legStr{ii}],...
        'callback','spotl(''legendBaselineSelect'',gcbo)',...
        'userdata',h(ii),'tag','off');
end
set(hMenu,'userdata',struct('hMenu',hMenuSub,'hLine',h));

hUI = get(gca,'uicontextmenu');
if isempty(hUI)
    hUI = uicontextmenu;
    set(gca,'uicontextmenu',hUI);
end
hBL = findobj(hUI,'Label','BaseLine');
if ~isempty(hBL)
    delete(hBL)
end
set(hMenu,'parent',hUI);
for ii = 1:length(h)
    hlUI = uicontextmenu;
    set(h(ii),'uicontextmenu',hlUI);
    uimenu('label',legStr{ii},'parent',hlUI);
    uimenu('label','Set As Baseline','parent',hlUI,...
        'callback','spotl(''lineBaselineSelet'',gcbo);',...
        'userdata',h(ii));
    uimenu('label','Delete Line','parent',hlUI,...
        'callback','spotl(''lineDelete'',gcbo);',...
        'userdata',h(ii));
end

return

function [index,sel] = getTideTypeSelection(hFig)
sel = [ 0 0 0];
for ii = 1:3
    sel(ii) = get(hFig.chboxType(ii),'value');
end
index = sel * [1 ; 2 ; 4];
sel = find(sel);
return

function hFig = lineDelete(hFig,handle)
% This deletes a station from Tides or Hartid, removes that
% station from the station select and does the approritate
% cleanup.
hLine = get(handle,'userdata');
hMenu = findobj(get(gca,'uicontextmenu'),'Label','BaseLine');
hMenuLine = findobj(hMenu,'userdata',hLine);

stationIndexStr = get(hLine,'tag');
stationIndex = str2num(stationIndexStr);
stationSel = get(hFig.stationSelection,'userdata');
if ~isempty(stationSel)
    stationSel = setdiff(stationSel,stationIndex);
    set(hFig.stationSelection,'userdata',stationSel);
    set(hFig.stationSelectionText,'string',...
        sprintf('Stations: %d',length(stationSel)));
    hFig.currentStationSelect = hFig.currentStationSelect + 1;
else
    set(hFig.stationSelectionText,'string','Stations: All');
end

ui = get(hMenu,'userdata');
index = find(ui.hLine~=hLine);
ui.hMenu = ui.hMenu([1,1+index]);
ui.hLine = ui.hLine(index);
set(hMenu,'userdata',ui);

delete(hMenuLine);
hLine = findobj(gca,'tag',stationIndexStr);
delete(hLine);

return


function number = protectedGetEditNumber(handle,throwError)

if nargin == 0
    throwError = 0;
end

try
    number = eval(get(handle,'string'));
catch
    if (throwError)
        errdlg('Unable to read value from edit box: %s, bailing.', ...
            get(handle,'tag'));
    else
        number = 0;
        msgbox('Unable to read value from edit box: %s, using 0.', ...
            get(handle,'tag'));
    end
end
return

function [ymdhms,isNew] = readTimeStamp(hFig)
year  = protectedGetEditNumber(hFig.yearEdit,1);
month = protectedGetEditNumber(hFig.monthEdit,1);
day   = protectedGetEditNumber(hFig.dayEdit,1);
hour  = protectedGetEditNumber(hFig.hourEdit,1);
min   = protectedGetEditNumber(hFig.minEdit,1);
sec   = protectedGetEditNumber(hFig.secEdit,1);

ymdhms = [year,month,day,hour,min,sec];
oldYmdhms = get(hFig.yearEdit,'userdata');
isNew = 1;
if ~isempty(oldYmdhms) && (sum(oldYmdhms == ymdhms) == 6)
    isNew = 0;
end
set(hFig.yearEdit,'userdata',ymdhms);
return

function hFig = updateTidalStructure(hFig,loadTide)
% This function sets the load tide data to the userdata
% of the text object descriping the load tide data and updates that
% text to descripte this new data.

set(hFig.currentLoadDataHandle,'userdata',loadTide);

% I'm assuming all the stations are the same.
station = loadTide(1).Station;
info = cat(1,loadTide.Info);
greenFile = unique({info.GreenFile});
for ii = 1:length(greenFile)
    periods = find(greenFile{ii}=='.');
    greenFile{ii} = greenFile{ii}((periods(1)+1):(periods(2)-1));
end
polygon = unique({info.PolyFile});

tideModel = unique({info.TideModel});
darwin = cell(size(tideModel));
baseModel = cell(size(tideModel));
for ii = 1:length(tideModel);
    darwin{ii} = tideModel{ii}(1:2);
    baseModel{ii} = tideModel{ii}(4:end);
end
darwin    = unique(darwin);
baseModel = unique(baseModel);

% Start piecing the string together one line at a time.
str = sprintf(['Name: %s\nNumber Stations:    %d\nRange Long: %.2f     ',...
    '%.2f\nRange Lat:     %.2f     %.2f\n'],hFig.setname,...
    length(station.Lat),min(station.Long),max(station.Long),...
    min(station.Lat),max(station.Lat));

str = sprintf('%sGreen:\t\t%s\nPolygon:\t\t%s\nTidal Model:',...
    str,greenFile{1},polygon{1});
for ii = 1:length(baseModel)
    str = sprintf('%s\t   %s',str,baseModel{ii});
end
str = sprintf('%s\nDarwin:',str);
for ii = 1:length(darwin)
    str = sprintf('%s   %s',str,darwin{ii});
    if (mod(ii,5)==0 && ii ~= length(darwin))
        str = sprintf('%s\n',str);
    end
end
str = sprintf('%s\nPhase: %s',str, info(1).Phase);
set(hFig.currentLoadDataHandle,'string',str);


DS = unique({loadTide.Darwin});
prevValue = getStringMenuSelection(hFig.darwinSP);
index = find(ismember(DS,upper(prevValue)));
if length(index) ~=1
    index = 1;
end

set(hFig.darwinSP,'enable','on','string',DS,'value',index);
hFig = enableLoadWriteToWorkspaceIfPass(hFig);
hFig.currentNLoadF  = hFig.currentNLoadF + 1;
return

function hFig = enableLoadWriteToWorkspaceIfPass(hFig)
% Enable the Write to Workspace command only if there is a loadfile
% and the variable name is a valid MATLAB variable name
if ~isempty(get(hFig.currentLoadDataHandle)) && ...
        isvarname(get(hFig.saveDataNameEdit,'string'))
    set(hFig.saveDataRun,'enable','on');
else
    set(hFig.saveDataRun,'enable','off');
end

return

function hFig = constructBaseGUI(station)
%
% This function runs when the program is first called.  It constructs all
% the objects in the gui.
%

% Change the fontsize if you are having trouble with not 
% all the text showing in the buttons.
fontsize = 14;
fontname = 'Ariel';

%fontname = 'Helvetica';
lcOffSet = .02;  % Do not change
lcWidth = .14;   % Do not change

hFig.fontsize = fontsize;
hFig.fontname = fontname;

figBGColor = [0 0 .3];
figFontColor = [1 1 1];

hFig.figColor = figBGColor;
hFig.fontColor = figFontColor;

[directory,~] = fileparts(which('spotl'));
[baseDirectory,~] = fileparts(directory);

hFig.isFrozen = 0;

hFig.indName = station.Name;
hFig.setname = station.Name;
if iscell(station.Name)
    if length(station.Name) > 1
        hFig.setname = 'Various';
    else
        hFig.setname = station.Name{1};
    end
end
if iscell(station.Name)
    if length(station.Name) == length(station.Lat)
        hFig.indName = station.Name;
    else 
        hFig.indName = cell(length(station.Lat),1);
        for ii = 1:length(Station.Lat)
            hFig.indName{ii} = num2str(ii);
        end
    end
else 
    if length(station.Lat) == 1
        hFig.indName = {station.Name};
    else
        hFig.indName = cell(length(station.Lat),1);
        for ii = 1:length(hFig.Lat)
            hFig.indName{ii} = num2str(ii);
        end
    end
end

hFig.fig = figure('Name',['SPOTL: ',hFig.setname],'units','normalized',...
    'MenuBar','none','color',figBGColor,'position',[.038 .02 .96 .94],...
    'NumberTitle','off','tag','open');

hFig.StationInfoLabel = uicontrol('style','text','units','normalized',...
    'position',[lcOffSet,.975 lcWidth .02],'fontsize',fontsize,...
    'fontname',fontname,'string','Station Information',...
    'foregroundcolor',figFontColor','backgroundcolor',figBGColor);

hFig.StationInfoH = uicontrol('style','text','units','normalized',...
    'position',[lcOffSet .92 lcWidth .05],'fontsize',fontsize,'string',...
    sprintf(['Number Stations:    %d\nRange Long: %.2f     %.2f\nRange Lat:',...
    '     %.2f     %.2f\t'],length(station.Lat),min(station.Long),...
    max(station.Long),min(station.Lat),max(station.Lat)),'fontname',...
    fontname,'horizontalalignment','left','Userdata',station);

hFig.greenModelList = dir(fullfile(fullfile(baseDirectory,'green'),'green*'));
hFig.greenModelList = {hFig.greenModelList.name}';

hFig.greenModelSelectTextH = uicontrol('style','text','units',...
    'normalized','position',[lcOffSet .88 lcWidth .02],'fontsize',...
    fontsize,'fontname',fontname,'foregroundcolor',figFontColor',...
    'backgroundcolor',figBGColor,'string','Greens Function Selection');

hFig.greenModelSelectH = uicontrol('style','popupmenu','units',...
    'normalized','position',[lcOffSet .85 lcWidth .03],'string',...
    hFig.greenModelList,'fontsize',fontsize','fontname',fontname,...
    'value',2,'userdata',2,'callback','spotl(''notCurrentCheck'',gcbo)');

hFig.polygonListFull = dir(fullfile(fullfile(baseDirectory,'polys'),...
    'poly*'));
hFig.polygonListFull = {hFig.polygonListFull.name}';
hFig.polygonListText = {'None'};
for ii = 1:length(hFig.polygonListFull)
    hFig.polygonListText{ii+1} = hFig.polygonListFull{ii}(6:end);
end

hFig.polygonSelectTextH = uicontrol('style','text','units',...
    'normalized','position',[lcOffSet .82 lcWidth .02],'fontsize',...
    fontsize,'fontname',fontname,'foregroundcolor',figFontColor',...
    'backgroundcolor',figBGColor,'string','Polygon File Selection');

hFig.polygonSelectH = uicontrol('style','popupmenu','units',...
    'normalized','position',[lcOffSet .78 lcWidth .04],'string',...
    hFig.polygonListText,'fontsize',fontsize','fontname',fontname,...
    'callback','spotl(''polygonSelect'',gcbo)','userdata',1);

% Figure out what tide files are available.
tideListing = dir(fullfile(baseDirectory,'tidmod'));
tideListing = {tideListing.name}';
tideListing = tideListing(~strcmp(tideListing,'.'));
tideListing = tideListing(~strcmp(tideListing,'..'));

for ii = 1:length(tideListing)
    tideListing{ii} = tideListing{ii}(1:end-4);
end
tideListing = unique(tideListing);

DarwinS = cell(size(tideListing));
TideName    = cell(size(tideListing));
for ii = 1:length(tideListing)
    DarwinS{ii} = tideListing{ii}(1:2);
    TideName{ii} = tideListing{ii}(4:end);
end

[hFig.DarwinS,~,sForward]   = unique(DarwinS);
[hFig.tideName,~,tForward]  = unique(TideName);
hFig.tideNameMap = cell(size(hFig.tideName));
for ii = 1:length(hFig.tideName)
    hFig.tideNameMap{ii} = sForward(tForward==ii);
end


ind = find(strcmp(hFig.tideName,'tpxo70'));
if isempty(ind)
    ind = 1;
end
hFig.tideModelSelectWorldTextH = uicontrol('style','text','units',...
    'normalized','position',[lcOffSet .76 lcWidth .02],'fontsize',...
    fontsize,'fontname',fontname,'foregroundcolor',figFontColor',...
    'backgroundcolor',figBGColor,'string','Tide Model Selection: World');

hFig.tideModelSelectWorldH = uicontrol('style','popupmenu','units',...
    'normalized','position',[lcOffSet .72 lcWidth .04],'string',...
    hFig.tideName,'fontsize',fontsize','fontname',fontname,...
    'callback','spotl(''tideSelectWorld'',gcbo)','value',ind,'userdata',...
    ind);

hFig.tideModelSelectPolyTextH = uicontrol('style','text','units',...
    'normalized','position',[lcOffSet .70 lcWidth .02],'fontsize',...
    fontsize,'fontname',fontname,'foregroundcolor',figFontColor',...
    'backgroundcolor',figBGColor,'string','Tide Model Selection: Polygon');

hFig.tideModelSelectPolyH = uicontrol('style','popupmenu','units',...
    'normalized','position',[lcOffSet .68 lcWidth .02],'string',...
    hFig.tideName,'fontsize',fontsize','fontname',fontname,...
    'callback','spotl(''tideSelectPoly'',gcbo)','value',ind,...
    'enable','off','userdata',ind);

hFig.polygonOverrideDarwin = uicontrol('style','pushbutton','units',...
    'normalized','position',[lcOffSet .645 lcWidth .02],'fontsize',...
    fontsize,'fontname',fontname,'foregroundcolor',figFontColor',...
    'backgroundcolor',figBGColor,'string',['Allow World Model Inside',...
    ' Poly'],'enable','off','userdata',0,'callback',...
    'spotl(''overridePolygonDarwin'',gcbo);','style','checkbox');

hFig.darwinTextH = uicontrol('style','text','units',...
    'normalized','position',[lcOffSet .615 lcWidth .02],'fontsize',...
    fontsize,'fontname',fontname,'foregroundcolor',figFontColor',...
    'backgroundcolor',figBGColor,'string','Darwin Harmonics');

positionX = lcOffSet+(0:3)*lcWidth/4;
positionY = [.61 .59 .57 .55]-.02;
positionX = repmat(positionX,4,1)';
positionY = repmat(positionY',1,4)';


for ii = 1:length(hFig.DarwinS)
    hFig.darwinCheckBox(ii) = uicontrol('units',...
        'normalized','position',[positionX(ii),positionY(ii),...
        lcWidth/4,.02],'fontname',fontname,'fontsize',...
        fontsize,'String',hFig.DarwinS{ii},'style','checkbox',...
        'value',0,'foregroundcolor',figFontColor,'backgroundcolor',...
        figBGColor,'enable','off','userdata',0,...
        'callback','spotl(''notCurrentCheck'',gcbo)');
end

hFig.darwinNoneh = uicontrol('units','normalized',...
    'position',[lcOffSet*3/2 + lcWidth/2, .505, (lcWidth-lcOffSet)/2, .02],...
    'string','None','callback','spotl(''darwinNone'',gcbo)',...
    'style','pushbutton','fontname',fontname,'fontsize',fontsize);

hFig.darwinAllh = uicontrol('units','normalized',...
    'position',[lcOffSet, .505, (lcWidth-lcOffSet)/2, .02],...
    'string','All','callback','spotl(''darwinAll'',gcbo)',...
    'style','pushbutton','fontname',fontname,'fontsize',fontsize);


hFig.textSpecialOptions = uicontrol('style','text','units','normalized',...
    'position',[lcOffSet, .47 lcWidth, .02],'String','Special Options',...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    figFontColor,'backgroundcolor',figBGColor);

hFig.overrideLndSea = uicontrol('style','checkbox','units','normalized',...
    'position',[lcOffSet, .45 lcWidth, .02],'String','Override LandSea Database',...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    figFontColor,'backgroundcolor',figBGColor,'userdata',0,...
    'callback','spotl(''notCurrentCheck'',gcbo)');

hFig.overrideCourse = uicontrol('style','checkbox','units','normalized',...
    'position',[lcOffSet, .43 lcWidth, .02],'String','Override Course Lookup',...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    figFontColor,'backgroundcolor',figBGColor,'userdata',0,...
    'callback','spotl(''notCurrentCheck'',gcbo)');

hFig.worldGridFactorPU = uicontrol('style','popupmenu','units','normalized',...
    'position', [lcOffSet .405 (lcWidth)/3 .02],'fontname',...
    fontname,'fontsize',fontsize,'String',{'0.5','1','2','5','10'},...
    'value',2,'userdata',2,...
    'callback','spotl(''notCurrentCheck'',gcbo)');

hFig.worldGridFactorText = uicontrol('style','text','units','normalized',...
    'position',[lcOffSet*4/3 + lcWidth/2, .405, lcWidth/2+lcOffSet*2/3,.02],...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    figFontColor,'backgroundcolor',figBGColor,'string','World Grid Factor',...
    'horizontalAlignment','left');

hFig.polyGridFactorPU = uicontrol('style','popupmenu','units','normalized',...
    'position', [lcOffSet .38 (lcWidth)/3 .02],'fontname',...
    fontname,'fontsize',fontsize,'String',{'0.5','1','2','5','10',...
    '20','50','100'},'value',2);

hFig.polyGridFactorText = uicontrol('style','text','units','normalized',...
    'position',[lcOffSet*4/3 + lcWidth/2, .38, lcWidth/2+lcOffSet*2/3,.02],...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    figFontColor,'backgroundcolor',figBGColor,'string','Polygon Grid Factor',...
    'horizontalAlignment','left');

hFig.usePointSource = uicontrol('style','checkbox','units','normalized',...
    'position',[lcOffSet,.35,(lcWidth-lcOffSet)/2,.02],...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    figFontColor,'backgroundcolor',figBGColor, 'string','Point Source',...
    'callback','spotl(''pointSourceCB'',gcbo)');

hFig.pointSourceData = uicontrol('style','pushbutton','units','normalized',...
    'position',[lcOffSet*3/2 + lcWidth/2, .35 (lcWidth-lcOffSet)/2,.02],...
    'fontname',fontname,'fontsize',fontsize, 'string','None',...
    'callback','spotl(''pointSourceData'',gcbo)','enable','off');

hFig.runNLOADF = uicontrol('style','pushbutton','units','normalized',...
    'position',[lcOffSet,.30,(lcWidth-lcOffSet/2)/2,.035],'string','Run NLOADF',...
    'fontname',fontname,'fontsize',16,'callback',...
    'spotl(''runNLoadF'',gcbo);');

hFig.loadNLOADF = uicontrol('style','pushbutton','units','normalized',...
    'position',[lcOffSet*1.25+lcWidth/2,.30,(lcWidth-lcOffSet/2)/2,.035],...
    'fontname',fontname,'fontsize',16,'callback',...
    'spotl(''importLoadFile'',gcbo);','string','Import Load');

hFig.curentLoadDataHeader = uicontrol('style','text','units','normalized',...
    'position',[lcOffSet, .27, (lcWidth * 2/3)-lcOffSet/2, .02],...
    'String','Current Load Data',...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    figFontColor,'backgroundcolor',figBGColor,'horizontalAlignment','left');

hFig.loadDataCurrentText = uicontrol('style','text','units','normalized',...
    'position',[lcOffSet*1.25+lcWidth*2/3 , .27, lcWidth/3, .02],'String',...
    'Not Current','visible','on',...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    [1 0 0],'backgroundcolor',figBGColor,'horizontalAlignment','left');

hFig.currentLoadDataHandle = uicontrol('style','text','units',...
    'normalized','position',[lcOffSet, .10, lcWidth, .165],...
    'fontname',fontname,'fontsize',fontsize,'String',...
    'No Load Data','horizontalAlignment','left');

hFig.saveDataNameHeader = uicontrol('style','text','units','normalized',...
    'position',[lcOffSet, .075, lcWidth, .02],'String','Workspace Write Data Name',...
    'fontname',fontname,'fontsize',fontsize,'foregroundcolor',...
    figFontColor,'backgroundcolor',figBGColor);

hFig.saveDataNameEdit = uicontrol('style','edit','units','normalized',...
    'position',[lcOffSet, .055 lcWidth .02],'String','loadOut',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''checkWriteName'',gcbo);');

hFig.saveDataRun = uicontrol('style','pushbutton','units','normalized',...
    'position',[lcOffSet,.01,lcWidth,.035],'string','Write to Workspace',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''writeLoadData'',gcbo);','enable','off',...
    'keypressfcn','spotl(''writeLoadData'',gcbo);');

nowAsVector = datevec(now);

timeFrame = [.265 .01 0 0];
hFig.yearText = uicontrol('style','text','units','normalized',...
    'position',timeFrame + [.005 .09 .05 .02],'string','Year',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);
hFig.yearEdit = uicontrol('style','edit','units','normalized',...
    'position',timeFrame + [.005 .065 .05 .025],'string',num2str(nowAsVector(1)),...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''timeChange'',gcbo);','userdata',nowAsVector(1),...
    'tag','Years');

hFig.monthText = uicontrol('style','text','units','normalized',...
    'position',timeFrame + [.065 .09 .05 .02],'string','Month',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);
hFig.monthEdit = uicontrol('style','edit','units','normalized',...
    'position',timeFrame + [.065 .065 .05 .025],'string',num2str(nowAsVector(2)),...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''timeChange'',gcbo);','userdata',nowAsVector(2),...
    'tag','Months');

hFig.dayText = uicontrol('style','text','units','normalized',...
    'position',timeFrame+[.125 .09 .05 .02],'string','Day',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);
hFig.dayEdit = uicontrol('style','edit','units','normalized',...
    'position',timeFrame + [.125 .065 .05 .025],'string',num2str(nowAsVector(3)),...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''timeChange'',gcbo);','userdata',nowAsVector(3),...
    'tag','Days');

hFig.hourText = uicontrol('style','text','units','normalized',...
    'position',timeFrame + [.005 .035 .05 .02],'string','Hour',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);
hFig.hourEdit = uicontrol('style','edit','units','normalized',...
    'position',timeFrame + [.005 .01 .05 .025],'string','0',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''timeChange'',gcbo);','userdata',nowAsVector(4),...
    'tag','Hours');

hFig.minText = uicontrol('style','text','units','normalized',...
    'position',timeFrame + [.065 .035 .05 .02],'string','Minute',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);
hFig.minEdit = uicontrol('style','edit','units','normalized',...
    'position',timeFrame + [.065 .01 .05 .025],'string','0',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''timeChange'',gcbo);','userdata',nowAsVector(5),...
    'tag','Minutes');

hFig.secText = uicontrol('style','text','units','normalized',...
    'position',timeFrame + [.125 .035 .05 .02],'string','Second',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);
hFig.secEdit = uicontrol('style','edit','units','normalized',...
    'position',timeFrame + [.125 .01 .05 .025],'string','0',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''timeChange'',gcbo);','userdata',nowAsVector(6),...
    'tag','Seconds');

hFig.durationText = uicontrol('style','text','units','normalized',...
    'position',timeFrame + [.185 .09 .05 .02],'string','Duration (Days)',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);
hFig.durationEdit = uicontrol('style','edit','units','normalized',...
    'position',timeFrame + [.185 .065 .05 .025],'string','2',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''timeChange'',gcbo);','userdata',2,'tag','Duration');

hFig.nStepText = uicontrol('style','text','units','normalized',...
    'position',timeFrame + [.185 .035 .05 .02],'string','Step Size (Min)',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);
hFig.nStepEdit = uicontrol('style','edit','units','normalized',...
    'position',timeFrame + [.185 .01 .05 .025],'string','15',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''timeChange'',gcbo);','userdata',1000,'tag','N-Step');

hFig.stationSelectionText = uicontrol('Style','Text','units','normalized',...
    'position',[.18 .10 .07 .02],'string','Stations: All',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);

hFig.stationSelection = uicontrol('style','pushbutton','units','normalized',...
    'position',[.18 .065 .07 .035],'string','Select Stations',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''stationSelect'',gcbo);','userdata',[]);

hFig.plotTides = uicontrol('style','pushbutton','units','normalized',...
    'position',[.18 .02 .07 .035],'string','Update Plot',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''updatePlots'',gcbo);','userdata',[]);

%hFig.loadOutFields = {'gravLoadTide','potentialHeight',...
%    'displacement','tilt','strain','VolumeStrain',...
%    'ShearStrain','ExtensionStrain'};
%hFig.loadOutNames = {'Load Tide','Potential Height','Displacement',...
%    'Tilt','Strain','Volume Strain','Shear Strain','Extension Strain'};
%
%hFig.loadOutUnits = {'\muGal','mm','mm','nRad','nStrain','nStrain',...
%    'nStrain','nStrain' };

hFig.loadOutFields = {'gravLoadTide','potentialHeight','Tilt', ...
    'TiltN','TiltE','VerticalDisp','HorizontalDisp','DispN','DispE',...
    'VolumeStrain','ArealStrain','DifferentialStrain',...
    'EngineeringStrain','ShearStrain','StrainN','StrainE','StrainNE'};

hFig.loadOutNames = {'Load Tide','Potential Height','Tilt (Az)', ...
    'Tilt-North','Tilt-East','Vertical Displacement',...
    'Horizontal Dispacement (Az)','Displacement-North',...
    'Displacement-East','Volume Strain','Areal Strain',...
    'Differential Strain','Engineering Strain','Shear Strain',...
    'Strain-North','Strain-East','Strain-NE'};

hFig.loadOutUnits = {'\muGal','mm','nRad','nRad','nRad','mm','mm','mm',...
    'mm','nStrain','nStrain','nStrain','nStrain','nStrain','nStrain',...
    'nStrain','nStrain'};


pF = [.605 .01 0 0];
hFig.hartidTextX = uicontrol('style','text','units','normalized',...
    'position',pF+[.005 .09 .08 .02],'string','Hartid Select-X',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);

hFig.hartidSelectX = uicontrol('style','popupmenu','units','normalized',...
    'position',pF+[.005 .06 .08 .03],'string',hFig.loadOutNames,...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''incrementHartidX'',gcbo);','value',1);

hFig.hartidTextY = uicontrol('style','text','units','normalized',...
    'position',pF+[.005 .035 .08 .02],'string','Hartid Select-Y',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);

hFig.hartidSelectY = uicontrol('style','popupmenu','units','normalized',...
    'position',pF+[.005 .005 .08 .03],'string',[{'Angle'},...
    hFig.loadOutNames],'fontname',fontname,'fontsize',fontsize,...
    'callback','spotl(''incrementHartidY'',gcbo);','value',1);

hFig.azXText =  uicontrol('style','text','units','normalized',...
    'position',pF+[.09 .09 .045 .02],'string','Az-X',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);

hFig.azX = uicontrol('style','edit','units','normalized',...
    'position',pF+[.09 .065 .045 .025],'string','0',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''incrementHartidX'',gcbo);','tag','Azimuth-X');

hFig.azYText =  uicontrol('style','text','units','normalized',...
    'position',pF+[.09 .035 .045 .02],'string','Az-Y',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);

hFig.azY = uicontrol('style','edit','units','normalized',...
    'position',pF+[.09 .01 .045 .025],'string','0',...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''incrementHartidY'',gcbo);','tag','Azimuth-Y');

hFig.darwinSPText = uicontrol('style','text','units','normalized',...
    'position',pF+[.14 .09 .05 .02],'string','Darwin',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);

hFig.darwinSP = uicontrol('style','popupmenu','units','normalized',...
    'position',pF+[.14 ,.065 .05 .025],'string',{'A','B'},...
    'fontname',fontname,'fontsize',fontsize,'enable','off',...
    'callback','spotl(''incrementHartidX'',gcbo);');

hFig.angleText = uicontrol('style','text','units','normalized',...
    'position',pF+[.14 .035 .05 .02],'string','Phase Angle',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);

frameColor = [.3 .1 .1];

angle = {'Abs'};
angDeg = 0:10:350;
for ii = 1:length(angDeg);
    angle{ii+1} = [num2str(angDeg(ii)),'°'];
end

hFig.angle = uicontrol('style','popupmenu','units','normalized',...
    'position',pF+[.14 .01 .05 .025],'string', angle,...
    'fontname',fontname,'fontsize',fontsize,'callback',...
    'spotl(''incrementHartidY'',gcbo)');

tT = [.515 .01 0 0];
hFig.tideText = uicontrol('style','text','units','normalized',...
    'position',tT+[.005 .08 .07 .025],'string','Tide Type Select:',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',frameColor);
hFig.tideTypes = {'LoadTide','EarthTide','CombinedTide'};
for ii = 1:3
    hFig.chboxType(ii) = uicontrol('units','normalized','position',...
        tT+[.005, .085-(.025*ii) .07,.025],'style','checkbox','string',...
        hFig.tideTypes{ii},'callback','spotl(''tideTypeChkBox'',gcbo);',...
        'fontname',fontname,'fontsize',fontsize,...
        'foregroundcolor', figFontColor,'backgroundcolor',frameColor);
end
set(hFig.chboxType(1),'value',1);

hFig.giantAxes = axes('units','normalized','position',[0,0,1,1],'xlim',...
    [0,1],'ylim',[0,1],'visible','off','tag','FirstAxes');


hFig.rectAsFram = rectangle('position',[.18 ,.17,.81 .8],'FaceColor',...
    [0,0,0], 'edgecolor',[0,0,0],'parent',hFig.giantAxes,...
    'linewidth',.001);

hFig.timeFrame = rectangle('position',timeFrame+[0 0 .24 .115],...
    'facecolor',frameColor);

set([hFig.yearText,hFig.monthText,hFig.dayText,hFig.hourText,...
    hFig.minText,hFig.secText,hFig.durationText,hFig.nStepText],...
    'backgroundcolor',frameColor);

hFig.paramFrame = rectangle('position',pF + [0 0 .195 .115],...
    'facecolor',frameColor);

hFig.tTFrame = rectangle('position',tT + [0 0 .08 .115],...
    'facecolor',frameColor');

set([hFig.hartidTextX,hFig.hartidTextY,hFig.azXText,hFig.azYText,...
    hFig.darwinSPText,hFig.angleText],'backgroundcolor',frameColor);

hFig.makeMovie = uicontrol('units','normalized','position',...
    [.815 .025 .07 .035],'string','Make Movie','fontname',fontname,...
    'fontsize',fontsize,'callback','spotl(''makeMovie'',gcbo)');

hFig.movieTypeText = uicontrol('style','text','units','normalized',...
    'position',[.815 .095 .07 .02],'string','Movie Type',...
    'fontname',fontname,'fontsize',fontsize,...
    'foregroundcolor', figFontColor,'backgroundcolor',figBGColor);

hFig.movieType = uicontrol('style','popupmenu','units','normalized',...
    'position',[.815 .065 .07 .03],'string',{'X-Y','Strain Ellipse'},...
    'fontname',fontname,'fontsize',fontsize);


xPatch = [.2 .27 .3 .2 .2] -.02;
yPatch = [.135 .135 .17 .17 .135];

xText = .22;
yText = .155;

xSep = .115;
%tabNames = {'Stations','Tides','Load','Hartid','X-Y','Strain'};
tabNames = {'Stations','Load','X-Y','Strain','Tides','Hartid'};

hFig.tabNames = tabNames;

for ii = 1:length(tabNames)
    hFig.tab(ii) = patch(xPatch+xSep*(ii-1),yPatch,frameColor);
    set(hFig.tab(ii),'linewidth',.0001,'tag',tabNames{ii},...
        'userdata',0);
    hFig.tabText(ii) = text(xText+xSep*(ii-1),yText,tabNames{ii});
    set(hFig.tabText(ii),'fontname',fontname,'fontsize',18,...
        'HorizontalAlignment','center','color',[1 1 1]);
end
hFig.legend = -1 * ones(size(tabNames));

% These increment when things change
hFig.currentStation = 1;
hFig.currentStationSelect = 1;
hFig.currentNLoadF = 1;
hFig.currentTime = 1;
hFig.currentHartidX = 1;
hFig.currentHartidY = 1;

% OK, this is how the code determines when a plot needs to be updated.
% Whenever there is a change that affects one of the four "current" values,
% that value is increment.  The values in hFig.lastUpdated contains the
% "current" vales when that plot was last made.  Since various updates only
% effect various plots, the lastUpdated gets complicated and is tab
% specific.  The index matches the variable hFig.tabNames.  The comments
% give what the particular values in lastUpdated correspond to.  The
% lastUpdated is only looked at in the function updateTabIfNeeded.

hFig.lastUpdated = cell(length(tabNames),1);
for ii = 1:length(tabNames)  % This length resets to the correct length
    hFig.lastUpdated{ii} = zeros(1,5); % when it gets reset.
end  %See updateTabIfNeeded for details



hFig.plotDataStorage = cell(length(tabNames),1);
hFig.plotHandlesEnable = repmat(struct('visible',[],'hidden',[]),...
    size(tabNames));

% Plotting order stuff.
hFig.symbols = {'x','+','s','d','v','^','<','>','p','h'};
hFig.colors  = jet(8);
hFig.colors = hFig.colors(2:7,:);

set(cat(2,hFig.tab, hFig.tabText),'buttondownfcn',...
    'spotl(''tabs'',gcbo);');

for ii = 1:length(tabNames)
    hFig.axes(ii) = axes('position',[.235 .24 .72 .68],...
        'visible','off','nextplot','add',...
        'tag','update','userdata',colormap);
end

% Axis Properties
set(hFig.axes,'color',[0 0 0],'box','on','xcolor',[1 0 0],'zcolor',...
    [1 0 0],'ycolor',[1 0 0],'fontweight','bold','linewidth',6,...
    'fontname','Helvetica','fontsize',18);
hText = [get(hFig.axes,'xlabel'),get(hFig.axes,'ylabel'),...
    get(hFig.axes,'title')];
set([hText{:}],'fontname','Helvetica','fontsize',24,'color',[1 1 1],...
    'fontweight','bold');

% More UIControls
hFig.notCurrent = uicontrol('style','text','foregroundcolor',[1 0 0],...
    'backgroundcolor',[0 0 0],'units','normalized','position',[.875 .18 ...
    .08 .025],'String','Plot Not Current','fontname',fontname,...
    'fontsize',fontsize);

hFig.zoomString = {'Zoom Off','Zoom In','Zoom Back','Zoom Reset','Zoom X',...
    'Zoom Y','Pan'};

hFig.zoom = uicontrol('style','popupmenu','units','normalized',...
    'position',[.9 .12 .08 .035],'backgroundcolor',[1 1 1],...
    'foregroundcolor',[0 0 0],'fontname',fontname,'fontsize',fontsize,...
    'String',hFig.zoomString, 'Callback','spotl(''zoomset'',gcbo);');

hFig.statusLabel = uicontrol('style','text','units','normalized',...
    'position',[.9 .085 .08 .02], 'fontname',fontname,...
    'fontsize',fontsize,'foregroundcolor', figFontColor,...
    'backgroundcolor',figBGColor,'horizontalalignment','center',...
    'String','Status');

hFig.status = uicontrol('style','text','units','normalized',...
    'position',[.9 .015 .08 .065],'fontname',fontname,...
    'fontsize',fontsize,'horizontalAlignment','left');

hFig.uifigure = uicontextmenu;
set(hFig.fig,'uicontextmenu',hFig.uifigure);

hFig.ptf = uimenu(hFig.uifigure,'label','Print To Figure',...
    'callback','spotl(''ptf'',gcbo);');
%hFig.clear = uimenu(hFig.uifigure,'label','Clear Queued Callbacks',...
%    'callback','spotl(''clearQueue'',gcbo)');

% The gui is made.  Plot the first map and place hFig
% into the correct location.
hFig = selectTab(hFig,hFig.tab(1));
hFig = darwinCheck(hFig);
hFig = updateTabIfNeeded(hFig);
set(hFig.fig,'userdata',hFig,'busyaction','cancel');

return
