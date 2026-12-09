function output = nloadf(station,tideFile,greenFile,modo,varargin)
%
% For the various read function to work, all the folders in the nloadf need
% to be in the MATLAB search path.  The function
% addDirectoryToPathRecursive(headSpotlDirectory) is included to do this
%
% Call: output = nloadf(station,tideFile,greenFile,modo,flags,....)
%
% Input:
%
%   station:    This is a station structure giving the stations position(s).
%               See/use makeStation for creating this structure.
%
%   tideFile:   This is either the tide model filename or the loaded tide
%               model structure.  See readTideModel for more information
%               on the requirements for the text file and the structure
%               information.  It is suggested that you preload the tide
%               model before running nloadf if you are going to call it
%               multiple times using readTideModel.
%
%   greenFile:  Either the file for the Greens function information or a
%               structure containing that information.  See/use 
%               readGreensFunctionFile for more information.
%
%   modo:       A single character flag to set the phase to be local (l) or
%               Greenwich (g).  The original spotl code had a map option(m)
%               but that option is currently unimplemented.
%
%   Flags:      The first 5 inputs are required, the following are various
%               flags and key/value pairs for changing the run modes.  The  
%               flags and key/values are evaluated left to right and will 
%               overwrite each other without warning.  The key/values are 
%               two inputs while the flags are just one.  The flags and 
%               keys are not case sensitive.  If returns an error about 
%               inputs not being strings, the most likely cause is either 
%               include a value for a flag or not including a value for a 
%               key.  Technically, you could enter a single structure with
%               all the key/value pairs and flags information, but that is
%               strongly discourage.  That option is used for easier
%               recursions calls within the program.
%
%   Key/Flag:   
%
%   Polygon     Key/Value  Value is the polygon file name or polygon
%               structure.  The default include/exclude is used.
%   
%   PolygonInclude      Key/Value.  Same as Polygon, but sets default
%                       to include.
%
%   PolygonExclude      Key/Value.  Same as Polygon, but sets default
%                       to exclude.
%
%   ShowPlot        Flag. Tells the program to plot the points used to
%                   compute the load.
%
%   OverrideLndsea  Flag. Tells the program to not use the landsea database
%                         to determine if a point is over land and should
%                         be ignored.  Normally the landsea database is
%                         used if a fine scale lookup is used
%   
%   OverrideCourse  Flag. Tells the program to use a fine scale lookup for
%                         tidal information regardless of the greens 
%                         function default.
%
%   GridFactor/AngleGridFactor/RangeGridFactor   Key/Value   These three
%               Key/Value pairs change the resolution factor for computing
%               the tidal loads.  This is a factor, so a value of two for 
%               RangeGridFactor will double the range sample rate.  
%               Likewise, setting AngleGridFactor to 2 will double the
%               angle sample rate from the default ceil(360*sin(Range)).
%               GridFactor is shorthand for setting both the Angle and
%               Range grid factors to the same value.  I would be wary of
%               the product of the two gridfactors being higher than say 
%               100 without using SeekPolygon
%
%   SeekPolygon    Flag.   This is a special run mode that seeks out points
%                  in a polygon and allows for higher gridfactors without
%                  the memory crashing.  The program normally find all the
%                  points on the sphere over all ranges and angles, and
%                  then does a check to see if they are inside/outside the
%                  polygon.  For a high grid factor, this can be
%                  prohibitively memory intensive.  SeekPolygon first looks
%                  for the range and angle boundaries for the polygon and
%                  only samples that area.  Because the points sampled will
%                  be different, using SeekPolygon will not produce
%                  identical results as without.  Furthermore, an error is
%                  thrown if SeekPolygon is used without using a polygon
%                  include.
%
%   PointSource    Key/Value.  This is a special run mode where a set of
%                  lat/long/extents are the only sources used to compute
%                  the load tides.  The value is a structure giving those
%                  points:
%
%                  Value.Station:    A Station structure that includes
%                               the fields Lat/Long/Height
%                  Value.Area:  (sq km) The effective area weighting in square
%                               kilometers. 
%                  Value.Depth  (mm) This field gives the over
%                                   rides saying to ignore the tidalModel
%                                   and uses these value instead.  The
%                                   value to this field needs to be an Nx1
%                                   structure array with the fields Darwin
%                                   and Tide.
%
%                  When using the Overrides, the tidal model is still used
%                  to determine the current harmonic, matched using the
%                  Darwin symbol.  If no Darwin symbol matched is found,
%                  the tidal model value is used and a warning is thrown.
%                  If multiple point sources are used, then the input
%                  structure should become a structure array where each
%                  element in the array corresponds to a point source.
%
%   Output:        A Nx1 structure where each element in the structure
%                  corresponds to a specific frequncy constituent.  The
%                  fields are:
%           
%         Station:  The station structure.
%         Type:     This will always have the value 'LoadTide'  This allows
%                   differentiating between load tide, earth tide, etc.
%         
%   Calls: (directly or indirectly)
%
%   isPointInclosed:  Determines if a point is contained in a polygon
%   combineTideStructs:  Adds multiple loads
%   lndsea: Determines if a lat/long is over land or sea, using Duncan's
%           database
%   tideModelLookup:   Returns the complex amplitude of the tidal strength
%                       for a given lat/long and tide model.
%   readGreensFunctionFile
%   readTideModelFile
%   
%   A usefull function is phasor -- which converts the output from X,iY to
%   amplitude and phase.
%
%   Written 1/2012 by Charlie Sievers @ UNAVCO 

if (nargin < 4)
    error('Invalid number of inputs: nloadf requires atleast 4, %d given',nargin)
end

% This either reads in the structures from file or tests them for validity
tideModel = readTideModelFile(tideFile);
green     = readGreensFunctionFile(greenFile);

% Check station
if (~isstruct(station) || sum(~isfield(station,{'Lat','Long','Height'})))
    disp(station);
    error('Station must have the fields Lat, Long, and Height.');
end

if  ~sum(strcmpi(modo,{'l','g'}))
    error(['Invalid Input: The modo must be local time (l) or ',...
        'Greenich time (g).']);
end

% Default run parameters
argStruct.polygon = '';
argStruct.defaultPoly = '';
argStruct.overrideLndSea = 0;
argStruct.overrideCourse = 0;
argStruct.specialRunMode = 'none';
argStruct.specialRunParameters = struct;
argStruct.specialRunOverride = 0;
argStruct.phiResolutionFactor = 1;
argStruct.delResolutionFactor = 1;
argStruct.showPlot = 0;


Nargs = length(varargin);
if ((Nargs==1) && (isstruct(varargin{1})))
    % Make sure the structure is of the right type
    fnAS = fieldnames(argStruct);    
    fnVA = fieldnames(varargin{1});
    if (length(fnAS) ~= length(fnVA)) || length(fnAS) ~= ...
            sum(strcmp(fnAS,fnVA))
        error(['The attempted override for argument structure is wrong.',...
            'The structure is not of the right type.'])
    end
    argStruct = varargin{1};
    if length(varargin) > 1
        warning('SPOTL:IlligialModification',['Attempts to modify an ',...
            'argument structure with key/value and flags is not ',...
            'allowed.  All modification are ignored.'])
    end
else
    iArg=1;
    while (iArg <= Nargs)
        if ~ischar(varargin{iArg})
            key=varargin{iArg};
            error('Invalid key: %s.  Keys must be strings.',key);
        end
        switch lower(varargin{iArg})
            case 'polygon'
                argStruct.polygon = varargin{iArg+1};
                iArg = iArg + 2;
            case 'polygoninclude'
                argStruct.polygon = varargin{iArg+1};
                argStruct.defaultPoly = '+';
                iArg = iArg + 2;
            case 'polygonexclude'
                argStruct.polygon = varargin{iArg+1};
                argStruct.defaultPoly = '-';
                iArg = iArg + 2;
            case 'showplot'
                argStruct.showPlot=1;
                iArg = iArg + 1;
            case 'overridelndsea'
                argStruct.overrideLndSea = 1;
                iArg = iArg + 1;
            case 'overridecourse'
                argStruct.overrideCourse = 1;
                iArg = iArg + 1;   
            case 'pointsource'  %  Error checking needed
                argStruct.specialRunMode = 'pointSource';
                argStruct.specialRunParameters = varargin{iArg+1};
                iArg = iArg + 2;       
            case 'seekpolygon'
                argStruct.specialRunMode = 'seekPolygon';
                iArg = iArg + 1;
            case 'rangegridfactor'
                argStruct.delResolutionFactor = varargin{iArg+1};
                iArg = iArg + 2;
            case 'anglegridfactor'
                argStruct.phiResolutionFactor = varargin{iArg+1};
                iArg = iArg + 2;
            case 'gridfactor'
                argStruct.delResolutionFactor = varargin{iArg+1};
                argStruct.phiResolutionFactor = varargin{iArg+1};
                iArg = iArg + 2;                
            otherwise
                error('Unknown Key: %s\n', varargin{iArg});
        end
    end
end

% Read the polygon file.
argStruct.polygon = readPolygonFile(argStruct.polygon);
if ~isempty(argStruct.defaultPoly)
    argStruct.polygon.default = argStruct.defaultPoly;
end

% Input consistency checks.
if strcmp(argStruct.specialRunMode,'seekpolygon') && ...
        ~strcmpi(argStruct.polygon.default,'+')
    error(['Nloadf attempted to seek points within a polygon, but ',...
        'either no polygon was given, or the default was to exclude.'])
end


% Checks the input structure for point source to make sure
% it makes sense.
if (strcmp(argStruct.specialRunMode,'pointSource'))
    if (length(station.Lat) > 1)
        % Use recursion for point source for multiple stations.
        % It would be too confusing otherwise.
        N = length(station.Lat);
        for ii = 1:N
            singleStation = makeStation(station,ii);
            out(ii) = nloadf(singleStation,tideFile,greenFile,...
                        modo,argStruct); %#ok<AGROW>
        end
        output = out(1);
        fields = {'gravLoadTide','potentialHeight','displacement',...
            'tilt','strain'};
        for jj = 1:length(fields)
            output.(fields{jj})=cat(1,out.(fields{jj}));
        end
        output.Station = station;
        return  % End Recursions
    end
    sRP = argStruct.specialRunParameters;
    if ~isstruct(sRP) || isempty(sRP) || sum(~ismember({'Station','Area'},...
            fieldnames(sRP)))
        disp(sRP)
        keyboard
        error('The Point Source structure appears to be of the wrong form.')
    end
    try
        sensorTrial = cat(1,sRP.Station);
        areaTrial   = cat(1,sRP.Area);
        latTrial    = cat(1,sensorTrial.Lat);
        longTrial   = cat(1,sensorTrial.Long);
        if length(areaTrial) ~= length(latTrial) || ...
                length(areaTrial) ~= length(longTrial)
            error('Numel Error')
        end
    catch E
        disp(E)
        error('Errors trying to evaluation the point source structure.');
    end
    if isfield(sRP,'Overrides')
        argStruct.specialRunOverride=1;
    end
end


% Ok, the program uses recursion to loop all the tide models 
% (IE K1, O2, etc.) 
if (length(tideModel) > 1)
    for ii = 1:length(tideModel)
        outputSub(ii) = nloadf(station,tideModel(ii),...
            green,modo,argStruct); %#ok<AGROW>
    end
    output = combineTideStruct(outputSub);
    return % End Tidal Model Recursion
end    



% Parse the green function data
nGreen = sum([green.ngr]);
greenDel   = zeros(nGreen,1);
greenWidth = zeros(nGreen,1);
greenData  = zeros(nGreen,7);
greenFine  = zeros(nGreen,1);

iGr=0;
for ii = 1:length(green)
    ind = transpose(1:green(ii).ngr) + iGr;
    greenDel(ind,1) = transpose(green(ii).rin: ...
        green(ii).spc:green(ii).rout);
    greenWidth(ind,1) = green(ii).spc;
    greenData(ind,:) = green(ii).data / (green(ii).spc*pi/180);   
    if strcmpi(green(ii).fingrd,'F')
        greenFine(ind,1) = 1;
    else
        greenFine(ind,1) = 0;
    end
    iGr = ind(end);
end

[greenDel,order] = sort(greenDel);
greenWidth = greenWidth(order);
greenData = greenData(order,:);
greenFine = greenFine(order);

% Force fine grid lookup
if (argStruct.overrideCourse)
    greenFine(:) = 1;
end

% Resample the range values in the greens function
% by a multiplicative factor.  Interpolate and Spline 
% the data to match
if ((argStruct.delResolutionFactor ~= 1 ) && ...
        ~strcmp(argStruct.specialRunMode,'pointSource'))
    gLower = greenDel - 0.5 * greenWidth;
    gUpper = greenDel + 0.5 * greenWidth;
    gBound = union(gLower,gUpper);
    gBound = unique(1e-8 * round(1e8*gBound));
    
    xBoundL = linspace(0,1,length(gBound))';
    xBoundU = linspace(0,1,length(gBound) ...
        * argStruct.delResolutionFactor)';
    gBound = spline(xBoundL,gBound,xBoundU);
    
    greenWidth = diff(gBound);
    tmpGreenDel = (gBound(1:(end-1)) + gBound(2:end))/2;
    greenData = transpose(spline(greenDel,transpose(greenData),...
        tmpGreenDel));
    greenFine = round(spline(greenDel,greenFine,tmpGreenDel));
    greenDel  = tmpGreenDel;
end


lat    = station.Lat(:);
long   = station.Long(:);
height = station.Height(:);
rLat   = lat * pi/180;
rLong  = long * pi/180;

boundriesAz = [0,2*pi];
if strcmpi(argStruct.specialRunMode,'seekPolygon')  
    % Find a polygon and explicitly ignore all points outside
    % the polygon.  This allows to over sample that region without wasting
    % too much time on the outside points.
    [bDel,bPhi] = rThetaBoundry(lat,long,argStruct.polygon);
    boundriesAz =  [min(bPhi(:,1)),max(bPhi(:,2))]*pi/180;
    boundriesDel = [min(bDel(:,1)),max(bDel(:,2))];
    % Sanity Check
    if (diff(boundriesAz) > 2 * pi)
        boundriesAz(2) = boundriesAz(1) * 2 * pi;
    end
    % Remove unneeded Ranges
    ind = find((greenDel >= boundriesDel(1)) + ...
        (greenDel <= boundriesDel(2)) == 2);
    greenDel   = greenDel(ind);
    greenWidth = greenWidth(ind);
    greenData  = greenData(ind,:);
    greenFine  = greenFine(ind);
end

N = length(height);
grav0 = zeros(N,1) + 0i;
% Stations
ct = cos((90 - lat) * pi/180);
st = sin((90 - lat) * pi/180);
rho = 1.025e3;
gParam = constructGFParams(height,ct);

% Point Sources.
if (strcmp(argStruct.specialRunMode,'pointSource'))
    pSS = cat(1,argStruct.specialRunParameters.Station);
    psLat    = pSS.Lat * pi/180;
    psLong   = pSS.Long * pi/180;
    
    if length(lat) ~= 1
        error('The point source run mode does not work with multiple sensors');
    end
    
    % Find the range and bearing from the Sensor to the point sources
    deltaLat  = psLat-rLat;
    deltaLong = psLong-rLong; 
    a = sin(deltaLat/2).^2 + cos(rLat)*cos(psLat) ...
                .*(sin(deltaLong/2).^2);
    range2PSR = (2 * atan2(sqrt(a),sqrt(1-a))); 
    range2PSD = range2PSR * 180 / pi;
    bearing2PSR = angle(1i * sin(deltaLong).*cos(psLat) + ...
            cos(rLat) .* sin(psLat) - sin(rLat) .* ...
            cos(psLat) .* cos(deltaLong)); 
      
    % Incorporate the area weighting equally between range and azimuth
    solidAngle = cat(1,argStruct.specialRunParameters.Area) / 5.10072e8;
    angleWeighting = sqrt(solidAngle ./ (range2PSR/2 + range2PSR.^3/48 ...
        + range2PSR.^5/3840)); % An approximation for the 
        %range and azimuth extent in radians
    
    greenData  = transpose(spline(greenDel,greenData',range2PSD));
    greenDel   = range2PSD;
    greenWidth = angleWeighting * 180/pi;
    greenFine = ones(size(greenDel));
    
end

% Range variables
NGreen = length(greenDel);
del = greenDel * (pi/180);
width = greenWidth * (pi/180);
cd  = cos(del);
sd  = sin(del);

useLndSea = 1-argStruct.overrideLndSea;

% Use the zero point if it's below water.
sel = find(height < 0);
if (~isempty(sel)) && ~(strcmp(argStruct.specialRunMode,'pointSource'))
    amp = rho * tideModelLookup(tideModel,lat(sel),long(sel),...
          'fingrd',green.fingrd,'polygon',polygon,'uselndsea',useLndSea);
    grav0(sel) = 2 * pi * amp .* integratedGreensFunction(del(1),...
        2*del(1),gParam);
end


g   = zeros(N,NGreen);  % Grav
t   = zeros(N,NGreen);  % Tilt
pot = zeros(N,NGreen);  % Potential Height.

% Process the greens functions with the sensor location corrections
for ii = 1:NGreen
    [g(:,ii),t(:,ii),pot(:,ii)] = integratedGreensFunction(del(ii),...
        width(ii),gParam);
end

g   = g   + repmat(transpose(greenData(:,3).*width),N,1);
t   = t   + repmat(transpose(greenData(:,4).*width),N,1);
pot = pot + repmat(transpose(greenData(:,7).*width),N,1);
u = greenData(:,1).*width;
v = greenData(:,2).*width;
ett = greenData(:,5).*width;
ell = greenData(:,6).*width;

% Compute the lat/long for points in the concentric rings for each
% greens function radius.  I am keeping to the original spotl code
% so I'm using a different number of points for each ring, but 
% MATLAB does work efficient with loops so I'm vectoring the 
% azimuth computations, even the number of azimuthal points varies.

% How many azimuthal points for each ring
nAzWhole = floor(360 * sd);
sel = find((del < pi/2) + (nAzWhole < 150)==2);
if ~isempty(sel)
    nAzWhole(sel) = 150;
end

% Rescales for higher resolution
nAzWhole = ceil(nAzWhole * argStruct.phiResolutionFactor);
nAzWhole(nAzWhole==0)=1;  % Make sure the point on the opposite

%side of the globe doesn't add a NaN;

% For zooming in.
nAzNum = ceil(nAzWhole * diff(boundriesAz)/(2*pi));
maxNAZ = max(nAzNum);

% Override for point source.  I'm doing this a little backwards
% so I can feed it into my program more easily.
if (strcmp(argStruct.specialRunMode,'pointSource'))
    stepAzRad  = angleWeighting;
    azimuthRad = bearing2PSR;
    logicalIndexZero = false(size(azimuthRad));
    nAzNum = ones(size(azimuthRad,1),1);
    maxNAZ = 1;
else % This is for the general case. 
    % Compute the azimuthal values for each ring
    stepAzRad = 2*pi./nAzWhole;
    azimuthRad = NaN + zeros(NGreen,maxNAZ);
    for ii = 1:NGreen
        tmpAz = boundriesAz(1) + ((1:nAzNum(ii)) - 0.5) * stepAzRad(ii);
        azimuthRad(ii,1:length(tmpAz)) = tmpAz;
    end
    logicalIndexZero = isnan(azimuthRad);
    azimuthRad(logicalIndexZero) = 0;
end

% The original spotl had a iterative way of propagating sin and cos.
% There was no reason to keep it though since I took it out of the loop
caz = cos(azimuthRad);
saz = sin(azimuthRad);

% Ok, I'm need to call ocmodl for a LOT of points, I don't want to call it
% a lot of times, so I'm going to create a buffer for all the points
% I need and call it once and the go back and loop through to see what
% I need to do with the amp;

% The number of rows -- azimuth values for the #columns. 
NpointsCall = NGreen * N;

cb = zeros(NpointsCall,maxNAZ);
rlong = zeros(NpointsCall,maxNAZ);

% This is a mapping used later for making sure the right green weighting
% is used for each point/green function ring combination
greenMapping = zeros(NpointsCall,1);

% Compute the lat/long for the concentric rings
iPointsCall = 0;
for iGreen = 1:NGreen
    for jPoint = 1:N;
        iPointsCall = iPointsCall + 1;
        greenMapping(iPointsCall) = iGreen;
        tmpcb = cd(iGreen) * ct(jPoint) + sd(iGreen) * st(jPoint) ...
            * caz(iGreen,1:nAzNum(iGreen));
        sel = find(abs(tmpcb) > 1);
        if ~isempty(sel)
            tmpcb(sel) = sign(tmpcb(sel));
        end
        cb(iPointsCall,1:length(tmpcb)) = tmpcb;
        sb = sqrt(1-tmpcb.^2);
        sel = find(sb > 1e-3);
        if ~isempty(sel)
            sg = sd(iGreen) * saz(iGreen,sel) ./ sb(sel);
            cg = (st(jPoint) * cd(iGreen) - sd(iGreen) * ...
                ct(jPoint)*caz(iGreen,sel)) ./ sb(sel);
            rlong(iPointsCall,sel) = long(jPoint) + atan2(sg,cg)*180/pi;
        end
    end
end

rlat = 90 - acos(cb)*180/pi;
rlong = mod(rlong,360);


% Do a two tidal amplitude lookups -- one course and one fine -- 
% which combined account for all the lat/long pair for all 
% concentric rings/sensors pairs,

ampLookup = zeros(size(rlat)) + 0i;

fineCourse = zeros(size(rlat));
fineCourse(find(greenFine(greenMapping)),:) = 1;  %#ok<FNDSB>

selFine   = fineCourse(:)==1;
selCourse = fineCourse(:)==0;

if ~(strcmp(argStruct.specialRunMode,'pointSource'))
    if sum(selFine) > 0
        ampLookup(selFine) = rho * tideModelLookup(tideModel,rlat(selFine),...
            rlong(selFine),'fingrd','f','polygon',argStruct.polygon,...
            'uselndsea',useLndSea);
    end
    if sum(selCourse) > 0  % Use Land/Sea is automatically 
                           %ignored with course lookups.
        ampLookup(selCourse) = rho * tideModelLookup(tideModel,...
            rlat(selCourse),rlong(selCourse),'fingrd','c',...
            'polygon',argStruct.polygon);
    end
else
    ampLookup = argStruct.specialRunParameters.Depth;
end

% Null the empty spaces in ampLookup that correspont to variable 
% length azimuth
indexZero = find(logicalIndexZero(greenMapping,:));
ampLookup(indexZero) = 0;  %#ok<FNDSB>


% This if structure plots a general view of what's going on in the
% computation of nloadf.  It's more a sanity check/debugging tool than
% anything else.  However, I know if I delete it, then I will immediately
% need it again.
if (argStruct.showPlot)
    figure('Name','NLoadF Points');
    plot(mod(rlong+180,360)-180,rlat,'r.')
    hold on
    plot(mod(long+180,360)-180,lat,'w^');
    if ~isempty(argStruct.polygon.points)
        p = argStruct.polygon.points;
        plot(mod(p([end,1:end],1)+180,360)-180,p([end,1:end],2),'b')
    end
    xLongLim = get(gca,'xlim');
    yLatLim  = get(gca,'ylim');
    xLongLim = xLongLim + diff(xLongLim) .* [-.05,.05];
    yLatLim  = yLatLim + diff(yLatLim) .* [-.05,.05];
    xLong = linspace(xLongLim(1),xLongLim(2),500);
    yLat  = linspace(yLatLim(1),yLatLim(2),500);    
    xLongM = repmat(xLong',1,500);
    yLatM  = repmat(yLat,500,1);
    isLSPlot = lndsea(yLatM,xLongM);
    hold off
    imagesc(xLong,yLat,(isLSPlot-3)')
    set(gca,'ydir','normal');
    hold on
 
    set(plot(mod(long+180,360)-180,lat,'w^'),'markersize',16);
    if ~isempty(argStruct.polygon.points)
        p = argStruct.polygon.points;
        set(plot(mod(p([end,1:end],1),360),p([end,1:end],2),'k'),'linewidth',12);
    end
    
    absAmp = abs(ampLookup(:));
    bins = [-1,linspace(0,max(absAmp),33)];
    colors = [ 1, 1, 1 ;flipud(hot(32))];
    for ii = 1:33
        sel = find((absAmp > bins(ii)) + (absAmp <= bins(ii+1)) == 2);
        set(plot(mod(rlong(sel)+180,360)-180,rlat(sel),'.'),'color',colors(ii,:));
    end 
    colormap([0 .8 0 ; 0 0 1 ; colors]);
    caxis([-2,32]);
    cb = colorbar;
    set(cb,'xcolor',[1 0 0],'ycolor',[1 0 0],'fontsize',14)
    set(cb,'ytick',[-1.5,-0.5,0.5,32],'yticklabel',{'Land','Sea','0',...
        sprintf('%.1e',max(absAmp))});
    
    if (exist('fmakep','file'))
        fmakep
    end
    
end


% Azimuthal Weights.
sinAzStep = sin(stepAzRad(greenMapping));
cosAzStep = cos(stepAzRad(greenMapping));
stepfactor = 2*sin(stepAzRad(greenMapping)/2);

% Repeat azmuthial rows for each station
stepAzRad = stepAzRad(greenMapping);
caz = caz(greenMapping,:);
saz = saz(greenMapping,:);

% Do the weighted sums over the azimuthal values for each
% concentric ring/sensor set.
ampLookupSum = sum(ampLookup,2) .* stepAzRad;
ampLookupCos = stepfactor .* sum(ampLookup .* caz,2);
ampLookupSin = stepfactor .* sum(ampLookup .* saz,2);
ampLookupC2mS2 = stepfactor .* sum(ampLookup .* (caz.^2 - saz.^2),2);
ampLookupCAS = sinAzStep .* cosAzStep .* sum(ampLookup.*caz.*saz,2);

% Reshape the (GreensRing/Interleaved with Sensor) data
% into Sensor X GreensRing.  This allows me to use 
% sum/matrix instead of loops for the green function sums
ampLookupSum = reshape(ampLookupSum,[N,NGreen]);
ampLookupCos = reshape(ampLookupCos,[N,NGreen]);
ampLookupSin = reshape(ampLookupSin,[N,NGreen]);
ampLookupC2mS2 = reshape(ampLookupC2mS2,[N,NGreen]);
ampLookupCAS   = reshape(ampLookupCAS,[N,NGreen]);

% Sum over the concentric circles.  This uses matrix multiplication
% for doing some of the sums implicitly
dispVar(:,1) = ampLookupSum * u;
dispVar(:,2) = ampLookupCos * v;
dispVar(:,3) = ampLookupSin * v;

% Grav starts with the r=0 value, hence it's added.
grav(:,1) = grav0 + sum( g .* ampLookupSum,2);  
pothi(:,1) = sum(pot .* ampLookupSum,2);
tilt(:,1) = sum(t .* ampLookupCos,2);
tilt(:,2) = sum(t .* ampLookupSin,2);
bb = 0.5 * (ampLookupSum + ampLookupC2mS2);
cc = 0.5 * (ampLookupSum - ampLookupC2mS2);
strain(:,1) = bb*ett + cc*ell;
strain(:,2) = bb*ell + cc*ett;
strain(:,3) = ampLookupCAS * (ett-ell);

% Include the local phase conversion, if needed  
toLocalPhase =  long * tideModel.DoodsonNum(1) * pi/180;
toLocal = cos(toLocalPhase) + 1i * sin(toLocalPhase); 
phase = 'Local';
if strcmpi(modo,'g')
    toLocal = ones(size(toLocalPhase)) + 0i;
    phase = 'Greenwich';
end

% Turn the phases from positive to negative, add the local phase 
% conversion is working with modo == 'l'  Reset the units and the 
% default coordinates used.  This was originally done in lodout.f
% 


grav   = conj(toLocal .* 1e8 .* grav);
pothi  = conj(1e3 .* toLocal .* pothi);
dispVar   = conj(-1e3 * repmat(toLocal,1,3) .* dispVar(:,[3,2,1]));
dispVar(:,3) = dispVar(:,3) * -1;
tilt   = conj(1e9 * repmat(toLocal,1,2) .* tilt(:,[2,1]));
strain = conj(1e9 * repmat(toLocal,1,3) .* strain(:,[2,1,3])); 

output = struct('Station',          station,...
                'Type',             'LoadTide',...
                'Phase',            phase,...
                'Info',             [],...
                'Darwin',           tideModel.Darwin,...
                'DoodsonNum',       tideModel.DoodsonNum,...
                'gravLoadTide',     grav,...
                'potentialHeight',  pothi,...
                'displacement',     dispVar,...
                'tilt',             tilt,...
                'strain',           strain);
            
yn = {'No','Yes'};            
output.Info = struct('GreenFile', green(1).filename,...
                     'TideModel', tideModel.file,...
                     'PolyFile',  argStruct.polygon.file,...
                     'PInclude',  argStruct.polygon.default,...
                     'Phase',     phase,...
                     'OverrideLndSea', yn{1+argStruct.overrideLndSea},...
                     'OverrideCourse', yn{1+argStruct.overrideCourse},...
                     'PhiResolution', argStruct.phiResolutionFactor,...
                     'DelResolution', argStruct.delResolutionFactor,...
                     'SpecialRunMode', argStruct.specialRunMode,...
                     'PointSourceData',argStruct.specialRunParameters);
                                                 
return

function [grav,tilt,pot] = integratedGreensFunction(del,stp,g,index)

%  Returns the integrated green value from [del-stp/2,del+stp/2]
%  in concentric rings.
%
%  del  is the current radius
%  stp  is the stepsize,
%
%  In fortran spotl this is the function ignewt

% There are two approximations here, if del > 0.05 or < 0.05

if (nargin < 4)
    index = transpose(1:length(g.eps));
end
    
c1   = sin(0.25 * stp);
sthl = 0.5 * stp;

if (del >= 0.05)
    grav = -g.G2(index) .* cos(del/2) .* c1 .* (1 + g.eps(index) / ...
        (cos(sthl) - cos(del)));
    tilt = g.em(index) * (-2.0 * sin(del/2) * c1 + log( tan((del + sthl)/4) ...
        ./ (tan((del - sthl) / 4))));
else % del < 0.05
    d1 = del + stp/2;
    d2 = del - stp/2;
    
    grav = -g.Gn * (g.eps1(index) * d1 * d1 - 2 * g.eps(index)) ./ ...
        (g.eps3(index) .* sqrt(g.eps1(index) * d1 * d1 + g.eps2(index))) + ...
        g.Gn * (g.eps1(index) * d2 * d2 - 2 * g.eps(index)) ./ ...
        (g.eps3(index) .* sqrt(g.eps1(index) * d2 * d2 + g.eps2(index)));
    
    tilt = g.em(index) .* (d2 ./ sqrt(g.eps2(index) + d2 * d2) - d1 ./ ...
        sqrt(g.eps2(index) + d1 * d1) + log((d1 + sqrt(g.eps2(index)+d1*d1)) ...
        ./ (d2 + sqrt(g.eps2(index) + d2 * d2))));
end

pot = g.plc(index) * cos(del/2) * c1;

return



function g = constructGFParams(height,ct)

% This sets up the variables for 
% doing the greens function integration lookup.
%
% This was originally in the subroutine ignewt


N = length(ct);

% Partial Height Corrections: Done it ignewt.f
a  = 6.371e6; %  Radius of the Earth
Gn = 6.67e-11; % Gravitational Constant

EpsN = zeros(N,4);
EpsN(:,1) = height ./ a;
EpsN(:,2) = 1 + EpsN(:,1);
EpsN(:,3) = EpsN(:,1).^2;
EpsN(:,4) = 2 * EpsN(:,2).^2;
G2 = 2 * Gn ./(1 + 1.5 * EpsN(:,1));
localg = 9.7803327 * ( 1+ .005279 * ct.^2) - 3.08e-6 * height;
em = Gn ./ localg;
plc = 4 * a * em;

g = struct('N',       N,...
    'eps',     EpsN(:,1),...
    'eps1',    EpsN(:,2),...
    'eps2',    EpsN(:,3),...
    'eps3',    EpsN(:,4),...
    'G2',      G2,...
    'localg',  localg,...
    'em',      em,...
    'a',       a,...
    'plc',     plc,...
    'Gn',      Gn);

return

