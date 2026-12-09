function amp = tideModelLookup(tideModel,lat,long,varargin)
%
%   Function amp = tideModelLookup(tideModel, lat, long, varargin)
%
%   This function looks up the tidal strength from a particular latidude
%   and longitude using a given tidal model.  If the lat/long points are
%   not contained in the model, then the output amplitude for those points
%   are zero.  Furthermore, if a polygon file is given, the lat/long pair
%   is checked again that polygon and an output amplitude of zero is given
%   if it is outside the region.
%
%   Inputs:
%
%   tideModel:      Either a tideModel structure or the filename for one.
%                   See readTideModelFile for more information.  If
%                   multiple tidal models are give, the output will be a
%                   matrix with the rows corresponding to the positions and
%                   the columns corresponding to the model index.  In this
%                   case, the original lat,lat will be turned into a Nx1
%                   vector.
%
%   lat:    NxM     A scalar, array, or matrix of latitudes.
%   long:   NxM     A scalar, array, or matrix of longitudes.  Must be
%                   the same size as lat.
%
%   varargin:       A pairwise key/value entry.  Must come in pairs.
%                   Possible values are:
%   
%           Key:        Value:
%
%           polygon     The polygon structure or polygon file.  The
%                       default is no polygon.  See readPolygonFile
%                       for more information.
%           
%           fingrd      'c' or 'f'.  'c' Does a course array lookup to
%                       do the amplitude lookup.  'f' Does a bilinear
%                       interpolation with the 4 closest points.  The
%                       default is 'f'.
%           
%           useLndSea    Override the lndsea database lookup.  The finescale
%                       interpolation defaults to checking the lndsea
%                       database and overriding the tide file.  A value of  
%                       '1' explicitly uses the lndsea database (as long as
%                       fingrd is 'f') while a value of '0' ignores it;
%   Output:         If one tide model is given, the output will be a complex 
%                   NxM matrix the same size as lat filled with the tidal
%                   amplitudes.  If multiply tidal models are used, the 1st
%                   index is (NxM) long representing
%
%
%   Calls:
%       readTideModelFile, readPolygonFile, lndsea, isPointInclosed
%
%   Written January 2012 by Charlie Sievers @UNAVCO

if nargin < 3
    error(['Error using oceanModelLookup.  There must be at least 3',...
        ' inputs, only %d were given'],nargin);
end

if (~isstruct(tideModel)) || (sum(isfield(tideModel,...
        {'NSEWBoundry','dims','tideval'}))~=3)
    disp(tideModel)
    error('Invalid Model.');
end

[Mlat,Nlat] = size(lat);
[Mlong,Nlong] = size(long);
if (Mlat ~= Mlong) || (Nlat ~= Nlong)
    error('The latidude and longitude are not of equal size.');
end

% Read the tide model file, if needed.
if ischar(tideModel)
    tideModel = readTideModelFile(tideModel);
end

% Use recursion for multiple tidal models
if (length(tideModel) > 1)
    NModel = length(tideModel);
    lat  = lat(:);
    long = long(:);
    amp = zeros(length(lat),NModel) + 0i;
    for ii = 1:NModel
        amp(:,ii) = tideModelLookup(tideModel(ii),lat,long,varargin{:});
    end
    return
end

if (Nlat > 1)  % lat and long need to be Nx1 vectors for the code
               % to work correctly, but I want to be able to handle
               % matrices as well.  Hense recursion. 
    amp = tideModelLookup(tideModel,lat(:),long(:),varargin{:});
    amp = reshape(amp,[Mlat,Nlat]); % Shape amp to be the same size as lat
    return
end

% Process the key/value pairs
fingrd = 'f';
polygon = [];
useLndSea = 1;
for ii = 4:2:nargin
    if strcmpi(varargin{ii-3},'fingrd');
        fingrd = lower(varargin{ii-2});
    elseif strcmpi(varargin{ii-3},'polygon')
        polygon = varargin{ii-2};
        if ~isempty(polygon) && ischar(polygon)
            polygon = readPolygonFile(polygon);
        end
        if (~isstruct(polygon)) || (size(polygon.points,1) < 2)
            polygon = [];
        end
    elseif strcmpi(varargin{ii-3},'uselndsea')
        useLndSea = varargin{ii-2};
        % Allows yes/no instead of just 0/1.
        if ischar(useLndSea) && sum(strcmpi({'no','yes'},useLndSea))
            if strcmpi(useLndSea,'no')
                useLndSea = 0;
            else
                useLndSea = 1;
            end
        end
        if ~(isnumeric(useLndSea) && length(useLndSea) == 1 && ...
                sum(useLndSea==[0,1])==1)
            error('Bad useLndSea key in tideModelLookup ::%s',varargin{ii-2});
        end
    else
        error(['Unknown key: ',varargin{ii-3}]);
    end
end
        


% Read the polygon file, if needed.
if ischar(polygon) && ~isempty(polygon)
    polygon = readPolygonFile(polygon);
end


if ~sum(strcmpi({'f','c'},fingrd))
    error('Invalid fingerd value ::%s:: in oceanModelLookup.',fingrd);
end

NPoints = Mlat;
NILat    = tideModel.dims(1);
NILong   = tideModel.dims(2);

% Moves the longitude to be the most likely in the tide model boundry lines
long = mod(long - tideModel.NSEWBoundry(4),360) + tideModel.NSEWBoundry(4);

%   Set the default for amp to be zero.
amp = zeros(length(lat),1) + 0i;

% Process the polygon information
polygonKeep = ones(NPoints,1);
if ~isempty(polygon)  && ~isempty(polygon.points);
    % This isn't the best way of doing it, but isPointInclosed is very fast
    % for points that are way outside of the boundry so only the one call
    % here that actually will return positive results will take time.
    includeE = isPointInclosed([long,lat],polygon.points);
    includeM = isPointInclosed([long-360,lat],polygon.points);
    includeP = isPointInclosed([long+360,lat],polygon.points);
    polygonKeep = includeE + includeM + includeP > 0.5;
    if strcmp(polygon.default,'-')
        polygonKeep = 1-polygonKeep;
    end
end
% Bail if everything should be Null
if sum(1-polygonKeep) == NPoints
    % This happens too frequently to display it every time.
    %disp('Bailing from oceanModel: Everything Null');
    return
end

% Remove the indeces that are exluded by the polygon.
% The default amplitude is zero, so implecity all excluded
% points are zero.
indexIntoAmp = find(polygonKeep);
lat  = lat(indexIntoAmp);
long = long(indexIntoAmp);

[indLat,indLong,fLat,fLong] = getIndeces(tideModel,lat,long);

Nstart = length(indLat);

% This gets ride of the points that are outside the tide model 
selKeep = find(((indLat>0.5) + (indLong >0.5) + (indLat <= NILat) ...
        + (indLong <= NILong)) == 4);
indexIntoAmp = indexIntoAmp(selKeep);
indLat  = indLat(selKeep);
indLong = indLong(selKeep);
fLat    = fLat(selKeep);
fLong   = fLong(selKeep);

lat = lat(selKeep);
long = long(selKeep);


if strcmpi(fingrd,'C')  % Get the course value only
     amp(indexIntoAmp) = tideModel.tideval(indLat * NILong + indLong);
    return
end

% Get rid of the land only elements, but only if useLndSea == 1

if (useLndSea)
    isLand   = lndsea(lat,long);
    subIndex = find(isLand==2);
    if isempty(subIndex)
        return;
    end
    indLat   = indLat(subIndex);
    indLong  = indLong(subIndex);
    fLat     = fLat(subIndex);
    fLong    = fLong(subIndex);
    indexIntoAmp = indexIntoAmp(subIndex);
end

% Start doing the interpelation.  Find the 4 closest points and go
% from there.
dLatN  = sign(fLat) * -1 * NILong;
dLongN = sign(fLong);

fLat  = abs(fLat);
fLong = abs(fLong);

ind = indLat*tideModel.dims(2)+indLong;
subArrayInds = [ind, ind+dLatN, ind+dLatN+dLongN,ind+dLongN];

% If I picked a closest point that is out of bounds, don't 
% use it.
selRemove = find((subArrayInds < 1) + (subArrayInds > ...
    tideModel.dims(1)*tideModel.dims(2)));

subArrayInds(selRemove) = 1;
subArrayValue = tideModel.tideval(subArrayInds);
subArrayValue(selRemove) = 0 + 0i;

% I need to move things around to make sure zeros get
% handled appropriately.  What I'm doing here is looking at 4 points
%   4   3
%   1   2
%   Where the number is the column index in subArrayValue/subArrayIndex.
%   What I want to do is a bilinear interpolation of the four values, but
%   zero values need to be handled with care.  To do this, I create a
%   special key, linestatus, that says which of the four indecies are zero.
%   For example, a line status of 15 has all the values non-zero so nothing
%   needs to be done with it.  A line status of 6 has zero values in column
%   1 and 4 but non-zero values in 2 and three, so 2 is copied to 1 and 3
%   to 4.  I don't want to loop through points here because MATLAB does
%   that exceedingly slow, so I loop over the possible line status because
%   there are only 14 of them possible that have zeros that need to be
%   changed.

lineStatus = (abs(subArrayValue) > 1e-10) * [1;2;4;8];

for ii = 1:14  % Case 0 and 15 need nothing done to them
    sel = find(lineStatus==ii);
    if isempty(sel)
        continue;
    end
    switch ii
        case 1  % (1) is the only non-zero
            subArrayValue(sel,2:4)     = repmat(subArrayValue(sel,1),1,3);
        case 2  % (2) is the only non-zero
            subArrayValue(sel,[1,3,4]) = repmat(subArrayValue(sel,2),1,3);
        case 3  % (3) and (4) are zero, (1) and (2) are non-zero
            subArrayValue(sel,[4,3])   = subArrayValue(sel,[1,2]); % ERRROR
        case 4  %  (3) is the only non-zero
            subArrayValue(sel,[1,2,4]) = repmat(subArrayValue(sel,3),1,3);
        case 5  %  (1) and (3) are non-zero : This is a diagonal case
            subArrayValue(sel,2) = sum(subArrayValue(sel,[1,3]),2) * 0.5;
            subArrayValue(sel,4) = subArrayValue(sel,2);
        case 6  %  (2) and (3) are non-zero, (1) and (4) are zero
            subArrayValue(sel,[4,1]) = subArrayValue(sel,[3,2]);
        case 7  %  (1), (2), and (3) are non-zero, (4) is zero
            subArrayValue(sel,4) = subArrayValue(sel,1) + ...
                subArrayValue(sel,3) - subArrayValue(sel,2);
        case 8  %  (4) is the only non-zero
            subArrayValue(sel,[1,2,3]) = repmat(subArrayValue(sel,4),1,3);
        case 9  %  (1) and (4) are non-zero, (2) and (3) are zero
            subArrayValue(sel,[2,3]) = subArrayValue(sel,[1,4]);
        case 10 %  (2) and (4) are non-zero: The other diagonal case
            subArrayValue(sel,1) = sum(subArrayValue(sel,[2,4]),2) / 2;
            subArrayValue(sel,3) = subArrayValue(sel,1);
        case 11 %  (1), (2), and (4) are non-zero. (3) is zero
            subArrayValue(sel,3) = subArrayValue(sel,4) + ...
                subArrayValue(sel,2) - subArrayValue(sel,1);
        case 12 %  (3) and (4) are non-zero
            subArrayValue(sel,[1,2]) = subArrayValue(sel,[4,3]);
        case 13 %  (1),(3),and (4) are non-zero, (2) is zero
            subArrayValue(sel,2) = subArrayValue(sel,1) + ...
                subArrayValue(sel,3) - subArrayValue(sel,4);
        case 14 %  (2),(3),and (4) are non-zero, (1) is zero
            subArrayValue(sel,1) = subArrayValue(sel,2) + ...
                subArrayValue(sel,4) - subArrayValue(sel,3);
    end % End Switch
end % End For Loop

% Do the fine-scale bilinear interpolation
amp(indexIntoAmp) = sum(subArrayValue .* [(1-fLat).*(1-fLong),...
    fLat.*(1-fLong), fLat.*fLong, (1-fLat).* fLong],2);

return  




function [indLat,indLong,fLat,fLong] = getIndeces(tideModel,lat,long)
%
% Returns the index into the tideModel for a given latidude and longitude.
%
% indLat is 0 based while indLong is 1 based.  This give the index into 
% the tideModel to be indLat*NLong + indLong
%
% fLat and fLong are the fractional distance to the next index.  Negative 
% values imply the previous index is close.  They have a range of [-.5,.5)
%

N = length(lat);

indLat = -1 * ones(N,1);
indLong = -1 * ones(N,1);
fLat = -1 * ones(N,1);
fLong = -1 * ones(N,1);

NSEW = tideModel.NSEWBoundry;

% Find the indeces that are within the tideModel
indexIn = find((NSEW(1) >= lat) + (NSEW(2) <= lat) + ...
    (NSEW(3) >= long) +(NSEW(4) <= long) == 4);

X = tideModel.dims(2) * mod(long(indexIn) - NSEW(4),360) / (NSEW(3)-NSEW(4));
Y = tideModel.dims(1) * (NSEW(1)-lat(indexIn)) ./ (NSEW(1)-NSEW(2));

indLong(indexIn) = floor(X) + 1;
indLat(indexIn) = floor(Y);

fLong(indexIn) = X - indLong(indexIn) + 0.5;
fLat(indexIn) = indLat(indexIn) - Y + 0.5;

return




