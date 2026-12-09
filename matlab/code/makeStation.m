function station = makeStation(varargin)
% Function makeStation: creates, checks, or indexes a station structure.
%
% A station variable is strucuture of arrays with the fields:
% Name, Lat, Long, and Height.  Name can either be a string or cell array
% of strings the same size as Lat.  Lat, Long, and Height are Nx1 double
% arrays that must be the same size. 
%
% Call: station = makeStation(Name,Lat,Long,Height)
% Creates a new station variable with the input values
%
% Call: station = makeStation(station)
% Checks the input structure station to make sure it's a valid station
% structure.  If not, it throws an error.  If station is an array of
% structures, it returns a structure of arrays.
%
% Call: station = makeStation(station,index)
% Returns the indexed station structure.
%
% Call: station = makeStation(station,string)
% Does a string match (can also be a cell array of strings) and returns
% only those stations.  The string match only goes for the first N
% characters where N is length of the string.  For example
% makeStation(station,'B9') will return all the stations B900-B999.
%
% Written 6/2012 by Charlie Sievers @ UNAVCO   sievers@unavco.org

nargPass = 0;
% This tests the first argument to make sure it's a valid station variable
% If it's an array of structures, convert it to a structure of arrays
if nargin == 1 && isstruct(varargin{1})
    station = varargin{1};
    fieldsExp   = {'Name','Lat','Long','Height'};
    fieldsFound = sort(fieldnames(station));
        
    if (length(fieldsExp) == length(fieldsFound)) && ...
       (sum(ismember(fieldsExp,fieldsFound))==length(fieldsExp))
        if (length(station) == 1)
            ;  % The input was a valid station, just return it.
        else  % It's valid, but I want to concatinate it.
            Name = {station.Name};
            Lat  = cat(1,station.Lat);
            Long = cat(1,station.Long);
            Height = cat(1,station.Height);
            station = makeStation(Name,Lat,Long,Height);
        end
        return
    else
        disp(station)
        error(['The only input into makeStation was a structure,',...
            ' but it wasn''t a station structure'])
    end
end

% This is a subindexing special function
if (nargin == 2) && isstruct(varargin{1}) && isnumeric(varargin{2}) ...
        && length(varargin{1})==1
    station = makeStation(varargin{1});
    index   = varargin{2};
    if iscell(station.Name) && (length(station.Name) ...
            == length(station.Lat))
        station.Name = station.Name(index);
    end
    station.Lat    = station.Lat(index);
    station.Long   = station.Long(index);
    station.Height = station.Height(index);
    return
end    

% This is a concatination special function
if ((nargin == 2) && isstruct(varargin{1}) && length(varargin{1}) > 1)
    stn = varargin{1};
    makeStation(stn);  % Error Check
    arg = varargin{2};
    if isnumeric(arg)
        if (max(arg) <= length(stn))
            ind = arg;
        else
            error(['Attempting to index station for concatination, but',...
                ' the index is out of bounds']);
        end
    elseif ischar(arg)
        if strcmpi(arg,'All')
            ind = 1:length(stn);
        else
            N = length(arg);
            ind = find(strncmpi({stn.Name},arg,N));
        end
    elseif iscell(arg)
        ind = [];
        for ii = 1:length(arg)
            N = length(arg{ii});
            sel = find(strncmpi({stn.Name},arg{ii},N));
            ind((end+1):(end+length(sel))) = sel;
        end
        ind = unique(ind);
    else
        error('Incorrect Call.');
    end
    station.Name = {stn(ind).Name};
    station.Lat = cat(1,stn(ind).Lat);
    station.Long = cat(1,stn(ind).Long);
    station.Height = cat(1,stn(ind).Height);
    return;
end

            
if ~nargPass
    narginchk(4,4);
end



Name = varargin{1};
Lat = varargin{2};
Long = varargin{3};
Height = varargin{4};

[Mlat,Nlat]       = size(Lat);
[Mlong,Nlong]     = size(Long);
[Mheight,Nheight] = size(Height);

% Size Check
if ~((Mlat == Mlong) && (Mlat == Mheight) && (Nlat == Nlong) ...
        && (Nlat == Nheight))
    whos('Lat','Long','Height')
    error(['Attempting to construct a sensor structure, but the sizes',...
        'aren''t consistent.'])
end

station = struct('Name',[],...
                 'Lat',Lat,...
                 'Long',Long,...
                 'Height',Height);
station.Name = Name;  
if iscell(Name) && length(Name) == 1
    station.Name = Name{1};
end

return