function station = loadBSMStations(list)
% Loads some or all of the BSM Station Locations from the file 'BSMllh.txt'
%
% If no input is given, loadBSMStations will return all the BSM Stations as
% an array of structures.  Spotl expects a strucutre of arrays for the
% station variable.  Use m
%
% If an input is given, either a string or an cell array of strings, a
% case-sensitive string match is done for the station name and returns only
% those stations listed.  That returned strucuture is an structure of
% arrays.
%
% Written by Charlie Sievers 6/2012 @ UNAVCO


fptr = fopen('BSMllh.txt','r');
out = textscan(fptr,'%s%f%f%f');
fclose(fptr);
station = struct('Name',out{1},'Lat',[],'Long',[],'Height',[]);

N = length(station);
for ii = 1:N
    station(ii).Lat = out{2}(ii);
    station(ii).Long = out{3}(ii);
    station(ii).Height = out{4}(ii);
end

% Return only the correct ones.
if (nargin == 1)
    sel = find(ismember({station.Name},list));
    if isempty(sel)
        disp('No Matching stations.');
        disp(list)
        station = [];
    else
        station = makeStation(station(sel));  
    end
end
    
return