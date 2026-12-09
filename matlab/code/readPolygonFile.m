function p = readPolygonFile( file )
%  Function p = readPolygonFile( file )
%
%  Reads a polygon files and returns the information in a structure.
%
%  The polygon file is expected as follows:
%
%  Line 1: A text descripter of the polygon file.
%  Line 2: The number of polygons in the file
%  Line 3: The name of the polygon
%  Line 4: The number of points to define the polygon
%  Line 5: Either + or - to set the default include/exclude
%  Line 5+(1:N): The N long/lat pairs to define the verticies of the
%           polygon, one vertex per a line.
%
%  Though the second line tells the number of polygons in a file, only the
%  first one is read.  If there are more than one polygon in a file, a
%  warning is thrown.
%
%  The output structure is as follows:
%  
%   Fieldname     Descriptor
%   
%   file          The name of the polygon file read
%   name          The description of the polygon found on line 3 of the
%                   polygon file.
%   default       The include/exclude symbol. Either '+' or '-'.  If a blank
%                   polygon is returned, this value will be '!'.
%   points        An Nx2 array of long/lat pairs for the vertices.
%
%   Inputs:    Action
%   
%   none:       If an empty value or no value at all is given, an empty
%               polygon structure is returned.
%   filename:   That file is assumed to be a polygon file and is read.
%   structure:  That structure is check to see if it is a polygon file.  If
%               it passes, that structure is returned, else an error is
%               thrown.
%
%  Written Jan. 2012 by Charlie Sievers @ UNAVCO
;

% Default empty polygon.
if nargin==0 || isempty(file)
    p = struct('file','None',...
               'name',[],...
               'default','!',...
               'points',zeros(0,2));
    return
end

% Do a polygon check
if isstruct(file)
    p = file;
    fn = fieldnames(p);
    if ~((length(fn) == 4) && sum(ismember(fn, ...
            {'file','name','default','points'}))==4)
        disp(p)
        error('The structure p is not a valid polygon structure.');
    end
    return
end

if ~ischar(file)
    error('The polygon file must be a string.');
end

fptr = fopen(file,'r');
if (fptr == -1)
    fptr = fopen(['poly.',file]);
    if (fptr == -1)
        error('The polygon file %s was not found.',file);
    end
end

% Start reading the file.
p.file =  file;
fgetl(fptr);  % Remove the desciptor line
Npoly = str2num(fgetl(fptr));
if length(Npoly) && Npoly ~= 1
    warning('SPOTL:MultiplePolygon',['There were multiple polygons',...
        ' found in the file ',file,'. Only the first was used.']);
end

p.name = fgetl(fptr);
N = str2num(fgetl(fptr));
p.default = fgetl(fptr);
points = zeros(N,2);
for ii = 1:N
    pLine = fgetl(fptr);
    value = str2num(pLine);
    if length(value) ~= 2;
        error('Invalid long/lat pair line in polygon file %s: %s.',...
            file,pLine);
    end
    points(ii,:) = value;
end
p.points = points;
fclose(fptr);

return

