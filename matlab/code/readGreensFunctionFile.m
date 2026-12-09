function green = readGreensFunctionFile(file)
%
%  Function green = readGreensFunctionFile(file)
%
%   This function reads a green's function text file and imports
%   that data into MATLAB.  Some simple consistency checks are placed
%   on the read greens function and an error is thrown if they are not
%   meet.
%
%   If a structure is the input, that structure is returned if it is a
%   valid greens function structure, otherwise an error is thrown.
%
%   The file must be formatted as following
%   
%   Line 1. A string description of the green's function 
%
%   Line 2. 8 inputs whitespace delimited, the first 4 integers, the next 3
%   are doubles, the last one a single caracter, either F or C.  The
%   variables are:  NGreen  Num  Ntot  Ngr  Rin  Rout Spc Fingrd
%  
%   NGreen:  The number of columns in the data line. -- This should be 7
%   Num:     The current greens function section''
%   Ntot:    The total number of greens fuction section in the file
%   Ngr:     How many lines of data this section contains
%   Rin:     The inner radius for this section, in degrees
%   Rout:    The outer radius for this section, in degrees
%   Spc:     The radius stepsize,  (Ngr-1)*Spc == Rout-Rin
%   Fingrd:  Do course 'C' or file scale 'F' interpelation for this section
%
%   Line 3+:   The integrated greens function. There should be Ngreen 
%              whitespace delimited entries for each line and Ngr lines.  
%              Look at the documentation for the origional FORTRAN spotl 
%              code for more information.
%
%   Line2 is the repeated Ntot times.
%
%   Input:  
%       file    The greens function filename.
%
%   Output:
%       green:  A Nx1 structure with each element being one section.  The
%       fields are the same as Line 2 variables, plus a filename,
%       descriptor, and data line.
%
%   Written 12/11 by Charlie Sievers @ UNAVCO

if isstruct(file) % Check to see if it's valid.
    green = file;
    fields = {'filename','description','ngreen','num',...
    'ntot','ngr','rin','rout','spc','fingrd','data'};
    if (sum(1-isfield(green,fields)) || length(fields) ~= length(...
            fieldnames(green)))
        dips(green)
        error('Invalid green function structure.  Wrong fields.')
    end
    return;
end


fptr = fopen(file,'r');
if (fptr == -1)
    error(['Unable to open Green''s function file: ',file,'.']);
end

green.filename    = file;
green.description = strtrim(getNextLine(fptr));

ii=0;
while (1)  % I break out when I'm done.
    line = getNextLine(fptr);
    if isempty(line)  % This is effectively feof is true
        break;
    end
    params = tokenize(line);
    if length(params) ~= 8
        break;
    end
   
    if length(params) ~= 8
        error(['Bad Green''s Function file: ',file,'.']);
    end
    ii = ii+1;
    green(ii).ngreen = str2num(params{1});
    green(ii).num    = str2num(params{2}); %#ok<*AGROW>
    green(ii).ntot   = str2num(params{3});
    green(ii).ngr    = str2num(params{4});
    green(ii).rin    = str2num(params{5});
    green(ii).rout   = str2num(params{6});
    green(ii).spc    = str2num(params{7});
    green(ii).fingrd = upper(params{8});
    
    data = zeros(green(ii).ngr,green(ii).ngreen);
    try
        for jj = 1:green(ii).ngr
            line = getNextLine(fptr);
            data(jj,:) = str2num(line);
        end
    catch
        error(['The green''s function file %s was improperly formated.',...
            'The %d data line of the %d section was expected to be a ',...
            'data line, but instead it read %s.\n'],file,jj,ii,line);
    end
    green(ii).data = data;
    
end

[green(2:end).filename]    = deal(green(1).filename);
[green(2:end).description] = deal(green(1).description);

if ~isempty(getNextLine(fptr))
    error('The green function file %s was not fully read.');
end

fclose(fptr);

% Consistency check for the greens function

fn = fieldnames(green);  % Nothing got lost in str2num
for ii = 1:length(green)
    for jj = 1:length(fn)
        if isempty(getfield(green(ii),fn{jj}))
            disp(green(ii));
            error('The field %s in the %d section of %s is empty.\n',...
                fn{jj}, ii, file);
        end
    end
end

for ii = 1:length(green)
    [M,N] = size(green(ii).data);  % All the data's there
    if (M~=green(ii).ngr) || (N~=green(ii).ngreen)
        disp(green(ii))
        error(['Consistency check failure on the %d green''s',...
            ' function in %s.  Sizes not compatable.\n'],ii,file);
    end
    % The radius's added up correctly
    if (abs(green(ii).rin + green(ii).spc * (green(ii).ngr-1) - green(ii).rout) > 1e-6)
        disp(green(ii))  
        error(['Consistency check failure on the %d green''s',...
            ' function in %s.  rout - rin != spc*(ngr-1).\n'],ii,file);
    end
end

% All the sections are there
ntot = unique([green.ntot]) ;
if length(ntot) ~= 1 || ntot ~= length(green) || sum((1:ntot) == ...
        sort(cat(2,green.num))) ~= ntot
    error(['The green''s function file %s doesn''t have the ',...
        'expected number of section.\n'],file);
end

return

function line = getNextLine(fptr)
    % Gets the next line from a file that isn't blank
    line = '';
    while isempty(line) && ~feof(fptr);
        line = deblank(fgetl(fptr));
    end
return


function [tokens,str] = tokenize(str)
% Convert a line into cell tokens.
[tmp,str] = strtok(str);
if isempty(str)
    tokens = {tmp};
else
    subtokens = tokenize(str);
    tokens = {tmp,subtokens{:}};
end
return



