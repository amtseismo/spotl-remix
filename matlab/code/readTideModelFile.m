function tidmod = readTideModelFile(tideFile)
%   Function tidmod = readTideModelFile(tideFile)
%
%   Reads in one or multiple tide files.  The extension on tideFile can
%   either by txt, mat, or none.  The exension will be ignored in any case.
%
%   This program first looks for the existance of a .mat file and will
%   attempt to load that file before reading in a .txt file.  If there is
%   not .mat file, it will read in the .txt file and save it as a .mat file
%   before returning the tide model.
%
%   If you give the full filename (e.g. o2.csr4tr.txt) Then it will load
%   only that one file.  If you remove the Darwin label (e.g. csr4tr) then
%   all models with that basename will be loaded.
%
%   If tideFile is a cell array, each member of that cell array will be
%   recursively feed into tideFile.
%
%   If you input a tide structure, this function will check to see if it's
%   a valid tide structure, if it passes, it will return that structure.
%   If it fails, an error is thrown.
%
%   Written 1/12 by C. Sievers @ UNAVCO
;

if (nargin < 1)
    error('Function readTideModelFile expects 1 input, %d given.',nargin);
end


% If tideFile is a structure, check to see if it's a valid tide model and
% throw an error if it isn't.  If it is, pass it back.
if isstruct(tideFile)
    tidmod = tideFile;
    fields = {'Name','file','Darwin','DoodsonNum'...
              'NSEWBoundry','dims', 'tideval'};
    if (sum(1-isfield(tideFile,fields)) || length(fields) ~= ...
            length(fieldnames(tideFile)))
        disp(tidmod);
        error('Invalid Tide Model.')
    end
    return;
end


% Recursively deal with cell arrays.
if iscell(tideFile)
    out = cell(size(tideFile));
    for ii = 1:length(tideFile)
        out{ii} = readTideModelFile(tideFile{ii});
    end
    tidmod = cat(2,out{:});
    return
end

if ~ischar(tideFile)
    tideFile
    error('The input in readTideModel was not a string.');
end

% Get the base name.  fileparts doesn't work
% because there too many periods used in the filename
base = tideFile;
if (length(tideFile) > 4)
    if (strcmp(tideFile((end-3):end),'.txt'))
        base = tideFile(1:(end-4));
    elseif (strcmp(tideFile((end-3):end),'.mat'))
        base = tideFile(1:(end-4));
    end
end

existTxt = exist([base,'.txt'],'file');
existMat = exist([base,'.mat'],'file');

% Search to see if a mat file exists.  If so, load the mat file instead of
% reading the text file.  If not, read the text file and then save it as a
% mat file.
if (~(existTxt || existMat))
    startDirectory = pwd;
    toTideFolder;
    list = dir(['*.',base,'.*']);
    cd(startDirectory);
    if (length(list) == 0)
        error('The tide model file: %s could not be found.',tideFile);
    end
    list = {list.name};
    for ii = 1:length(list)
        list{ii} = list{ii}(1:(end-4));
    end
    list = unique(list);
    %fprintf('There were %d files found with the basename of %s.\n',...
    %    length(list),tideFile);
    %for ii = 1:length(list)
    %    fprintf('File %d: %s\n',ii,list{ii});
    %end
    for ii = 1:length(list)
        tidmod(ii) = readTideModelFile(list{ii});
    end
    return
end

if (existMat)
    try
        load([base,'.mat'])
        return
    catch
        disp(lasterr)
        error('The mat file %s failed to load.',[base,'.mat']);
    end
end
   

txtFile = [base,'.txt'];
fptr = fopen(txtFile,'r');
if (fptr == -1)
    error('Failed to find file: %s.',txtFile);
end

tidmod.Name = '';
tidmod.file = base;
tidmod.Darwin = strtrim(getNextLine(fptr));
if length(tidmod.Darwin) ~= 2
    fprintf('Nonstandard Darwin Symbol ::%s:: in file %s.\n',...
        tidmod.Darwin,txtFile)
end
tidmod.DoodsonNum = str2num(getNextLine(fptr));
if length(tidmod.DoodsonNum) ~= 6
    error(['The doodson number isn''t the expected 6 ',...
        'integers in file %s'], txtFile);
end
num = str2num(getNextLine(fptr));
North = num(1) + num(2)/1000;
num = str2num(getNextLine(fptr));
South = num(1) + num(2)/1000;
num = str2num(getNextLine(fptr));
East = num(1) + num(2)/1000;
num = str2num(getNextLine(fptr));
West = num(1) + num(2)/1000;
if isempty(North) || isempty(South) || isempty(East) || isempty(West)
    error('Bad/No boundry values in tide file: %s',txtFile); 
end
tidmod.NSEWBoundry = [North,South,East,West];
dims = str2num(getNextLine(fptr));
if length(dims) ~= 2
    error('Bad dimensions in tid file %s',txtFile);
end
tidmod.dims = dims;
tidmod.Name = strtrim(getNextLine(fptr));

% Read the tidal data.  This allows for variable amount of data
% per a line.  Lines with text (which there shouldn't be) are ignored with
% the str2num command (it returns an empty array.)  The error catching
% ocurrs with checking the length of data -- For there should be 2N
% entries.  The first set of N correspond to the real values, the second
% set are the imaginary values.



iData = 0;
N = dims(1)*dims(2);
data = zeros(1,2 * N);
while ~(feof(fptr))
    line = str2num(fgetl(fptr));
    nLine = length(line);
    data(iData+(1:nLine)) = line;
    iData = iData + nLine;
end
fclose(fptr);

if (N*2 ~= iData)
    error(['The tide file %s didn''t have the expected number',...
        'of data points.  Expected %d, found %d.'],txtFile, N*2,iData);
end

% I leave the tidal values
tidmod.tideval = .001 * (data(1:N) + 1i * data(N+1:end));

% Save the tidmod to a mat file for faster call next time.
cDir = pwd;
toTideFolder;
save([base,'.mat'],'tidmod');
cd(cDir);


return


function toTideFolder
    % Goes to the folder with the tide files relative to the source
    % code directory
    [d,~,~] = fileparts(which('readTideModelFile'));
    [d,~,~] = fileparts(d);
    cd(d); cd('tidmod');
return
    

function line = getNextLine(fptr)
    % Gets the next line from a file that isn't blank
    line = '';
    while isempty(line) && ~feof(fptr);
        line = deblank(fgetl(fptr));
    end
return
    