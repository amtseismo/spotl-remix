function output = combineTideStruct(varargin)
% Function combineTideStruct
%
% This is a simple function to combine multiple load tide structures 
% (the output of nloadf) based on the Darwin Symbol and type. 
%
% Call: output = combineTideStruct(loadStruct1,loadStruct2,...)
%
% Concatinates all tide structures into a single tide structure array.
% After concatination, it looks by type/Darwin pairs to combine (sum) tide
% structures.
%
% Call: output = combineTideStruct(flag,loadStruct1,...)
%
% Sets the combine flag.  If flag is 's' (default), then all types are kept 
% seperate.  If the flag is 'c' (combine) then it will look for load and
% earth tides, and sum them together changing the type to combined.  The
% seperate earth and load are still kept in there original forms, but all
% previous combined tides are thrown out.
%
% Output: A single (Nx1) load structure, one element for each unique Darwin
% Symbol/type pair.
%
% Written 1/2012 by Charlie Sievers @ UNAVCO


if nargin < 1
    error('CombineLoadTideStructures expects an input.');
end

% flag says wheither to combine load and earth tides.
if isstruct(varargin{1})
    flag = 's'; % This is the default flag
else
    flag     = lower(varargin{1});
    varargin = varargin(2:end);
end
   
if ~ischar(flag) || length(flag) ~= 1 || sum(flag=='sc') == 0
    disp(flag)
    error('The flag must be either s (seperate) or c (combine).');
end

if length(varargin) < 1
    error('No tidal structure passed to combineTideStruct');
end

% Check to make sure there aren't any body tides
goodTypes={'EarthTide','LoadTide','CombinedTide'};
for ii = 1:length(varargin)
    if sum(~ismember({varargin{ii}.Type},goodTypes))
        error(['CombineTideStruct is only valid for ',...
            'Earth, Load, and Combined Tides'])
    end
end



% Error checking the inputs.
for ii = 1:length(varargin)
    if ~isstruct(varargin{ii})
        disp(varargin{ii})
        error('All inputs (other than the flag) must be structures.');
    end
    if (ii == 1)
        fnames  = fieldnames(varargin{ii});
    else
        fnames2 = fieldnames(varargin{ii});
        if sum(~ismember(fnames,fnames2)) || sum(~ismember(fnames2,fnames))
            error('All input structurs must be the same type.');
        end
    end
end    

% Combine all inputs into one array structure
inputStruct = varargin{1};
for ii = 2:length(varargin)
    inputStruct = [inputStruct(:) ; varargin{ii}(:)];
end
% Remove possible empty load sturctures
pass = zeros(length(inputStruct),1);
for ii = 1:length(inputStruct)
    pass(ii) = ~isempty(inputStruct(ii).Station);
end
inputStruct = inputStruct(find(pass));

% Fields that an error is thrown if not found.
obligitoryFields = {'Station','Type','Phase','Darwin','DoodsonNum'};


% Make sure they're there and remove them from the addition list
logInd = ismember(fnames,obligitoryFields);
if (sum(logInd) ~= length(obligitoryFields))
    ind = find(~ismember(obligitoryFields,fnames));
    disp(obligitoryFields{ind});
    error('The above required field for a loadStructure was not found.');
end
fnames = fnames(~logInd);

% Use recursion to keep things seperate.
type = {inputStruct.Type};
indLoad     = find(strcmp(type,'LoadTide'));
indEarth    = find(strcmp(type,'EarthTide'));
indCombined = find(strcmp(type,'CombinedTide'));
nind = [length(indLoad),length(indEarth),length(indCombined)];
if (sum(nind==0)~=2)
    loadTide     = inputStruct([]);
    earthTide    = inputStruct([]);
    combinedTide = inputStruct([]);
    if (nind(1) > 0)
        loadTide = combineTideStruct(inputStruct(indLoad));
    end
    if (nind(2) > 0)
        earthTide = combineTideStruct(inputStruct(indEarth));
    end
    if (nind(3) > 0)
        combinedTide = combineTideStruct(inputStruct(indCombined));
    end
    if (flag == 's') || (isempty(indLoad)) || (isempty(indEarth))
        output = cat(1,loadTide,earthTide,combinedTide);
    else % (flag == 'c')
        doodsonLoad  = cat(1,loadTide.DoodsonNum);
        doodsonEarth = cat(1,earthTide.DoodsonNum);
        passLoad  = find(ismember(doodsonLoad,doodsonEarth,'rows'));
        passEarth = find(ismember(doodsonEarth,doodsonLoad,'rows'));
        
        % This removes the old Combined, and makes a new combined.
        output = cat(1,loadTide,earthTide);
        [loadTide(passLoad).Type]    = deal('CombinedTide');
        [earthTide(passEarth).Type]  = deal('CombinedTide');
        output = combineTideStruct('s',cat(1,output,loadTide,earthTide));
    end
    return
end


% Fields that aren't added together, but don't need to be there.
optionalDiscriptorFields = {'Info'};
logInd = ~ismember(fnames,optionalDiscriptorFields);

% These are the fields that are added together.
dataFields = fnames(logInd);

% Do a check on the Station to make sure they're all the same
N = length(inputStruct);
Station1 = inputStruct(1).Station;
for ii = 2:N
    Station2 = inputStruct(ii).Station;
    fields = {'Lat','Long','Height'};
    for jj = 1:3
        A=Station1.(fields{jj});
        B=Station2.(fields{jj});
        if (sum(A(:) ~= B(:)))
            disp(Station1)
            disp(Station2)
            error(['Attempting to combine load structures ',...
                'from different stations']);
        end
    end
end


% Check the Darwnin Symbol, add if they are the same, concatinate if they
% are different.

darwinSym = lower({inputStruct.Darwin});
uniqueDarwin = unique(darwinSym);
[~,LOC] = ismember(uniqueDarwin,darwinSym);
output  = inputStruct(LOC);
hasInfo = isfield(inputStruct,'Info');
for ii = 1:N
    if sum(ii==LOC)
        continue;  % This index was already used
    end
    indexOut = strcmp(uniqueDarwin,darwinSym{ii});
    
    % Convert the phase if the don't match up.
    if ~strcmpi(inputStruct(ii).Phase,output(indexOut).Phase);
        inputStruct(ii) = tidePhaseRotation(inputStruct(ii),...
            output(indexOut).Phase);
    end
        
    for jj = 1:length(dataFields)
        output(indexOut).(dataFields{jj})=output(indexOut).( ...
            dataFields{jj}) + inputStruct(ii).(dataFields{jj});
    end
    if (hasInfo)  % Concatinate the Infos
        info = inputStruct(ii).Info;
        output(indexOut).Info = cat(1,output(indexOut).Info,info);
    end
            
end

return


% function bool = stringStructEqual(s1,s2)
% %
% % Returns 1 if the structures are the same, 0 if differnt.  All fields
% % must be strings.
% %
% 
% fn1 = fieldnames(s1);
% fn2 = fieldnames(s2);
% 
% bool = 0;
% if ~((length(fn1) == length(fn1)) && (sum(ismember(fn1,fn2))==length(fn1)) ...
%         && (sum(ismember(fn2,fn1)) == length(fn1)))
%     return; % The fields are different
% end
% 
% bool = 1;
% for ii = 1:length(fn1)
%     eval(['bool = bool * strcmpi(s1.',fn1{ii},',s2.',fn1{ii},');']);
% end
% 
% return