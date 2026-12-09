function isLand = lndsea(inputLat,inputLong)

%  function isLand = lndsea(inputLat,inputLong)
%
%  This function is directly converted from fortran form
%  Duncan Agnew's SPOTL progrom.
%
%
%  This function looks up if a particular lattitude and longitude
%  corresponds to a point over land or over water.  If land, then it will 
%  return 1, if water, then 2.
%
%  Inputs:
%
%  inputLat:     A scalar, array, or matrix of lattitudes in degrees.
%  inputLong:    A scalar, array, or matrix of longitudes in degrees.  
%                It must match inputLat in size.
%
%  Output:
%
%  isLand:       A scalar, array or matrix the same size
%                as inputLat. 1 is land, 2 is water.
%
%  Dependancies:
%
%  lndsea.ind    A binary file for a gridded earth.
%  lndsea.bit    A binary file providing smaller resolution
%                for segments in lndsea.ind that contain
%                both land and sea areas.
%
%  Written 12/11 by Charlie Sievers @ UNAVCO
 

if (nargin ~= 2)
    error('The function lndsea expects 2 arguments, recieved %d.',...
        num2str(nargin));
end
     
[M1,N1] = size(inputLat);
[M2,N2] = size(inputLong);

if ~((M1 == M2) && (N1 == N2))
    error(['The size of the input lattitude is %d by %d.  ',...
        'The size of the input longitude is %d by 5d. ',...
        'Error: These two sizes must match.'],M1,N1,M2,N2);
end

if (N1 ~= 1)  % Recursively deal with matrices
    isLand = lndsea(inputLat(:),inputLong(:));
    isLand = reshape(isLand,M1,N1);
    return
end


N = M1 * N1;
isLand = -1 + zeros(N,1);  % I'm using a negative value so I 
                             % know if I haven't changed it later

dataDir = spotl_data_path();
filelndsea_ind = fullfile(dataDir, 'lndsea', 'lndsea.ind');
filelndsea_bit = fullfile(dataDir, 'lndsea', 'lndsea_mat.bit');


persistent lndseaData;
if isempty(lndseaData) % The is the first call, load the files.
    
    % Read the index file.  This file has 1/2 degree bins in lat and long
    fptr = fopen(filelndsea_ind,'r');
    indexData = fread(fptr,inf,'int16');
    fclose(fptr);
    indexData = indexData(3:(end-2));

    % Read the binary bit file.
    fptr    = fopen(filelndsea_bit,'r');
    bitData = fread(fptr,inf,'uint32=>uint32');
    fclose(fptr);
   
    % Put the data into persistant mememory for later calls.
    lndseaData = struct('bitData',bitData,'indexData',indexData);
else %Bring the data in from the memory
    bitData = lndseaData.bitData;
    indexData = lndseaData.indexData;
end
    

indexRemaining = (1:N)';  % This is the values that haven't been solved for yet.

% Check artic regions -- Avoid interp error.
preFindIndex = (inputLat(indexRemaining) >= 85);
index = find(preFindIndex);

if ~isempty(index)
    isLand(indexRemaining(index)) = 2;
    indexRemaining = indexRemaining(find(~preFindIndex));
    if isempty(indexRemaining)
        return; % Leave function if no more points need to be found.
    end
end

% Check antartic region -- Avoid interp error.
preFindIndex = (inputLat(indexRemaining) <= -87);
index = find(preFindIndex);

if ~isempty(index)
    isLand(indexRemaining(index)) = 1;
    indexRemaining = indexRemaining(find(~preFindIndex));
    if isempty(indexRemaining)
        return; % Leave function if no more points need to be found.
    end
end

latFromNorthPole = 90 - inputLat(indexRemaining);
longEast = mod(inputLong(indexRemaining),360);

indexLatFromNP = floor(latFromNorthPole * 2) + 1;
indexLongEast  = floor(longEast * 2) + 1;

indexIntoLandSeaInd = 720 * (indexLatFromNP - 1) + indexLongEast;

% Find the grid sections that are all land or all sea.
preFindIndex = indexData(indexIntoLandSeaInd) < 0;
index = find(preFindIndex);
if ~isempty(index)
    isLand(indexRemaining(index)) = ...
        -1 * indexData(indexIntoLandSeaInd(index));
    keep = find(~preFindIndex);
    if isempty(keep)
        return; % Leaving function, all points found.
    end
    % Keep index remaing up to date
    indexRemaining      = indexRemaining(keep);
    longEast            = longEast(keep);
    indexIntoLandSeaInd = indexIntoLandSeaInd(keep);
end


bitArrayLat  = min(floor(32 * (2 * inputLat(indexRemaining) - ...
    ceil(2 * inputLat(indexRemaining)) + 1))+1,32);
bitArrayLong = min(1 + floor(32 * ((2 * longEast) - floor(2 * longEast))),32);


% The bitArrayLong determines which of the 32 uint32 value to grab
% while the bitArrayLat says which bit of the uint32 to use.


indexBitArray = 32 * (indexData(indexIntoLandSeaInd)-1) + bitArrayLong;

landSeaBitValues = -5 + zeros(size(indexRemaining));
for ii = 1:32  % Check for each possible bit value, this helps vectorize large lookups
    sel = find(bitArrayLat == ii);
    if ~isempty(sel)
        landSeaBitValues(sel) = bitget(bitData(indexBitArray(sel)),ii);
    end
end


isLand(indexRemaining) = 2-landSeaBitValues; % Convert 0's to 2's.

return
















