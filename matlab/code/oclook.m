function out = oclook(Station,tideModel)
% Function tideStruct = oclook(Station,tideModel)
%
% This is a wrapper function for tideModelLookup.  It takes the lat/long
% found in the Station structure (see makeStation for details) and looks up
% the ocean tide value from the tidal model.  This function does a fine
% grid lookup and ignores the land/sea database.
%
% The variable tideModel can either be a string (or cell array of strings)
% containing the model name, or the loaded tidal model.
%
% The output is a tidal structure with the data field bodyTide.  
%
% Written 6/12 by Charlie Sievers @ UNAVCO.  sievers@unavco.org

if ~isstruct(tideModel)
    tideModel = readTideModelFile(tideModel);
end

lat  = Station.Lat(:);
long = Station.Long(:);

oceanTide = cell(1,length(tideModel));
for ii = 1:length(tideModel)
    oceanTide{ii} = conj(tideModelLookup(tideModel(ii),lat,...
        long,'uselndsea',0));
end

out    = struct('Station',      Station,...
                'Type',         'OceanTide',...
                'Phase',        'Greenwich',...
                'Info',         [],...
                'Darwin',       {tideModel.Darwin},...
                'DoodsonNum',   {tideModel.DoodsonNum},...
                'oceanTide',     oceanTide);
            
for ii = 1:length(tideModel)
    out(ii).Info = struct('TideModel',tideModel(ii).file);
end

return
