function tide = tidePhaseRotation(tide,phase)
% Function tide = tidePhaseRotation(tide,phase)
%
% This function rotates the phase of all the components in the tidal
% structure: tide.  If phase is an integer, then the phase rotation will be
% a constant rotation of that phase in degrees.  If phase is either (g) or
% (l), then the phase of all the components will be converted to Greenwich
% or Local phase respectively.
%
% For information on the tide structure, see nloadf.
%
% Written by C.Sievers @ UNAVCO 4/2012 
% sievers@unavco.org

if nargin ~= 2
    error('Bad Elements')
end

long = tide(1).Station.Long;
if ischar(phase)
    if (strncmpi(phase,'l',1))
        angle = -long;
        for ii = 1:length(tide)
            if strcmpi(tide(ii).Phase,'Greenwich')
                rot = exp(1i * tide(ii).DoodsonNum(1) * angle * pi / 180);
                tide(ii) = applyRotation(tide(ii),rot); 
                tide(ii).Phase = 'Local';
            end
        end
    elseif (strncmpi(phase,'g',1))
        angle = long;
        for ii = 1:length(tide)
            if strcmpi(tide(ii).Phase,'Local')
                rot = exp(1i * tide(ii).DoodsonNum(1) * angle * pi / 180);
                tide(ii) = applyRotation(tide(ii),rot);
                tide(ii).Phase = 'Greenwich';
            end
        end
    else
        error('Bad phase: %s\n',phase);
    end
else % This adds a constant phase to everything
    if (length(phase) == length(long))
        angle = phase;
    elseif length(phase) == 1
        angle = repmat(phase,size(long));
    else
        phase
        error('Bad Phase');
    end
    for ii = 1:length(tide)
        tide(ii) = applyRotation(tide(ii),exp(1i * angle * pi / 180));
    end
end

return


function tide = applyRotation(tide,rot)
    fieldsIgnore = {'Station','Type','Phase','Info','Darwin','DoodsonNum'};
    fields = fieldnames(tide);
    fields = setdiff(fields,fieldsIgnore);
    for ii = 1:length(fields)
        value = getfield(tide,fields{ii});
        if isnumeric(value)
            tide = setfield(tide,fields{ii},value .* ...
                repmat(rot,1,size(value,2)));
        end
    end
    
return
