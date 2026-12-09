function varargout = harprp(tideStruct,field,azimuth)
% Function tideStruct = harprp(tideStruct,field,azimuth)
%
% This harprp adds fields to the tide structure that are derived from other
% fields.  Possible fields are:
%
% For Strain:  VolumeStrain, ExtentionStrain (Az), ShearStrain (Az), 
%              ArealStrain, DifferentialStrain, EngineeringStrain,
%              StrainN, StrainE, StrainNE
% For Displacement: HorizontalDisp (Az), VerticalDisp, DispN, DispE
% For Tilt:   Tilt (Az), TiltN, TiltE
%
% The fields with the (Az) descriptor require an azimuth (0 Deg for North,
% increasing clockwise) value.  The output fields names append a rounded
% three digit azimuthal value.  The azimuth is in degrees.  The fields with
% N and E represent North and East respectively.
%
% The primary purpose for this script it to handle special cases for
% hartid.  If you add fields to tideStruct, you can no longer call
% functions such as addEarthTide and combineTideStruct.
%
% Written 6/2012 by Charlie Sievers @ UNAVCO.  sievers@unavco.org

fieldsWithAzimuth = {'ExtentionStrain','ShearStrain',...
    'HorizontalDisp','Tilt'};
fieldsWithoutAzimuth = {'VolumeStrain','ArealStrain',...
    'DifferentialStrain','EngineeringStrain','VerticalDisp','TiltE',...
    'TiltN','StrainE','StrainN','StrainNE','DispN','DispE'};
fieldsStrain = {'ExtentionStrain','ShearStrain','VolumeStrain',...
    'ArealStrain','DifferentialStrain','EngineeringStrain',...
    'StrainN','StrainE','StrainNE'};
fieldsTilt = {'TiltN','TiltE','Tilt'};
fieldsDisp = {'HorizontalDisp','VerticalDisp','DispN','DispE'};

if (nargin < 2)
    error('Harprp requires atleast 2 inputs.');
end

if ~isstruct(tideStruct)
    error('The first input to harprp needs to be a tide structure.');
end

% Use recursion to handle multiple fields.
if iscell(field)
    fieldOut=cell(size(field));
    if (nargin == 2)
        for ii = 1:length(field)
            [tideStruct,fieldOut{ii}] = harprp(tideStruct,field{ii});
        end
    else % nargin == 3
        for ii = 1:length(field)
            [tideStruct,fieldOut{ii}] = harprp(tideStruct,...
                field{ii},azimuth);
        end
    end
    varargout = {tideStruct,fieldsOut};
    return
end

if ~(ischar(field))
    error(['The field input must be either a string ',...
        'or cell array of strings.']);
end

if isfield(tideStruct,field)
    varargout = {tideStruct,field};
    return;  % It's already there, nothing to be done.
end


selWithAzimuth    = find(strcmpi(fieldsWithAzimuth,field));
selWithoutAzimuth = find(strcmpi(fieldsWithoutAzimuth,field));
isStrain = sum(strcmpi(fieldsStrain,field));

if isempty(selWithAzimuth) && isempty(selWithoutAzimuth)
    error('The field ::%s:: is not recognized as a valid field.\n',field);
end

if (isempty(selWithoutAzimuth) && nargin == 2)
    error('The field ::%s:: requires an azimuth argument.\n');
end

% Precompute the rotation matrices and fields.  Realize this are left
% multiplied, not right multiplied so they are the transpose of what you
% would expect.
if ~isempty(selWithAzimuth)
    azimuth = mod(azimuth,360);
    caz = cos(-azimuth * pi / 180);
    saz = sin(-azimuth * pi / 180);
    Rot3D = [caz^2,     saz^2,          -caz * saz ; ...
             saz^2,     caz^2,           caz * saz ; ... 
             2*saz*caz, -2 * caz*saz,   (caz^2-saz^2)];
    Rot2D = [caz -saz ; saz caz];
    field = fieldsWithAzimuth{selWithAzimuth};
    fieldOut = sprintf('%s%d',field,round(azimuth));
else
    field = fieldsWithoutAzimuth{selWithoutAzimuth};
    fieldOut = field;
end

if isfield(tideStruct,fieldOut)
    varargout = {};
    return;  % It's already there, nothing to be done.
end


% Setup the conversion matrix
switch (field)
    case 'VolumeStrain'
        matrix = [2/3;  2/3;  0];
    case 'ArealStrain'
        matrix = [1; 1; 0];
    case 'DifferentialStrain'
        matrix = [1;-1; 0];
    case 'EngineeringStrain'
        matrix = [0 ; 0 ; 2];
    case 'ExtentionStrain'
        matrix = Rot3D * [0 ; 1 ; 0];
    case 'ShearStrain'
        matrix = Rot3D * [0 ; 0 ; 1];
    case 'StrainN'
        matrix = [0 ; 1 ; 0];
    case 'StrainE'
        matrix = [1 ; 0 ; 0];
    case 'StrainNE'
        matrix = [0 ; 0 ; 1];
    case 'Tilt'
        matrix = Rot2D * [0 ; 1];
    case 'TiltE'
        matrix = [ 1 ; 0];
    case 'TiltN'
        matrix = [ 0 ; 1];
    case 'HorizontalDisp'
        matrix = [Rot2D * [0 ; 1] ; 0];
    case 'VerticalDisp'
        matrix = [0 ; 0 ; 1];
    case 'DispN'
        matrix = [1 ; 0 ; 0];
    case 'DispE'
        matrix = [0 ; 1 ; 0];
    otherwise
        error('Unknown field %s.\n',field);
end

% Do the Conversion
for ii = 1:length(tideStruct)
    if (isStrain)
        tideStruct(ii).(fieldOut) = tideStruct(ii).strain * matrix;
    elseif (sum(strcmp(fieldsTilt,field)))
        tideStruct(ii).(fieldOut) = tideStruct(ii).tilt * matrix;
    elseif (sum(strcmp(fieldsDisp,field)))
        tideStruct(ii).(fieldOut) = tideStruct(ii).displacement * matrix;
    else
        error('I don''t know how to apply the field.');
    end
end

varargout = {tideStruct,fieldOut};

return
