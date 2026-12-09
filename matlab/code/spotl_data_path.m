function dataPath = spotl_data_path()
% spotl_data_path  Returns the path to the SPOTL data directory.
%
% The data directory is assumed to be at ../../data/ relative to this
% file's location (i.e. spotl-remix/data/ when code is in
% spotl-remix/matlab/code/).
%
% Override by setting the environment variable SPOTL_DATA_DIR:
%   setenv('SPOTL_DATA_DIR', '/path/to/your/data')

envPath = getenv('SPOTL_DATA_DIR');
if ~isempty(envPath)
    dataPath = envPath;
    return
end

% Default: two levels up from matlab/code/, then into data/
[thisDir, ~, ~] = fileparts(mfilename('fullpath'));
dataPath = fullfile(thisDir, '..', '..', 'data');
end
