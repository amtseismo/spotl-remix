function addDirectoryToPathRecursive(headDir)
    if isempty(headDir)
        headDir = pwd;
    end
    addpath(headDir)
    list = dir(headDir);
    for ii = find([list.isdir])
        if strcmp(list(ii).name,'.') || strcmp(list(ii).name,'..')
            continue;
        else
            subfile = fullfile(headDir,list(ii).name);
            addDirectoryToPathRecursive(subfile);
        end
    end
return
        
    
    