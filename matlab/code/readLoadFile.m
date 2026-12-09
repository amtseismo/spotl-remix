function load = readLoadFile(file)

% Reads a spotl load file and returns the values
        
    fptr = fopen(file,'r');
    line = struct('code','','value','');
    nLine = 0;
    while ~(feof(fptr))
        nLine = nLine + 1;
        [line(nLine).code,line(nLine).value] = strtok(fgetl(fptr));
    end

    fclose(fptr);

    %displayFile(line);
    
    codes = cat(1,line.code);
    index = find(codes=='S');
    if length(index) ~= 1
        dispFile(lines);
        error('Invalid File, no/multiple Sensors found');
    end
    
    tokens = tokenize(line(index).value);
    sensor.Name = tokens{1};
    sensor.Lat  = str2num(tokens{2});
    sensor.Long  = str2num(tokens{3});
    sensor.Height = str2num(tokens{4}(1:end-1));
    
    index0 = find(codes=='O');
    index0(end+1) = find(codes=='X');
    
    harmonic = tokenize(line(index0(1)).value);
    
    darwin = harmonic{1};
    doodson = str2num(cat(1,harmonic{2:7}))';
    %%doodson = [1 -1 0 0 0 0];
    
    for ii = 1:(length(index0)-1)
        ind = index0(ii):(index0(ii+1)-1);
        subcodes = codes(ind);
        sublines = line(ind);
        model(ii).tide = deblank(sublines(1).value);
        indG = find(subcodes=='G');
        model(ii).greensFunction = {sublines(indG).value}';
        indP = find(subcodes=='P');
        model(ii).polygon = {sublines(indP).value}';
    end
    
    loadTide = str2num(line(find(codes=='g')).value);
    poth= str2num(line(find(codes=='p')).value);
    disp = reshape(str2num(line(find(codes=='d')).value),[2,3])';
    tilt = reshape(str2num(line(find(codes=='t')).value),[2,2])';
    strain = reshape(str2num(line(find(codes=='s')).value),[2,3])';
    
   
    load = struct('Station',sensor,...
                  'Type','LoadTide',...
                  'Info',model,...
                  'Darwin',darwin,...
                  'DoodsonNum',doodson,...
                  'gravLoadTide',loadTide(:,1) .* exp(1i * loadTide(:,2)*pi/180),...
                  'potentialHeight',transpose(poth(:,1) .* exp(1i * poth(:,2)*pi/180)),...
                  'displacement',transpose(disp(:,1) .* exp(1i * disp(:,2) * pi/180)),...
                  'tilt',transpose(tilt(:,1) .* exp(1i * tilt(:,2) * pi/180)),...
                  'strain',transpose(strain(:,1) .* exp(1i * strain(:,2) * pi/180)));
    
return

function displayFile(lines)

    for ii = 1:length(lines)
        fprintf('%s::%s\n',lines(ii).code,lines(ii).value);
    end
    
return
    


function tokens = tokenize(line)
[a,b] = strtok(line);
if isempty(b)
   tokens = {a};
else
    tokens = [{a},tokenize(b)];
end
return


