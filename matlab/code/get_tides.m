function [bsig, lsig, loadTides, bodyTide]=get_tides(lat, lon, dep, yr, month, day, hr, minute, sec, dt, leng,lame)
% [bsig, lsig]=gettides(lat, lon, dep, yr, month, day, hr, minute, sec, dt, leng)
% Arguments are latitude, longitude, depth (in km), start year month day hour min and second, dt (usually 15
% minutes = 900 second) and the length of the timeseries desired

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%% CALCULATE THE TIDES %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
station=makeStation('station', lat, lon, 0) ;
darwinSymbols={'k1','k2','m2','n2','o1','p1','q1','s2'}; % components
polywc=readPolygonFile('../../data/polys/poly.hawaii');
disp(polywc)
pause
gr=['../../data/green/green.bou.' num2str(dep)]; % get depth specific greens function
%gr=['../../data/green/green.gbcont.wef.p01.cm']
green=readGreensFunctionFile(gr); 
for iDarwin = length(darwinSymbols):-1:1 
    tideModelWorld=readTideModelFile(['../../data/tidmod/',darwinSymbols{iDarwin},'.osu.tpxo72.2010.txt']) ;
    tideModel=readTideModelFile(['../../data/tidmod/',darwinSymbols{iDarwin},'.osu.hawaii.2010.txt']);
    loadTides(iDarwin*2)=nloadf(station,tideModelWorld,green,'l','polygonExclude' ,polywc); 
    loadTides(iDarwin*2-1)=nloadf(station,tideModel,green,'l','polygonInclude' ,polywc);
end
loadTides = combineTideStruct(loadTides);

% Load tides for Day 263 from Lambert et al is Sept 20, 2005 format [EW, NS, NE, EZ, NZ, ZZ]
[time,load_strain] = hartid(loadTides,'strain', leng, dt, 'ymdhms', yr , month, day, hr, minute, sec);
% Calculate and the body tides
v=lame.nu; % Poissons ratio
bodyTide = computeEarthTide(loadTides);
[time,body_strain] = hartid(bodyTide,'strain', leng, dt, 'ymdhms', yr, month, day, hr, minute, sec);
body_strain=horzcat(body_strain,-v/(1-v)*(body_strain(:,1)+body_strain(:,2)));
% % This comes from the boundary condition t_rr=0 [lamda/(lamda+2G)]=v/(1-v)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% CONVERT BT TO STRESS %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
G=lame.G; % shear modulus
E=lame.E; % Youngs modulus in Pa
K=lame.K;
lam=lame.lambda;
for i=1:leng
    e=[body_strain(i,1) body_strain(i,3) 0; ...
       body_strain(i,3) body_strain(i,2) 0; ...
       0 0 body_strain(i,4)]*10^-9;
    bsig(:,:,i)=lam*trace(e)*eye(3)+2*G*e;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% CONVERT LT TO STRESS %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:leng
    % [EE, NN, NE, EZ, NZ, ZZ]
    e=[load_strain(i,1) load_strain(i,3) load_strain(i,4); ...
        load_strain(i,3) load_strain(i,2) load_strain(i,5); ...
        load_strain(i,4) load_strain(i,5) load_strain(i,6)]*10^-9;
    lsig(:,:,i)=lam*trace(e)*eye(3)+2*G*e;
end
end