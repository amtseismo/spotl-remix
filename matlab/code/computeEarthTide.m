function earthTide = computeEarthTide(loadStruct,arg)
%   Function earthTide = computeEarthTide(loadStruct)
%
%   This function computes the earth tides for the stations and 
%   doodson numbers found in loadStruct.  The output is the earth tides
%   in the same format as loadStruct.
%
%   Input: loadStruct  The output tidal structure from nloadf
%   Output: earthTide  The earth tide in the same structure type as
%       loadStruct
%   
%   The optional second argument 'a' will compute the earth tide and then
%   add it to the load structure, changing the type to 'CombinedTide'  
%
%   This program with only return the N<=3 order earth tides.  It will
%   return NaN's for N==4 and throw errors for higher orders.
%
%   This function comes from etharm.f.  The subfunction sph is fromc
%   ertid.f. The subfunction cteput is from cteput.f
%
%   Written April 2012 by C. Sievers @UNAVCO.  sievers@unavco.org

if nargin == 2 && ischar(arg) && strncmpi(arg,'a',1)
    % Add the earthtides
    type = {loadStruct.Type};
    loadTide  = loadStruct(strcmp(type,'LoadTide'));
    earthTide = computeEarthTide(loadTide);
    earthTide = combineTideStruct('c',loadTide,earthTide);
    return
end

station    = loadStruct(1).Station;
[doodsonSet,order] = unique(cat(1,loadStruct.DoodsonNum),'rows');
loadStruct = loadStruct(order);

NStation = numel(station.Long);
NDoodson = size(doodsonSet,1);

[geocenFR,localg,ctheta,stheta]  = sph(station);
[harmAmp,nDegree,mOrder] = cteput(doodsonSet);
 harmAmp = abs(harmAmp);

gM = 9.7982886;
aE = 6378140;
%  Hardcoded love numbers; the N==4 is faked
hLove =  [ 0.6114, 0.2891  0.175  0]';
skLove = [ 0.3040, 0.09421 0.043  0]';
slLove = [ 0.0832, 0.0145  0.0103 0]';

rNorm = sqrt(((2*nDegree+1) .* factorial(nDegree-mOrder)) ./ ...
    (4*pi*factorial(nDegree+mOrder)));
sel = find(~mod(mOrder,2));
if length(sel);
    rNorm(sel) = -1 * rNorm(sel);
end

Nall = NStation * NDoodson;
indFromStation = reshape(repmat(1:NStation,NDoodson,1)',Nall,1);
indFromDoodson = reshape(repmat(1:NDoodson,NStation,1),Nall,1);

geocenFR = geocenFR(indFromStation);
localg = localg(indFromStation);
ctheta = ctheta(indFromStation);
stheta = stheta(indFromStation);

nDegree = nDegree(indFromDoodson);
mOrder  = mOrder(indFromDoodson);
harmAmp = harmAmp(indFromDoodson);
rNorm   = rNorm(indFromDoodson);

nDegreeM1 = nDegree-1;

pN   = internalLegendre(nDegree,mOrder,ctheta);
pNm1 = internalLegendre(nDegree-1,mOrder,ctheta);
pNm2 = internalLegendre(nDegree-2,mOrder,ctheta);

% Do the caculation linearly, I'll put them back later
potr = harmAmp .* (gM./localg) .* geocenFR.^(nDegree) .* rNorm .* pN;
pot = 1000 * potr .* (1+skLove(nDegreeM1)-hLove(nDegreeM1));
grav = harmAmp.*(gM/aE).*nDegree.*geocenFR.^(nDegreeM1) .* rNorm .* pN;

grav = 1e8 * grav .* (1 + (2./nDegree).*hLove(nDegreeM1) - ...
    ((nDegree+1)./nDegree) .* skLove(nDegreeM1)); % in microgal

sfac = (gM./(localg.*aE.*(stheta.^2))) .* geocenFR.^(nDegreeM1).*rNorm;

strain = zeros(Nall,3);
strain(:,1) = 1e9 * harmAmp .* sfac .* ((hLove(nDegreeM1).* stheta.^2 + ...
    slLove(nDegreeM1) .* ((nDegree .* ctheta).^2-nDegree)) .* pN - ...
    2*slLove(nDegreeM1).*(nDegreeM1).*(nDegree+mOrder).*ctheta.*pNm1 ...
    + slLove(nDegreeM1).*(nDegree+mOrder).*(nDegreeM1+mOrder).*pNm2);
strain(:,2) = 1e9 * harmAmp .* sfac .* ((hLove(nDegreeM1) .*stheta.^2 +...
    slLove(nDegreeM1).*(nDegree.*ctheta.^2-mOrder.^2)) .* pN - ...
    slLove(nDegreeM1).*(nDegree+mOrder).*ctheta.*pNm1);
strain(:,3) = 1e9 * harmAmp .* sfac .* mOrder .*slLove(nDegreeM1) .* ...
    (nDegreeM1 .* ctheta .* pN - (nDegree+mOrder).*pNm1);

tilt = zeros(Nall,2);
tilt(:,1) = -1e9 * (1 + skLove(nDegreeM1) - hLove(nDegreeM1)) .* harmAmp .* ...
    stheta .* sfac .* (nDegree .* ctheta .* pN - (nDegree+mOrder) .* pNm1);
tilt(:,2) = 1e9 * (1 + skLove(nDegreeM1) - hLove(nDegreeM1)) .* harmAmp .* ...
    stheta.*sfac.*mOrder.*pN;

a = geocenFR * aE;
disp = zeros(Nall,3);
disp(:,1) = 1e3 * hLove(nDegreeM1) .* potr;
disp(:,2) = (a.*slLove(nDegreeM1) ./ (1 + skLove(nDegreeM1)-...
    hLove(nDegreeM1))) .* (tilt(:,1)/1e6);
disp(:,3) = (a.*slLove(nDegreeM1) ./ (1 + skLove(nDegreeM1)-...
    hLove(nDegreeM1))) .* (tilt(:,2)/1e6);

earthTide = struct('Station',{loadStruct.Station},...
                   'Type','EarthTide',...
                   'Phase','Local',...
                   'Info',[],...
                   'Darwin',{loadStruct.Darwin},...
                   'DoodsonNum',{loadStruct.DoodsonNum},...
                   'gravLoadTide',[],...
                   'potentialHeight',[],...
                   'displacement',[],...
                   'tilt',[],...
                   'strain',[]);

% Rearrange orientation;
ips = sign(pot);
grav = ips .* grav + 0i;
pot  = ips .* pot + 0i;
disp = disp(:,[2,3,1]) .* [ips, 1i*ips, ips];
tilt = tilt(:,[2,1]) .* [1i*ips,ips];
strain = strain(:,[2,1,3]) .* [ips,ips,-1i*ips];


% Put it back.
for ii = 1:NDoodson
    ind = (1:NStation)' + NStation * (ii-1);
    earthTide(ii).gravLoadTide = grav(ind,:);
    earthTide(ii).potentialHeight = pot(ind,:);
    earthTide(ii).displacement = disp(ind,:);
    earthTide(ii).tilt = tilt(ind,:);
    earthTide(ii).strain = strain(ind,:);
end

% Rotate back into greenwich, if needed.
for ii = 1:NDoodson
    if strcmpi('Greenwich',loadStruct(ii).Phase)
        earthTide(ii) = tidePhaseRotation(earthTide(ii),'g');
    end
end

return

function p = internalLegendre(n,m,c)
    % Computes legendre polynomials up to degree n for linear vectors.
    
    p = zeros(size(c));
    s = sqrt(1-c.^2);
    sel = find((n==0)+(m==0)==2);
    if ~isempty(sel)
        p(sel) = 1;
    end
    sel = find(n==1);
    if ~isempty(sel)
        ind = (m(sel)==0);
        p(sel(ind)) = c(sel(ind));
        ind = (m(sel)==1);
        p(sel(ind)) = s(sel(ind));
    end
    sel = find(n==2);
    if ~isempty(sel)
        ind = (m(sel)==0);
        p(sel(ind)) = 0.5 * (3 * c(sel(ind)).^2 - 1);
        ind = (m(sel)==1);
        p(sel(ind)) = 3 * s(sel(ind)).* c(sel(ind));
        ind = (m(sel)==2);
        p(sel(ind)) = 3 * s(sel(ind)).^2;
    end
    sel = find(n==3);
    if ~isempty(sel)
        ind = (m(sel)==0);
        p(sel(ind)) = 0.5 * c(sel(ind)) .* (5 * c(sel(ind)).^2-3);
        ind = (m(sel)==1);
        p(sel(ind)) = 1.5 * s(sel(ind)) .* (5 * c(sel(ind)).^2-1);
        ind = (m(sel)==2);
        p(sel(ind)) =  15 * s(sel(ind)).^2 .* c(sel(ind));
        ind = (m(sel)==3);
        p(sel(ind)) = 15 * s(sel(ind)).^3;
    end
    sel = find(n==4);
    if ~isempty(sel)
        ind = (m(sel)==0);
        p(sel(ind)) = (1/8) * (35 * c(sel(ind)).^4 - 30 * c(sel(ind)).^2 + 3);
        ind = (m(sel)==1);
        p(sel(ind)) = -2.5 * (7 * c(sel(ind)).^3 - 3) .* s(sel(ind));
        ind = (m(sel)==2);
        p(sel(ind)) = 7.5 * (7 * c(sel(ind)).^2 - 1) .*s(sel(ind)).^2;
        ind = (m(sel)==3);
        p(sel(ind)) = -105 * c(sel(ind)) .*s(sel(ind)).^3;
        ind = (m(sel)==4);
        p(sel(ind)) = 105 * s(sel(ind)).^4;
    end
        
return



function [radn,g,ctheta,stheta] = sph(station)
%   for a point at geographical lat/long/height , finds geocentric position   
%   and local g using formulae for a spheroid
gn = 9.798277692;
ae =     6378140;
f  =  0.00335281;
rm =  0.00344978;

%clong = cos(station.Long * pi / 180);
%slong = sin(station.Long * pi / 180);

dvert = f*(1+0.5*f)*sin(2*station.Lat*pi/180) ...
    - 0.5*f*f*sin(4*station.Lat*pi/180);
gcclat = (pi/2) - (station.Lat*pi/180 - dvert);

ctheta = cos(gcclat);
stheta = sin(gcclat);

% Geocentric Radius
radn = 1 - f*(ctheta.^2) .* (1+1.5*f*stheta.^2);

% Formulae for g are from jeffreys, 4.022 and 4.023      
g = gn*(1.+f-1.5*rm+f*(f-(27/14)*rm) + (2.5*rm -f -f*(f- ...  
    (39/14)*rm))*(ctheta.^2) - (f/2.)*(7.*f-15.*rm)*((ctheta.*stheta).^2));

%   free air correction 
g = g - g.*(2.*station.Height.*(1.+f+rm-2.*f.*(ctheta.^2))/ae);    

return

function [amp,n,m] = cteput(doodsonSet)
% Returns the amplititude, degree, and order for a doodson set (c-t form).
% If the doodson set isn't found, then it returns NaNs

persistent tamp;
persistent idd;

if isempty(tamp)
    tamp = [... % Tidal amplitudes
       .63192, .29400, .12099, .07966, .02383,-.02358, .02298, .01932,...
      -.01786, .01720, .01601, .00467,-.00466,-.00451, .00447, .00447,...
       .00259,-.00246,-.00218, .00197, .00195, .00192,-.00190, .00180,...
       .36878,-.26221,-.12203,-.05020, .05001,-.04945, .02062, .02062,...
       .01129,-.00954,-.00947,-.00802, .00741,-.00730, .00723,-.00714,...
      -.00664, .00525, .00414, .00409, .00395, .00394, .00343, .00342,...
       .00293, .00289, .00216, .00194,-.00194,-.00180,-.06663,-.03518,...
      -.02762,-.01276,-.00673,-.00583,-.00529,-.00288,-.00258, .00765,...
       .00210, .00100,-.00043]';
   idd = [...
      2, 0, 0, 0, 0, 0,  2, 2,-2, 0, 0, 0,  2,-1, 0, 1, 0, 0,  2, 2, 0,...
      0, 0, 0,  2, 2, 0, 0, 1, 0,  2, 0, 0, 0,-1, 0,  2,-1, 2,-1, 0, 0,...
      2,-2, 2, 0, 0, 0,  2, 1, 0,-1, 0, 0,  2, 2,-3, 0, 0, 1,  2,-2, 0,...
      2, 0, 0,  2,-3, 2, 1, 0, 0,  2, 1,-2, 1, 0, 0,  2,-1, 0, 1,-1, 0,...
      2, 3, 0,-1, 0, 0,  2, 1, 0, 1, 0, 0,  2, 2, 0, 0, 2, 0,  2, 2,-1,...
      0, 0,-1,  2, 0,-1, 0, 0, 1,  2, 1, 0, 1, 1, 0,  2, 3, 0,-1, 1, 0,...
      2, 0, 1, 0, 0,-1,  2, 0,-2, 2, 0, 0,  2,-3, 0, 3, 0, 0,  1, 1, 0,...
      0, 0, 0,  1,-1, 0, 0, 0, 0,  1, 1,-2, 0, 0, 0,  1,-2, 0, 1, 0, 0,...
      1, 1, 0, 0, 1, 0,  1,-1, 0, 0,-1, 0,  1, 2, 0,-1, 0, 0,  1, 0, 0,...
      1, 0, 0,  1, 3, 0, 0, 0, 0,  1,-2, 2,-1, 0, 0,  1,-2, 0, 1,-1, 0,...
      1,-3, 2, 0, 0, 0,  1, 0, 0,-1, 0, 0,  1, 1, 0, 0,-1, 0,  1, 3, 0,...
      0, 1, 0,  1, 1,-3, 0, 0, 1,  1,-3, 0, 2, 0, 0,  1, 1, 2, 0, 0, 0,...
      1, 0, 0, 1, 1, 0,  1, 2, 0,-1, 1, 0,  1, 2,-2, 1, 0, 0,  1, 0, 2,...
     -1, 0, 0,  1,-1, 2, 0, 0, 0,  1, 3,-2, 0, 0, 0,  1, 1, 1, 0, 0,-1,...
      1, 1,-1, 0, 0, 1,  1, 4, 0,-1, 0, 0,  1, 0,-2, 1, 0, 0,  1,-4, 2,...
      1, 0, 0,  1,-2, 2,-1,-1, 0,  0, 2, 0, 0, 0, 0,  0, 1, 0,-1, 0, 0,...
      0, 2, 0, 0, 1, 0,  0, 3, 0,-1, 0, 0,  0, 1,-2, 1, 0, 0,  0, 2,-2,...
      0, 0, 0,  0, 3, 0,-1, 1, 0,  0, 2, 0,-2, 0, 0,  0, 2, 0, 0, 2, 0,...
      3,0,0,0,0,0,  3,-1,0,1,0,0,  3,2,0,0,0,0,  3,0,0,0,-1,0];
  idd = transpose(reshape(idd,6,length(idd)/6));
end

[wasFound,index] = ismember(doodsonSet,idd,'rows');

ind = find(~wasFound);
if length(ind)
    for ii = 1:length(ind)
        fprintf(['The Doodson Set: %2d %2d %2d %2d %2d %2d was',...
            'not found in cteput.\n'],doodsonSet(ind(ii),:));
    end
end

amp = NaN + zeros(size(doodsonSet,1),1);
amp(wasFound) =  tamp(index(find(wasFound))); % If it wasn't found, returns NaN;
m = doodsonSet(:,1);
n = zeros(size(m))+2;
if sum(m==3)
    n(find(m==3))=3;
elseif sum(m==4)
    n(find(m==4))=4;
end

return

            