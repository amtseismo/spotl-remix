function isInclosed = isPointInclosed(points,perimeter,basis)

    % Function isInclosed = isPointInclosed(points,perimeter)
    %
    % This function finds the points that are on the interior of a polygon
    %
    % Input:     Size       Description
    %
    % Points:    Nx2        The x and y value for the N points that 
    %                      are being checked
    % Perimeter: Mx2        The x and y value for the M points that define 
    %                      the perimeter of the polygon.  The points are
    %                      assumed to be in order and the created polygon
    %                      is simple.  Furthermore, there is no need
    %                      to repeat the first point at the end
    % (Optional) 
    % Bases:     1x2         A unit vector that is used internally to 
    %                      determine if a point is in the perimeter
    %                      in most cases there isn't a reason to set 
    %                      this value, but for lat,long points a vector
    %                      north in the southern hemisphere and vice versa
    %                      will reduce distortion error.
    %
    % Output:    
    % 
    % isInclosed  Nx1         A logical vector of 0's and 1's with
    %                      0 corresponding to points outside the polygon
    %                      and 1 being inside.
    %
    % Written by C. Sievers @ UNAVCO, December 2011 

    if (nargin < 2)
        error(['Input Error, isPointInclosed expects at least 2 ',...
        'inputs, only %d were found.'],nargin);
    end
    
    [Npoint,Lpoint] = size(points);
    if (Lpoint ~= 2)
        error(['Improper point input.  isPointInclosed expects the points',...
            ' to be a Nx2 array but %dx%d was given.'],Npoint,Lpoint);
    end
    [Nperim,Lperim] = size(perimeter);
    if (Lperim ~= 2)
        error(['Improper perimeter input.  isPointInclosed expects the perimeter',...
            ' to be a Nx2 array but %dx%d was given.'],Nperim,Lperim);
    end
    
    
    maxVal = max(perimeter,[],1);
    minVal = min(perimeter,[],1);

    % Start off with a quick way to exlude a point
    % with min and max.
    
    isInclosed = zeros(size(points,1),1);
    
    quickCheck = (points(:,1) >= minVal(1)) + (points(:,1) <= maxVal(:,1)) + ...
        (points(:,2) >= minVal(2)) + (points(:,2) <= maxVal(:,2)) == 4;
    
    indexPassQC = find(quickCheck);
    if length(indexPassQC) == 0
        return
    end
    
    
    % Now do it the smart way.  This meathod goes around the 
    % edge of the perimeter and see how many times an arbitrary
    % ray from the point crosses the perimeter.  If this number
    % is odd, then it is inclosed, if it is even, then it is outside.
    if (nargin < 3) % Random basis
        basis = rand(2,1)-0.5;
    end
    % Make sure it's a unit vector
    basis = basis / sqrt(dot(basis,basis));
    
    
    
    N = size(perimeter,1);
    
    perimeter = transpose(perimeter);
    perimeter(:,end+1) = perimeter(:,1);
    
    Np = length(indexPassQC);
    crosses = zeros(Np,N);
    for ii = 1:N
        crosses(:,ii) = linerizedDoCross(points(indexPassQC,:),...
            perimeter(:,ii),perimeter(:,ii+1),basis);
    end
    
    isInclosed(indexPassQC) = mod(sum(crosses,2),2);
 
return

% This function works by finding the point X where the vector X-P1 is
% parrellel to P2-P1 and X-r is parrellel to n.  It then checks the
% sign of X-r dot n and the magitude of X-P1 dot P2-P1 over P2-P1 squared
% I've analytically solved the 2x2 matrix inverse problem to linearize 
% the problem for MATLAB.
function crosses = linerizedDoCross(r,p1,p2,n)
    dP = p2 - p1;
    idetvalue = 1./(dP(1)*n(2) - dP(2)*n(1));
    tmp1 = p1(2) * dP(1) - p1(1) * dP(2);
    tmp2 = n(1)*r(:,2) - n(2) * r(:,1);
    x(:,1) = idetvalue * (n(1) * tmp1 - dP(1) * tmp2);
    x(:,2) = idetvalue * (n(2) * tmp1 - dP(2) * tmp2);
    metric =  ((x(:,1)-p1(1)) * dP(1) + (x(:,2)-p1(2)) * dP(2)) / (dP(1)^2 + dP(2)^2);
    distChk = (x(:,1)-r(:,1)) * n(1) + (x(:,2)-r(:,2)) * n(2) >= 0;
    crosses = (((metric < 1)) + (metric >=0)) + distChk == 3;    
return


%deprecated. This is the pre-linerized form
function crosses = doesCross(p1,p2,basis)
% It is assumed that the basis is magnitude 1

deltaP = p2 - p1;

M = [basis(2), -basis(1) ; -deltaP(2),deltaP(1)];

if (abs(det(M)) < 100 * eps)  % Matrix singular, vectors are parrellel
    crosses = 0;
    return
end

b = [0 ; deltaP(1) * p1(2) - deltaP(2) * p1(1)];
X = inv(M) * b;  % This intersect point;

if (sum(basis .* X)) < 0
    crosses = 0;
else
    LenP = sqrt(deltaP(1)^2 + deltaP(2).^2);
    LProj = sum(deltaP .* (X - p1))/LenP;
    if ( LProj >=0 ) && (LProj < LenP)
        crosses = 1;
    else
        crosses = 0;
    end
end


return


