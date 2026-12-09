function [boundryR,boundryPhi] = rThetaBoundry(lat,long,perimeter)
    % Finds the range of distance and azimuthal angle for a sensor and a
    % perimeter 

    
    points = perimeter.points;
    
    Nin = length(lat);
    boundryR    = zeros(Nin,2);
    boundryPhi  = zeros(Nin,2);

    % If the point is inclosed, then only find max range
    isInclosed = isPointInclosed([long(:),lat(:)],points);

    lat  = lat * pi / 180;
    long = long * pi / 180;
    points = points * pi / 180;

    
    
    for ii = 1:length(Nin)
        
        
        deltaLat  = points(:,2)-lat(ii);
        deltaLong = points(:,1)-long(ii);
      
        a = sin(deltaLat/2).^2 + cos(lat(ii))*cos(points(:,2)) ...
            .*(sin(deltaLong/2).^2);
        R = (2 * atan2(sqrt(a),sqrt(1-a))) * 180 / pi;  % Converted to degrees
        
        phi = (180/pi) * phase(1i * sin(deltaLong).*cos(points(:,2)) + ...
            cos(lat(ii)) .* sin(points(:,2)) - sin(lat(ii)) .* ...
            cos(points(:,2)) .* cos(deltaLong)); 
        
        if isInclosed(ii)
            boundryR(ii,:) = [0,max(R)];
            boundryPhi(ii,:) = [0,2*pi];
        else
            boundryR(ii,:)   = [min(R),max(R)];
            boundryPhi(ii,:) = [min(phi),max(phi)];
        end
    end
        
    
    % For visulisation and double checking.  
    doPlot=0;
    if (doPlot)
        long = long * 180 / pi;
        lat = lat * 180 / pi;
        points = points * 180/pi;
        figure('Name','Range-Theta Check Plot')
        cR = boundryR([1,2,2,1,1]);
        cP = boundryPhi([1,1,2,2,1]) * pi / 180;
        hold on
        
        h(2) = plot(points(:,1),points(:,2),'c');
        h(1) = plot(long,lat,'rp');
        
        xlim = get(gca,'xlim');
        ylim = get(gca,'ylim');
        
        len = .2 * sqrt(diff(xlim).^2 + diff(ylim).^2);
        
        h(3) = plot(long(1) + [len*sin(cP(1)),0,len*sin(cP(3))], ...
            lat(1) +  [len*cos(cP(1)),0,len*cos(cP(3))],'r');
            
        [lat2,long2] = propForward(lat,long,cR,cP);
        
        plot(long2,lat2,'g');
             
        fmakep    
        set(findobj(hl,'type','text'),'color',[1 1 1]);
        set(h(4),'marker','d','markersize',14);
        set(h(3),'linewidth',4);
        set(h(2),'marker','*','markersize',14);
    end
    
    return
    
    
 
    
    function [lat2,long2] = propForward(lat,long,R,phi)
        % Propogate a distance and bearing from one lat/long to another.
        
        lat  = lat  * (pi/180);
        long = long * (pi/180);
        R = R * (pi/180);
          
        lat2  = asin(sin(lat) .* cos(R) + cos(lat).*sin(R).*cos(phi));
        long2 = long + atan2(sin(phi) .* sin(R) .* cos(lat), ...
            cos(R)-sin(lat).*sin(lat2));
       
        
        lat2 = lat2 * (180/pi);
        long2 = long2 * (180/pi);
        
    return
        
        
    
    