function varargout = for_mtj(varargin)
   % main driver program to do lfe stacks
   [varargout{1:nargout}] = feval(varargin{:});
end

function setopts()
    o.year=2018; 
    o.month=1; 
    o.day=1;
    o.hr=0; 
    o.minute=0; 
    o.sec=0;
    o.dt=900; % in seconds
    number_of_days=datenum(2025,1,1)-datenum(2018,1,1);
    o.leng=number_of_days*24*4;
    locs=readmatrix('/Users/amt/Documents/2025_mtjlfetides/LFE_relocs_run3.txt')
    o.worldmod='.osu.tpxo72atlas.2011'
    o.darwinSymbols={'k1','k2','m2','n2','o1','p1','q1','s2'}; % components  
    o.localmod='.osu.usawest.2010.txt'
    o.poly='../../data/polys/poly.westcoastusa'
    for ii=1:size(locs,1)
        o.fam=locs(ii,1);
        o.lat=locs(ii,2);
        o.lon=locs(ii,3);  
        o.dep=locs(ii,4);
        [o.lame]=lame_params('mu',3*10^10,'nu', .25)
        cd('../../data/green/')
        greens_func(o.dep,o.lame)
        %pause
        cd('../../matlab/code/')
        [sig]=get_tides(o)
        for i=1:o.leng
            outsig(i,1)=sig(1,1,i);
            outsig(i,2)=sig(2,2,i);
            outsig(i,3)=sig(1,2,i);
            outsig(i,4)=sig(1,3,i);
            outsig(i,5)=sig(2,3,i);
            outsig(i,6)=sig(3,3,i);
        end
        save(['mtj_' num2str(o.fam) '.dat'],'outsig','-ascii')
    end
end

function [sig]=get_tides(o)
    % [bsig, lsig]=gettides(lat, lon, dep, yr, month, day, hr, minute, sec, dt, leng)
    % Arguments are latitude, longitude, depth (in km), start year month day hour min and second, dt (usually 15
    % minutes = 900 second) and the length of the timeseries desired

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%% CALCULATE THE TIDES %%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    station=makeStation('station', o.lat, o.lon, 0) ;
    darwinSymbols=o.darwinSymbols;
    polywc=readPolygonFile(o.poly);
    gr=['../../data/green/green.bou.' num2str(o.dep)]; % get depth specific greens function
    green=readGreensFunctionFile(gr); 
    for iDarwin = length(darwinSymbols):-1:1 
        tideModelWorld=readTideModelFile(['../../data/tidmod/',darwinSymbols{iDarwin},o.worldmod]) ;
        tideModel=readTideModelFile(['../../data/tidmod/',darwinSymbols{iDarwin},o.localmod]);
        loadTides(iDarwin*2)=nloadf(station,tideModelWorld,green,'l','polygonExclude' ,polywc); 
        loadTides(iDarwin*2-1)=nloadf(station,tideModel,green,'l','polygonInclude' ,polywc);
    end
    loadTides = combineTideStruct(loadTides);
    [time,load_strain] = hartid(loadTides,'strain', o.leng, o.dt, 'ymdhms', o.year , o.month, o.day, o.hr, o.minute, o.sec);
    v=o.lame.nu; % Poissons ratio
    bodyTide = computeEarthTide(loadTides);
    [time,body_strain] = hartid(bodyTide,'strain', o.leng, o.dt, 'ymdhms', o.year, o.month, o.day, o.hr, o.minute, o.sec);
    body_strain=horzcat(body_strain,-v/(1-v)*(body_strain(:,1)+body_strain(:,2)));
    % % This comes from the boundary condition t_rr=0 [lamda/(lamda+2G)]=v/(1-v)

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%% CONVERT BT TO STRESS %%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    G=o.lame.G; % shear modulus
    E=o.lame.E; % Youngs modulus in Pa
    K=o.lame.K;
    lam=o.lame.lambda;
    for i=1:o.leng
        e=[body_strain(i,1) body_strain(i,3) 0; ...
           body_strain(i,3) body_strain(i,2) 0; ...
           0 0 body_strain(i,4)]*10^-9;
        bsig(:,:,i)=lam*trace(e)*eye(3)+2*G*e;
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%% CONVERT LT TO STRESS %%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for i=1:o.leng
        % [EE, NN, NE, EZ, NZ, ZZ]
        e=[load_strain(i,1) load_strain(i,3) load_strain(i,4); ...
            load_strain(i,3) load_strain(i,2) load_strain(i,5); ...
            load_strain(i,4) load_strain(i,5) load_strain(i,6)]*10^-9;
        lsig(:,:,i)=lam*trace(e)*eye(3)+2*G*e;
    end
    sig=bsig+lsig;
end

function [ n, s ] = akirich(strike, dip, rake)
    % [ n, s ] = akirich(strike, dip, rake)
    % strike (degrees clockwise from north), dip, and
    % rake (0=ll, 90=thrust, -90=normal, 180=RL)
    strike=strike*pi/180;
    dip=dip*pi/180;
    rake=rake*pi/180;
    % I flipped these from pg 108 in A and R because I want x=east, y=north,
    % and z=up
    n=[ sin(dip)*cos(strike);...
        -sin(dip)*sin(strike); ...
        cos(dip) ];
    s=[ cos(rake)*sin(strike)-cos(dip)*sin(rake)*cos(strike);...
        cos(rake)*cos(strike)+cos(dip)*sin(rake)*sin(strike);...
        sin(rake)*sin(dip) ];
end

