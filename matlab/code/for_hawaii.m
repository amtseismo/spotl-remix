clear all 
%close all
year=1999; month=1; day=1;
hr=0; minute=0; sec=0;
dt=900; % in seconds
leng=736320;
lat=19.805984428571428 
lon=-155.48982871428572
dep=23.821428571428573;
[lame]=lame_params('mu',2.66*10^10,'lambda', 3.42*10^10)
cd('../../data/green/')
greens_func(dep,lame)
cd('../../matlab/code/')
[bsig,lsig]=get_tides(lat, lon, dep, year, month, day, hr, minute, sec, dt, leng, lame);
sig=bsig+lsig;

out=zeros(length(bsig),6);
for i=1:leng
    out(i,1)=sig(1,1,i); % EE
    out(i,2)=sig(2,2,i); % NN
    out(i,3)=sig(3,3,i); % ZZ
    out(i,4)=sig(1,2,i); % EN
    out(i,5)=sig(1,3,i); % EZ
    out(i,6)=sig(2,3,i); % NZ
end

dlmwrite('tides_for_aaron_hawaii_24.txt',out)
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%% FIND SHEAR AND NORMAL DIRECTION AT LOCATION %%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %Pure thrust mechanism, Fault Dip: 15 degrees from horizontal, Fault Dip Azimuth: N52E
% strike=52-90; % in deg west of north %%%% CHANGE
% dip=15; %%%% CHANGE
% rake=90; %%%% CHANGE
% [n,s] = akirich(strike, dip, rake)
% 
% for i=1:size(bsig,3)
%     btiden(i)=(n'*bsig(:,:,i))*n;
%     btides(i)=(n'*bsig(:,:,i))*s;
%     ltiden(i)=(n'*lsig(:,:,i))*n;
%     ltides(i)=(n'*lsig(:,:,i))*s;
%     time(i)=263+1/96*i;
% end
% 
% figure
% subplot(2,1,1)
% plot(time,ltides,'k')
% hold on
% plot(time,ltiden,'r')
% subplot(2,1,2)
% plot(time,btides,'k')
% hold on
% plot(time,btiden,'r')