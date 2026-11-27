
kwr=0;
prec='real*4'; typ='b';
kwr=1;

rt=6370; %- in km
nMil=pi*rt/180/60; %- nautic mile in km
f0=1.45e-4;   %- f=1.436 @ 80^o and f=1.458 @ 90^o
rhoConst=1030;

%- Note:

%- x in km ;
nx=320; dx=4.;
ny=nx; dy=dx;
xc=[0.5:nx]*dx;
xf=[0:nx]*dx;

%nr=50;
%dz=8*ones(1,nr);
%k1=26; k2=k1+12;
%dz(k1+1:k2)=[9 10.0 11.2 12.6 14.2 16.0 18.0 20.2 22.8 25.6 28.4 31.0];

nr=40;
dz=8*ones(1,nr); %dz(16:nr)=100;
k1=19; k2=k1+16;
dz(k1+1:k2)=[9 10.0 11.2 12.6 14.2 16.0 18.0 20.2 22.8 25.6 28.8 32.2 36.2 41. 46.2 52.];

dz(k2:nr)=dz(k2);
zf=[0 cumsum(dz)]; zc=(zf(1:nr)+zf(2:nr+1))*0.5;
tit1=sprintf( ...
    'nr= %i ; dz: %4.1f (x%i) z=%5.1f up to %4.1f (x%i) from %5.1f to %5.1f', ...
     nr,dz(1),k1,zf(k1+1),dz(k2),nr-k2+1,zf(k2),zf(end) );
fprintf('%s\n',tit1);

figure(1);clf;
hold on;
plot(dz,-zc,'r-');
hold off
grid;
title(tit1);

Hb=800; Hb=zf(end);
hb=-Hb*ones(nx,ny);

%- close at Northern & Eastern boundary
hb(nx,:)=0;
hb(:,ny)=0;
ic=nx/2; %- index of tracer location at the center of the domain

if kwr > 0,
 fnam='bathy_box.bin'; fprintf(' writing file: %s\n',fnam);
 fid=fopen(fnam,'w',typ); fwrite(fid,hb,prec); fclose(fid);
end

%- circular wind stress:
%tauMax=1.e-4; %- max wind-stress magnitude
rMx=300;      %- radius of circle where Max wind stress
rWd=1.1*rMx;  %- width of annulus where wind stress decrease to 0
%rMx=200; rWd=1.5*rMx;
%rMx=300; rWd=0.9*rMx;

rx=xc-xc(ic); txSign=max(min(rx,1),-1);
recRx=abs(rx); recRx(ic)=-1; recRx=1./recRx; recRx(ic)=0;
rf=xf-xc(ic); recRf=1./abs(rf);

 var=abs(rx/rMx);
tx1=-sin(var*pi/2); tx1=tx1.*txSign;
 var=(abs(rx)-rMx)/rWd; var=min(var,1);
 msk=ones(1,nx); msk(find(var < 0))=0;
tx2=-0.5*(1+cos(var*pi)); tx2=tx2.*txSign;
tx3=(1-msk).*tx1+msk.*tx2;

%- divergence of Ekman transport:
dtx=tx3.*abs(rx); dtx(2:nx)=dtx(2:nx)-dtx(1:nx-1); dtx(1)=0;
dtx=dtx.*recRf(1:nx);

%- wind-stress magnitude to get target W_ek = 10 m/yr
Wek=10/86400/360;
%- vertically integrated transport (in m2/s): Uek ~ tau/(f*rho) 
tauMax=max(-dtx)/(dx*1000); %- wind-stress divergence
tauMax=Wek*f0*rhoConst/tauMax; %- max wind-stress magnitude

figure(2);clf;
subplot(212)
xax=xc; xBnd=[xf(1) xf(end)];
xax=rx; xBnd=xBnd-xc(ic);
hold on;
plot(xax,tx1,'b-');
plot(xax,tx2,'c-');
plot(xax,tx3,'r--');
hold off;
grid
AA=axis; axis([xBnd AA(3:4)]);

subplot(211)
hold on;
var=tx3;
plot(xax,var,'r-');
var=22*dtx; xax=xf(1:nx)-xc(ic);
plot(xax,var,'b-');
hold off;
grid
AA=axis; axis([xBnd AA(3:4)]);
legend('tau_{\theta}','div_{ek}','location','Best');

%- taux @ U.pt:
xx=(xf(1:nx)'-xc(ic))*ones(1,ny); 
yy=ones(nx,1)*(xc-xc(ic)); 
rc=xx.*xx+yy.*yy; rc=sqrt(rc); %alph=atan2(yy,xx);

 var=rc/rMx;
tx1=-sin(var*pi/2);
 var=(rc-rMx)/rWd; var=min(var,1);
 msk=ones(nx,ny); msk(find(var < 0))=0;
tx2=-0.5*(1+cos(var*pi));
tx3=(1-msk).*tx1+msk.*tx2;
%tx4=-tx3.*sin(alph);
taux=-tauMax*tx3.*yy; taux=taux./rc;

%- tauy @ V.pt:
xx=(xc'-xc(ic))*ones(1,ny); 
yy=ones(nx,1)*(xf(1:ny)-xc(ic)); 
rc=xx.*xx+yy.*yy; rc=sqrt(rc); %alph=atan2(yy,xx);

 var=rc/rMx;
tx1=-sin(var*pi/2);
 var=(rc-rMx)/rWd; var=min(var,1);
 msk=ones(nx,ny); msk(find(var < 0))=0;
tx2=-0.5*(1+cos(var*pi));
tx3=(1-msk).*tx1+msk.*tx2;
%tx4=tx3.*cos(alph);
tauy=tauMax*tx3.*xx; tauy=tauy./rc;

if kwr > 0,
 fnam=sprintf('taux_%i_%i.bin',rMx,rWd); 
 fprintf(' writing file: %s\n',fnam);
 fid=fopen(fnam,'w',typ); fwrite(fid,taux,prec); fclose(fid);
 fnam=sprintf('tauy_%i_%i.bin',rMx,rWd); 
 fprintf(' writing file: %s\n',fnam);
 fid=fopen(fnam,'w',typ); fwrite(fid,tauy,prec); fclose(fid);
end

figure(3);clf;
subplot(211);
 var=taux;
 imagesc(xf(1:nx),xc,var');
 set(gca,'YDir','normal');colorbar
 title('taux');
subplot(212);
 var=tauy;
 imagesc(xc,xf(1:ny),var');
 set(gca,'YDir','normal');colorbar
 title('tauy');

var=zeros(nx+1,ny); var(1:nx,:)=taux.*taux;
tauM=var(1:nx,:)+var(2:nx+1,:);
var=zeros(nx,ny+1); var(:,1:ny)=tauy.*tauy;
tauM=tauM+var(:,1:ny)+var(:,2:ny+1);
tauM=tauM/2; tauM=sqrt(tauM);

figure(4);clf;
subplot(211);
 hold on;
 plot(xc,taux(ic,:),'r-');
 plot(xc,tauy(:,ic),'b-');
 hold off;
 grid
 legend('taux','tauy');
 title('taux along Y & tauy along X');
subplot(212);
 var=tauM;
 imagesc(xc,xc,var');
 set(gca,'YDir','normal');colorbar
 title('tau');

%- relaxation mask:
mRelax=zeros(1,nr);
 mRelax(1,nr)=1.;    fnam='rbcs_mask_01.bin'; 
 mRelax(1,nr-1)=0.2; fnam='rbcs_mask_02.bin'; 

rlx3d=ones(nx*ny,1)*mRelax;
if kwr > 0,
 fprintf(' writing file: %s\n',fnam);
 fid=fopen(fnam,'w',typ); fwrite(fid,rlx3d,prec); fclose(fid);
end

%- salinity relaxation target:
Sd=35.; S1=27;
if kwr > 0,
 var=Sd*ones(nx,ny,nr);
 fnam=sprintf('%s%i%s','rbcs_S',Sd,'.bin'); 
 fprintf(' writing file: %s\n',fnam);
 fid=fopen(fnam,'w',typ); fwrite(fid,var,prec); fclose(fid);
 var=S1*ones(nx,ny);
 fnam=sprintf('%s%i%s','surf_S',S1,'.bin'); 
 fprintf(' writing file: %s\n',fnam);
 fid=fopen(fnam,'w',typ); fwrite(fid,var,prec); fclose(fid);
end

%- initial salinity:
sAvZ=34+zc/zf(end);
delS=1.e-4;
ds=delS*(rand([nx*ny 1])-0.5)*ones(1,nr);
s1=ones(nx*ny,1)*sAvZ+ds; fnam='S.w_2d_noise.bin';
if kwr > 0,
 fprintf(' writing file: %s\n',fnam);
 fid=fopen(fnam,'w',typ); fwrite(fid,s1,prec); fclose(fid);
end


return
