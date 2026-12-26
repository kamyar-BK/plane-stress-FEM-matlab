function fecontour(nn,nd,np,nel,xy,xylim,topo,ug,stnod,iopts)
%--------------------------------------------------------------------------
% Plot the contours of requested variables
%
% Works for 4-noded and 8-noded elements. The variable
% is interpolated inside each element from its nodal values with the
% element shape functions, so it calls Shapf(xi,eta,nn).
%
% fecontour(...,stnod)        asks which variables to plot
% fecontour(...,stnod,iopts)  plots the variables listed in iopts, e.g.
%                             [2 4] for uy and sig-yy, without asking
%     1=ux 2=uy 3=sxx 4=syy 5=sxy 6=princ1 7=princ2
%--------------------------------------------------------------------------
% Initialise nodal contour array
vb(1:np)=0.0; vbnod(1:nn)=0.0; xco(1:4)=0.0 ; yco(1:4)=0.0;
if nargin<10
    nplot=input('\nHow many contour plots are required ---> ');
    fprintf('\n');
    iopts=zeros(1,nplot);
else
    nplot=length(iopts);
end
pname=['ux    ' ;'uy    ' ;'sig-xx'; 'sig-yy' ;'sig-xy' ;'p max ' ;'p min ' ];
for iplot=1:nplot
%   Check which variable is to be plotted
if nargin<10
    iopts(iplot)=input('1=ux 2=uy 3=sxx 4=syy 5=sxy 6=princ1 7=princ2 --> ');
end
iopt=iopts(iplot);
%   Plotting box
scrsz = get(0,'ScreenSize');
bsz=max([xylim(3)-xylim(1) xylim(4)-xylim(2)]) ; % plot box size=max(Dx,Dy)
fig=figure('Position',[scrsz(3)/5 scrsz(4)/5 scrsz(3)/1.7 scrsz(4)/1.7],'Color','w');
try theme(fig,'light') ; catch ; end     % white background in recent versions of MATLAB
% Number of sub-divisions in each direction within an element
ndivn=5 ;
%   Extract variable
if iopt<3
    for i=1:np
        vb(i)=ug((i-1)*nd+iopt);
    end
else
    for ip=1:np
        vb(ip)=stnod(ip,iopt-2);
    end
end
%   Find limits and set contours
vmax=max(vb) ; vmin=min(vb);
%   Contour colours
ired=1.0 ; igrn=+0.0 ; iblu=+0.0; ncontour=21; nival=ncontour-1;
colrs=zeros(ncontour,3);
colrs(1,:)=[ired,igrn,iblu];
for i=2:(nival/2)+1
    ired=ired-2/nival ; igrn=igrn+2/nival;
    colrs(i,:)=[ired,igrn,iblu];
end
for i=(nival/2)+2:ncontour
    iblu=iblu+2/nival ; igrn=igrn-2/nival;
    colrs(i,:)=[ired,igrn,iblu];
end
colrs=min(max(colrs,0),1);
bsz=1.25*bsz ;              % add margin
%   Centre of mesh
xcen=0.5*(xylim(1)+xylim(3)) ; ycen=0.5*(xylim(2)+xylim(4)) ;
%   plot background box
xb=[xcen-bsz*0.45 xcen+bsz*0.55] ; yb=[ycen-bsz/2 ycen+bsz/2] ;
rect=[xb(1) yb(1) ; xb(2) yb(1) ; xb(2) yb(2) ; xb(1) yb(2)];
C=[1 1 1] ;             % Set background colour
patch(rect(:,1),rect(:,2),C,'edgecolor',C);
axis equal ; axis off
de=2.0/ndivn;
%   Loop elements
for iel=1:nel
%   Element nodal coordinates
   xyel=xy(topo(iel,1:nn),1:nd);
%   Element nodal values of variable being plotted
   for in=1:nn
     vbnod(in)=vb(topo(iel,in));
   end
%  loop eta regions
    for iy=1:ndivn
       yy=double(iy);
%      eta at centre of region, and either side of sub-region
       etc=-1.0+(yy-0.5)*de; etai=-1.0+(yy-1)*de ; etaj=etai+de;
       for ix=1:ndivn
          xx=double(ix);
%         xi at centre of region, and either side of sub-region
          exc=-1.0+(xx-0.5)*de; exii=-1.0+(xx-1)*de ; exij=exii+de;
          exicrn=[exii exij exij exii];  etcrn=[etai etai etaj etaj];
%         Interpolate variable at centre of region to be plotted
          [shp,~]=Shapf(exc,etc,nn);
          vbcur=shp*vbnod';
%         Get x and y coordinates of four corners
          for k=1:4
             [shp,~]=Shapf(exicrn(k),etcrn(k),nn);
             xco(k)=shp*xyel(:,1) ; yco(k)=shp*xyel(:,2);
          end
%         Set colour
          if vbcur<vmin; vbcur=vmin; end
          kol=int32(1.0+(nival*(vbcur-vmin))/((vmax-vmin)+1.0e-12));
          if kol>nival+1 ; kol=nival+1 ; end
%         Plot patch
          col=colrs(kol,:);
          patch(xco,yco,col,'edgecolor',col) ;
       end
    end
end
% Write contours
x1=xcen+bsz*0.52 ; x2=xcen+bsz*0.55;
xpos=x1 ; ypos=ycen+bsz*0.53 ;
text(xpos,ypos,pname(iopt,1:6),'fontsize',10,'color','k') ;
x=[x1 x2 x2 x1];
dy=bsz*0.9/ncontour;
for i=1:ncontour
    vbcur=vmin+((i-1)/nival)*(vmax-vmin);
    col=colrs(i,:);
    y1=(ycen-bsz*0.45)+dy*i ; y2=y1+dy;
    y=[y1 y1 y2 y2];
    patch(x,y,col);
    text(mean(x2*1.01),y1,num2str(vbcur,'%8.3e\n'),'fontsize',8,'color','k') ;
end
end
