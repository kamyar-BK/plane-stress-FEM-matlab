function plotmesh(nel,nn,topo,xy,xylim,numbers)
%--------------------------------------------------------------------------
% Plot the finite element mesh, with the element numbers (blue) and the
% node numbers (black)
%
% Works for 4-noded and 8-noded elements, provided
% that the nodes of each element are listed anticlockwise round the
% element (corner, mid-side, corner, ... for the 8-noded element). The curved edges of an
% 8-noded element are drawn as two straight lines. The numbers are written
% smaller as the mesh gets finer: zoom in to read them.
%
% plotmesh(nel,nn,topo,xy,xylim)         mesh with numbers
% plotmesh(nel,nn,topo,xy,xylim,false)   mesh only (quicker for a very
%                                        fine mesh)
%--------------------------------------------------------------------------
if nargin<6
    numbers=true;
end
scrsz = get(0,'ScreenSize');
bsz=max([xylim(3)-xylim(1) xylim(4)-xylim(2)]) ; % plot box size=max(Dx,Dy)
fig=figure('Position',[scrsz(3)/5 scrsz(4)/5 scrsz(3)/1.5 scrsz(4)/1.5],'Color','w');
try theme(fig,'light') ; catch ; end     % white background in recent versions of MATLAB
bsz=1.05*bsz ;              % add margin
%   Centre of mesh
xcen=0.5*(xylim(1)+xylim(3)) ; ycen=0.5*(xylim(2)+xylim(4)) ;
%   Plot background box
xb=[xcen-bsz/2 xcen+bsz/2] ; yb=[ycen-bsz/2 ycen+bsz/2] ;
rect=[xb(1) yb(1) ; xb(2) yb(1) ; xb(2) yb(2) ; xb(1) yb(2)];
C=[1 1 1] ;             % Set background colour
patch(rect(:,1),rect(:,2),C,'edgecolor',C);
axis equal ; axis off
%   Size of the numbers: 12 point for a coarse mesh, smaller for a fine one
fs=max(5,min(12,round(12*sqrt(40/double(nel)))));
%   Plot elements
C=[0.9 1.0 0.9] ;       % Set colour using RGB cube
x=zeros(1,nn) ; y=zeros(1,nn);
for iel=1:nel
    x(1:nn)=xy(topo(iel,1:nn),1) ;
    y(1:nn)=xy(topo(iel,1:nn),2) ;
    patch(x,y,C) ;      % plot element
    if numbers
        text(mean(x),mean(y),num2str(iel),'fontsize',fs,'color','b', ...
             'HorizontalAlignment','center') ;                  % element number
    end
end
%   Write each node number once, just above and to the right of the node
if numbers
    for ip=1:size(xy,1)
        text(xy(ip,1),xy(ip,2),[' ' num2str(ip)],'fontsize',max(fs-1,5),'color','k', ...
             'VerticalAlignment','bottom') ;                    % node number
    end
end
