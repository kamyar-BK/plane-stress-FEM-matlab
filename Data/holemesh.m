function [xy,topo,edge]=holemesh(R,W,L,nt,nr,ny,bias,nn)
%--------------------------------------------------------------------------
% Mesh of one quarter of a rectangular plate with a central circular hole
%
% The quarter modelled is 0<=x<=W, 0<=y<=L, with the centre of the hole at
% the origin, so the full plate is 2W wide and 2L long (L must be greater
% than W). The mesh is in two parts:
%   part A  the square 0<=y<=W round the hole: nt elements round the
%           quarter circle (nt must be even) by nr elements between the
%           hole and the outer edges of the square
%   part B  the rectangle W<=y<=L: nt/2 elements across by ny elements up
%
% [xy,topo,edge]=holemesh(R,W,L,nt,nr,ny,bias,nn)
%   R      radius of the hole
%   W,L    half-width and half-length of the plate
%   nt     number of elements round the quarter circle (even)
%   nr     number of elements between the hole and the edge of part A
%   ny     number of elements in the y direction in part B
%   bias   length of the outermost element of the nr divided by the length
%          of the innermost (1 = equal lengths; more than 1 puts smaller
%          elements next to the hole)
%   nn     nodes per element: 4 or 8
%
%   xy     node coordinates (np x 2)
%   topo   element node numbers (nel x nn), anticlockwise; for nn=8 in the
%          order (corner, mid-side, corner, ...)
%   edge   lists of the node numbers along each edge of the quarter plate,
%          in order along the edge:
%            edge.hole   the hole, from (R,0) to (0,R)
%            edge.symy   y=0, from (R,0) to (W,0)
%            edge.symx   x=0, from (0,R) to (0,L)
%            edge.side   x=W, from (W,0) to (W,L)
%            edge.top    y=L, from (0,L) to (W,L)
%          For nn=8 these lists include the mid-side nodes.
%
% For nn=8 the mid-side nodes on the hole lie on the circle, so the element
% edges there are curved; all other mid-side nodes are at the middle of
% straight edges.
%--------------------------------------------------------------------------
if mod(nt,2)~=0 ; error('holemesh: nt must be even') ; end
if nn~=4 && nn~=8 ; error('holemesh: nn must be 4 or 8') ; end
if L<=W || R>=W ; error('holemesh: need R < W < L') ; end
% Positions (0 to 1) of the corner nodes between the hole and the outer edge
if nr>1
    rat=bias^(1/(nr-1));
else
    rat=1;
end
len=rat.^(0:nr-1) ; s=[0 cumsum(len)]/sum(len);
% --- Part A. Fine grid of points: i=1..2nr+1 outwards, j=1..2nt+1 round
ma=2*nr+1 ; na=2*nt+1 ; ida=zeros(ma,na) ; np=0;
xy=zeros(ma*na+(nt+1)*(2*ny+1),2);
hole=@(j) R*[cos(0.5*pi*(j-1)/(2*nt)) sin(0.5*pi*(j-1)/(2*nt))];
for j=1:2:na                                   % corner nodes
    if j<=nt+1
        outer=[W W*(j-1)/nt];
    else
        outer=[W*(2*nt+1-j)/nt W];
    end
    for i=1:2:ma
        np=np+1 ; ida(i,j)=np;
        xy(np,:)=hole(j)+s((i+1)/2)*(outer-hole(j));
    end
end
if nn==8                                       % mid-side nodes
    for j=1:2:na
        for i=2:2:ma
            np=np+1 ; ida(i,j)=np;
            xy(np,:)=0.5*(xy(ida(i-1,j),:)+xy(ida(i+1,j),:));
        end
    end
    for j=2:2:na
        for i=1:2:ma
            np=np+1 ; ida(i,j)=np;
            if i==1
                xy(np,:)=hole(j);              % on the circle
            else
                xy(np,:)=0.5*(xy(ida(i,j-1),:)+xy(ida(i,j+1),:));
            end
        end
    end
end
% --- Part B. Fine grid: c=1..nt+1 across (x=0 to W), r=1..2ny+1 up
mb=nt+1 ; nb=2*ny+1 ; idb=zeros(mb,nb);
for c=1:mb
    idb(c,1)=ida(ma,2*nt+2-c);                 % shared with the top of part A
end
for r=2:nb
    for c=1:mb
        iscorner=mod(c,2)==1 && mod(r,2)==1;
        ismid=xor(mod(c,2)==1,mod(r,2)==1);
        if iscorner || (nn==8 && ismid)
            np=np+1 ; idb(c,r)=np;
            xy(np,:)=[W*(c-1)/nt  W+(L-W)*(r-1)/(2*ny)];
        end
    end
end
xy=xy(1:np,:);
% --- Element topology
nel=nt*nr+(nt/2)*ny ; topo=zeros(nel,nn) ; iel=0;
for b=1:nt
    for a=1:nr
        iel=iel+1 ; i=2*a-1 ; j=2*b-1;
        topo(iel,:)=quad(ida,i,j,nn);
    end
end
for r=1:ny
    for c=1:nt/2
        iel=iel+1;
        topo(iel,:)=quad(idb,2*c-1,2*r-1,nn);
    end
end
% --- Edge node lists
nz=@(v) v(v>0);
edge.hole=nz(ida(1,:))';
edge.symy=nz(ida(:,1));
edge.symx=[nz(ida(:,na)) ; nz(idb(1,2:nb))'];
edge.side=[nz(ida(ma,1:nt+1))' ; nz(idb(mb,2:nb))'];
edge.top=nz(idb(:,nb));
end

function nodes=quad(id,i,j,nn)
% Node numbers of the element whose first corner is at (i,j) of the grid
if nn==4
    nodes=[id(i,j) id(i+2,j) id(i+2,j+2) id(i,j+2)];
else
    nodes=[id(i,j) id(i+1,j) id(i+2,j) id(i+2,j+1) ...
           id(i+2,j+2) id(i+1,j+2) id(i,j+2) id(i,j+1)];
end
end
