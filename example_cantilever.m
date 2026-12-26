% EXAMPLE_CANTILEVER  Template for setting up your own problem.
% Makes a mesh of 8-noded elements for a cantilever with a load at its tip
% and writes Data/cantilever.dat. Then run FEProg and type: cantilever
%
% To adapt it, change the four numbered steps. Any consistent set of units
% works; N and mm are used here, so stresses are in N/mm2.
clear
addpath('Data')
% 1. Dimensions, material and mesh
L=1000 ; H=100 ; t=10;                 % length, depth, thickness
E=200000 ; nu=0.3;
nx=20 ; ny=2;                          % elements along and through the depth
P=-1000;                               % total tip load (negative = down)
% 2. Nodes and elements. Number the points of a fine grid, leaving out the
%    centre point of each element, which an 8-noded element does not have
id=zeros(2*nx+1,2*ny+1) ; xy=[];
for j=1:2*ny+1
    for i=1:2*nx+1
        if mod(i,2)==1 || mod(j,2)==1
            xy(end+1,:)=[(i-1)*L/(2*nx) (j-1)*H/(2*ny)]; %#ok<SAGROW>
            id(i,j)=size(xy,1);
        end
    end
end
topo=zeros(nx*ny,8) ; iel=0;
for b=1:ny
    for a=1:nx
        i=2*a-1 ; j=2*b-1 ; iel=iel+1; % anticlockwise: corner, mid-side, ...
        topo(iel,:)=[id(i,j) id(i+1,j) id(i+2,j) id(i+2,j+1) ...
                     id(i+2,j+2) id(i+1,j+2) id(i,j+2) id(i,j+1)];
    end
end
% 3. Supports: [node fix_x fix_y value_x value_y]. Here x=0 is fully fixed
left=find(xy(:,1)==0) ; n=numel(left);
fix=[left ones(n,2) zeros(n,2)];
% 4. Loads: [node Px Py]. A uniform load on the edge of an 8-noded element
%    is shared 1/6, 2/3, 1/6 between its corner, mid-side and corner nodes
tip=id(end,:)' ; Py=zeros(numel(tip),1);
for k=1:2:numel(tip)-2
    Py(k:k+2)=Py(k:k+2)+P/ny*[1/6 ; 2/3 ; 1/6];
end
loads=[tip zeros(numel(tip),1) Py];
writedat('cantilever','Cantilever with tip load',topo,xy,E,nu,t,fix,loads);
% Beam theory, to compare with the results in Data/cantilever.out
I=t*H^3/12 ; G=E/(2*(1+nu));
fprintf('Tip node (mid-depth)         : %d\n',id(end,ny+1))
fprintf('Beam theory tip deflection   : %.4f\n',P*L^3/(3*E*I)+P*L/(5/6*G*t*H))
fprintf('Beam theory stress at x=L/2  : +/- %.3f\n',abs(P)*(L/2)*(H/2)/I)
fprintf('Top node at x=L/2            : %d\n',id(nx+1,end))
