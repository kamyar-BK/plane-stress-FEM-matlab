% MESH GENERATOR for the plate with a hole.
% Makes a mesh of one quarter of the plate, plots it, and writes a data
% file into the folder Data, ready to be read by FEProg. The
% boundary conditions and the loads are set below.
% It uses the functions holemesh and writedat, which are kept in the folder
% Data.
clear ; close('all')
addpath('Data')
% Dimensions and material
R=36 ; W=100 ; L=200;                  % hole radius, half-width, half-length
E=70000 ; nu=0.3 ; t=5;
% Mesh controls (explained in Data/holemesh.m). Increase nt, nr and ny for
% a finer mesh.
nt=8 ; nr=8 ; ny=8 ; bias=1;
nn=8;                                  % nodes per element: 4 or 8
[xy,topo,edge]=holemesh(R,W,L,nt,nr,ny,bias,nn);
% Look at the mesh
xylim=[min(xy(:,1)) min(xy(:,2)) max(xy(:,1)) max(xy(:,2))];
plotmesh(size(topo,1),nn,topo,xy,xylim)
% Fixed nodes: one row for each fixed node, [node ifx ify prex prey].
% edge.symx, edge.symy, edge.hole, edge.side and edge.top list the nodes
% on each edge of the quarter plate.
% Symmetry: x=0 edge -> ux=0 ; y=0 edge -> uy=0
n1=length(edge.symx) ; n2=length(edge.symy);
fix=[edge.symx(:) ones(n1,1)  zeros(n1,1) zeros(n1,2) ;
     edge.symy(:) zeros(n2,1) ones(n2,1)  zeros(n2,2)];
% Loaded nodes: one row for each loaded node, [node Px Py]
% Uniform stress sig on the top edge (y=L) -> force sig*t*l per element edge
sig=50;                                % applied stress (N/mm2)
top=edge.top(:) ; Py=zeros(length(top),1);
if nn==4                               % 1/2 to each end node
    for k=1:length(top)-1
        l=abs(xy(top(k+1),1)-xy(top(k),1));
        Py(k:k+1)=Py(k:k+1)+sig*t*l*[1/2 ; 1/2];
    end
else                                   % 1/6 corner, 2/3 mid-side, 1/6 corner
    for k=1:2:length(top)-2
        l=abs(xy(top(k+2),1)-xy(top(k),1));
        Py(k:k+2)=Py(k:k+2)+sig*t*l*[1/6 ; 2/3 ; 1/6];
    end
end
loads=[top zeros(length(top),1) Py];
% Write Data/mymesh.dat, ready to be read by FEProg
writedat('mymesh','Quarter plate with hole',topo,xy,E,nu,t,fix,loads);