% PLANE STRESS FINITE ELEMENT CODE.
clear ; clc ; close('all')
% Read data file and set local and global variables
[nd,ns,nn,nev,ng,nel,np,nf,ntv,ngt,topo,xy,E,nu,t,xylim,nof,ifp,pre,fxy,ofile]=Readat;
% Plot the mesh
plotmesh(nel,nn,topo,xy,xylim)
% Compute D-matrix
D=Dmatx(E,nu);
% Form stiffness matrix
Kg=Kgmatx(nel,ntv,nn,nd,nev,ng,topo,xy,D,t);
% Apply boundary conditions
[rhsm,Kgm]=BoundC(ntv,nd,nf,nof,ifp,pre,Kg,fxy);
% Solve equations
ug=Kgm\rhsm';
% Compute stresses at Gauss points for all elements (and extrapolated nodal stresses)
[sig,xygp,stnod]=Stresses(ns,nd,ng,nn,nev,np,nel,xy,topo,ug,D);
% Output the results
Output(ofile,ng,nd,np,nel,ug,sig,xygp,stnod)
fclose(ofile);
% Plot deformed mesh
plotdmesh(np,nel,nn,nd,topo,xy,xylim,ug)
% Plot contours
fecontour(nn,nd,np,nel,xy,xylim,topo,ug,stnod)
