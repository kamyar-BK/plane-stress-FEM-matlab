function plotdmesh(np,nel,nn,nd,topo,xy,xylim,ug,dmagn)
%--------------------------------------------------------------------------
% Plot the deformed mesh
%
% plotdmesh(...,ug)        asks for the magnification factor
% plotdmesh(...,ug,dmagn)  uses the magnification factor dmagn
%--------------------------------------------------------------------------
%   Get required magnification factor
if nargin<9
    dmagn=input('Type in magnification factor ---> ');
end
%   Compute deformed coordinates
dxy=zeros(np,nd);
for ip=1:np
    for id=1:nd
        ig=(ip-1)*nd+id;
        dxy(ip,id)=xy(ip,id)+dmagn*ug(ig);
    end
end
%   Plot deformed mesh
plotmesh(nel,nn,topo,dxy,xylim);
