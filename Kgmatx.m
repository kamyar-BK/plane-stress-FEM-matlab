function Kg=Kgmatx(nel,ntv,nn,nd,nev,ng,topo,xy,D,t)
%--------------------------------------------------------------------------
% Form the (full) global stiffness matrix. Works for any number of nodes
% per element.
%--------------------------------------------------------------------------
Kg=zeros(ntv,ntv);
% Loop elements
for iel=1:nel
%   Extract element nodal coordinates
    xyel=xy(topo(iel,1:nn),1:nd);
%   Compute the current element stiffness matrix
    Ke=Ematx(nev,ng,xyel,D,t);
%   Add it into the global matrix
    for in=1:nn
        for id=1:nd
            ie=(in-1)*nd+id;
            ig=(topo(iel,in)-1)*nd+id;
            for jn=1:nn
                for jd=1:nd
                    je=(jn-1)*nd+jd;
                    jg=(topo(iel,jn)-1)*nd+jd;
                    Kg(ig,jg)=Kg(ig,jg)+Ke(ie,je);
                end
            end
        end
    end
end
