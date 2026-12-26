function [rhsm,Kgm]=BoundC(ntv,nd,nf,nof,ifp,pre,Kg,fxy)
%--------------------------------------------------------------------------
% Apply boundary conditions: for each fixed degree of freedom
% modify the right-hand side, zero the row and column, and keep the
% diagonal term. Written with whole rows and columns, which is quicker
% than looping over every term.
%--------------------------------------------------------------------------
rhsm=fxy(1:ntv); Kgm=Kg;
% List the fixed degrees of freedom and their prescribed values
nfd=0 ; igf=zeros(1,nf*nd) ; prf=zeros(1,nf*nd);
for iv=1:nf
    for id=1:nd
        if ifp(iv,id)~=0
            nfd=nfd+1;
            igf(nfd)=(nof(iv)-1)*nd+id;
            prf(nfd)=pre(iv,id);
        end
    end
end
igf=igf(1:nfd) ; prf=prf(1:nfd);
% Modify the right-hand side for the prescribed displacements
rhsm=rhsm-(Kg(:,igf)*prf')';
% Zero the rows and columns, then restore the diagonal terms
Kgm(igf,:)=0.0 ; Kgm(:,igf)=0.0;
for k=1:nfd
    ig=igf(k);
    Kgm(ig,ig)=Kg(ig,ig);
    rhsm(ig)=prf(k)*Kg(ig,ig);
end
