function Ke=Ematx(nev,ng,xyel,D,t)
%--------------------------------------------------------------------------
% Element stiffness matrix by Gauss quadrature
%
% 4-noded quadrilateral with the 2x2 rule (ng=4).
% 8-noded quadrilateral with the 3x3 rule (ng=9).
% (Readat sets ng=9 for a mesh of 8-noded elements.)
%--------------------------------------------------------------------------
nn=nev/2;                 % number of nodes per element
if ng~=4 || nn~=4
    Ke(1:nev,1:nev)=0.0;
    % Set Gauss point positions and weights
    c = -sqrt(3/5);
    pgp=[-c -c ; c -c ; c c ; -c c; 0 -c;...
        c 0; 0 c; -c 0; 0 0];
    wgp(1:ng)=[25/81 25/81 25/81 25/81 ...
               40/81 40/81 40/81 40/81 64/81];
    % Gaussian integration loop
    for ig=1:ng
        xi=pgp(ig,1) ; eta=pgp(ig,2);
        [~,sdv]=Shapf(xi,eta,nn);
        [B,detJ]=JBMat(xyel,sdv);
        dv=wgp(ig)*detJ*t;
        Ke=Ke+B'*D*B*dv;
    end
elseif ng==4 || nn==4
    Ke(1:nev,1:nev)=0.0;
    % Set Gauss point positions and weights
    c=0.577350269189626;
    pgp=[-c -c ; c -c ; c c ; -c c] ;
    wgp(1:ng)=1.0 ;
    % Gaussian integration loop
    for ig=1:ng
        xi=pgp(ig,1) ; eta=pgp(ig,2);
        [~,sdv]=Shapf(xi,eta,nn);
        [B,detJ]=JBMat(xyel,sdv);
        dv=wgp(ig)*detJ*t;
        Ke=Ke+B'*D*B*dv;
    end
else
    error('Ematx: only the 4 & 8-noded element has been written so far')
end