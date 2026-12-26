function [sig,xygp,stnod]=Stresses(ns,nd,ng,nn,nev,np,nel,xy,topo,ug,D)
%--------------------------------------------------------------------------
% Stresses at the Gauss points of every element (sig, with the Gauss point
% coordinates xygp), and nodal stresses (stnod) found by extrapolating the
% Gauss point values to the element nodes and averaging at shared nodes.
%
% Works for 4-noded elements (2x2 rule) and for 8-noded
% elements (3x3 rule). It calls Shapf(xi,eta,nn) and JBMat(xyel,sdv).
%
% The extrapolation is a least-squares fit.
%--------------------------------------------------------------------------
% Gauss point positions and weights
[pgp,wgp]=gausspoints(ng);
% Matrix that extrapolates Gauss point values to the element nodes
exmat=extrapolation(nn,ng,pgp,wgp);
% Initialise stress and Gauss point coordinate arrays
sig=zeros(nd+ns,nel*ng);
xygp=zeros(nd,nel*ng);
ue=zeros(nev,1);
nap=zeros(np,1);
stnod=zeros(np,nd+ns);
sge=zeros(ng,nd+ns);
% Initialise global Gauss point counter
lgp=0;
% Loop over all elements
for iel=1:nel
%   Extract element nodal coordinates
    xyel=xy(topo(iel,1:nn),1:nd);
%   Extract element nodal displacements
    for in=1:nn
%       Count the number of appearances of each node
        nap(topo(iel,in))=nap(topo(iel,in))+1;
        for id=1:nd
            ie=(in-1)*nd+id;
            ig=(topo(iel,in)-1)*nd+id;
            ue(ie)=ug(ig);
        end
    end
%   Loop over Gauss points
    for ig=1:ng
        lgp=lgp+1;
        xi=pgp(ig,1) ; eta=pgp(ig,2);
        [shp,sdv]=Shapf(xi,eta,nn);
        [B,~]=JBMat(xyel,sdv);
        stn=B*ue;                  % Cartesian strains
        str=D*stn;                 % Cartesian stresses
        [prs,~]=prince(str);       % Principal stresses
        sge(ig,1:ns)=str(1:ns);    % Record Gauss point stresses for extrapolation
        sge(ig,ns+1:ns+nd)=prs;
        sig(1:ns,lgp)=str(1:ns);   % Record stresses in global array
        sig(ns+1:ns+nd,lgp)=prs;   % Record principal stresses in global array
        xygp(:,lgp)=shp*xyel;      % Compute Gauss point coordinates
    end
%   Extrapolate each stress component to the element nodes
    stre=exmat*sge;
%   Add to the global nodal array
    for in=1:nn
        stnod(topo(iel,in),:)=stnod(topo(iel,in),:)+stre(in,:);
    end
end
% Average the nodal stresses
for ip=1:np
    stnod(ip,:)=stnod(ip,:)/nap(ip);
end

%--------------------------------------------------------------------------
function [pgp,wgp]=gausspoints(ng)
% Gauss point positions pgp(1:ng,1:2) and weights wgp(1:ng)
if ng==4                           % 2x2 rule
    c=0.577350269189626;
    pgp=[-c -c ; c -c ; c c ; -c c];
    wgp(1:4)=1.0;
elseif ng==9                       % 3x3 rule
    c=0.774596669241483 ; p=[-c 0 c] ; w=[5 8 5]/9;
    pgp=zeros(9,2) ; wgp=zeros(1,9) ; ig=0;
    for j=1:3
        for i=1:3
            ig=ig+1;
            pgp(ig,:)=[p(i) p(j)];
            wgp(ig)=w(i)*w(j);
        end
    end
else
    error('Stresses: ng must be 4 or 9')
end

%--------------------------------------------------------------------------
function exmat=extrapolation(nn,ng,pgp,wgp)
% Extrapolation matrix: (nodal values) = exmat * (Gauss point values)
% Least-squares fit, with the
% Jacobian determinant taken as constant:
%    M*sn = P*sgp,   M = sum_g w_g N_g' N_g,   P(:,g) = w_g N_g'
if nn==8 && ng==4
%   Four Gauss point values cannot fix eight nodal values: extrapolate to
%   the corners as for the 4-noded element, and give each mid-side node the
%   mean of its two corners
    ex4=extrapolation(4,4,pgp,wgp);
    exmat=zeros(8,4);
    exmat([1 3 5 7],:)=ex4;
    exmat(2,:)=0.5*(ex4(1,:)+ex4(2,:));
    exmat(4,:)=0.5*(ex4(2,:)+ex4(3,:));
    exmat(6,:)=0.5*(ex4(3,:)+ex4(4,:));
    exmat(8,:)=0.5*(ex4(4,:)+ex4(1,:));
    return
end
M=zeros(nn,nn) ; P=zeros(nn,ng);
for ig=1:ng
    shp=Shapf(pgp(ig,1),pgp(ig,2),nn);
    M=M+wgp(ig)*(shp'*shp);
    P(:,ig)=wgp(ig)*shp';
end
exmat=M\P;
