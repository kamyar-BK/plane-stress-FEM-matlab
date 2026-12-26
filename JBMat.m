function [B,detJ]=JBMat(xyel,sdv)
%--------------------------------------------------------------------------
% Jacobian determinant and B-matrix
%
% 4-noded quadrilateral.
% 8-noded quadrilateral.
%--------------------------------------------------------------------------
if size(sdv,2)==4
    % Jacobian, its determinant and inverse
    J=sdv*xyel;
    detJ=det(J);
    Ji=inv(J);
    % Cartesian derivatives
    sd=Ji*sdv;
    % B-matrix
    B(1:3,1:8)= ...
    [sd(1,1)    0     sd(1,2)    0     sd(1,3)    0     sd(1,4)    0     ;
        0    sd(2,1)    0     sd(2,2)    0     sd(2,3)     0    sd(2,4)  ;
     sd(2,1) sd(1,1)  sd(2,2) sd(1,2)  sd(2,3) sd(1,3)  sd(2,4) sd(1,4) ];
elseif size(sdv,2)==8
    J=sdv*xyel;
    detJ=det(J);
    Ji=inv(J);
    % Cartesian derivatives
    sd=Ji*sdv;
    % B-matrix
    B(1:3,1:16)= ...
    [sd(1,1)     0     sd(1,2)    0     sd(1,3)    0     sd(1,4)    0    ...
     sd(1,5)     0     sd(1,6)    0     sd(1,7)    0     sd(1,8)    0;
        0    sd(2,1)    0     sd(2,2)    0     sd(2,3)     0    sd(2,4) ...
        0    sd(2,5)    0     sd(2,6)    0     sd(2,7)     0    sd(2,8);
     sd(2,1) sd(1,1)  sd(2,2) sd(1,2)  sd(2,3) sd(1,3)  sd(2,4) sd(1,4) ...
     sd(2,5) sd(1,5)  sd(2,6) sd(1,6)  sd(2,7) sd(1,7)  sd(2,8) sd(1,8)];
else
    error('JBMat: nn must be 4 or 8')
end
