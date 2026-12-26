function [prs,alpha] = prince(str)
%--------------------------------------------------------------------------
%   Compute principal stresses and angle
%   str=(sigma_xx,sigma_yy,tau_xy), alpha is in radians
%--------------------------------------------------------------------------
small=1.0e-10;
%   Compute principal stresses
fac=sqrt(((str(1)-str(2))/2.0)^2+str(3)^2);
smean=(str(1)+str(2))/2.0;
prs(1)=smean+fac;
prs(2)=smean-fac;
%   Compute angle of principal axis, checking for zero divide
stest=abs(str(2)-str(1));
if stest>small
    alpha=0.5*atan(2.0*str(3)/(str(1)-str(2)));
else        % Set angle to that for pure shear i.e. pi/4
    alpha=pi/4;
end
