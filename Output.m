function Output(ofile,ng,nd,np,nel,ug,sig,xygp,stnod)
%--------------------------------------------------------------------------
% Write output to file
%
% Works for any number of Gauss points per element,
% and writes the displacements to six significant figures.
%--------------------------------------------------------------------------
%   Write displacements
fprintf(ofile,'\n\n\nResults');
fprintf(ofile,'\n\nNode       x-disp         y-disp\n');
for ip=1:np
    ig1=(ip-1)*nd+1 ; ig2=ig1+1;
    fprintf(ofile,'%4i   %13.5e  %13.5e\n',ip,ug(ig1:ig2));
end
%   Write stresses
fprintf(ofile,'\nElement stresses\n');
fprintf(ofile,['Elem G.P.    x-coord    y-coord      xx-stres   yy-stres' ...
               '   xy-stres     princ1     princ2\n']);
for iel=1:nel
    for ig=1:ng
        lgp=(iel-1)*ng+ig;
        fprintf(ofile,'%4i  %2i   %9.3f  %9.3f    %10.4f %10.4f %10.4f %10.4f %10.4f\n',...
                iel,ig,xygp(:,lgp),sig(:,lgp));
    end
end
%   Write nodal stresses
fprintf(ofile,'\nNodal stresses\n');
fprintf(ofile,'Node      xx-stres   yy-stres   xy-stres     princ1     princ2\n');
for ip=1:np
   fprintf(ofile,'%4i    %10.4f %10.4f %10.4f %10.4f %10.4f\n', ip,stnod(ip,:));
end
