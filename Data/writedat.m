function writedat(name,titl,topo,xy,E,nu,t,fix,loads)
%--------------------------------------------------------------------------
% Write a data file Data/name.dat in the form read by Readat
%
% name    file name without extension, e.g. 'mesh1'
% titl    title line (text)
% topo    nel x nn array of element node numbers (nn = 4 or 8)
% xy      np x 2 array of node coordinates
% E,nu,t  Young's modulus, Poisson's ratio, thickness
% fix     one row per fixed node:  [node  ifx  ify  prex  prey]
%         (ifx, ify = 1 fixed or 0 free; prex, prey = prescribed values)
% loads   one row per loaded node: [node  Px  Py]
%--------------------------------------------------------------------------
[nel,nn]=size(topo) ; np=size(xy,1) ; nf=size(fix,1) ; npl=size(loads,1);
if ~exist('Data','dir') ; mkdir('Data') ; end
fid=fopen(fullfile('Data',[name '.dat']),'wt');
fprintf(fid,'%s\n',titl);
fprintf(fid,'%6i %6i %6i %6i\n',np,nel,nf,npl);
for iel=1:nel
    fprintf(fid,'%6i  ',iel); fprintf(fid,' %6i',topo(iel,:)); fprintf(fid,'\n');
end
for ip=1:np
    fprintf(fid,'%6i  %18.10f %18.10f\n',ip,xy(ip,1),xy(ip,2));
end
fprintf(fid,'%14.6f %10.6f %12.6f\n',E,nu,t);
for i=1:nf
    fprintf(fid,'%6i  %2i %2i  %16.8e %16.8e\n',fix(i,1),fix(i,2),fix(i,3),fix(i,4),fix(i,5));
end
for i=1:npl
    fprintf(fid,'%6i  %18.10e %18.10e\n',loads(i,1),loads(i,2),loads(i,3));
end
fclose(fid);
