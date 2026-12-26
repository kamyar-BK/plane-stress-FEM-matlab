function [nd,ns,nn,nev,ng,nel,np,nf,ntv,ngt,topo,xy,E,nu,t,xylim,nof,ifp,pre,fxy,ofile]=Readat(name)
%--------------------------------------------------------------------------
% Read and echo data and set key control variables
%
% The form of the data file is given in README.md. Each topology line may
% hold either 4 or 8 node numbers. The number of nodes per element, nn, is found from the first
% topology line, so the same program reads meshes of 4-noded and of
% 8-noded elements. All the elements of a mesh must be of the same type.
%
% Readat          asks for the name of the data file
% Readat('name')  reads Data/name.dat without asking
%--------------------------------------------------------------------------
% Set number of dimensions and stress components
nd=2; ns=3;
%   Set path to data file
if nargin<1
    name=input('input mesh file name (no extension, data should be *.dat) --> ','s');
end
iname=fullfile('Data',[name '.dat']);  % Input file should have an extension .dat
oname=fullfile('Data',[name '.out']);  % Output file should have an extension .out
ifile=fopen(iname);
if ifile<0
    error('Readat: cannot open the data file %s',iname)
end
ofile=fopen(oname,'wt');
%   ofile=1 ; % Write to screen option
%   Read title
titl=nextline(ifile);
fprintf(ofile,'Title : %s',strtrim(titl));
%   Read control parameters
nin=sscanf(nextline(ifile),'%d')';
np=nin(1); nel=nin(2); nf=nin(3); npl=nin(4);
%   Read the first topology line to find the number of nodes per element
lin=sscanf(nextline(ifile),'%d')';
nn=length(lin)-1;
if nn~=4 && nn~=8
    error('Readat: each topology line must hold an element number and 4 or 8 node numbers')
end
nev=nn*nd;
%   Number of Gauss points per element: 2x2 rule for the 4-noded element,
%   3x3 rule for the 8-noded element
if nn==4
    ng=4;
else
    ng=9;
end
fprintf(ofile,'\n\nControl data \n');
fprintf(ofile,'Number of nodal points =  %4i\n',np);
fprintf(ofile,'Number of elements     =  %4i\n',nel);
fprintf(ofile,'Number of fixed nodes  =  %4i\n',nf);
fprintf(ofile,'Number of loaded nodes =  %4i\n',npl);
fprintf(ofile,'Nodes per element      =  %4i\n',nn);
fprintf(ofile,'Gauss points per elem. =  %4i\n',ng);
ntv=np*nd;     % Total number of degrees of freedom
ngt=nel*ng;    % Total number of Gauss points in mesh
% Initialise various arrays
topo=zeros(nel,nn); xy=zeros(np,nd); fxy(1:ntv)=0.0;
nof(1:nf)=0 ; ifp=zeros(nf,nd) ; pre=zeros(nf,nd) ;
%   Read and echo element topology
fprintf(ofile,'\nElem      Nodes\n');
for iel=1:nel
    if iel>1
        lin=sscanf(nextline(ifile),'%d')';
    end
    if length(lin)~=nn+1
        error('Readat: topology line %i does not hold %i node numbers',iel,nn)
    end
    jel=lin(1);
    topo(jel,1:nn)=lin(2:nn+1);
    fprintf(ofile,'%4i    ',jel); fprintf(ofile,' %5i',topo(jel,:)); fprintf(ofile,'\n');
end
%   Read coordinates
fprintf(ofile,'\nNode      Coords\n');
for i=1:np
    lin=sscanf(nextline(ifile),'%f')';
    ip=lin(1); xy(ip,1)=lin(2); xy(ip,2)=lin(3);
    fprintf(ofile,'%4i   %10.4f  %10.4f\n', ip,xy(ip,:) );
end
%   Set max and min coords
xylim=[min(xy(:,1)) min(xy(:,2)) max(xy(:,1)) max(xy(:,2))];
%   Material properties
fprintf(ofile,'\nMaterial properties\n');
fprintf(ofile,'Young      Poiss    Thick\n');
lin=sscanf(nextline(ifile),'%f')';
E=lin(1) ; nu=lin(2) ; t=lin(3);
fprintf(ofile,'%9.2f  %4.3f  %8.3f\n',E,nu,t)  ;
%   Fixed and prescribed nodes
fprintf(ofile,'\nNode   Codes   Prescribed values\n');
for i=1:nf
    lin=sscanf(nextline(ifile),'%f')';
    nof(i)=lin(1) ;
    ifp(i,1)=lin(2) ; ifp(i,2)=lin(3);
    pre(i,1)=lin(4) ; pre(i,2)=lin(5);
    fprintf(ofile,'%4i   %2i %2i   %8.5f %8.5f  \n', ...
        nof(i),ifp(i,1:nd),pre(i,1:nd));
end
%   Read nodal loads and put them in the force array
fprintf(ofile,'\nNode       Px         Py\n');
for i=1:npl
    lin=sscanf(nextline(ifile),'%f')';
    ip=lin(1) ; ipx=(ip-1)*nd+1 ; ipy=ipx+1 ;
    fxy(ipx)=lin(2) ; fxy(ipy)=lin(3);
    fprintf(ofile,'%4i   %12.4f  %12.4f\n',ip,fxy(ipx:ipy));
end
fclose(ifile);
end

function lin=nextline(ifile)
% Return the next line of the data file that is not blank
lin='';
while isempty(strtrim(lin))
    lin=fgetl(ifile);
    if ~ischar(lin)
        error('Readat: the end of the data file was reached too early. Check the control line.')
    end
end
end
