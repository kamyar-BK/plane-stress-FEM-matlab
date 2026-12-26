% RUN_CHECKS  Verification checks for the plane stress program.
% Run from the folder that holds FEProg.m. Needs no input and draws no plots.
% Every line should end in "ok". Run it again after you change the program.
%
%   1  Shape functions: sum to 1, equal 1 at their own node, derivatives
%   2  Rigid body modes: an unsupported element has exactly 3
%   3  Patch test: a distorted mesh reproduces a constant stress exactly
%   4  Plate with a hole: peak stress against Heywood's formula, and
%      equilibrium of the reactions
function run_checks
addpath('Data')
nbad=0;
for nn=[4 8]
    fprintf('\n%d-noded element\n',nn)
    ng=4+5*(nn==8);
    % --- 1 Shape functions
    if nn==4
        pt=[-1 -1;1 -1;1 1;-1 1];
    else
        pt=[-1 -1;0 -1;1 -1;1 0;1 1;0 1;-1 1;-1 0];
    end
    N=zeros(nn); 
    for i=1:nn ; N(i,:)=Shapf(pt(i,1),pt(i,2),nn); end
    nbad=nbad+report('value 1 at own node, 0 at others',max(max(abs(N-eye(nn)))),1e-12);
    a=0.31 ; b=-0.47 ; h=1e-5;
    [s,sd]=Shapf(a,b,nn);
    nbad=nbad+report('shape functions sum to 1',abs(sum(s)-1),1e-12);
    fd=[Shapf(a+h,b,nn)-Shapf(a-h,b,nn) ; Shapf(a,b+h,nn)-Shapf(a,b-h,nn)]/(2*h);
    nbad=nbad+report('derivatives match finite differences',max(max(abs(sd-fd))),1e-8);
    % --- 2 Rigid body modes
    D=Dmatx(200000,0.3);
    Ke=Ematx(2*nn,ng,pt*10+0.1*pt(:,[2 1]).^2,D,1);
    ev=sort(abs(eig((Ke+Ke')/2)));
    nz=sum(ev<1e-9*ev(end));
    nbad=nbad+report('number of zero-energy modes minus 3',abs(nz-3),0);
    % --- 3 Patch test: 2x2 distorted elements, linear displacement field
    [xy,topo,bn]=patchmesh(nn);
    A=[1e-3 2e-4;-3e-4 5e-4];
    ub=(A*xy(bn,:)')';
    fix=[bn ones(numel(bn),2) ub];
    writedat('check_tmp','Patch test',topo,xy,200000,0.3,1,fix,[1 0 0]);
    [ug,sig,~]=solve('check_tmp');
    ex=D*[A(1,1);A(2,2);A(1,2)+A(2,1)];
    nbad=nbad+report('patch test, relative stress error', ...
        max(max(abs(sig(1:3,:)-ex)))/max(abs(ex)),1e-9);
    % --- 4 Plate with a hole
    R=36 ; W=100 ; L=200 ; t=5 ; s0=50;
    r=R/W ; kt=(2+(1-r)^3)/(1-r);          % Heywood, on the gross stress
    fprintf('  hole: Heywood peak stress %.1f\n',kt*s0)
    fprintf('     nt nr ny     dof    peak  diff %%\n')
    for m=[4 8 16]
        [xy,topo,edge]=holemesh(R,W,L,m,m,m,4,nn);
        n1=numel(edge.symx) ; n2=numel(edge.symy);
        fix=[edge.symx(:) ones(n1,1) zeros(n1,3); ...
             edge.symy(:) zeros(n2,1) ones(n2,1) zeros(n2,2)];
        top=edge.top(:) ; P=zeros(numel(top),1);
        if nn==4 ; w=[1;1]/2 ; st=1 ; else ; w=[1;4;1]/6 ; st=2 ; end
        for k=1:st:numel(top)-st
            q=k:k+st;
            P(q)=P(q)+s0*t*abs(xy(top(k+st),1)-xy(top(k),1))*w;
        end
        writedat('check_tmp','Hole check',topo,xy,70000,0.3,t,fix,[top 0*P P]);
        [ug,~,stnod,Kg,fxy]=solve('check_tmp');
        pk=stnod(edge.hole(1),2);
        fprintf('    %3d%3d%3d %7d %7.1f %7.1f\n',m,m,m,numel(ug),pk,100*(pk/(kt*s0)-1))
    end
    reac=Kg*ug-fxy';
    nbad=nbad+report('vertical equilibrium, relative error', ...
        abs(sum(reac(2:2:end))+s0*t*W)/(s0*t*W),1e-8);
    nbad=nbad+report('peak stress within 5% of Heywood',abs(pk/(kt*s0)-1),0.05);
end
delete(fullfile('Data','check_tmp.*'))
if nbad==0 ; fprintf('\nAll checks passed.\n')
else ; error('run_checks: %d check(s) failed',nbad) ; end
end

function bad=report(name,val,tol)
bad=~(val<=tol);
if bad ; s='FAILED' ; else ; s='ok' ; end
fprintf('  %-42s %9.1e  %s\n',name,val,s)
end

function [ug,sig,stnod,Kg,fxy]=solve(name)
% The same steps as FEProg, without the plots or the output file
[nd,ns,nn,nev,ng,nel,np,nf,ntv,~,topo,xy,E,nu,t,~,nof,ifp,pre,fxy,of]=Readat(name);
fclose(of);
D=Dmatx(E,nu);
Kg=Kgmatx(nel,ntv,nn,nd,nev,ng,topo,xy,D,t);
[rhsm,Kgm]=BoundC(ntv,nd,nf,nof,ifp,pre,Kg,fxy);
ug=Kgm\rhsm';
[sig,~,stnod]=Stresses(ns,nd,ng,nn,nev,np,nel,xy,topo,ug,D);
end

function [xy,topo,bn]=patchmesh(nn)
% Unit square, 2x2 elements, with the centre corner node moved off centre
c=[0 0;.5 0;1 0;0 .5;.58 .43;1 .5;0 1;.5 1;1 1];
q=[1 2 5 4;2 3 6 5;4 5 8 7;5 6 9 8];
if nn==4
    xy=c ; topo=q;
else
    xy=c ; topo=zeros(4,8) ; seen=zeros(9);
    for e=1:4
        for k=1:4
            i=q(e,k) ; j=q(e,mod(k,4)+1) ; lo=min(i,j) ; hi=max(i,j);
            if seen(lo,hi)==0
                xy(end+1,:)=(c(i,:)+c(j,:))/2; %#ok<AGROW>
                seen(lo,hi)=size(xy,1);
            end
            topo(e,2*k-1:2*k)=[i seen(lo,hi)];
        end
    end
end
bn=find(xy(:,1)==0|xy(:,1)==1|xy(:,2)==0|xy(:,2)==1);
end
