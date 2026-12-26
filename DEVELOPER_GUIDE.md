# Developer guide

How to adapt the program to your own problem. For the order to work in, see the [roadmap](ROADMAP.md). Run `run_checks` before you start, and again after each change.

## Which file do I change?

| I want to | Change |
|---|---|
| Solve a different shape, load or support | Only the data file: copy `example_cantilever.m` |
| Use plane strain or another elastic material | `Dmatx.m` |
| Run bigger meshes | `Kgmatx.m` |
| Add self-weight or another body force | `FEProg.m`, before `BoundC` |
| Use more than one material | `Readat.m`, `Kgmatx.m`, `Stresses.m` |
| Add an element type | `Shapf.m`, `JBMat.m`, `Ematx.m`, `Readat.m`, `Stresses.m`, plotting |

## Main variables

| Name | Meaning | Size |
|---|---|---|
| `np`, `nel` | number of nodes, elements | |
| `nn`, `ng` | nodes and Gauss points per element | |
| `nd`, `ns` | degrees of freedom per node (2), stress components (3) | |
| `nev`, `ntv` | degrees of freedom per element, in total | |
| `topo` | node numbers of each element | `nel × nn` |
| `xy` | node coordinates | `np × 2` |
| `ug` | displacements, ordered u₁, v₁, u₂, v₂, ... | `ntv × 1` |
| `sig` | Gauss point stresses: xx, yy, xy, principal 1 and 2 | `5 × nel·ng` |
| `stnod` | nodal stresses, same five components | `np × 5` |

Node `n` has degrees of freedom `2*n-1` (x) and `2*n` (y).

## 1. Your own shape, loads and supports

No program changes are needed. Points to watch:

- **Supports** must stop the body moving left, moving up and rotating. If they do not, MATLAB warns that the matrix is singular and the displacements are meaningless.
- **Symmetry** lets you model part of the shape: on the line x = 0 fix x only, and on y = 0 fix y only.
- **Uniform load on an edge** of length `l`, thickness `t` and stress `s`: the total is `s*t*l`. Share it 1/2, 1/2 for a 4-noded element, and 1/6, 2/3, 1/6 for a straight-edged 8-noded element with its mid-side node at the centre. Equal shares on the 8-noded element are wrong.

## 2. Plane strain

Replace the matrix in `Dmatx.m`:

```matlab
D=E/((1+nu)*(1-2*nu))*[1-nu   nu      0; ...
                        nu   1-nu     0; ...
                        0     0   (1-2*nu)/2];
```

Set the thickness to 1. The out-of-plane stress is then `nu*(sxx+syy)`, which the program does not print. As ν approaches 0.5 the elements become too stiff (locking), so this simple version is not suitable for nearly incompressible materials.

## 3. Bigger meshes: sparse storage

In `Kgmatx.m`, replace everything after the comment header with:

```matlab
I=zeros(nev^2,nel) ; J=I ; V=I;
for iel=1:nel
    dof=reshape([2*topo(iel,:)-1 ; 2*topo(iel,:)],[],1);
    Ke=Ematx(nev,ng,xy(topo(iel,:),:),D,t);
    I(:,iel)=repmat(dof,nev,1);
    J(:,iel)=repelem(dof,nev,1);
    V(:,iel)=Ke(:);
end
Kg=sparse(I(:),J(:),V(:),ntv,ntv);
```

Nothing else has to change. On the cantilever example this gives the same matrix as the original.

## 4. Self-weight and other body forces

Add this to `FEProg.m` just before the call to `BoundC`. `q` is the force per unit volume. As written it is for **8-noded elements**:

```matlab
q=[0 ; -7.7e-5];                        % steel, N/mm3
c=sqrt(3/5) ; p=[-c 0 c] ; w=[5 8 5]/9;
for iel=1:nel
    xe=xy(topo(iel,:),:);
    dof=[2*topo(iel,:)-1 ; 2*topo(iel,:)];
    for i=1:3
        for j=1:3
            [N,dN]=Shapf(p(i),p(j),nn);
            [~,dJ]=JBMat(xe,dN);
            fxy(dof(:))=fxy(dof(:))+reshape(q*N,1,[])*w(i)*w(j)*dJ*t;
        end
    end
end
```

Check that the sum of the vertical forces equals the weight of the body.

## 5. More than one material

This one is an outline, not tested code:

1. Add a material number for each element to the data file and read it in `Readat.m`.
2. In `Kgmatx.m` and `Stresses.m`, pick `D` (and `t`) inside the element loop.
3. Do not average nodal stresses across a material boundary, where some stress components really do jump.

## 6. A new element type

Also an outline. For example, for a 9-noded quadrilateral:

1. **`Shapf.m`**: add the shape functions and their derivatives for `nn==9`.
2. **`JBMat.m`**: the pattern is the same for any `nn`, so you can replace both cases with a general form:
   ```matlab
   J=sdv*xyel ; detJ=det(J) ; sd=J\sdv ; nn=size(sdv,2);
   B=zeros(3,2*nn);
   B(1,1:2:end)=sd(1,:) ; B(2,2:2:end)=sd(2,:);
   B(3,1:2:end)=sd(2,:) ; B(3,2:2:end)=sd(1,:);
   ```
3. **`Ematx.m`** and **`Stresses.m`**: choose a Gauss rule. Triangles also need their own points and weights.
4. **`Readat.m`**: accept the new number of nodes and set `ng`.
5. **`plotmesh.m`** and **`fecontour.m`**: both assume quadrilaterals. `plotmesh` also assumes the nodes run round the edge, so leave out the centre node.
6. **`run_checks.m`**: add the element, and do not use it until it passes the patch test.

## When results look wrong

| Symptom | Likely cause |
|---|---|
| Warning that the matrix is singular | Too few supports, or a node not attached to any element |
| Negative `detJ`, or a tangled mesh plot | Nodes listed clockwise or in the wrong order |
| Results wrong by a factor of 1000 | Mixed units, such as metres with N/mm² |
| Uneven stresses along a uniformly loaded edge | Edge load shared equally between the nodes of 8-noded elements |
| Peak stress keeps rising as the mesh is refined | A sharp corner or point load, where the theoretical stress is infinite |

For any new problem, refine the mesh until the result you need stops changing, check that the reactions balance the loads, and compare with a hand calculation.
