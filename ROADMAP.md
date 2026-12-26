# Development roadmap

A path for turning this program into the tool you need. Each stage is useful on its own, so stop when it solves your problem. The [developer guide](DEVELOPER_GUIDE.md) has the code and details for the stages marked "guide".

## Choose your route

| Your goal | Follow these stages |
|---|---|
| Analyse my own plate, bracket or beam | 1 → 2 |
| Analyse a complicated shape | 1 → 2 → 3 → 4 |
| Dams, tunnels, retaining walls and other long structures | 1 → 2 → 5 → 6 |
| Composite or repaired parts | 1 → 2 → 7 |
| Research or a new element | 1 → 2 → 3 → 8 → 9 |

## Stages

| Stage | What you add | Files to change | Difficulty |
|---|---|---|---|
| 1 | Your own geometry, supports and loads (guide, section 1) | Copy of `example_cantilever.m` | Easy |
| 2 | Von Mises stress | `FEProg.m`, `fecontour.m` | Easy |
| 3 | Sparse storage for bigger meshes (guide, section 3) | `Kgmatx.m` | Easy |
| 4 | Meshes from an outside generator, such as Gmsh | New converter that calls `writedat` | Medium |
| 5 | Plane strain (guide, section 2) | `Dmatx.m` | Easy |
| 6 | Self-weight and body forces (guide, section 4) | `FEProg.m` | Medium |
| 7 | Several materials or thicknesses (guide, section 5) | `Readat.m`, `Kgmatx.m`, `Stresses.m` | Medium |
| 8 | New elements, such as triangles (guide, section 6) | `Shapf.m`, `JBMat.m`, `Ematx.m`, `Readat.m`, `Stresses.m`, plotting | Hard |
| 9 | Vibration or plasticity | New main program | Hard |

## How to know each stage works

Do not start the next stage until the current one passes its check.

| Stage | Check |
|---|---|
| 1 | The reactions balance the loads, and the result stops changing as you refine the mesh |
| 2 | A plate in simple tension gives a von Mises stress equal to the applied stress |
| 3 | The displacements match those from before the change |
| 4 | A simple rectangle from the generator gives the same answer as your own mesh |
| 5 | A thick cylinder under internal pressure matches Lamé's solution |
| 6 | The vertical reactions add up to the weight of the body |
| 7 | Giving every element the same material reproduces the single-material result |
| 8 | The element passes the patch test in `run_checks.m` |
| 9 | Vibration: the first natural frequency of a slender cantilever matches beam theory. Plasticity: a bar in tension yields at the yield stress |

Run `run_checks` after every stage as well. Stage 5 changes `Dmatx.m`, which `run_checks` uses for the plate with a hole, so keep the plane stress version as an option.

## Stage 2: von Mises stress

1. In `fecontour.m`, add an eighth name to the end of the `pname` list. It must be six characters long:

   ```matlab
   pname=['ux    ' ;'uy    ' ;'sig-xx'; 'sig-yy' ;'sig-xy' ;'p max ' ;'p min ' ;'mises '];
   ```

2. In `FEProg.m`, add this line after the call to `Output`:

   ```matlab
   stnod(:,6)=sqrt(stnod(:,1).^2-stnod(:,1).*stnod(:,2)+stnod(:,2).^2+3*stnod(:,3).^2);
   ```

3. Run `FEProg` and type `8` when asked which variable to plot.

This formula is for plane stress. Plane strain also needs the out-of-plane stress.

## Stage 4: meshes from another generator

Write a short script that reads the generator's file into two arrays and passes them to `writedat`:

- `xy`: one row of x, y for each node
- `topo`: one row of node numbers for each element

Check the node order first. Many generators list the four corners and then the four mid-side nodes. This program alternates corner and mid-side nodes. If the file lists corners 1 to 4 and then the mid-side nodes between corners 1–2, 2–3, 3–4 and 4–1, reorder the columns:

```matlab
topo=topo(:,[1 5 2 6 3 7 4 8]);
```

Make sure the elements are anticlockwise, and remove any nodes that no element uses, or the matrix will be singular.

## Stage 9: beyond linear statics

- **Vibration:** build a mass matrix with the same loop as the stiffness matrix, Mₑ = ∫ ρ Nᵀ N t dA. Remove the fixed degrees of freedom from both matrices, then solve K φ = ω² M φ with `eigs`.
- **Plasticity:** apply the load in steps, store the stress and plastic strain at every Gauss point, and repeat the solution within each step until the forces balance.

## Working habits that save time

1. Keep an unchanged copy, or use a Git branch for each stage.
2. Change one thing at a time.
3. Test on one or two elements before a full mesh.
4. Add a check to `run_checks.m` for each new feature.
