# 2D plane stress finite element program in MATLAB

A small, readable finite element program for linear elastic plane stress problems. It uses 4-noded or 8-noded quadrilateral elements and is meant for learning how a finite element code works and for adapting to your own 2D problems.

| Mesh (quarter plate with a hole) | Stress in the loading direction, σyy (N/mm²) |
|:---:|:---:|
| ![Mesh of 96 eight-noded elements](images/mesh.png) | ![Contours of the vertical stress](images/sigma_yy.png) |

## What it does

- 4-noded elements (2×2 Gauss rule) and 8-noded elements (3×3 Gauss rule), including curved edges for the 8-noded element
- Point loads at nodes, and fixed or prescribed displacements
- Displacements, stresses at the Gauss points, averaged nodal stresses and principal stresses
- Plots of the mesh, the deformed shape and stress or displacement contours
- A mesh generator for a quarter plate with a central circular hole

It does **not** cover plane strain, body forces, non-linear materials, large displacements, contact or dynamics. The [developer guide](DEVELOPER_GUIDE.md) shows how to add the first two.

## Quick start

You need MATLAB; no toolboxes are used.

1. Download or clone the repository and make its folder the current folder in MATLAB.
2. Run `FEProg`.
3. At the file name prompt, type `mymesh` (no extension).
4. When asked for a magnification factor, type `100`.
5. When asked how many contour plots you want, type `1`, then `4` for σyy.

The full results are written to `Data/mymesh.out`. The peak σyy at the edge of the hole (node 1) should be **181.4 N/mm²**.

To change the plate, edit the dimensions, material, load and mesh size at the top of `MeshGenerator.m`, run it, then run `FEProg` again.

**Units:** the program has none built in, so use a consistent set. The examples use N and mm, which gives stresses in N/mm² (MPa).

## Solving your own problem

Start from `example_cantilever.m`. It has four numbered steps to replace: dimensions and mesh, nodes and elements, supports, and loads. It writes a data file that `FEProg` reads. You can also write the data file by hand or export it from another mesh generator, using the format below.

To take the program further, follow the [development roadmap](ROADMAP.md). It shows which stages to do for your goal, which files to change and how to check each one.

## Input file format

A plain text file, `Data/name.dat`, with values separated by spaces:

| Block | Lines | Contents |
|---|---|---|
| Title | 1 | Any text |
| Control | 1 | Number of nodes, elements, fixed nodes, loaded nodes |
| Elements | one per element | Element number, then its 4 or 8 node numbers |
| Coordinates | one per node | Node number, x, y |
| Material | 1 | Young's modulus, Poisson's ratio, thickness |
| Supports | one per fixed node | Node, fix x (1 or 0), fix y (1 or 0), prescribed x, prescribed y |
| Loads | one per loaded node | Node, Px, Py |

Rules for elements:

- List nodes **anticlockwise**.
- For 8-noded elements, start at a corner and alternate corner, mid-side, corner, and so on.
- Use one element type for the whole mesh.

```
 7-----6-----5        4-----------3
 |           |        |           |
 8           4        |           |
 |           |        |           |
 1-----2-----3        1-----------2
```

## How it works

`FEProg` runs these steps in order:

| Step | File | Method |
|---|---|---|
| Read the data | `Readat` | Finds the element type from the first element line |
| Material matrix | `Dmatx` | Plane stress, isotropic: σ = D ε |
| Element stiffness | `Ematx`, `Shapf`, `JBMat` | Kₑ = ∫ Bᵀ D B t dA, by Gauss quadrature on isoparametric elements |
| Assembly | `Kgmatx` | Adds each Kₑ into the global matrix K |
| Supports | `BoundC` | Moves prescribed displacements to the right-hand side, then clears those rows and columns |
| Solution | `FEProg` | K u = f, with the MATLAB backslash operator |
| Stresses | `Stresses`, `prince` | σ = D B u at the Gauss points; least-squares extrapolation to the nodes, then averaging between elements |
| Output and plots | `Output`, `plotmesh`, `plotdmesh`, `fecontour` | |

`Data/holemesh.m` makes the mesh of the plate with a hole, and `Data/writedat.m` writes the data file.

## Verification

Run `run_checks` to repeat these tests.

| Check | 4-noded | 8-noded |
|---|---|---|
| Shape functions and their derivatives | pass | pass |
| Three rigid body modes, no others | pass | pass |
| Patch test on a distorted mesh (relative stress error) | below 1e-9 | below 1e-9 |
| Vertical equilibrium, plate with a hole (relative error) | below 1e-8 | below 1e-8 |

**Plate with a hole.** Hole radius 36 mm, plate 200 × 400 mm, stress 50 N/mm² on the ends. Heywood's formula for a finite-width plate gives a peak stress of 176.7 N/mm²:

| Mesh (`nt`, `nr`, `ny`) | 4-noded: peak | Difference | 8-noded: peak | Difference |
|---|---|---|---|---|
| 4, 4, 4 | 164.5 | −6.9% | 182.1 | +3.1% |
| 8, 8, 8 | 176.9 | +0.1% | 180.2 | +2.0% |
| 16, 16, 16 | 179.9 | +1.8% | 179.6 | +1.6% |

These meshes use `bias = 4`, which puts smaller elements next to the hole. The two element types settle at about the same value, 1.6 to 1.8% above the formula. The formula is itself approximate and assumes a long plate, so the close match of the 8, 8, 8 mesh of 4-noded elements is a coincidence, not a sign that it is the best mesh.

**Cantilever.** `example_cantilever.m` gives a tip deflection of −2.009 mm, against −2.016 mm from beam theory with shear, and a bending stress of 30.0 N/mm² at mid-span, the same as beam theory.

**Abaqus.** I also ran the plate with a hole in Abaqus 2024, using the same nodes, elements, supports and load (CPS8 elements for the 8-noded meshes, CPS4 for the 4-noded). These meshes use `bias = 1`. Peak σyy at the edge of the hole, in N/mm²:

| Element | `nt`, `nr`, `ny` | Elements | This program | Abaqus | Difference |
|---|---|---|---|---|---|
| 8-noded | 6, 4, 4 | 36 | 182.85 | 181.97 | +0.48% |
| 8-noded | 8, 4, 4 | 48 | 182.14 | 181.62 | +0.29% |
| 8-noded | 8, 8, 8 | 96 | 181.39 | 181.00 | +0.22% |
| 8-noded | 10, 12, 12 | 180 | 180.50 | 180.31 | +0.11% |
| 8-noded | 14, 16, 16 | 336 | 180.02 | 179.94 | +0.04% |
| 8-noded | 20, 24, 24 | 720 | 179.68 | 179.65 | +0.02% |
| 4-noded | 6, 8, 8 | 72 | 172.68 | 172.68 | 0.00% |
| 4-noded | 8, 10, 10 | 120 | 177.04 | 177.04 | 0.00% |
| 4-noded | 12, 10, 10 | 180 | 179.57 | 179.57 | 0.00% |
| 4-noded | 14, 16, 16 | 336 | 180.65 | 180.65 | 0.00% |
| 4-noded | 18, 20, 20 | 540 | 181.10 | 181.10 | 0.00% |

- A separate fine Abaqus mesh of 39,117 CPS8 elements gives **179.73 N/mm²**. The finest 8-noded mesh here is within 0.03% of it.
- The largest displacement also agrees: 0.17152 mm in both the finest 8-noded mesh and the fine Abaqus mesh.
- Stresses at the Gauss points are the same in both programs. The small differences for 8-noded elements come from how each one extrapolates stresses to the nodes, and they shrink as the mesh is refined.
- Howland's solution for an infinitely long strip gives 177.8 N/mm², about 1% lower. The plate here has a finite length, which can account for a difference of about that size.

## Limitations

- **Problem size.** The global matrix is stored in full, so memory grows with the square of the number of degrees of freedom: 10,000 need about 0.8 GB for each copy. The developer guide has a sparse version.
- **Nodal stresses are averaged.** Averaging hides stress jumps between elements. Do not rely on it where the thickness or material changes.
- **Nodal principal stresses** are extrapolated separately from the other components, so they can differ slightly from values worked out from the nodal σxx, σyy and σxy.
- **Sharp corners and point loads** give stresses that keep rising as the mesh is refined.

## Author and credits

**Kamyar Bakpour**

I developed this code during the Finite Element module taught by Dr Evan Ricketts at Cardiff University.
