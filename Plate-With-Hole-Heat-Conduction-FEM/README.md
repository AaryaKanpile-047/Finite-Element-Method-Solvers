# Plate with an Insulated Circular Hole: Validation and Mesh Sensitivity Study (FEM)

A finite element solver for steady two-dimensional heat conduction in a square plate with an insulated circular hole, written from scratch with linear triangles. The work is organized as a verification, validation and mesh sensitivity study: the code is checked against a hand calculation, against a commercial solver on the same mesh, and against a published series solution on four refined meshes. Everything lives in one MATLAB file.

## Problem

A square plate spans -1 <= x, y <= 1 (lengths scaled by the half-width b) and has a circular hole of radius R = 0.2 at its center, so R/b = 1/5. The left edge is held at 100 F and the right edge at 150 F. The top and bottom edges and the hole boundary are insulated. Conductivity and thickness are 1 and cancel in the temperature field.

Governing equation: d/dx(k dT/dx) + d/dy(k dT/dy) = 0. The prescribed temperatures are essential conditions and the insulated boundaries are natural conditions.

Four report nodes are the same points in every mesh: N1 = (0, 1) on the top edge, N2 = (0, 0.2) at the top of the hole, N3 = (0.2, 0) at the side of the hole facing the hot edge, and N4 = (1, 0) on the hot edge.

![Problem definition](results/problem_definition.jpg)

## Method

- Three-node linear triangles, element conductivity matrices from the shape-function gradients, sparse assembly, and a reduced solve for the free nodes.
- Element heat flux q = -k grad T is constant per element. Nodal flux is the area-weighted average of the surrounding elements.
- Meshes: a 12-element mesh for the hand calculation, and four refined meshes with maximum size h = 0.40, 0.20, 0.10 and 0.05. Each refined mesh is a square grid with three rings of nodes around the hole, triangulated with Delaunay and the hole removed.
- Reference solution: the series of Rao, Rao and Ariman (1971) for a square plate with a central hole, in Cartesian form through n = 4. It satisfies the hole condition exactly and the outer edges only approximately.

## Verification

On the 12-element mesh, the temperature at the hole node (0.2, 0) follows from one equation by symmetry, T(-x, y) = 250 - T(x, y). The hand result is 130.861 F and agrees with the full solve to round-off (about 3e-14 F). The global matrix is symmetric and singular before the boundary conditions, and the reduced matrix is positive definite with a condition number of about 14. The heat balance, the sum of nodal heat flows, is zero to round-off on every mesh.

![Hand-calculation mesh](results/fem_hand_calculation.png)

## Validation

| Comparison | Result |
|---|---|
| Own code vs hand calculation (12 elements) | T at (0.2, 0): 130.861 F by both |
| Own code vs ANSYS (PLANE55, same 12-element mesh and node numbering) | Identical at N1 to N4: 125.000, 125.000, 130.861, 150.000 F |
| Own code vs Rao series, coarse mesh | Within 0.05 F at N1, N2, N4; 2.844 F at N3 |
| Own code vs Rao series, finest mesh (h = 0.05) | Within 0.07 F at all four nodes |

Temperatures on the finest mesh (1768 nodes, 3324 elements) against the series:

| Node | Rao series (F) | Finest mesh (F) | Difference (F) |
|---|---|---|---|
| N1 (0, 1) | 124.999 | 125.000 | 0.001 |
| N2 (0, 0.2) | 124.999 | 125.000 | 0.001 |
| N3 (0.2, 0) | 134.692 | 134.625 | 0.067 |
| N4 (1, 0) | 150.066 | 150.000 | 0.066 |

Part of the N4 difference belongs to the series itself, which gives 150.066 F where 150 F is prescribed. The rest at N3 comes from the mesh and from replacing the circular hole by a polygon. The ANSYS results are recorded values from the same mesh and are not reproduced by this repository.

![Validation against the Rao series](results/fem_validation_rao.png)

## Mesh sensitivity

| h | Nodes | Elements |
|---|---|---|
| 0.40 | 72 | 108 |
| 0.20 | 164 | 272 |
| 0.10 | 504 | 900 |
| 0.05 | 1768 | 3324 |

The error of the normalized temperature against the series falls steadily on log-log axes, with an observed order of about 1.3 from the RMSE. Each refinement multiplies the element count by 2.5 to 3.7 and reduces the error by a factor of 2.3 to 2.7. The order is below the value of 2 expected for linear triangles because the error is concentrated in the steep field around the hole.

**Temperature at N3** converges monotonically from below, and the change per refinement shrinks from 0.58 F to 0.28 F to 0.11 F.

| Mesh | T at N3 (F) |
|---|---|
| Hand (12 elements) | 130.861 |
| h = 0.40 | 133.651 |
| h = 0.20 | 134.234 |
| h = 0.10 | 134.516 |
| h = 0.05 | 134.625 |
| Richardson extrapolation (three finest) | 134.694 |
| Rao series | 134.692 |

From the three finest meshes the observed order is p = 1.37 and the grid convergence index of the finest mesh is about 0.06 %. The extrapolated value matches the series to 0.002 F.

**Heat flux** is a derivative of the temperature, so it converges more slowly. The reference flux comes from differentiating the series.

| Mesh | |q| at N2 (top of hole) | |q| at N3 (stagnation point) |
|---|---|---|
| Hand (12 elements) | 25.6 | 24.9 |
| h = 0.40 | 33.9 | 16.7 |
| h = 0.20 | 38.7 | 11.2 |
| h = 0.10 | 42.7 | 6.2 |
| h = 0.05 | 45.5 | 3.2 |
| Rao series | 48.5 | 0 |

The flux error at both nodes shrinks by successive orders of about 0.6, 0.8 and 0.95, so it approaches first order, which is what the gradient of a linear-element solution should give. The coarse mesh does not resolve the hole: its flux is nearly uniform at 24 to 26. The finest mesh puts 45.5 at N2, 1.8 times the far-field value of 25, against 1.94 times (48.5) from the series, and 3.2 at N3 where the true value is zero. At N1 and N4 the finest-mesh flux is within about 1 % of the series.

![Mesh sensitivity](results/fem_mesh_sensitivity.png)

![Finest mesh fields](results/fem_finest_fields.png)

## Findings

- The insulated hole forces heat around it. The isotherms bend toward the hole, T at N3 rises above the undisturbed 130 F, and the flux crowds above and below the hole while it nearly stagnates at the sides facing the edges.
- The total heat flow through the plate is 6 % below the no-hole value of 50 on the finest mesh and 2.3 % below on the coarse mesh, so the coarse mesh underestimates the effect of the hole.
- Temperature is mesh-insensitive away from the hole and converges to the reference with extrapolation. Flux at the hole needs local refinement, which is why the meshes carry three rings of nodes around it.

## Limitations

- The reference series meets the outer edges only approximately, so differences of about 0.07 F at N4 are not mesh error.
- The hole is a polygon, which adds a small geometric error at N3.
- Linear triangles give constant flux per element, so peak flux at the hole is underestimated even on the finest mesh.
- The study uses one geometry (R/b = 0.2) because that is the case with a published series.

## Run it

MATLAB R2020b or newer:

```matlab
cd Plate-With-Hole-Heat-Conduction-FEM/src
run_all
```

This prints the verification, mesh quality, node tables, observed order, extrapolation and GCI, and saves five figures to `results/`.

## Layout

```
src/      plate_hole_fem.m  run_all.m
results/  figures generated by run_all, plus the problem sketch
```

## Reference

Rao, Rao and Ariman (1971), series solution for steady conduction in a square plate with a central circular hole, Table 1 coefficients for a/b = 1, R/b = 1/5.
