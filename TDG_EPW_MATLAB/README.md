# Trefftz methods with evanescent plane waves

MATLAB codes for the numerical experiments comparing evanescent (EPW) and
propagative (PPW) plane waves for the Helmholtz equation.

Each main file is a script that runs one experiment.\
The scripts print the relative H1 errors and draw the plots.
 
Main files:

- `H1_projection_2D.m`: H1 projection on a triangle (circular wave, corner
  singularity, fundamental solution).
- `H1_projection_3D.m`: H1 projection on a tetrahedron (spherical wave, edge
  singularity, fundamental solution).
- `pum_epw_spinning_2d.m`: PUM in an annulus, spinning waves.
- `Trefftz_UWVF_fs_3D.m`: UWVF on a cube, fundamental solution.
- `Trefftz_UWVF_scattering_3D.m`: UWVF, scattering by a sound-soft cube.

The folder `lib` contains the shared functions:

- `quadrature`: Gauss rules on intervals, triangles and tetrahedra, refinement of
  triangles and tetrahedra, choice of the refinement level.
- `waves`: directions and normalizations of the PPWs and EPWs.
- `integrals`: integrals of products of plane waves in closed form.
- `uwvf`: UWVF matrices and right-hand side, truncated SVD, product by the reduced matrix.
- `solutions`: fundamental solution in 3D and Bessel functions.
- `mesh`: meshes of the experiments.
- `plots`: helper functions for the plots.