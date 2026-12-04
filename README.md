# PDE HW6 — FEM on Triangular Meshes

Solutions for MATH550A (Sprinkle), the last homework: **Finite Element Matrices**.

Assemble finite element mass and stiffness matrices from linear elements on
triangular meshes, then use them to solve PDEs on surfaces:

1. **Poisson on a sphere** — build global sparse S and M from local element
   matrices on an icosphere mesh, solve ∆u = f with f = −2cos(θ) via
   (S + εI)u = Mf (minimal-norm regularization for the singular system),
   and show the L2 error decreases quadratically as the mesh is refined.
2. **Fun with the code** — plot spherical harmonics as eigenvectors of the
   discrete Laplacian, solve the heat/wave equation on the sphere, or run
   mean curvature flow on an arbitrary mesh (e.g. the Stanford bunny).
