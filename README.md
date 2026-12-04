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

## Report (`report.tex`)

The written report contains, in order:

- **Introduction** — motivation for the FEM on surfaces and a summary of the
  approach: piecewise linear (hat) basis functions on triangular meshes of
  the sphere, local-to-global matrix assembly, and validation against a
  known solution.
- **Weak Formulation** — derivation of the weak form of the Poisson equation
  on the sphere, the hat-function expansion u_h = Σ u_i ψ_i, assembly into
  the linear system Su = −Mf, and a proof that S is singular (constants lie
  in its kernel), motivating the regularized solve (S + εI)u = Mf.
- **Convergence Study** — numerical results for the Poisson problem:
  L2 error under successive mesh refinement (second order, O(h²)), plus
  a radial visualization of the numerical solution.
- **Eigenvectors of the Discrete Laplacian** — the generalized eigenproblem
  Su = λMu, solved to recover the discrete spherical harmonics. The report
  shows the eigenfunctions (both on the sphere and as radial deformations)
  and a convergence study of the eigenvalue clusters for degrees ℓ = 1, 2, 3
  against the exact spectrum λ = ℓ(ℓ+1).
