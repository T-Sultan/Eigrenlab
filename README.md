# EigenLab 2026 — STEM Matrix Studio

An interactive React + TypeScript web app for computing eigenvalues and eigenvectors of real symmetric matrices.

## Features
- Editable symmetric matrix input, 2×2 through 8×8.
- Jacobi rotation eigensolver (no external math dependency).
- STEM example matrices: vibration, principal stress, quantum observable and coupled modes.
- Eigenvectors normalised to unit length.
- Residual check: `||Av − λv||` for each eigenpair.
- Precision controls, copyable results and responsive interface.
- Educational overview of the numerical method and STEM applications.

## Run locally
Requires Node.js 18+.

```bash
npm install
npm run dev
```

Open the local URL printed by Vite.

## Production build
```bash
npm run build
npm run preview
```

## Mathematics and limitations
The app uses Jacobi rotations to diagonalise a **real symmetric** matrix. For a symmetric matrix, all eigenvalues are real and eigenvectors can be chosen orthonormal. The diagonal entries after convergence are the eigenvalues; the accumulated rotation matrix columns are the eigenvectors.

This release intentionally validates symmetry and supports dimensions 2–8. It does not yet solve general non-symmetric matrices or complex eigenpairs. The residual `||Av − λv||` is displayed as a numerical accuracy check. Eigenvector signs are arbitrary: `v` and `−v` represent the same eigendirection.

## Suggested next upgrades
- General real/complex matrices using a robust QR/Schur implementation.
- Export results to CSV/PDF and LaTeX.
- Plot eigenvectors and transformation geometry.
- Add guided worked examples and classroom exercises.
- Add PCA/covariance analysis and vibration frequency workflow.

## Stack
React 18 · TypeScript · Vite · Lucide React · CSS
