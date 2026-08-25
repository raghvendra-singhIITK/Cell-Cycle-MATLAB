> ## **How to build a fundamental unit of a cell cycle oscillator with redundancy?**
> Utkarsh Tripathi, Raghvendra Singh

Each script reproduces the correspondingly numbered figure in the manuscript. 
Supplementary figures are prefixed with `S`.

---

## Requirements

- MATLAB (R2024a recommended)
- **Signal Processing Toolbox** — required by `FigureS4.m` (`findpeaks`)
- **Statistics and Machine Learning Toolbox** — required by `Figure5DE.m` (`pca`, `zscore`, `biplot`)

---

## Files

### Model definitions (shared functions)

These four files define the right-hand sides of the ODE systems. They are **not run
directly**, they are called by `Figure5C.m`.

| File | Model |
|------|-------|
| `cell_cycle_fundamental_p.m` | Fundamental 3-variable model (Wnt, CDK, APC) |
| `cell_cycle_redundant_p.m`   | 5-variable redundant model (+ p27, E2F) |
| `cell_cycle_yap_p.m`         | Redundant model + YAP positive-feedback loop |
| `cell_cycle_shh_p.m`         | Redundant model + SHH negative-feedback loop |

### Figure scripts

| Script | Generates | Description |
|--------|-----------|-------------|
| `Figure3A.m`  | Figure 3A    | CDK activity and period, fundamental model |
| `Figure3B.m`  | Figure 3B    | CDK activity with doubled rate constants (period across two cycles) |
| `Figure3C.m`  | Figure 3C    | Basal Wnt production rate at S₁ = S₂ = 0.1 |
| `Figure3D.m`  | Figure 3D    | Basal Wnt production rate at S₁ = S₂ = 0.5 |
| `Figure3E.m`  | Figure 3D    | Dimensional Wnt dynamics (nM) |
| `Figure4A.m`  | Figure 4A    | Core regulatory proteins (CDK, Wnt, APC, p27, E2F) |
| `Figure5C.m`  | Figure 5C    | Robustness analysis |
| `Figure5D_E.m`| Figure 5D & E| Principal component analysis |
| `FigureS2.m`  | Figure S2    | Effect of k_p,Wnt on the dimensional period |
| `FigureS3.m`  | Figure S3    | Effect of redundancy strength S on Wnt/CDK dynamics |
| `FigureS4.m`  | Figure S4    | Sensitivity analysis (period and amplitude) |
| `FigureS5.m`  | Figure S5    | Stochastic analysis |

---

## How to run

All files must be in the **same folder** (or on the MATLAB path). From MATLAB, run the
script for the figure you want, e.g.:

```matlab
Figure3A
```

Every figure script is self-contained **except `Figure5C.m`**, which requires the four
model-definition files in the same folder:

- `cell_cycle_fundamental_p.m`
- `cell_cycle_redundant_p.m`
- `cell_cycle_yap_p.m`
- `cell_cycle_shh_p.m`