> **How to build a fundamental unit of a cell cycle oscillator with redundancy?**
> Utkarsh Tripathi, Raghvendra Singh

Each script reproduces the correspondingly numbered figure in the manuscript. 
Supplementary figures are prefixed with `S`.

---

## Requirements

- MATLAB (R2024a recommended)
- **Signal Processing Toolbox** — required by `Figure9.m` (`findpeaks`)
- **Statistics and Machine Learning Toolbox** — required by `Figure11.m` (`pca`, `zscore`, `biplot`)

---

## Files

### Model definitions (shared functions)

These four files define the right-hand sides of the ODE systems. They are **not run
directly**, they are called by `Figure8.m`.

| File | Model |
|------|-------|
| `cell_cycle_fundamental_p.m` | Fundamental 3-variable model (Wnt, CDK, APC) |
| `cell_cycle_redundant_p.m`   | 5-variable redundant model (+ p27, E2F) |
| `cell_cycle_yap_p.m`         | Redundant model + YAP positive-feedback loop |
| `cell_cycle_shh_p.m`         | Redundant model + SHH negative-feedback loop |

### Figure scripts

| Script | Generates | Description |
|--------|-----------|-------------|
| `Figure3A.m`  | Figure 3A  | CDK activity and period, fundamental model |
| `Figure3B.m`  | Figure 3B  | CDK activity with doubled rate constants (period across two cycles) |
| `Figure5A.m`  | Figure 5A  | Basal Wnt production rate at S₁ = S₂ = 0.1 |
| `Figure5B.m`  | Figure 5B  | Basal Wnt production rate at S₁ = S₂ = 0.5 |
| `Figure5C.m`  | Figure 5C  | Dimensional Wnt dynamics (nM) |
| `Figure6A.m`  | Figure 6A  | Core regulatory proteins (CDK, Wnt, APC, p27, E2F) |
| `Figure8.m`   | Figure 8   | ABRE robustness analysis across all four models |
| `Figure9.m`   | Figure 9   | Sensitivity analysis (period and amplitude) |
| `Figure10.m`  | Figure 10  | Stochastic analysis |
| `Figure11.m`  | Figure 11  | Principal component analysis |
| `FigureS2.m`  | Figure S2  | Effect of k_p,Wnt on the dimensional period |
| `FigureS3.m`  | Figure S3  | Effect of redundancy strength S on Wnt/CDK dynamics |

---

## How to run

All files must be in the **same folder** (or on the MATLAB path). From MATLAB, run the
script for the figure you want, e.g.:

```matlab
Figure3A
```

Every figure script is self-contained **except `Figure8.m`**, which requires the four
model-definition files in the same folder:

- `cell_cycle_fundamental_p.m`
- `cell_cycle_redundant_p.m`
- `cell_cycle_yap_p.m`
- `cell_cycle_shh_p.m`
