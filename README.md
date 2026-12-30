# Sex-Specific QSP Model of Diabetic Cardiomyopathy — model v2.0, code release v2.1

MATLAB code for the three-layer, 19-equation quantitative systems pharmacology (QSP) model of diabetic cardiomyopathy and coronary microvascular dysfunction in six sex–disease states (F-Pre-H, F-Pre-T2DM, F-Post-H, F-Post-T2DM, M-H, M-T2DM).

**Manuscript:** Soheili M, Gilzad-Kohan H, Lotfi AS. *Sex-Specific QSP Modeling of Diabetic Cardiomyopathy and Microvascular Dysfunction Across the Hormonal Lifespan* (submitted).

## Requirements

- Base MATLAB only (no toolboxes). Tested on MATLAB R2026b (Windows 64-bit); older releases have not been tested.
- Runtime: about 10 minutes on a recent laptop, mostly the Monte Carlo analysis.
- GNU Octave: `+qsp/solver_opts.m` switches to `ode45` when run in Octave (Octave's `ode15s` fails on this system). This branch was used only for code testing; all reported results come from MATLAB with `ode15s`.

## How to reproduce all results

1. Open MATLAB and set the Current Folder to this folder.
2. Type `run_all` and press Enter.
3. Results are written to `results/` (CSV/MAT files), with figures in `results/figures/` (600-dpi PNG and PDF, 7 in wide). Everything printed to the Command Window is saved in `results/run_log.txt`. `results/Run_Manifest.csv` lists each script's status and runtime.
4. After the scripts, `run_all` checks the principal numerical results against `tests/expected_values.csv` (`qsp.verify`) and writes `results/Verification.csv`. It ends with an error if any script fails or any check fails; a successful run ends with "All scripts completed and all numerical checks passed." 

## Files

| File | Purpose |
|---|---|
| `run_all.m` | Runs Scripts 1–5 in order, logs the run and runs the numerical checks |
| `tests/expected_values.csv` | Reference values and tolerances for the automated checks |
| `+qsp/` | Shared model code: parameters (`params.m`), equations (`rhs.m`), steady-state solver (`steady.m`), intervention scenarios (`drugs.m`, `apply_drug.m`), parameter bounds (`bound_state.m`), classification (`classify.m`), verification (`verify.m`, `read_csv.m`) and plotting helpers |
| `Script1_Baseline.m` | Six-state steady states and baseline time courses |
| `Script2_Interventions.m` | Seven intervention arms in all six states, plus the equal-increment estradiol check |
| `Script3_Sensitivity.m` | Local (±20%, all 75 parameters, 3 states) and Morris global sensitivity analysis |
| `Script4_MonteCarlo.m` | Parameter-uncertainty analysis (paired, independent and CV 50% designs) |
| `Script5_ParameterSwap.m` | Estrogen-block vs diabetes-block swap between F-Post-T2DM and M-T2DM (variants A–C) and a five-group Shapley decomposition |

## Where each manuscript item comes from

| Manuscript item | Script | Result file |
|---|---|---|
| Table 1, Table 2, Tables S5–S6, Figure 4, Figures S5–S8, S11 | Script1 | `Baseline_SteadyState.csv`, `Baseline_TimeCourses.mat` |
| Table 4, Tables S8 and S11, Figures 1–3, S3–S4 | Script2 | `Interventions_Results.csv`, `Interventions_EqualIncrement.csv`, `Interventions_E2_TimeCourse.mat` |
| Table S7, Figures S9, S10, S12 | Script3 | `Sensitivity_Local.csv`, `Sensitivity_Morris.csv` |
| Table 3, Figures S1–S2 | Script4 | `MC_Summary.csv`, `MC_Comparison.csv`, `MC_Raw.csv` (CSV values have 10 significant digits; `MC_Results.mat` holds the full-precision draws from which all Monte Carlo statistics are computed) |
| Tables S10A–S10B (parameter swap) | Script5 | `Swap_Results.csv`, `Swap_Decomposition.csv`, `Swap_Shapley5.csv` |
| Automated checks | run_all | `Verification.csv` |

## Numerical methods

- The 19 equations are solved as one coupled system with `ode15s` (RelTol 1e-8, AbsTol 1e-10).
- Steady states are found by integrating until max|dy/dt| / max(|y|, 10⁻³) < 10⁻⁷ h⁻¹ (checked every 1,000 h, up to 20,000 h).
- Every script checks that its starting (untreated) steady states are accepted before any analysis.
- A run is accepted (`info.ok`) only if every integration block reached its end time, all states are finite, no solver warning or retry occurred and the terminal residual meets the criterion. Diagnostics are exported for every run (baseline, interventions, parameter swap and each Monte Carlo draw).
- `eNOS_activity`, `vasc_estrogen` and `estrogen_prot` are fractions of the premenopausal healthy reference and are capped at 1.0 after any multiplier, perturbation or random draw (`qsp.bound_state`).
- Intervention runs start from the untreated steady state and are integrated to the new steady state. Model time is not calibrated to clinical time.
- Baseline, intervention and swap runs that are not accepted stop the analysis with an error. Sensitivity and Monte Carlo runs that are not accepted are recorded as missing and counted; they are never replaced.
- Interventions are evaluated at nominal parameters only. The reference constants `CFR_max` and `dPsi_ref` are not sampled, so Monte Carlo intervals are conditional on them.
- Random draws use `rng(42,'twister')`. Log-normal factors have median 1 and the stated coefficient of variation.

## Changes from v1.1

- Steady states are now computed to convergence. In v1.1, Layers 2 and 3 were stopped at fixed times (120 h and 168 h), before they had fully settled.
- One shared code base (`+qsp`) replaces the duplicated equations in each script, and the layers are solved as one coupled system.
- `k_E2` (h⁻¹, estradiol relaxation) is now separate from `k_ERb_on` (pM⁻¹·h⁻¹, receptor activation). Both keep the value 0.05.
- The CFR ceiling (`CFR_max` = 3.5) and the ΔΨm reference (`dPsi_ref` = 50) are now explicit parameters.
- The estradiol scenario (arm `E2`, formerly `MHT`; combination `S+E2`, formerly `S+M`) raises eNOS activity once (×1.50). v1.1 also applied an extra ×1.50 boost. The E2 arm is an estrogen-pathway counterfactual, not a therapy, in F-Pre-T2DM and the male states, and final estradiol differs between states (not matched exposures).
- Steady states replace the fixed simulation horizons of v1.x.
- Stricter run acceptance, per-run diagnostics, physiological bounds, an equal-increment estradiol check, swap variants B–C, a Shapley decomposition and automated numerical checks were added.
- **Sensitivity analysis:**
  - each state is now perturbed around its own nominal values (v1.1 used F-Post-T2DM values for all states);
  - all 75 parameters are tested in both directions;
  - a Morris global screen was added.
- **Monte Carlo:**
  - paired (common-random-number) and wider-CV designs were added;
  - failed runs are recorded as missing instead of replaced with nominal values;
  - dead code was removed;
  - the Statistics Toolbox is no longer needed.
- A hierarchical, mutually exclusive CMD classification is applied everywhere (`qsp.classify`).
- Figures are 7 in wide with 10-pt text, panel letters and a colorblind-safe palette.
- The literature-evidence workbook (`Layer1_Parameters.xlsx`) is not part of v2.0 or v2.1. The literature calibration targets are listed in Supplemental Table S2.

All parameter values are assumed values adjusted manually to approximate literature-reported ranges. They are not direct measurements; see Supplemental Tables S1A–S1B.

## Changes in code release v2.1 (presentation only)

The model itself (equations, parameters, initial conditions, classification rules) is unchanged and is still
model v2.0, which is why the script headers and `results/run_log.txt` say "model v2.0". Release v2.1 is the
same model with updated figure presentation.

v2.1 changes **plotting code only**. No equation, parameter, initial condition, or
classification rule was modified, so every exported value is identical to v2.0 and
`run_all.m` passes the same 123 numerical checks.

| File | Change |
|---|---|
| `+qsp/hline.m` | Reference thresholds drawn in gray, so clinical reference values are visually distinct from modeled outputs. |
| `Script1_Baseline.m` | Axis labels `CFR` → `CFR (model)`, `IMR (U)` → `IMR (model U)` (Figures 4, S5–S8, S11). |
| `Script2_Interventions.m` | Same axis labels (Figures 1, 2, S3); Figure 3 now prints the absolute change on each bar alongside the percentage scale. |
| `Script4_MonteCarlo.m` | Same axis labels (Figures S1, S2). |

`Script3_Sensitivity.m` and `Script5_ParameterSwap.m` are unchanged: they plot
dimensionless sensitivity indices and decomposition shares, not CFR or IMR values.

These changes respond to reviewer comments that modeled CFR and IMR must be
distinguished from clinically measured values, and that absolute changes should be
shown alongside percentage changes.
