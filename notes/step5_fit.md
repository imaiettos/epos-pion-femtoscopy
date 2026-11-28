# Step 5: 3D Lévy fit of C(q) (2026-11-28)

Code: `code/fit_C.C`. Logs: `results/fit_variants.log`. Figure: `plots/C_fit.png/.pdf`.

    root -l -b -q 'code/fit_C.C+("results/C_kT200_300.root","default",0.3,0,0.,"plots/C_fit")'

Arguments: input, tag, q_max [GeV/c], error mode (0 = 6-block, 1 = uniform), fixed α (0 = free), plot name.

## Method (and why)
- **Fit function:** C(q) = 1 + λ exp(−[(q_o²R_o² + q_s²R_s² + q_l²R_l²)/(ħc)²]^{α/2}). This is the task's function, with ħc written explicitly (q in GeV/c, R in fm).
- **Points:**
  - Only the independent half of the q grid (q_long > 0, plus half of the q_long = 0 plane). C(−q) = C(q) by construction, so the other half would count every point twice.
  - q = 0 is excluded: C(0) = 2 exactly, with zero error.
- **Fit range:** a sphere |q| < 0.3 GeV/c (as in 2611.00996), 237 384 points.
- **Minimisation:** χ² with Minuit2 (Migrad + Hesse). Limits: 0 ≤ λ ≤ 2 (λ physical), 0.2 ≤ α ≤ 2, 0.5 ≤ R ≤ 30 fm.
- **Errors:** the default is the 6-hydro-block errors from `make_C.C`. Parameter errors are multiplied by √(χ²/NDF) when χ²/NDF > 1.
- **1D fallback / cross-check:** each slice C(q_i, 0, 0) is fitted with 1 + λ exp(−|q_i R_i/ħc|^α), which is exactly the slice of the 3D function, so its parameters are directly comparable.

## Result (default)
| | 3D fit | 1D out | 1D side | 1D long |
|---|---|---|---|---|
| λ | 1.099 ± 0.003 | 1.014 ± 0.009 | 0.991 ± 0.009 | 1.164 ± 0.029 |
| R [fm] | R_o = 8.82 ± 0.03, R_s = 8.22 ± 0.03, R_l = 9.11 ± 0.03 | 8.28 ± 0.10 | 6.66 ± 0.11 | 10.89 ± 0.35 |
| α | 1.366 ± 0.004 | 1.60 ± 0.03 | 1.74 ± 0.05 | 1.16 ± 0.04 |
| χ²/NDF | 1.76 (NDF 237 379) | 17/45 | 131/45 | 58/45 |

Fit status 0 in all cases (converged).

## Systematics (`results/fit_variants.log`)
| variant | λ | R_out | R_side | R_long | α | χ²/NDF |
|---|---|---|---|---|---|---|
| default (211 bins, ±100 fm, \|q\| < 0.3, block errors) | 1.099 | 8.82 | 8.22 | 9.11 | 1.366 | 1.76 |
| \|q\| < 0.2 GeV/c | 1.099 | 8.82 | 8.22 | 9.11 | 1.366 | 1.96 |
| \|q\| < 0.4 GeV/c | 1.099 | 8.82 | 8.22 | 9.11 | 1.366 | 1.69 |
| uniform errors (scaled to χ²/NDF = 1) | 1.072 | 8.42 | 7.45 | 9.27 | 1.430 | not given |
| grid 317 bins, ±150 fm (Δq = 4.1 MeV/c) | 1.057 | 8.59 | 7.98 | 8.89 | 1.399 | 1.75 |
| grid 311 bins, ±100 fm | 1.097 | 8.83 | 8.20 | 9.08 | 1.368 | 1.71 |
| grid 111 bins, ±100 fm, \|q\| < 0.2 | 1.106 | 8.92 | 8.31 | 9.13 | 1.355 | 2.05 |
| **α fixed to 2 (Gaussian)** | 0.808 | 6.62 | 5.98 | 7.05 | 2 | 1.91 |
| **α fixed to 1 (exponential/Cauchy)** | 1.584 | 13.40 | 12.86 | 13.40 | 1 | 1.87 |

- **The fit range does not matter** (identical parameters for 0.2/0.3/0.4). C is already exactly 1 above ~0.12 GeV/c (no long-range background in a model), so the extra points carry no information on the parameters. They only change χ²/NDF.
- **The error model and the q resolution do matter.**
  - Uniform errors give more weight to the many large-q points. They shift R_side by −0.8 fm.
  - The finer Δq of the ±150 fm grid brings λ closer to 1 (1.057).
- **Systematic uncertainty** = the largest deviation from the default among the error-model and grid variants (uniform, 317/±150, 311, 111):
  - λ ± 0.042, R_out ± 0.40 fm, R_side ± 0.77 fm, R_long ± 0.22 fm, α ± 0.064.
  - These are 10-30 times the statistical errors, so they dominate.

**Final:** λ = 1.10 ± 0.003 (stat) ± 0.04 (syst), R_out = 8.82 ± 0.03 ± 0.40 fm, R_side = 8.22 ± 0.03 ± 0.77 fm, R_long = 9.11 ± 0.03 ± 0.22 fm, **α = 1.37 ± 0.004 ± 0.06**.

## Interpretation
1. **α vs 2 and 1.**
   - α = 1.37 lies clearly between the Gaussian (2) and the exponential/Cauchy (1) case.
   - Fixing α = 2 raises χ² by 3.7×10⁴, and fixing α = 1 by 2.5×10⁴ (237 k points). Both are strongly disfavoured.
   - The source has heavy, power-law-like tails, as already visible in D(ρ) (step 3: slice vs projection). This is consistent with the Lévy picture of the Nature paper (anomalous diffusion / Lévy walk in the hadronic phase, plus resonance decays).
2. **Direction dependence.**
   - The 1D slice fits want different α: long 1.16, out 1.60, side 1.74.
   - A single α cannot describe all three slices. The pull panels of `C_fit.png` show the 3D fit below the data in side and above it at small q_long, while the 1D fits have pulls ≈ 0. Hence χ²/NDF = 1.76 for the 3D fit.
   - Physically, the longitudinal direction has the heaviest tail (strong longitudinal expansion, and long-lived resonances emit at late times, which also enters ρ_long through the time term).
   - The common α of the 3D fit is a compromise and also pulls R_side up (8.2 fm in 3D vs 6.7 fm from the side slice alone), because R and α are strongly correlated.
3. **λ ≈ 1.**
   - By construction C(0) = 2. λ deviates from 1 only because the Lévy shape does not match the very first q bins exactly (finer Δq gives λ = 1.057, and the 1D out/side fits give λ = 1.01/0.99).
   - λ ≥ 0 was imposed and never reached.
   - With a normalisation that includes the 37 % of pairs in the long-lived-decay halo (as in the papers), the intercept would instead be about 0.63 × the fitted λ, i.e. the usual core-halo λ < 1.
4. **Radii.**
   - R_long > R_out > R_side (9.1, 8.8, 8.2 fm), with R_out/R_side ≈ 1.07.
   - A ratio slightly above 1 is what one expects from a finite emission duration, which enters ρ_out through the time term (β_T Δt).
