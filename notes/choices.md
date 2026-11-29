# Analysis choices (running list, for the summary)

| choice | value | justification | decided |
|---|---|---|---|
| events | all 30 (6 hydro × 5 freeze-out samples) | the whole file. Same-event pairs only | 11-22 |
| particles | π⁺π⁺: `ist == 0`, `id == 120` | identical charged pions, as in the task and 2611.08069 | 11-22 |
| energy | E = √(m² + p²), m from branch `e` | `e` is the mass. The π⁺ mass varies between 0.1380 and 0.1396 GeV in the file | 11-22 |
| acceptance | 0.15 < pT < 1.0 GeV/c, \|η\| < 1 | STAR/PHENIX-like cuts used by the group (2511.01808, 2611.08069) | 11-22 |
| kT range | 0.20 ≤ kT < 0.30 GeV/c | two of the group's standard 50 MeV bins merged. Best statistics in this file (≈90 k pairs after the Q cut) | 11-22 |
| frame | LCMS, Bertsch-Pratt out/side/long, ρ from Kincses, Nagy, Csanád, Commun. Phys. 8, 55 (2025), Eqs. 13-15 (time term in ρ_out, ρ_long) | ρ = r − βt is the vector conjugate to q in the Bose-Einstein phase | 11-22 |
| pair cut | Q_LCMS < √(0.15 GeV · m_T), m_T at the bin center (kT = 0.25 GeV/c gives Q < 0.207 GeV/c) | as in 2511.01808 / 2611.00996 / 2611.08069. Keeps only pairs in the femtoscopic (small-q) region | 11-22 |
| D(ρ) histogram | TH3D, 211 bins per axis over [−100, 100] fm (Δρ = 0.948 fm) | as in 2611.00996. Odd N puts ρ = 0 at a bin center. Gives Δq = 2πħc/200 fm = 6.2 MeV/c and q_Nyquist ≈ 0.65 GeV/c | 11-22 |
| symmetrization | each pair filled at +ρ and −ρ with weight ½ | D(ρ) = D(−ρ) for identical particles. Exact, unlike the random sign of 2611.08069, and makes the FFT real (Im F = 0 is a check) | 11-22 |
| code | C++ ROOT macros (ACLiC), reading as in the group's tree_reader.C | FFT via TVirtualFFT must be C++ (it hung in PyROOT). One language for the pipeline | 11-22 |
| C(q) normalization | C = 1 + Re F[D](q)/F[D](0), F[D](0) = in-range sum | as asked in the task. C(0) = 2 exactly. The 37 % of pairs outside ±100 fm (long-lived decays) are not part of D | 11-22 |
| FFT | FFTW 3D real-to-complex via ROOT TVirtualFFT, grid centered (ifftshift) | centering makes F real for symmetric D (Im/F(0) ~ 10⁻¹⁶). The q grid has Δq = 6.2 MeV/c, \|q_i\| ≤ 0.65 GeV/c | 11-22 |
| errors on C(q) | std over the 6 hydro-event blocks / √6 | the blocks are the independent fireballs in the file. Gives real errors including point-to-point correlations | 11-22 |
| fit function | C = 1 + λ exp(−[(q_o²R_o² + q_s²R_s² + q_l²R_l²)/(ħc)²]^{α/2}) | the task's 3D Lévy form. ħc explicit (q in GeV/c, R in fm) | 11-28 |
| fit points | independent half of the q grid, q = 0 excluded, 0 < \|q\| < 0.3 GeV/c | C(−q) = C(q) would double-count. C(0) = 2 by construction. Range as in 2611.00996 (0.2/0.4 give identical results) | 11-28 |
| fit method | χ² with Minuit2, limits 0 ≤ λ ≤ 2 and 0.2 ≤ α ≤ 2, errors × √(χ²/NDF) if > 1 | keeps λ physical and α in the stable range | 11-28 |
| errors | statistical only, from the spread over the 6 hydro events | the task asks for the fitted parameters; fit and grid variants were run as checks | 11-29 |
| 1D fallback | fit of each slice with 1 + λ exp(−\|q_i R_i/ħc\|^α) | exactly the slice of the 3D function. Shows the direction dependence of α | 11-28 |
