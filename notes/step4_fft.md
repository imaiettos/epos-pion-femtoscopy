# Step 4: FFT from D(ρ) to C(q) (2026-11-22)

Code: `code/make_C.C` (FFT + checks + block errors) and `code/plot_C.C` (slices).
Output: `results/C_kT200_300.root` (3D `hC` + slices `C_out/C_side/C_long` + `info`), log `results/make_C.log`, plots `plots/C_slices.png/.pdf`.

    root -l -b -q 'code/make_C.C+("results/D_kT200_300.root","results/C_kT200_300.root",211,100.)'
    root -l -b -q 'code/plot_C.C+("results/C_kT200_300.root","plots/C_slices")'

Run time ≈ 10 s (7 FFTs of 211³: the full sample + 6 blocks).

## Method (and why)
1. **D(ρ) is rebuilt from the pair tree** written by `make_D.C` (ρ_out, ρ_side, ρ_long, event number of each of the 94 508 accepted pairs). This allows other grids, event blocks and unbinned checks without redoing the pair loop.
   - Check: it is identical to the TH3D from `make_D.C` (max difference 0).
2. **Normalization:** C(q) = 1 + Re F[D](q)/F[D](0), with F[D](0) = the sum over the in-range bins, so C(0) = 2 by construction.
   - 62.6 % of the pairs are inside ±100 fm. The rest are in the long-lived-decay halo.
3. **Grid:** N = 211 per axis over ±100 fm gives Δρ = 0.948 fm, Δq = 2πħc/(200 fm) = **6.20 MeV/c**, |q_i| ≤ 105 Δq = **0.651 GeV/c**. ħc = 0.1973270 GeV fm.
4. **Centering:** before the FFT, circular shift (`ifftshift`) so that ρ = 0 is at FFT index 0. Without it, every F(q) would get a phase exp(2πi m·105/211).
5. **FFTW 3D real-to-complex** (`TVirtualFFT::FFT(3, n, "R2C ES K")`). It returns q_long ≥ 0 only. The other half is filled from C(−q) = C(q), which holds because D(ρ) = D(−ρ). Stored as a full centered TH3D (q = 0 at a bin center).
6. **Errors:** the 30 events are 6 hydro events × 5 freeze-out samples. C(q) is computed separately for each hydro block (8 000-12 000 in-range pairs each), and error = (sample std over the 6 blocks)/√6.
   - This is a real statistical error including the correlation between neighboring q points within a block. 2611.00996 instead uses uniform errors rescaled to χ²/NDF = 1.
   - C(0) has zero error (it is 2 in every block).

## Checks (from `results/make_C.log`)
| check | result |
|---|---|
| C(0) | **2** exactly (passed) |
| max \|Im F\|/F(0) | **1.3×10⁻¹⁶** (passed: centering right, D symmetric) |
| FFT vs explicit cosine sum over bins, 7 q points | identical to 5 digits (passed: index mapping and ħc factor right) |
| FFT vs cosine sum over pairs (no binning) | difference ≤ 8×10⁻⁴ (passed: binning effect negligible) |
| out-long cross term: C(q_o,0,q_l) vs C(−q_o,0,q_l), \|q\| < 0.1 GeV/c | ⟨pull²⟩ = 1.17 over 256 points: **no significant cross term**, so the fit function without R²_ol is justified |

Notes on the last check: with errors estimated from only 6 blocks, ⟨pull²⟩ is expected somewhat above 1 (t-distribution with 5 d.o.f.), so 1.17 is fully compatible with zero.

Direct comparison table:

| q = (q_o, q_s, q_l) [GeV/c] | C (FFT) | C (bin sum) | C (unbinned) |
|---|---|---|---|
| (0.006, 0, 0) | 1.90393 | 1.90393 | 1.90395 |
| (0, 0.019, 0) | 1.63338 | 1.63338 | 1.63365 |
| (0, 0, 0.031) | 1.16918 | 1.16918 | 1.16921 |
| (0.012, −0.019, 0.025) | 1.18523 | 1.18523 | 1.18541 |
| (0.062, 0.031, −0.043) | 1.00321 | 1.00321 | 1.00294 |
| (0.298, 0, 0) | 0.99914 | 0.99914 | 0.99927 |
| (0, 0, 0.298) | 1.00397 | 1.00397 | 1.00476 |

## C(q) slices (`plots/C_slices.png`)
- C(q_o,0,0), C(0,q_s,0), C(0,0,q_l) through q = 0. Linear q axes 0-0.2 GeV/c and C ∈ [0.9, 2.1] on all three pads.
- All start at exactly 2 and reach ≈ 1 within 0.05-0.07 GeV/c.
- **long:** the narrowest peak (largest R_long) but a slow tail up to ~0.1 GeV/c. That points to a smaller α / heavier spatial tail along the beam.
- **side:** the widest peak (smallest R_side) and the most Gaussian-looking shape.
- **Resolution warning:** with Δq = 6.2 MeV/c the long peak is sampled by only ~4 points above C = 1.2, see the grid variants below.

## Grid variants (systematics, as in 2611.00996)
See `results/make_C_variants.log`. Output: `results/C_kT200_300_N<N>_R<range>.root`.

| grid | Δρ [fm] | Δq [MeV/c] | q reach [GeV/c] | in-range pairs | C(0) | Im/F(0) | cross-term ⟨pull²⟩ |
|---|---|---|---|---|---|---|---|
| 211, ±100 fm (default) | 0.948 | 6.20 | 0.651 | 62.58 % | 2 | 1.3e-16 | 1.17 |
| 111, ±100 fm | 1.80 | 6.20 | 0.341 | 62.58 % | 2 | 0.9e-16 | 1.41 |
| 311, ±100 fm | 0.643 | 6.20 | 0.961 | 62.58 % | 2 | 1.5e-16 | 1.25 |
| 317, ±150 fm | 0.946 | **4.13** | 0.653 | 62.94 % | 2 | 1.6e-16 | 1.19 (576 pts) |

C at the same q points (first three grids share the q grid):

| q [GeV/c] | 111 bins | 211 bins | 311 bins | unbinned |
|---|---|---|---|---|
| (0.006, 0, 0) | 1.90380 | 1.90393 | 1.90393 | 1.90395 |
| (0, 0.019, 0) | 1.63282 | 1.63338 | 1.63355 | 1.63365 |
| (0, 0, 0.031) | 1.16850 | 1.16918 | 1.16912 | 1.16921 |
| (0.298, 0, 0) | 1.00096 | 0.99914 | 0.99908 | 0.99927 |
| (0, 0, 0.298) | 1.00579 | 1.00397 | 1.00521 | 1.00476 |

**Conclusions:**
- **ρ bin width (Δρ):** going from 211 to 311 bins changes C by ≤ 2×10⁻⁴ in the peak, so 211 bins is converged. With 111 bins the peak moves by ~10⁻³ and near q = 0.3 GeV/c it deviates by ~2×10⁻³ from the unbinned value: aliasing, because 0.3 GeV/c is close to its Nyquist limit of 0.34 GeV/c. So **do not fit up to 0.3 GeV/c with the 111-bin grid.** Use it only with a smaller fit range, or treat the difference as a binning systematic.
- **ρ range:** going from ±100 to ±150 fm raises the in-range fraction only from 62.6 % to 62.9 %. The halo pions are centimeters to meters away, far beyond either range, so the truncation of D does not matter for the core. The only effect is a 0.6 % change of F[D](0), i.e. ≈ 0.006 on λ.
- **q resolution:** the ±150 fm grid gives Δq = 4.1 MeV/c, so the narrow long peak gets ~50 % more points (C(0,0,21 MeV/c) = 1.37 is now on the grid). This variant is the main cross-check for the fitted R_long and α in step 5.
- All variants: C(0) = 2, Im ≈ 10⁻¹⁶, FFT = direct cosine sum, no out-long cross term.
