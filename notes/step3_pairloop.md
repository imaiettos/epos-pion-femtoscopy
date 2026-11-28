# Step 3: Pair loop and D(ρ) (2026-11-22, first version)

Code: `code/make_D.C` (C++ ROOT macro, compiled with ACLiC). Output: `results/D_kT200_300.root`, log `results/make_D.log`.

    root -l -b -q -e 'gSystem->Load("libGenVector")' \
         'code/make_D.C+("data/z-gg2my59a-1.root","results/D_kT200_300.root")'

Run time ≈ 7 s for all 30 events.

## Numbers
- kT ∈ [0.20, 0.30) GeV/c, m_T(center) = 0.2863 GeV, which gives Q_LCMS < 0.2072 GeV/c.
- Pairs in the kT bin: 1 410 975. After the Q_LCMS cut: **94 508**.
- Pairs with any |ρ_i| ≥ 100 fm: 35 363 = **37.4 %**. These are in under/overflow (the long-lived decay halo, see step 2).
  - So the in-range integral is 59 145 = 62.6 % of the pairs. This is the λ that a normalization including overflow (as in 2611.00996) would give.
  - Our task normalization, F[D](0) = in-range sum, gives λ close to 1 instead.

## Sanity checks (all on the first 20 000 accepted pairs)
| check | result |
|---|---|
| ρ from Eqs. 13-15 vs explicit `ROOT::Math::BoostZ` of x1, x2, then ρ = r′ − β′t′ | max relative deviation 5×10⁻¹⁵ (passed) |
| K_long in the LCMS | ≤ 10⁻¹⁶ GeV/c (passed) |
| q0 − β_out q_out in the LCMS | ≤ 0.9 MeV (not 0), see note |
| D(ρ) = D(−ρ) | exact by construction (max difference 0) |
| np ≤ npMax | passed |

**Note on q0 ≠ β·q.** q·K = (m1² − m2²)/2 vanishes only for equal masses. In this file some π⁺ have m = 0.1380 instead of 0.1396 GeV, giving q·K ≈ 2×10⁻⁴ GeV² and q0 − β q_out ≈ 1 MeV (consistent with the value above).
- Effect on the Bose-Einstein phase: (q0 − β q_out)·t/ħc ≈ 0.001 × 10 fm / 0.197 ≈ 0.05 rad for core pairs, i.e. a < 0.1 % change of the cosine. Negligible.
- It also confirms that E really is computed from the per-particle mass.

## First look at D(ρ)
| axis | RMS for \|ρ\| < 50 fm | fraction of projection within \|ρ\| < 20 fm |
|---|---|---|
| out | 13.2 fm | 0.88 |
| side | 11.1 fm | 0.93 |
| long | 15.0 fm | 0.82 |

- The ordering long > out > side is plausible for central Au+Au at low kT.
- The RMS values are much larger than Lévy R values (~5-8 fm) because of the heavy tails, which is exactly why the Lévy shape is used.
- Statistics per 3D bin are low: about 50 counts at ρ = 0 in a 3×3-bin central "tube". **For the D(ρ) slices plots, use either full 1D projections or slices with a band of a few fm around 0 in the other two directions.** To be decided at the plotting step (Nov 24-25).

## D(ρ) slices plot (`code/plot_D.C`, output `plots/D_slices.png/.pdf`)
- Per direction there are two curves, each normalized to unit area and shown as a density [1/fm]:
  - **full projection**: sum over all in-range bins of the other two axes (59 145 pairs).
  - **band slice**: other two components with |ρ_j| < 3.32 fm, i.e. 7 central bins (3 500-4 000 pairs).
- Identical axes on all three pads: ρ ∈ [−60, 60] fm (linear), D ∈ [10⁻⁵, 0.5] fm⁻¹ (log y, log axes are only excluded for C(q) plots).
- **Observation:** in all three directions the slice has a higher, narrower peak and much steeper tails than the projection.
- **Interpretation:**
  - For an elliptically contoured 3D Lévy source, the 1D projection is again a 1D Lévy with the same α and R (stability under projection), with tails ∝ |ρ|^−(1+α).
  - A slice through the center follows the 3D density along an axis, with tails ∝ |ρ|^−(3+α).
  - For a Gaussian (α = 2) projection and slice have the same shape.
  - So the visible difference is already a qualitative hint that α < 2. That is also why D(ρ) fits in the papers use *projections*, while C(q) is shown as *slices*: a slice of the 3D Lévy C(q) is exactly 1 + λ exp(−|q_i R_i|^α).
- Statistics in the slice drop to single counts beyond |ρ| ≈ 30 fm. That is the price of the band, and why I show both.
