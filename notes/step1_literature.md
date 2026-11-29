# Step 1: Literature notes (2026-11-22)

Sources actually read (and how):
- Nature/Commun. Phys. 8, 55 (2025), Kincses, Nagy, Csanád, "Lévy walk of pions in heavy-ion collisions", arXiv:2409.10373, Methods ("Frame choice", Eqs. 9-15, and "Simulations/EPOS").
- arXiv:2611.00996, Árpási, Kovács, Kincses, Csanád, EPOS 3D D(ρ), FFT and 3D C(q) fit. *Closest to our task.*
- arXiv:2611.08069, Szilágyi, Csanád, Kincses, 4 methods compared (direct D fit, CRAB, numerical integration, FFT), EPOS3 0-10%.
- arXiv:2610.18257, Huang, Csanád, EPOS4 BES, 3D D(ρ), FFT and C(q).
- arXiv:2610.16786, Pórfy, Rácz, UrQMD SPS, 1D D(ρ), Q_LCMS cut + its systematic variation.
- arXiv:2511.01808 (EPJC 86, 333), Kincses et al., the "Ref. [12]" whose method/cuts 2611.00996 reuses. Source of the acceptance cuts.


## 1. LCMS frame and Bertsch-Pratt axes (Nature paper, Methods "Frame choice")

- PCMS (pair rest frame) is rejected because the source is strongly non-spherical there.
- LCMS: boost along the beam (z) such that K_long = 0.
- The out axis points along the transverse pair momentum (K_x, K_y, 0), the long axis is the beam direction, and the side axis is perpendicular to both.
- In LCMS: K = (K_out, 0, 0), β = (K_out/K_0, 0, 0), so for identical particles q_0 = β_out q_out (Eq. 12 of Commun. Phys. 8, 55 (2025)).

Definitions: K = (p1+p2)/2, r = x1 − x2 = (t, r_x, r_y, r_z) in the lab,
k_T = √(K_x²+K_y²), cos φ = K_x/k_T, sin φ = K_y/k_T.

Eqs. 13-15 of Commun. Phys. 8, 55 (2025) (the same equations appear in 2611.08069, 2610.18257 and 2610.16786):

    ρ_out  = r_x cosφ + r_y sinφ − k_T/(K_0² − K_z²) · (K_0 t − K_z r_z)
    ρ_side = −r_x sinφ + r_y cosφ
    ρ_long = (K_0 r_z − K_z t) / √(K_0² − K_z²)

### Where the time term comes from
1. Longitudinal boost with β_L = K_z/K_0, γ_L = K_0/√(K_0²−K_z²):
   - r_long' = γ_L (r_z − β_L t) = (K_0 r_z − K_z t)/√(K_0²−K_z²), which is ρ_long.
   - t' = γ_L (t − β_L r_z) = (K_0 t − K_z r_z)/√(K_0²−K_z²).
   - In the LCMS: K_0' = √(K_0²−K_z²), K_out' = k_T (k_T is invariant under the z boost).
2. ρ_out = r_out − β_out' t' with β_out' = k_T/K_0' gives exactly Eq. 13 of Commun. Phys. 8, 55 (2025).
3. Why ρ = r − β t: for identical on-shell particles q·K = 0 ⇒ q_0 = β·q (Eq. 12 of Commun. Phys. 8, 55 (2025)), so the plane-wave phase is
   q·x = q_0 t − q·r = −q·(r − β t) = −q·ρ.
   So ρ is exactly the 3-vector that is conjugate to the 3-momentum q in the Bose-Einstein phase: C(q) = 1 + ∫D(ρ) cos(q·ρ/ħc) d³ρ is exact (plane waves, no FSI). Only "out" gets a time term in the LCMS because β points along out there. In the lab ρ_long also carries one, and that time term survives in Eq. 15 of Commun. Phys. 8, 55 (2025).
4. The overall normalization of K cancels in all formulas (average or sum both work). Units: t in fm/c, so everything comes out in fm.

## 2. q_LCMS pair cut when filling D(ρ)

| paper | cut | variations |
|---|---|---|
| 2511.01808 (Ref. 12) | Q_LCMS < √(A·m_T), A = 0.15 GeV | 0.05 / 0.25 GeV |
| 2611.00996 | same, "as in Ref. [11,12]" | 0.05 / 0.25 GeV. This cut had the largest systematic effect |
| 2611.08069 | Q_LCMS < √(150 MeV/c · m_T) | none (m_T at kT-bin center) |
| 2610.16786 (UrQMD) | q_LCMS < √(m_T · 150 MeV) | 100 / 200 MeV |
| 2610.18257 | not stated (refers to PLB 876 (2026) 140423) | |

Q_LCMS = √(q_out² + q_side² + q_long²), with q = p1 − p2 boosted to the same LCMS (q_long' = γ_L(q_z − β_L q_0)).
Example: kT = 0.45 GeV/c gives m_T = 0.471 GeV and Q_LCMS < 0.266 GeV/c.

Why it is needed (stated + my physics reasoning):
- Stated reason: it "approximately corresponds to the usual fit limits applied in experimental analyses" (2511.01808). It is used "to discard wide-angle pairs outside the femtoscopic correlation region" (2611.08069).
- Physics: the source has x-p correlations (flow), so S depends on K, and only pairs with similar momenta (small q) build the Bose-Einstein peak. In data the source is only "seen" through those pairs. Pairs with a large q / wide opening angle come from distant parts of the fireball. If they are included, D(ρ) gets wider than the homogeneity region that the measured C(q) actually probes. The cut makes the model D(ρ) comparable to what the correlation function measures.
- The √m_T scaling follows the expected peak width: R ∝ ~1/√m_T (hydro), so the peak width ∝ 1/R ∝ √m_T.
- Caveat for discussion: the cut is applied in q but builds a distribution in ρ. The result therefore depends on the cut, which is why the papers vary A as a systematic.

## 3. Acceptance and kT (what the group uses)
- pT: 0.15 < pT < 1.0 GeV/c. |η| < 1 (2511.01808, 2611.08069). The Nature paper only says "kinematic cuts close to experimental analyses".
- π⁺π⁺ (2611.08069, 2610.18257).
- kT bins 50 MeV/c wide, from 0.175 up to 0.575 (2611.08069) or 0.725 GeV/c (2511.01808).
- Original samples: 30k (0-10%) or 300k (0-60%) EPOS Au+Au events at 200 GeV. Our file is probably much smaller. Check this in step 2, then pick the kT bin.

## 4. D(ρ) histogram, FFT, normalization, symmetrization

| | 2611.00996 | 2611.08069 |
|---|---|---|
| range per axis | [−100, 100] fm | [−150.5, 150.5] fm |
| bins per axis | 211 (default, 111/311 as syst.) | 301 (Δρ = 1 fm) |
| Δq = 2πħc/(NΔρ) | 6.2 MeV/c | 4.12 MeV/c |
| normalization | total integral incl. under/overflow | unit integral |
| symmetrization | not stated | random sign ±ρ per pair |
| FFT | Eq. 4 of 2611.00996, DFT on N³ grid | FFTW3 |
| fit range | sphere, |q| < q_max = 0.3 GeV/c (0.2/0.4 syst.) | cube 0 < q_i < 150 MeV/c |
| errors on C(q) | uniform, rescaled to χ²/NDF = 1 | χ² |

ħc = 0.197327 GeV·fm. The Nyquist limit is q_max = πħc/Δρ (≈ 0.65 GeV/c for 211 bins over 200 fm).

Odd N: this puts ρ = 0 at a bin center, so the grid is symmetric around 0 and the DFT of a symmetric D is real.

Range vs resolution trade-off (key for step 4):
- The ρ range L sets the q resolution: Δq = 2πħc/L.
- The ρ bin width Δρ sets the q reach: q_max = πħc/Δρ.
- If the range is too short, the Lévy tail is cut, and the peak at q ≲ 2πħc/L is not resolved.
- If the bins are too coarse, the peak (q ~ ħc/R ~ 30-40 MeV/c) is fine, but large-q structure folds back (aliasing).

Normalization subtlety to discuss. 2611.00996 divides by the total *including overflow*, so F[D](0) < 1, C(0) < 2, and λ measures the fraction of pairs inside ±100 fm (Lévy tails!). The task asks for C = 1 + F[D](q)/F[D](0) instead. That gives C(0) = 2 exactly by construction, so λ ≈ 1 is the expected "ideal" result. The deviation of the fitted λ from 1 then comes only from the shape (the Lévy form not describing the peak's very first bins), not from lost tail pairs. I will state this choice explicitly.

## 5. Fit function
C(q) = 1 + λ exp(−|q_o²R_o² + q_s²R_s² + q_l²R_l²|^{α/2} / (ħc)^α), with 5 parameters (λ, R_o, R_s, R_l, α), 0 < α ≤ 2.

This corresponds to a 3D Lévy pair source with scales R (the single-particle Lévy scale would be R/2^{1/α}, see 2611.08069 Eq. 13).

## Choices taken from this literature review
These were proposed after reading the papers and then used in the analysis. Where the final choice differs from the first proposal, the reason is given.

1. π⁺π⁺ (`id == 120`, `ist == 0`), 0.15 < pT < 1.0 GeV/c, |η| < 1. Energy E = √(m² + p²) with m from the `e` (mass) branch.
2. One kT bin: 0.20 ≤ kT < 0.30 GeV/c. First proposal was 0.175-0.375 GeV/c if the file turned out small. After counting pairs in step 2 (about 90 k after the Q cut), two standard 50 MeV bins were enough.
3. Q_LCMS < √(0.15 GeV · m_T), with m_T at the kT-bin center (as in 2611.08069), which gives Q < 0.207 GeV/c.
4. D(ρ): TH3D with 211 bins over [−100, 100] fm per axis (as in 2611.00996). Each pair is filled at both +ρ and −ρ with weight ½. This is exactly symmetric, unlike the random sign, which adds noise, and the imaginary part of the FFT then vanishes, which is a free check.
5. FFT with FFTW via ROOT TVirtualFFT, grid centered. C = 1 + Re F[D](q)/F[D](0). Checked C(0) = 2 and Im ≈ 0.
6. Fit within a sphere |q| < 0.3 GeV/c (0.2 and 0.4 as variations), with 0 ≤ λ ≤ 2 and 0.2 ≤ α ≤ 2. Errors from the spread of C(q) over the 6 hydro events in the file. First proposal was uniform errors rescaled to χ²/NDF = 1 (as in 2611.00996). These were kept as a systematic variation, because the 6-block errors are a real statistical estimate.
