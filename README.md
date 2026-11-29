# π⁺π⁺ Bose-Einstein correlations from the EPOS freeze-out source

Short analysis task (ELTE femtoscopy group). Input: the pre-generated EPOS dataset provided with the task (`z-gg2my59a-1.root`, 30 Au+Au events at 200 GeV, from femto.elte.hu). EPOS itself was not run here. The whole analysis runs on a laptop in about 2 minutes.

Steps:
- 3D pair-separation distribution D(ρ) of same-event π⁺π⁺ pairs in the LCMS, built from the EPOS freeze-out coordinates.
- 3D FFT to the correlation function `C(q) = 1 + F[D](q) / F[D](0)`, no final-state interactions.
- 3D Lévy fit C(q) = 1 + λ exp(−|q_o²R_o² + q_s²R_s² + q_l²R_l²|^{α/2}).

**Summary (2 pages + 1 page of references): [`summary/summary.pdf`](summary/summary.pdf)**

## Result (EPOS Au+Au 200 GeV, 0-5%, 0.20 < k_T < 0.30 GeV/c)
| λ | R_out [fm] | R_side [fm] | R_long [fm] | α |
|---|---|---|---|---|
| 1.10 ± 0.003 | 8.82 ± 0.03 | 8.22 ± 0.03 | 9.11 ± 0.03 | 1.37 ± 0.004 |

Statistical errors from the 6 hydro events, χ²/NDF = 1.76. Gaussian (α = 2) and exponential/Cauchy (α = 1) fits are clearly worse. Separate 1D fits of the slices give α ≈ 1.6 (out), 1.7 (side) and 1.2 (long).

![C(q) slices with fits](plots/C_fit.png)
![D(rho) slices](plots/D_slices.png)

## Main choices
| | |
|---|---|
| particles | π⁺ (`id == 120`), final state (`ist == 0`), E = √(m² + p²) with m from branch `e` (the mass) |
| acceptance | 0.15 < p_T < 1.0 GeV/c, \|η\| < 1 |
| pairs | same event, 0.20 ≤ k_T < 0.30 GeV/c, Q_LCMS < √(0.15 GeV · m_T) = 0.207 GeV/c |
| frame | LCMS with out/side/long axes, ρ from Kincses, Nagy, Csanád, Commun. Phys. 8, 55 (2025), Eqs. 13-15 (time term included) |
| D(ρ) | TH3D, 211³ bins over ±100 fm, each pair filled at ±ρ with weight ½ (exactly symmetric) |
| FFT | FFTW 3D real-to-complex via ROOT `TVirtualFFT`, centered grid, Δq = 6.2 MeV/c, \|q_i\| ≤ 0.65 GeV/c |
| errors | spread of C(q) over the 6 independent hydro events in the file (30 events = 6 × 5 freeze-out samples) |
| fit | χ² (Minuit2) on the independent half of the grid, 0 < \|q\| < 0.3 GeV/c, 0 ≤ λ ≤ 2, 0.2 ≤ α ≤ 2 |

All choices with justification: [`notes/choices.md`](notes/choices.md). Step-by-step notes, numbers and checks: [`notes/`](notes/).

## Repository layout
```
code/inspect_data.py   first look at the data: multiplicities, freeze-out tail, pair counts per kT
code/make_D.C          pair loop: selection, LCMS q and rho, Q_LCMS cut, 3D D(rho) + pair tree
code/plot_D.C          D(rho) projections and slices           -> plots/D_slices.png
code/make_C.C          FFT D -> C(q), checks, 6-block errors   -> results/C_*.root
code/plot_C.C          C(q) slices                              -> plots/C_slices.png
code/fit_C.C           3D and 1D Levy fits, figure             -> plots/C_fit.png
results/*.log          printed output of every step (numbers quoted in notes and summary)
notes/                 step-by-step notes (step1 ... step5), choices.md, STATUS.md
summary/               2-page summary (LaTeX + PDF)
AI_USAGE.md            log of how an AI assistant was used
```

## How to run
Needs ROOT ≥ 6.30 with FFTW (`root-config --has-fftw3`), Python with `uproot` and `numpy`, and `pdflatex` for the summary.

```bash
./run_all.sh
```

This downloads the data from femto.elte.hu into `data/` (not stored here), checks the checksums in `data.sha256`, and runs all steps in about 2 minutes. The default commands use a conda environment called `hep`. Override them with, for example, `ROOTCMD="root -l -b -q" PY="python3" ./run_all.sh`.

## Checks built into the code
- ρ formulas vs. an explicit `ROOT::Math` boost (agreement 5×10⁻¹⁵), and K_long = 0 in the LCMS.
- C(0) = 2, Im F/F(0) ~ 10⁻¹⁶, FFT = explicit cosine sum over bins, unbinned sum over pairs agrees to < 10⁻³.
- No out-long cross term.
- Grid variants (111/311 bins, ±150 fm) to check that the binning is converged.

## Tools
ROOT 6.30 (FFTW, Minuit2, GenVector), Python/uproot, LaTeX. An AI assistant (Claude Code) was used interactively, see [`AI_USAGE.md`](AI_USAGE.md) and Sec. 4 of the summary.
