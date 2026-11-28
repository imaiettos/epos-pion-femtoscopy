# Step 2: Data and reader inspection (2026-11-22)

Files in `data/` (downloaded 2026-11-22 from femto.elte.hu/docs/):
- `z-gg2my59a-1.root`, 58 MB, sha256 `baca8730…8db7`
- `tree_reader.C`, sha256 `2dc736d0…9976`

Script: `code/inspect_data.py`. Full output: `notes/step2_inspect_output.txt`.

## tree_reader.C (read before running)
- Opens the file, loops over the tree `teposevent`, fills pT for *all* particles and saves `ptdist.png`. Harmless.
- Reads only `np, id, e, px, py, pz`. No `ist` selection, no space-time coordinates.
- `e` is the mass (the comment in the macro confirms it).
- Fixed arrays `npMax = 84000`, but the largest event has np = 83 535, so it just fits. My code reads with uproot (variable-length arrays), so there is no fixed limit.

## File content
- Header: EPOS version 3259, Au(197,79)+Au, √s_NN = 200 GeV, `nfull = 6`, `nfreeze = 5`.
- Tree `teposevent`: 30 entries. Per particle: `px py pz e(mass) x y z t id ist ity ior jor zus`. Per event: `np bim` (impact parameter), `psi2…`, `ecci2…`.
- **30 events = 6 hydro events × 5 freeze-out samples.** `bim` repeats in blocks of 5 (1.82, 2.67, 1.79, 3.17, 1.99, 2.49 fm), and particle numbers differ within a block. So the 5 events in a block share the same hydro evolution but are independent Cooper-Frye samplings + afterburner. Every b < 3.2 fm, i.e. very central (≈0-5 %).
  - Consequence: the 30 events are not 30 independent fireballs. This is fine for same-event pairs, but must be kept in mind for any event-by-event error estimate (use the 6 blocks).
- `ist` values present: −2 −1 0 1 3 6 7 8 9 21 25 29 31. Only `ist == 0` is used.

## Final-state π⁺ (ist == 0, id == 120)
- About 2200-2770 per event. After 0.15 < pT < 1.0 GeV/c and |η| < 1: about 510-710 per event (18 383 in total).
- Mass branch: between 0.13800 and 0.13957 GeV. Not all π⁺ carry the PDG mass, so E must be computed per particle from `e`, as the task says.
- Freeze-out time: median ≈ 18 fm/c (accepted π⁺), but there is a huge tail.

### Long-lived decay tail (important)
| | fraction of accepted π⁺ |
|---|---|
| t > 100 fm/c | 18 % |
| t > 10⁶ fm/c | 13.5 % |
| t > 10¹² fm/c (≥ 1 mm) | 12.5 % |

These are pions from weak decays (K⁰_S at cτ ≈ 2.7 cm, Λ at 7.9 cm, K± at 3.7 m, …), which EPOS lets decay with their real lifetimes.
- They sit at |ρ| ≫ 100 fm, so the pairs they form fall outside any reasonable ρ grid, into the over/underflow bins.
- Under the task's normalisation, C = 1 + F[D](q)/F[D](0) with F[D](0) = the in-range sum, these pairs drop out, and C(0) = 2, λ ≈ 1.
- Under the papers' normalisation (total including overflow), they would give λ < 1: roughly (1 − 0.18)² ≈ 0.67 for the pair fraction where both pions are "core". This is the core-halo picture.
- **To report:** how many pairs land in overflow. It is the natural cross-check that relates our λ ≈ 1 to the λ < 1 of the papers.

## Pair statistics (π⁺π⁺ in acceptance, i < j, 30 events summed)
| kT [GeV/c] | all pairs | Q_LCMS < √(0.15 GeV · m_T) |
|---|---|---|
| 0.175-0.225 | 675 758 | 42 076 |
| 0.225-0.275 | 713 633 | 49 191 |
| 0.275-0.325 | 682 848 | 40 862 |
| 0.325-0.375 | 600 063 | 31 592 |
| 0.375-0.425 | 496 487 | 23 347 |
| 0.425-0.475 | 388 213 | 17 076 |
| 0.475-0.525 | 298 328 | 12 145 |
| 0.525-0.575 | 218 873 | 8 594 |
| 0.575-0.625 | 144 243 | 5 966 |
| 0.625-0.675 | 88 178 | 4 243 |
| 0.675-0.725 | 51 802 | 3 035 |

The Q cut keeps only ≈ 6 % of the pairs. That is expected: Q < 0.2 GeV/c is a small fraction of the full relative-momentum space.

**Is ~40-90 k pairs enough?** F[D](q)/F[D](0) is just the pair average of cos(q·ρ/ħc), so its statistical error is ≲ 1/√(2N) ≈ 0.003 for N ≈ 50 k. That is small compared with the peak height of 1.
- A sparse 3D histogram (most of the 211³ bins empty) is not a problem for the FFT. The FFT is linear, and binning only adds a small sinc-type smearing.
- It *is* a problem for looking at D(ρ) itself. Show 1D slices summed over a few central bins, or projections, rather than single-bin lines.

## FFTW
- ROOT 6.30/04 in the `hep` env is built with the `fftw3` feature, and `libFFTW.so` (the TVirtualFFT backend) plus `libfftw3` are in the env.
- Test of `TVirtualFFT::FFT(1, &n, "R2C ES K")` in a ROOT macro: backend `TFFTRealComplex`. Cos(2πi/8) on n = 8 gives F[1] = 4 = n/2, all other bins 0. Passed.
- The same call through PyROOT hung (killed after 2 min). So the FFT is done in a C++ ROOT macro, not in PyROOT.
- No scipy or matplotlib in the env, so plots will be made with ROOT.
