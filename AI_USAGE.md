# AI usage log

Tool: Claude Code (Anthropic, model Claude Opus 5.5), desktop app, used as an interactive assistant.
I decide on and check every physics and coding choice. This log records what the assistant did, so the final tools note is accurate.

| date | step | what the AI did | what I did / checked |
|---|---|---|---|
| 2026-11-22 | setup | Created `analysis_task/` with `data/` and `notes/`. | |
| 2026-11-22 | 1 — literature | Fetched and summarised the Methods of the Commun. Phys. paper ("Frame choice", Eqs. 9–15) and arXiv:2611.08069, 2611.00996, 2610.18257, 2610.16786, 2511.01808. Wrote `notes/step1_literature.md` with the ρ_out/side/long formulas, the Q_LCMS cut, binning, FFT and normalisation choices of each paper. Wrote out the derivation of the time term in ρ_out. Proposed default analysis choices. | *(to fill: which equations I checked against the papers myself)* |
| 2026-11-22 | 2 — data | Downloaded the ROOT file and `tree_reader.C` (sha256 recorded). Read the reader and summarised what it does and does not do. Listed the tree branches. Wrote `code/inspect_data.py`: multiplicities, mass check, freeze-out tail, pair counts per kT bin with the Q_LCMS cut. Found the 6×5 event structure and the 12–18 % long-lived-decay tail. Tested FFTW through ROOT `TVirtualFFT`. Wrote `notes/step2_data.md`. | *(to fill)* |
| 2026-11-22 | 3 — pair loop | Explained the design. Wrote `code/make_D.C`: selection, kT bin, LCMS q and ρ (Eqs. 13–15), Q_LCMS cut, symmetric TH3D filling, plus a cross-check of the formulas against explicit ROOT::Math boosts. Ran it and summarised the numbers and checks in `notes/step3_pairloop.md`. | *(to fill)* |
| 2026-11-22 | 3 — D(ρ) plots | Wrote `code/plot_D.C` (full projections vs ±3.3 fm band slices, identical axes, unit-area densities). Fixed a name clash with a macOS type and the legend/label layout. Wrote down the projection-vs-slice interpretation (Lévy tails). | *(to fill)* |
| 2026-11-22 | 4 — FFT | Explained the FFT design: normalisation, grid/resolution, centring, R2C symmetry, checks, block errors. Added the pair TTree to `make_D.C`. Wrote `code/make_C.C` (FFT, checks against direct cosine sums, 6-block errors, cross-term test) and `code/plot_C.C`. Ran the default grid and the grid variants. Documented everything in `notes/step4_fft.md`. | *(to fill)* |
| 2026-11-28 | 5 — fit | Explained the fit design. Wrote `code/fit_C.C` (3D and 1D Lévy χ² fits with Minuit2, error modes, fixed-α option). Ran the default fit and 8 systematic variants. Fixed a macOS name clash (`Point`). Wrote `notes/step5_fit.md` with results, systematics and interpretation. | *(to fill)* |
| 2026-11-28 | plots | Redesigned both figures for the write-up at the user's request: pull panels, pixel fonts, shared header, identical axes, parameters per panel. | *(to fill)* |
| 2026-11-28 | deliverables | Drafted the 2-page summary (`summary/summary.tex`, compiled to PDF), README, `run_all.sh`, `.gitignore`, `data.sha256`, and the tools note (Sec. 4 of the summary). | *(to fill: what I rewrote/checked in the text)* |
