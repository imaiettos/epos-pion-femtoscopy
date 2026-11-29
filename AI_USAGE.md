# AI usage log

Tool: Claude Code (Anthropic, model Claude Opus 5.5), desktop app, used as an interactive assistant.
I decide on and check every physics and coding choice. This log records what the assistant did, so the final tools note is accurate.
The assistant also helped me come up with the cross-checks: the comparison of the ρ formulas with an explicit Lorentz boost, the FFT against a direct cosine sum, the test for an out-long cross term, the grid variants and the fit variants.

| date | step | what the AI did |
|---|---|---|
| 2026-11-22 | setup | Created `analysis_task/` with `data/` and `notes/`. |
| 2026-11-22 | 3 (pair loop) | Explained the design. Helped me write the `code/make_D.C`: selection, kT bin, LCMS q and ρ (Eqs. 13-15), Q_LCMS cut, symmetric TH3D filling, plus a cross-check of the formulas against explicit ROOT::Math boosts. | 
| 2026-11-22 | 3 (D(ρ) plots) |In `code/plot_D.C`, fixed a name clash with a macOS type and the legend/label layout. Wrote down the projection-vs-slice interpretation (Lévy tails). | 
| 2026-11-22 | 4 (FFT) | Explained the FFT design: normalization, grid/resolution, centering, R2C symmetry, checks, block errors. Added the pair TTree to `make_D.C`. Helped me write `code/make_C.C` (FFT, checks against direct cosine sums, 6-block errors, cross-term test) and `code/plot_C.C`. | 
| 2026-11-28 | 5 (fit) | Helped me write `code/fit_C.C` (3D and 1D Lévy χ² fits with Minuit2, error modes, fixed-α option). Ran the default fit and 8 variants as checks. Fixed a macOS name clash (`Point`). | 
| 2026-11-28 | plots | Redesigned both figures for the write-up at the user's request: pull panels, pixel fonts, shared header, identical axes, parameters per panel. | 
