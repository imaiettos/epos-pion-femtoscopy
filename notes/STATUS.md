# Status (2026-11-28)

| step | status | notes |
|---|---|---|
| 1 literature | ✔ | `notes/step1_literature.md` |
| 2 data + reader | ✔ | `notes/step2_data.md` |
| 3 pair loop, D(ρ) | ✔ | `notes/step3_pairloop.md`, `plots/D_slices.png` |
| 4 FFT → C(q) | ✔ | `notes/step4_fft.md`, `plots/C_slices.png` |
| 5 3D + 1D Lévy fits, systematics | ✔ | `notes/step5_fit.md`, `plots/C_fit.png`, `results/fit_*.log` |
| 6 summary + tools note | ✔ | `summary/summary.pdf` (2 pages; Sec. 4 = tools note) |
| 7 README, run script | ✔ | `README.md`, `run_all.sh`, `.gitignore`, `data.sha256` |
| repository | **open** | needs a public GitHub repo (no `gh` CLI here), then replace the placeholder link in `summary/summary.tex` (`\repourl`) and recompile |

Before submitting (yours):
- Fill in the "what I did / checked" column of `AI_USAGE.md`, and check that Sec. 4 of the summary describes your own checks honestly.
- Read the summary once and adjust anything you would phrase differently.
- Optionally check the Q_LCMS-cut values against the arXiv PDFs yourself.

Note: EPOS was not run; the task provides a pre-generated EPOS file (30 events). All analysis runs locally in about 2 minutes.
