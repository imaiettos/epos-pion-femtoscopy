#!/usr/bin/env bash
# Reproduce the full analysis (about 2 minutes). Run from the repository root.
# Needs ROOT (tested with 6.30 in a conda env "hep") with FFTW, and Python with uproot.
set -euo pipefail
ROOTCMD=${ROOTCMD:-"conda run -n hep root -l -b -q"}
PY=${PY:-"conda run -n hep python -I"}

mkdir -p data results plots

# 1. data (not stored in the repository)
if [ ! -f data/z-gg2my59a-1.root ]; then
  curl -sSfL -o data/z-gg2my59a-1.root https://femto.elte.hu/docs/z-gg2my59a-1.root
  curl -sSfL -o data/tree_reader.C     https://femto.elte.hu/docs/tree_reader.C
fi
shasum -a 256 -c data.sha256

# 2. inspection: multiplicities, freeze-out tail, pair counts per kT bin
$PY code/inspect_data.py data/z-gg2my59a-1.root | tee notes/step2_inspect_output.txt

# 3. pair loop -> D(rho), plots of its slices
$ROOTCMD -e 'gSystem->Load("libGenVector")' 'code/make_D.C+("data/z-gg2my59a-1.root","results/D_kT200_300.root")' | tee results/make_D.log
$ROOTCMD 'code/plot_D.C+("results/D_kT200_300.root","plots/D_slices")'

# 4. FFT -> C(q) (default grid + grid variants for systematics)
$ROOTCMD 'code/make_C.C+("results/D_kT200_300.root","results/C_kT200_300.root",211,100.)' | tee results/make_C.log
for nr in 111:100 311:100 317:150; do
  n=${nr%%:*}; r=${nr##*:}
  $ROOTCMD "code/make_C.C+(\"results/D_kT200_300.root\",\"results/C_kT200_300_N${n}_R${r}.root\",${n},${r}.)"
done | tee results/make_C_variants.log
$ROOTCMD 'code/plot_C.C+("results/C_kT200_300.root","plots/C_slices")'

# 5. fits: default (with figure) + systematic variants
$ROOTCMD 'code/fit_C.C+("results/C_kT200_300.root","default",0.3,0,0.,"plots/C_fit")' | tee results/fit_default.log
{
  $ROOTCMD 'code/fit_C.C+("results/C_kT200_300.root","uniform",0.3,1,0.,"")'
  $ROOTCMD 'code/fit_C.C+("results/C_kT200_300.root","qmax0.2",0.2,0,0.,"")'
  $ROOTCMD 'code/fit_C.C+("results/C_kT200_300.root","qmax0.4",0.4,0,0.,"")'
  $ROOTCMD 'code/fit_C.C+("results/C_kT200_300_N317_R150.root","N317R150",0.3,0,0.,"")'
  $ROOTCMD 'code/fit_C.C+("results/C_kT200_300_N311_R100.root","N311R100",0.3,0,0.,"")'
  $ROOTCMD 'code/fit_C.C+("results/C_kT200_300_N111_R100.root","N111R100",0.2,0,0.,"")'
  $ROOTCMD 'code/fit_C.C+("results/C_kT200_300.root","alpha2",0.3,0,2.,"")'
  $ROOTCMD 'code/fit_C.C+("results/C_kT200_300.root","alpha1",0.3,0,1.,"")'
} | grep -E "RESULT|1D |status" | tee results/fit_variants.log

# 6. summary
(cd summary && pdflatex -interaction=nonstopmode summary.tex >/dev/null && pdflatex -interaction=nonstopmode summary.tex >/dev/null)
echo "done: summary/summary.pdf"
