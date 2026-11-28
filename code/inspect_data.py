"""Step 2: inspect the EPOS file before writing the pair analysis.

Prints: header info, per-event multiplicities, checks on the pi+ mass and the
freeze-out coordinates, and the number of pi+pi+ pairs per kT bin (with and
without the Q_LCMS cut) so that a kT bin with enough statistics can be chosen.

Usage:  conda run -n hep python -I code/inspect_data.py data/z-gg2my59a-1.root
"""
import sys
import numpy as np
import uproot

PION_ID = 120          # EPOS code for pi+
PION_MASS = 0.13957    # GeV/c^2, only used as a cross-check of the 'e' branch
PT_MIN, PT_MAX, ETA_MAX = 0.15, 1.0, 1.0   # acceptance (as in arXiv:2511.01808)
A_QCUT = 0.15          # GeV, Q_LCMS < sqrt(A * mT)

fname = sys.argv[1]
f = uproot.open(fname)

head = f["teposhead"].arrays(library="np")
print("Header:", {k: v[0] for k, v in head.items()})

branches = ["np", "bim", "id", "ist", "e", "px", "py", "pz", "x", "y", "z", "t"]
ev = f["teposevent"].arrays(branches, library="np")
n_events = len(ev["np"])
print(f"\nEvents: {n_events},  max np = {ev['np'].max()} (reader array size 84000)")

# ---------------------------------------------------------------- per event
kt_edges = np.arange(0.175, 0.7251, 0.05)
pairs_all = np.zeros(len(kt_edges) - 1)
pairs_qcut = np.zeros(len(kt_edges) - 1)
all_ist = []

print(f"\n{'evt':>4} {'b[fm]':>6} {'np':>6} {'ist==0':>7} {'pi+':>5} {'pi+ acc':>8}")
for i in range(n_events):
    ist, pid = ev["ist"][i], ev["id"][i]
    all_ist.append(np.unique(ist))
    fs_pip = (ist == 0) & (pid == PION_ID)

    m = ev["e"][i][fs_pip]                       # 'e' branch is the MASS
    px, py, pz = ev["px"][i][fs_pip], ev["py"][i][fs_pip], ev["pz"][i][fs_pip]
    pt = np.hypot(px, py)
    p = np.sqrt(pt**2 + pz**2)
    eta = np.arcsinh(pz / np.where(pt > 0, pt, 1e-12))   # pT=0 -> |eta| huge, fails cut
    acc = (pt > PT_MIN) & (pt < PT_MAX) & (np.abs(eta) < ETA_MAX)
    print(f"{i:4d} {ev['bim'][i]:6.2f} {ev['np'][i]:6d} {np.sum(ist == 0):7d} "
          f"{np.sum(fs_pip):5d} {np.sum(acc):8d}")

    if i == 0:  # cross-checks on the first event only
        print(f"     pi+ mass from 'e': min {m.min():.5f}  max {m.max():.5f} GeV")
        t = ev["t"][i][fs_pip]
        r = np.hypot(ev["x"][i][fs_pip], ev["y"][i][fs_pip])
        print(f"     freeze-out t: min {t.min():.1f}  median {np.median(t):.1f}  max {t.max():.1f}  [fm/c]")
        print(f"     freeze-out r_T: median {np.median(r):.1f}  max {r.max():.1f}  [fm]")

    # pairs (i<j) in acceptance: kT and Q_LCMS
    E = np.sqrt(m**2 + p**2)[acc]
    px, py, pz = px[acc], py[acc], pz[acc]
    a, b = np.triu_indices(len(E), k=1)
    Kx, Ky = 0.5 * (px[a] + px[b]), 0.5 * (py[a] + py[b])
    Kz, K0 = 0.5 * (pz[a] + pz[b]), 0.5 * (E[a] + E[b])
    kT = np.hypot(Kx, Ky)
    q0, qx, qy, qz = E[a] - E[b], px[a] - px[b], py[a] - py[b], pz[a] - pz[b]
    # LCMS: longitudinal boost with beta_L = Kz/K0, then out/side rotation
    q_out = (qx * Kx + qy * Ky) / kT
    q_side = (-qx * Ky + qy * Kx) / kT
    q_long = (K0 * qz - Kz * q0) / np.sqrt(K0**2 - Kz**2)
    Q_lcms = np.sqrt(q_out**2 + q_side**2 + q_long**2)
    mT_pair = np.sqrt(kT**2 + PION_MASS**2)
    passed = Q_lcms < np.sqrt(A_QCUT * mT_pair)
    pairs_all += np.histogram(kT, kt_edges)[0]
    pairs_qcut += np.histogram(kT[passed], kt_edges)[0]

print("\nist values present:", np.unique(np.concatenate(all_ist)))

print(f"\npi+pi+ pairs in acceptance, summed over {n_events} events:")
print(f"{'kT bin [GeV/c]':>16} {'all pairs':>11} {'Q_LCMS cut':>11}")
for lo, hi, na, nq in zip(kt_edges[:-1], kt_edges[1:], pairs_all, pairs_qcut):
    print(f"  {lo:.3f}-{hi:.3f}   {na:11.0f} {nq:11.0f}")
