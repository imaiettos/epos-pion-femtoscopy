// make_D.C -- Step 3: build the 3D pair-separation distribution D(rho)
// of same-event pi+pi+ pairs in the LCMS (Bertsch-Pratt out/side/long).
//
// Reading follows the group's tree_reader.C (SetBranchAddress, fixed arrays);
// added: ist and the freeze-out coordinates x, y, z, t.
//
// rho definition: Kincses, Nagy, Csanad, Commun. Phys. 8, 55 (2025), Eqs. 13-15.
// Pair cut:       Q_LCMS < sqrt(A * mT), A = 0.15 GeV (arXiv:2511.01808, 2611.00996).
//
// Run (from analysis_task/):
//   root -l -b -q -e 'gSystem->Load("libGenVector")' \
//        'code/make_D.C+("data/z-gg2my59a-1.root","results/D_kT200_300.root")'

#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH3D.h>
#include <Math/Vector4D.h>
#include <Math/BoostZ.h>
#include <iostream>
#include <vector>
#include <cmath>

using namespace std;

// ------------------------------------------------------------ settings
const int    npMax    = 84000;   // max particles per event (as in tree_reader.C)
const int    PION_ID  = 120;     // EPOS code of pi+
const double PT_MIN   = 0.15, PT_MAX = 1.0, ETA_MAX = 1.0;   // GeV/c, -
const double KT_MIN   = 0.20, KT_MAX = 0.30;                 // GeV/c
const double M_PION   = 0.13957;                             // GeV, only for mT of the bin centre
const double A_QCUT   = 0.15;                                // GeV
const int    NBINS    = 211;     // odd -> rho = 0 is a bin centre
const double RHO_MAX  = 100.0;   // fm, histogram range [-RHO_MAX, RHO_MAX] per axis

struct Particle { double E, px, py, pz, t, x, y, z; };

// Pair quantities in the LCMS. K = (p1+p2)/2, q = p1-p2, r = x1-x2 (lab).
struct PairLCMS { double kT, qout, qside, qlong, rout, rside, rlong; };

PairLCMS ToLCMS(const Particle& a, const Particle& b)
{
  const double K0 = 0.5*(a.E + b.E),   Kx = 0.5*(a.px + b.px);
  const double Ky = 0.5*(a.py + b.py), Kz = 0.5*(a.pz + b.pz);
  const double q0 = a.E - b.E,  qx = a.px - b.px, qy = a.py - b.py, qz = a.pz - b.pz;
  const double t  = a.t - b.t,  rx = a.x - b.x,   ry = a.y - b.y,   rz = a.z - b.z;

  PairLCMS p;
  p.kT = sqrt(Kx*Kx + Ky*Ky);
  const double c  = Kx / p.kT, s = Ky / p.kT;      // cos(phi), sin(phi) of K_T
  const double K0L = sqrt(K0*K0 - Kz*Kz);          // pair energy in the LCMS

  // momentum difference: rotate to out/side, boost long with beta_L = Kz/K0
  p.qout  =  qx*c + qy*s;
  p.qside = -qx*s + qy*c;
  p.qlong = (K0*qz - Kz*q0) / K0L;

  // separation (Eqs. 13-15): rho = r' - beta' t' in the LCMS
  p.rout  =  rx*c + ry*s - p.kT/(K0L*K0L) * (K0*t - Kz*rz);
  p.rside = -rx*s + ry*c;
  p.rlong = (K0*rz - Kz*t) / K0L;
  return p;
}

// Independent cross-check with ROOT::Math boosts: boost both particles'
// momenta and positions to the LCMS, rotate to out/side/long and form
// rho = r' - (K'/K0') t'. Returns the largest relative deviation from ToLCMS,
// and the LCMS pair longitudinal momentum and q0 - beta_out q_out (both should be 0).
void CheckWithBoost(const Particle& a, const Particle& b, const PairLCMS& p,
                    double& maxDev, double& maxKlong, double& maxQ0)
{
  using ROOT::Math::PxPyPzEVector;
  PxPyPzEVector p1(a.px, a.py, a.pz, a.E), p2(b.px, b.py, b.pz, b.E);
  PxPyPzEVector x1(a.x, a.y, a.z, a.t),    x2(b.x, b.y, b.z, b.t);  // (x,y,z,t) as a 4-vector
  PxPyPzEVector K = 0.5*(p1 + p2);
  ROOT::Math::BoostZ toLCMS(-K.Pz()/K.E());        // GenVector boosts a vector *by* beta
  PxPyPzEVector Kl = toLCMS(K), ql = toLCMS(p1 - p2), rl = toLCMS(x1 - x2);

  const double c = Kl.Px()/Kl.Pt(), s = Kl.Py()/Kl.Pt();
  const double beta = Kl.Pt()/Kl.E();              // beta_out in the LCMS
  const double rout  =  rl.Px()*c + rl.Py()*s - beta*rl.E();   // rl.E() = t'
  const double rside = -rl.Px()*s + rl.Py()*c;
  const double rlong =  rl.Pz();
  const double qout  =  ql.Px()*c + ql.Py()*s;

  double dev = fabs(rout - p.rout) + fabs(rside - p.rside) + fabs(rlong - p.rlong);
  dev /= 1.0 + fabs(p.rout) + fabs(p.rside) + fabs(p.rlong);
  maxDev   = max(maxDev, dev);
  maxKlong = max(maxKlong, fabs(Kl.Pz()));
  maxQ0    = max(maxQ0, fabs(ql.E() - beta*qout));
}

void make_D(const char* infile  = "data/z-gg2my59a-1.root",
            const char* outfile = "results/D_kT200_300.root")
{
  TFile* fin = TFile::Open(infile);
  TTree* tree = fin ? (TTree*)fin->Get("teposevent") : nullptr;
  if (!tree) { cerr << "Could not open " << infile << endl; return; }

  static int   np, id[npMax], ist[npMax];
  static float mass[npMax], px[npMax], py[npMax], pz[npMax];
  static float x[npMax], y[npMax], z[npMax], t[npMax];
  tree->SetBranchAddress("np",  &np);
  tree->SetBranchAddress("id",  id);
  tree->SetBranchAddress("ist", ist);
  tree->SetBranchAddress("e",   mass);   // "e" is the MASS
  tree->SetBranchAddress("px",  px);
  tree->SetBranchAddress("py",  py);
  tree->SetBranchAddress("pz",  pz);
  tree->SetBranchAddress("x",   x);
  tree->SetBranchAddress("y",   y);
  tree->SetBranchAddress("z",   z);
  tree->SetBranchAddress("t",   t);

  const double kTc   = 0.5*(KT_MIN + KT_MAX);
  const double mTc   = sqrt(kTc*kTc + M_PION*M_PION);
  const double Q_MAX = sqrt(A_QCUT * mTc);
  cout << "kT in [" << KT_MIN << ", " << KT_MAX << ") GeV/c, mT(centre) = " << mTc
       << " GeV, Q_LCMS cut < " << Q_MAX << " GeV/c" << endl;

  // ---------------------------------------------------------- histograms
  TFile* fout = TFile::Open(outfile, "RECREATE");
  TH3D* hD = new TH3D("hD", "D(#rho);#rho_{out} [fm];#rho_{side} [fm];#rho_{long} [fm]",
                      NBINS, -RHO_MAX, RHO_MAX, NBINS, -RHO_MAX, RHO_MAX, NBINS, -RHO_MAX, RHO_MAX);
  hD->Sumw2();
  TH1D* hKt   = new TH1D("hKt",   "all pairs in acceptance;k_{T} [GeV/c];pairs", 100, 0, 1);
  TH1D* hQ    = new TH1D("hQ",    "pairs in k_{T} bin, before Q cut;Q_{LCMS} [GeV/c];pairs", 200, 0, 2);
  TH1D* hQout = new TH1D("hQout", "after Q cut;q_{out} [GeV/c];pairs",   100, -0.25, 0.25);
  TH1D* hQside= new TH1D("hQside","after Q cut;q_{side} [GeV/c];pairs",  100, -0.25, 0.25);
  TH1D* hQlong= new TH1D("hQlong","after Q cut;q_{long} [GeV/c];pairs",  100, -0.25, 0.25);
  TH1D* hNpi  = new TH1D("hNpi",  "#pi^{+} in acceptance per event;N;events", 100, 0, 1000);

  // accepted pairs (after the Q cut): LCMS separation and event number.
  // Lets make_C.C re-bin D(rho), split it into event blocks and do unbinned checks.
  TTree* tPairs = new TTree("pairs", "accepted pi+pi+ pairs");
  double tRout, tRside, tRlong;
  int tEvt;
  tPairs->Branch("rout",  &tRout,  "rout/D");
  tPairs->Branch("rside", &tRside, "rside/D");
  tPairs->Branch("rlong", &tRlong, "rlong/D");
  tPairs->Branch("evt",   &tEvt,   "evt/I");

  // ---------------------------------------------------------- loops
  long nKt = 0, nPairs = 0, nOutside = 0, nChecked = 0;
  double maxDev = 0, maxKlong = 0, maxQ0 = 0;
  vector<Particle> pions;

  const int nEvents = tree->GetEntries();
  for (int iEvt = 0; iEvt < nEvents; iEvt++) {
    tree->GetEntry(iEvt);
    if (np > npMax) { cerr << "np > npMax in event " << iEvt << endl; return; }

    // final-state pi+ in acceptance
    pions.clear();
    for (int i = 0; i < np; i++) {
      if (ist[i] != 0 || id[i] != PION_ID) continue;
      const double pt  = hypot(px[i], py[i]);
      if (pt < PT_MIN || pt > PT_MAX) continue;
      const double eta = asinh(pz[i] / pt);
      if (fabs(eta) > ETA_MAX) continue;
      const double p2 = pt*pt + double(pz[i])*pz[i];
      pions.push_back({sqrt(double(mass[i])*mass[i] + p2), px[i], py[i], pz[i],
                       t[i], x[i], y[i], z[i]});
    }
    hNpi->Fill(pions.size());

    // same-event pairs
    for (size_t i = 0; i < pions.size(); i++) {
      for (size_t j = i + 1; j < pions.size(); j++) {
        const PairLCMS p = ToLCMS(pions[i], pions[j]);
        hKt->Fill(p.kT);
        if (p.kT < KT_MIN || p.kT >= KT_MAX) continue;
        nKt++;
        const double Q = sqrt(p.qout*p.qout + p.qside*p.qside + p.qlong*p.qlong);
        hQ->Fill(Q);
        if (Q >= Q_MAX) continue;
        nPairs++;
        hQout->Fill(p.qout); hQside->Fill(p.qside); hQlong->Fill(p.qlong);
        tRout = p.rout; tRside = p.rside; tRlong = p.rlong; tEvt = iEvt;
        tPairs->Fill();

        // symmetric filling: D(rho) = D(-rho) for identical particles
        hD->Fill( p.rout,  p.rside,  p.rlong, 0.5);
        hD->Fill(-p.rout, -p.rside, -p.rlong, 0.5);
        if (fabs(p.rout) >= RHO_MAX || fabs(p.rside) >= RHO_MAX || fabs(p.rlong) >= RHO_MAX)
          nOutside++;

        if (nChecked < 20000) {   // cross-check the formulas on the first pairs
          CheckWithBoost(pions[i], pions[j], p, maxDev, maxKlong, maxQ0);
          nChecked++;
        }
      }
    }
    cout << "event " << iEvt << ": " << pions.size() << " pi+, pairs so far " << nPairs << endl;
  }

  // ---------------------------------------------------------- summary
  cout << "\nPairs in kT bin:              " << nKt
       << "\nPairs after Q_LCMS cut:       " << nPairs
       << "\nPairs with |rho_i| >= " << RHO_MAX << " fm: " << nOutside
       << "  (" << 100.0*nOutside/nPairs << " %, these are in under/overflow)"
       << "\nIntegral of D in range:       " << hD->Integral()
       << "  (sum of weights incl. overflow = " << nPairs << ")"
       << "\nCross-check on " << nChecked << " pairs:"
       << "\n  max rel. deviation rho (formula vs boost) = " << maxDev
       << "\n  max |K_long| in LCMS = " << maxKlong << " GeV/c"
       << "\n  max |q0 - beta_out q_out| in LCMS = " << maxQ0 << " GeV" << endl;

  fout->Write();
  fout->Close();
  cout << "Wrote " << outfile << endl;
}
