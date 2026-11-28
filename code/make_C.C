// make_C.C -- Step 4: Bose-Einstein correlation function from D(rho) by FFT.
//
//   C(q) = 1 + Re F[D](q) / F[D](0),   F[D](q) = sum_rho D(rho) exp(i q.rho / hbar c)
//
// (no final-state interactions, plane waves). FFTW via ROOT's TVirtualFFT.
//
// D(rho) is rebuilt from the pair tree written by make_D.C, so the grid
// (number of bins N, range +-RHO_MAX) can be varied without redoing the pair
// loop. With N odd, rho = 0 is a bin centre and the q grid is
//   q_m = m * dq,  m = -(N-1)/2 ... (N-1)/2,  dq = 2 pi hbar c / (2 RHO_MAX).
//
// Errors: the 30 events are 6 hydro events x 5 freeze-out samples. C(q) is
// also computed for each of the 6 blocks; the error of the full C is the
// standard deviation over blocks / sqrt(6).
//
// Run (from analysis_task/):
//   root -l -b -q 'code/make_C.C+("results/D_kT200_300.root","results/C_kT200_300.root",211,100.)'

#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TVirtualFFT.h>
#include <iostream>
#include <vector>
#include <cmath>

using namespace std;

const double HBARC = 0.1973269804;   // GeV fm
const int    N_BLOCKS = 6;           // hydro events in the file
const int    EVENTS_PER_BLOCK = 5;   // freeze-out samples per hydro event

struct Rho { double out, side, lng; int evt; };

// D(rho) on an n^3 grid over [-rhoMax, rhoMax], symmetric filling (+rho and -rho, weight 1/2).
// block < 0: all events; otherwise only events of that hydro block.
TH3D* FillD(const vector<Rho>& pairs, int n, double rhoMax, int block, const char* name)
{
  TH3D* h = new TH3D(name, ";#rho_{out} [fm];#rho_{side} [fm];#rho_{long} [fm]",
                     n, -rhoMax, rhoMax, n, -rhoMax, rhoMax, n, -rhoMax, rhoMax);
  h->SetDirectory(nullptr);
  for (const Rho& r : pairs) {
    if (block >= 0 && r.evt / EVENTS_PER_BLOCK != block) continue;
    h->Fill( r.out,  r.side,  r.lng, 0.5);
    h->Fill(-r.out, -r.side, -r.lng, 0.5);
  }
  return h;
}

// Index helpers. Grid index a = 0..n-1 of the FFT <-> signed offset m = -(n-1)/2..(n-1)/2.
// FFT convention: offset m sits at index a = m (m >= 0) or a = m + n (m < 0).
inline int Offset(int a, int n) { return a <= (n - 1)/2 ? a : a - n; }
inline int BinOf(int m, int n)  { return m + (n - 1)/2 + 1; }      // histogram bin of offset m

// C(q) from D(rho). Returns a TH3D on the q grid; maxImRel = max |Im F| / F(0).
TH3D* CorrelationFromD(const TH3D* hD, TVirtualFFT* fft, const char* name, double& maxImRel)
{
  const int n  = hD->GetNbinsX();
  const int nc = n/2 + 1;                       // R2C output length of the last dimension
  const int h  = (n - 1)/2;
  const double dq = 2*M_PI*HBARC / (n * hD->GetXaxis()->GetBinWidth(1));

  // input: circular shift so that rho = 0 is at FFT index 0 (otherwise F gets a phase)
  for (int a = 0; a < n; a++)
    for (int b = 0; b < n; b++)
      for (int c = 0; c < n; c++)
        fft->SetPoint((a*n + b)*n + c,
                      hD->GetBinContent(BinOf(Offset(a,n),n), BinOf(Offset(b,n),n), BinOf(Offset(c,n),n)));
  fft->Transform();

  double F0, im;
  fft->GetPointComplex(0, F0, im);              // F[D](0) = sum of D in range

  TH3D* hC = new TH3D(name, ";q_{out} [GeV/c];q_{side} [GeV/c];q_{long} [GeV/c]",
                      n, -(h + 0.5)*dq, (h + 0.5)*dq, n, -(h + 0.5)*dq, (h + 0.5)*dq,
                      n, -(h + 0.5)*dq, (h + 0.5)*dq);
  hC->SetDirectory(nullptr);
  maxImRel = 0;
  for (int a = 0; a < n; a++)
    for (int b = 0; b < n; b++)
      for (int c = 0; c < nc; c++) {            // only q_long >= 0 is stored by R2C ...
        double re;
        fft->GetPointComplex((a*n + b)*nc + c, re, im);
        const int ma = Offset(a,n), mb = Offset(b,n), mc = c;
        const double C = 1.0 + re / F0;
        hC->SetBinContent(BinOf( ma,n), BinOf( mb,n), BinOf( mc,n), C);
        hC->SetBinContent(BinOf(-ma,n), BinOf(-mb,n), BinOf(-mc,n), C);   // ... C(-q) = C(q)
        maxImRel = max(maxImRel, fabs(im) / F0);
      }
  return hC;
}

// 1D slice of a 3D histogram through the central bin along axis 0/1/2
TH1D* Slice(const TH3D* h3, int axis, const char* name)
{
  const int n = h3->GetNbinsX(), c = (n + 1)/2;
  const TAxis* ax = axis == 0 ? h3->GetXaxis() : axis == 1 ? h3->GetYaxis() : h3->GetZaxis();
  TH1D* h = new TH1D(name, Form(";%s;C", ax->GetTitle()), n, ax->GetXmin(), ax->GetXmax());
  for (int i = 1; i <= n; i++) {
    const int ix = axis == 0 ? i : c, iy = axis == 1 ? i : c, iz = axis == 2 ? i : c;
    h->SetBinContent(i, h3->GetBinContent(ix, iy, iz));
    h->SetBinError(i, h3->GetBinError(ix, iy, iz));
  }
  return h;
}

void make_C(const char* infile = "results/D_kT200_300.root",
            const char* outfile = "results/C_kT200_300.root",
            int n = 211, double rhoMax = 100.0)
{
  if (n % 2 == 0) { cerr << "use an odd number of bins" << endl; return; }

  // ---------------------------------------------------------- read pairs
  TFile* fin = TFile::Open(infile);
  TTree* t = fin ? (TTree*)fin->Get("pairs") : nullptr;
  if (!t) { cerr << "pair tree not found in " << infile << endl; return; }
  Rho r;
  t->SetBranchAddress("rout", &r.out);
  t->SetBranchAddress("rside", &r.side);
  t->SetBranchAddress("rlong", &r.lng);
  t->SetBranchAddress("evt", &r.evt);
  vector<Rho> pairs;
  for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); pairs.push_back(r); }

  const double drho = 2*rhoMax / n;
  const double dq = 2*M_PI*HBARC / (2*rhoMax);
  cout << "pairs: " << pairs.size() << ",  grid: " << n << "^3 bins over +-" << rhoMax
       << " fm (drho = " << drho << " fm)\n"
       << "q grid: dq = " << dq*1000 << " MeV/c, |q_i| <= " << (n - 1)/2*dq << " GeV/c" << endl;

  // ---------------------------------------------------------- full C(q)
  TH3D* hD = FillD(pairs, n, rhoMax, -1, "hD");
  const double inRange = hD->Integral(1, n, 1, n, 1, n);
  cout << "fraction of pairs inside the grid: " << inRange / pairs.size() << endl;

  // check: identical to the histogram made by make_D.C (default grid only)
  TH3D* hDref = (TH3D*)fin->Get("hD");
  if (hDref && hDref->GetNbinsX() == n && fabs(hDref->GetXaxis()->GetXmax() - rhoMax) < 1e-9) {
    double maxDiff = 0;
    for (int i = 1; i <= n; i++) for (int j = 1; j <= n; j++) for (int k = 1; k <= n; k++)
      maxDiff = max(maxDiff, fabs(hD->GetBinContent(i,j,k) - hDref->GetBinContent(i,j,k)));
    cout << "check: max |D(tree) - D(make_D)| = " << maxDiff << endl;
  }

  int dims[3] = {n, n, n};
  TVirtualFFT* fft = TVirtualFFT::FFT(3, dims, "R2C ES K");
  if (!fft) { cerr << "no FFT backend" << endl; return; }

  double maxIm;
  TH3D* hC = CorrelationFromD(hD, fft, "hC", maxIm);
  const int c0 = (n + 1)/2;
  cout << "check: C(0) = " << hC->GetBinContent(c0, c0, c0)
       << ",  max |Im F| / F(0) = " << maxIm << endl;

  // ---------------------------------------------------------- direct cross-checks
  // F at a few grid points: (a) cosine sum over histogram bins, (b) over the pairs (unbinned)
  const int mList[][3] = {{1,0,0}, {0,3,0}, {0,0,5}, {2,-3,4}, {10,5,-7}, {48,0,0}, {0,0,48}};
  cout << "\n  q = (qo, qs, ql) [GeV/c]          C(FFT)     C(bin sum)  C(unbinned)" << endl;
  for (auto& m : mList) {
    const double qo = m[0]*dq, qs = m[1]*dq, ql = m[2]*dq;
    double sumBins = 0;
    for (int i = 1; i <= n; i++) for (int j = 1; j <= n; j++) for (int k = 1; k <= n; k++) {
      const double w = hD->GetBinContent(i,j,k);
      if (w == 0) continue;
      sumBins += w * cos((qo*hD->GetXaxis()->GetBinCenter(i) + qs*hD->GetYaxis()->GetBinCenter(j)
                          + ql*hD->GetZaxis()->GetBinCenter(k)) / HBARC);
    }
    double sumPairs = 0, nIn = 0;
    for (const Rho& p : pairs) {
      if (fabs(p.out) >= rhoMax || fabs(p.side) >= rhoMax || fabs(p.lng) >= rhoMax) continue;
      sumPairs += cos((qo*p.out + qs*p.side + ql*p.lng) / HBARC);
      nIn++;
    }
    printf("  (%6.3f, %6.3f, %6.3f)   %10.5f  %10.5f  %10.5f\n", qo, qs, ql,
           hC->GetBinContent(BinOf(m[0],n), BinOf(m[1],n), BinOf(m[2],n)),
           1 + sumBins / inRange, 1 + sumPairs / nIn);
  }

  // ---------------------------------------------------------- errors from the 6 hydro blocks
  vector<double> s1(hC->GetNcells(), 0.0), s2(hC->GetNcells(), 0.0);
  for (int b = 0; b < N_BLOCKS; b++) {
    TH3D* hDb = FillD(pairs, n, rhoMax, b, "hDb");
    double im;
    TH3D* hCb = CorrelationFromD(hDb, fft, "hCb", im);
    for (int i = 0; i < hCb->GetNcells(); i++) {
      const double v = hCb->GetBinContent(i);
      s1[i] += v; s2[i] += v*v;
    }
    cout << "block " << b << ": " << hDb->Integral(1,n,1,n,1,n) << " pairs in grid" << endl;
    delete hDb; delete hCb;
  }
  for (int i = 0; i < hC->GetNcells(); i++) {
    const double mean = s1[i] / N_BLOCKS;
    const double var  = (s2[i] - N_BLOCKS*mean*mean) / (N_BLOCKS - 1);   // sample variance
    hC->SetBinError(i, sqrt(max(var, 0.0) / N_BLOCKS));
  }
  hC->SetBinError(c0, c0, c0, 0.0);   // C(0) = 2 by construction in every block

  // ---------------------------------------------------------- cross-term check
  // the fit function has no out-long term; then C(qo, 0, ql) = C(-qo, 0, ql)
  double sumPull2 = 0; int nPull = 0;
  const int mMax = int(0.1 / dq);
  for (int mo = 1; mo <= mMax; mo++)
    for (int ml = 1; ml <= mMax; ml++) {
      const double d = hC->GetBinContent(BinOf(mo,n), c0, BinOf(ml,n))
                     - hC->GetBinContent(BinOf(-mo,n), c0, BinOf(ml,n));
      const double e = hypot(hC->GetBinError(BinOf(mo,n), c0, BinOf(ml,n)),
                             hC->GetBinError(BinOf(-mo,n), c0, BinOf(ml,n)));
      if (e > 0) { sumPull2 += d*d/(e*e); nPull++; }
    }
  cout << "\ncheck out-long cross term: <pull^2> of C(qo,0,ql) - C(-qo,0,ql) for |q| < 0.1 GeV/c = "
       << sumPull2 / nPull << " (" << nPull << " points; ~1 if no cross term)" << endl;

  // ---------------------------------------------------------- output
  TFile* fout = TFile::Open(outfile, "RECREATE");
  hC->Write();
  Slice(hC, 0, "C_out")->Write();
  Slice(hC, 1, "C_side")->Write();
  Slice(hC, 2, "C_long")->Write();
  TH1D info("info", "grid info;;", 4, 0, 4);   // n, rhoMax, dq, fraction in grid
  info.SetBinContent(1, n); info.SetBinContent(2, rhoMax);
  info.SetBinContent(3, dq); info.SetBinContent(4, inRange / pairs.size());
  info.Write();
  fout->Close();
  cout << "Wrote " << outfile << endl;
}
