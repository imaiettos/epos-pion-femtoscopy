// fit_C.C -- Step 5: fit the 3D correlation function from make_C.C with
//
//   C(q) = 1 + lambda * exp( -[ (qo^2 Ro^2 + qs^2 Rs^2 + ql^2 Rl^2) / (hbar c)^2 ]^(alpha/2) )
//
// and, as a 1D fallback/cross-check, each slice C(q_i, 0, 0) with
//   C(q_i) = 1 + lambda_i * exp( -|q_i R_i / hbar c|^alpha_i )
// (which is exactly the slice of the 3D function).
//
// Fit points: only the independent half of the q grid (C(-q) = C(q) by
// construction), q = 0 excluded (C(0) = 2 exactly), |q| < qMax (sphere).
// Chi^2 minimisation with Minuit2. Limits: 0 <= lambda <= 2, 0.2 <= alpha <= 2.
//
// errMode 0: errors from the 6 hydro blocks (make_C.C)
// errMode 1: uniform errors, then parameter errors scaled to chi2/NDF = 1 (as arXiv:2611.00996)
// alphaFix > 0: alpha fixed to this value (e.g. 2 = Gaussian, 1 = exponential/Cauchy)
//
// Run (from analysis_task/):
//   root -l -b -q 'code/fit_C.C+("results/C_kT200_300.root","default",0.3,0,0.,"plots/C_fit")'

#include <TFile.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TGraph.h>
#include <TStyle.h>
#include <Math/Minimizer.h>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include <cmath>

using namespace std;

const double HBARC = 0.1973269804;   // GeV fm

struct QPoint { double q[3]; double C, err; };

struct FitResult {
  vector<double> par, err;
  double chi2 = 0; int ndf = 0; int status = -1;
};

// Generic chi^2 fit with Minuit2.
FitResult Fit(const vector<QPoint>& pts,
              function<double(const double*, const QPoint&)> model,
              const vector<string>& names, const vector<double>& start,
              const vector<double>& lo, const vector<double>& hi, const vector<bool>& fixed)
{
  const int nPar = names.size();
  auto chi2 = [&](const double* p) {
    double s = 0;
    for (const QPoint& pt : pts) { const double d = (pt.C - model(p, pt)) / pt.err; s += d*d; }
    return s;
  };
  ROOT::Math::Functor f(chi2, nPar);
  unique_ptr<ROOT::Math::Minimizer> m(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
  m->SetFunction(f);
  m->SetMaxFunctionCalls(100000);
  m->SetTolerance(0.01);
  m->SetPrintLevel(0);
  int nFree = 0;
  for (int i = 0; i < nPar; i++) {
    if (fixed[i]) m->SetFixedVariable(i, names[i], start[i]);
    else { m->SetLimitedVariable(i, names[i], start[i], 0.1*fabs(start[i]) + 0.01, lo[i], hi[i]); nFree++; }
  }
  m->Minimize();
  m->Hesse();

  FitResult r;
  r.status = m->Status();
  r.chi2 = m->MinValue();
  r.ndf = pts.size() - nFree;
  for (int i = 0; i < nPar; i++) { r.par.push_back(m->X()[i]); r.err.push_back(m->Errors()[i]); }
  return r;
}

// 3D Levy model, p = {lambda, Ro, Rs, Rl, alpha}
double Levy3D(const double* p, const QPoint& pt)
{
  const double x = (pt.q[0]*pt.q[0]*p[1]*p[1] + pt.q[1]*pt.q[1]*p[2]*p[2]
                  + pt.q[2]*pt.q[2]*p[3]*p[3]) / (HBARC*HBARC);
  return 1.0 + p[0] * exp(-pow(x, 0.5*p[4]));
}

// 1D Levy model along axis 0, p = {lambda, R, alpha}
double Levy1D(const double* p, const QPoint& pt)
{
  return 1.0 + p[0] * exp(-pow(fabs(pt.q[0]*p[1]/HBARC), p[2]));
}

void fit_C(const char* infile = "results/C_kT200_300.root", const char* tag = "default",
           double qMax = 0.3, int errMode = 0, double alphaFix = 0.0,
           const char* plotBase = "")
{
  TFile* f = TFile::Open(infile);
  TH3D* hC = f ? (TH3D*)f->Get("hC") : nullptr;
  if (!hC) { cerr << "hC not found in " << infile << endl; return; }
  const int n = hC->GetNbinsX(), h = (n - 1)/2;
  const double dq = hC->GetXaxis()->GetBinWidth(1);

  // ---------------------------------------------------------- 3D fit points
  // independent half: ml > 0, or ml == 0 and ms > 0, or ml == ms == 0 and mo > 0
  vector<QPoint> pts;
  for (int mo = -h; mo <= h; mo++)
    for (int ms = -h; ms <= h; ms++)
      for (int ml = 0; ml <= h; ml++) {
        if (ml == 0 && (ms < 0 || (ms == 0 && mo <= 0))) continue;
        const double qo = mo*dq, qs = ms*dq, ql = ml*dq;
        if (qo*qo + qs*qs + ql*ql >= qMax*qMax) continue;
        const int b = hC->GetBin(mo + h + 1, ms + h + 1, ml + h + 1);
        const double e = errMode == 0 ? hC->GetBinError(b) : 1.0;
        if (e <= 0) continue;
        pts.push_back({{qo, qs, ql}, hC->GetBinContent(b), e});
      }

  const bool fixA = alphaFix > 0;
  FitResult r3 = Fit(pts, Levy3D, {"lambda", "Ro", "Rs", "Rl", "alpha"},
                     {1.0, 6.0, 5.0, 7.0, fixA ? alphaFix : 1.5},
                     {0.0, 0.5, 0.5, 0.5, 0.2}, {2.0, 30., 30., 30., 2.0},
                     {false, false, false, false, fixA});
  // errors scaled with sqrt(chi2/NDF) (uniform errors: required; block errors: if chi2/NDF > 1)
  const double scale = sqrt(errMode == 1 ? r3.chi2/r3.ndf : max(1.0, r3.chi2/r3.ndf));

  printf("\n[%s] 3D fit, |q| < %.2f GeV/c, %s errors%s, %zu points, status %d\n", tag, qMax,
         errMode == 0 ? "block" : "uniform", fixA ? Form(", alpha fixed to %.1f", alphaFix) : "",
         pts.size(), r3.status);
  printf("  lambda = %.4f +- %.4f\n  R_out  = %.3f +- %.3f fm\n  R_side = %.3f +- %.3f fm\n"
         "  R_long = %.3f +- %.3f fm\n  alpha  = %.4f +- %.4f\n  chi2/NDF = %.1f/%d = %.3f\n",
         r3.par[0], r3.err[0]*scale, r3.par[1], r3.err[1]*scale, r3.par[2], r3.err[2]*scale,
         r3.par[3], r3.err[3]*scale, r3.par[4], r3.err[4]*scale, r3.chi2, r3.ndf, r3.chi2/r3.ndf);
  printf("RESULT %s qmax=%.2f err=%d alphafix=%.1f lambda=%.4f(%.4f) Ro=%.3f(%.3f) Rs=%.3f(%.3f) "
         "Rl=%.3f(%.3f) alpha=%.4f(%.4f) chi2ndf=%.3f\n", tag, qMax, errMode, alphaFix,
         r3.par[0], r3.err[0]*scale, r3.par[1], r3.err[1]*scale, r3.par[2], r3.err[2]*scale,
         r3.par[3], r3.err[3]*scale, r3.par[4], r3.err[4]*scale, r3.chi2/r3.ndf);

  // ---------------------------------------------------------- 1D slice fits
  const char* names[3] = {"out", "side", "long"};
  TH1D* hS[3];
  FitResult r1[3];
  for (int a = 0; a < 3; a++) {
    hS[a] = (TH1D*)f->Get(Form("C_%s", names[a]));
    vector<QPoint> p1;
    for (int m = 1; m <= h && m*dq < qMax; m++) {
      const int b = m + h + 1;
      const double e = errMode == 0 ? hS[a]->GetBinError(b) : 1.0;
      if (e > 0) p1.push_back({{m*dq, 0, 0}, hS[a]->GetBinContent(b), e});
    }
    r1[a] = Fit(p1, Levy1D, {"lambda", "R", "alpha"}, {1.0, 6.0, fixA ? alphaFix : 1.5},
                {0.0, 0.5, 0.2}, {2.0, 30., 2.0}, {false, false, fixA});
    const double s1 = sqrt(errMode == 1 ? r1[a].chi2/r1[a].ndf : max(1.0, r1[a].chi2/r1[a].ndf));
    printf("  1D %-4s: lambda = %.3f +- %.3f, R = %.2f +- %.2f fm, alpha = %.3f +- %.3f, "
           "chi2/NDF = %.1f/%d\n", names[a], r1[a].par[0], r1[a].err[0]*s1, r1[a].par[1],
           r1[a].err[1]*s1, r1[a].par[2], r1[a].err[2]*s1, r1[a].chi2, r1[a].ndf);
    for (int i = 0; i < 3; i++) r1[a].err[i] *= s1;
  }

  if (string(plotBase).empty()) return;

  // ---------------------------------------------------------- plot: slices + fits + pulls
  // Publication style: fonts in pixels (font 43) so they stay readable at page width,
  // identical linear q axes on all three columns. Top: C slice with the slice of the
  // 3D fit (solid) and the 1D fit of that slice (dashed). Bottom: pulls (data - fit)/sigma.
  const double Q_PLOT = 0.12, C_MIN = 0.95, C_MAX = 2.25;   // same on all pads
  const int FONT = 43, FS = 24;
  gStyle->SetOptTitle(0); gStyle->SetOptStat(0); gStyle->SetErrorX(0);
  const char* formula = "1+[0]*exp(-pow(abs(x*[1]/0.1973269804),[2]))";
  const double Rfit[3] = {r3.par[1], r3.par[2], r3.par[3]};
  const double Rerr[3] = {r3.err[1]*scale, r3.err[2]*scale, r3.err[3]*scale};
  const char* ytitle[3] = {"C(q_{out}, 0, 0)", "C(0, q_{side}, 0)", "C(0, 0, q_{long})"};

  // fit curves and pulls first, so all pull panels can share one y range
  TF1 *f3[3], *f1[3];
  TH1D *hp3[3];              // empty frame for the pull panel
  TGraph *gp3[3], *gp1[3];   // pulls w.r.t. the 3D fit and the 1D fit
  double pullMax = 3;
  for (int a = 0; a < 3; a++) {
    f3[a] = new TF1(Form("f3_%d", a), formula, 0, Q_PLOT);
    f3[a]->SetParameters(r3.par[0], Rfit[a], r3.par[4]);
    f1[a] = new TF1(Form("f1_%d", a), formula, 0, Q_PLOT);
    f1[a]->SetParameters(r1[a].par[0], r1[a].par[1], r1[a].par[2]);
    hp3[a] = (TH1D*)hS[a]->Clone(Form("pull3_%d", a)); hp3[a]->Reset();
    gp3[a] = new TGraph(); gp1[a] = new TGraph();
    for (int b = 1; b <= hS[a]->GetNbinsX(); b++) {
      const double q = hS[a]->GetBinCenter(b), e = hS[a]->GetBinError(b);
      if (q <= 0 || q > Q_PLOT || e <= 0) continue;   // q = 0: C = 2 exactly, no error
      const double p3 = (hS[a]->GetBinContent(b) - f3[a]->Eval(q)) / e;
      const double p1 = (hS[a]->GetBinContent(b) - f1[a]->Eval(q)) / e;
      gp3[a]->SetPoint(gp3[a]->GetN(), q, p3); gp1[a]->SetPoint(gp1[a]->GetN(), q, p1);
      pullMax = max(pullMax, max(fabs(p3), fabs(p1)));
    }
  }
  pullMax = ceil(1.15 * pullMax);

  TCanvas* c = new TCanvas("c", "C fit", 1650, 760);
  {  // header line with everything the three columns share
    c->cd();
    TLatex hdr; hdr.SetNDC(); hdr.SetTextFont(FONT); hdr.SetTextSize(FS + 1); hdr.SetTextAlign(22);
    hdr.DrawLatex(0.5, 0.965, Form("#color[%d]{3D Levy fit, |q| < %.1f GeV/c:   #lambda = %.3f #pm %.3f,   #alpha = %.3f #pm %.3f,   #chi^{2}/NDF = %.2f}",
                  kRed + 1, qMax, r3.par[0], r3.err[0]*scale, r3.par[4], r3.err[4]*scale, r3.chi2/r3.ndf));
  }
  for (int a = 0; a < 3; a++) {
    c->cd();
    TPad* top = new TPad(Form("top%d", a), "", a/3.0, 0.30, (a + 1)/3.0, 0.93);
    TPad* bot = new TPad(Form("bot%d", a), "", a/3.0, 0.00, (a + 1)/3.0, 0.30);
    top->SetMargin(0.18, 0.03, 0.015, 0.04);   // left, right, bottom, top
    bot->SetMargin(0.18, 0.03, 0.42, 0.02);
    top->Draw(); bot->Draw();

    // ---- top: data and fits
    top->cd();
    TH1D* hd = (TH1D*)hS[a]->Clone(Form("data_%d", a));
    hd->SetMarkerStyle(20); hd->SetMarkerSize(1.1);
    hd->SetMarkerColor(kBlack); hd->SetLineColor(kBlack);
    hd->GetXaxis()->SetRangeUser(0.0, Q_PLOT);
    hd->SetMinimum(C_MIN); hd->SetMaximum(C_MAX);
    hd->GetXaxis()->SetLabelSize(0);
    hd->GetYaxis()->SetTitle(ytitle[a]);
    hd->GetYaxis()->SetTitleFont(FONT); hd->GetYaxis()->SetTitleSize(FS + 2);
    hd->GetYaxis()->SetTitleOffset(1.8);
    hd->GetYaxis()->SetLabelFont(FONT); hd->GetYaxis()->SetLabelSize(FS);
    hd->GetXaxis()->SetNdivisions(506); hd->GetYaxis()->SetNdivisions(506);
    hd->Draw("E1");
    TLine one(0, 1, Q_PLOT, 1); one.SetLineStyle(2); one.SetLineColor(kGray + 1); one.DrawClone();
    f3[a]->SetLineColor(kRed + 1); f3[a]->SetLineWidth(3); f3[a]->SetNpx(500); f3[a]->Draw("same");
    f1[a]->SetLineColor(kAzure + 2); f1[a]->SetLineStyle(7); f1[a]->SetLineWidth(3);
    f1[a]->SetNpx(500); f1[a]->Draw("same");
    hd->Draw("E1 same");

    TLatex tex; tex.SetNDC(); tex.SetTextFont(FONT); tex.SetTextSize(FS); tex.SetTextAlign(13);
    const double x0 = 0.40, dy = 0.075;
    double y = 0.93;
    if (a == 0) {   // symbols only; numbers per column below
      TLegend* leg = new TLegend(x0 - 0.02, 0.70, 0.97, 0.95);
      leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(FONT); leg->SetTextSize(FS);
      leg->AddEntry(hd, "FFT of D(#rho)", "pe");
      leg->AddEntry(f3[a], "3D fit (slice)", "l");
      leg->AddEntry(f1[a], "1D fit of slice", "l");
      leg->Draw();
      y = 0.64;
    }
    tex.DrawLatex(x0, y, Form("#color[%d]{3D: R_{%s} = %.2f #pm %.2f fm}", kRed + 1, names[a], Rfit[a], Rerr[a]));
    y -= dy;
    tex.DrawLatex(x0, y, Form("#color[%d]{1D: R = %.2f #pm %.2f fm}", kAzure + 2, r1[a].par[1], r1[a].err[1]));
    y -= dy;
    tex.DrawLatex(x0, y, Form("#color[%d]{1D: #alpha = %.2f #pm %.2f}", kAzure + 2, r1[a].par[2], r1[a].err[2]));
    y -= dy;
    tex.DrawLatex(x0, y, Form("#color[%d]{1D: #lambda = %.3f #pm %.3f}", kAzure + 2, r1[a].par[0], r1[a].err[0]));

    // ---- bottom: pulls
    bot->cd();
    hp3[a]->SetMarkerStyle(20); hp3[a]->SetMarkerSize(0.9);
    hp3[a]->SetMarkerColor(kRed + 1); hp3[a]->SetLineColor(kRed + 1);
    gp3[a]->SetMarkerStyle(20); gp3[a]->SetMarkerSize(0.9); gp3[a]->SetMarkerColor(kRed + 1);
    gp1[a]->SetMarkerStyle(24); gp1[a]->SetMarkerSize(0.9); gp1[a]->SetMarkerColor(kAzure + 2);
    hp3[a]->GetXaxis()->SetRangeUser(0.0, Q_PLOT);
    hp3[a]->SetMinimum(-pullMax); hp3[a]->SetMaximum(pullMax);
    hp3[a]->GetXaxis()->SetTitle(Form("q_{%s} [GeV/c]", names[a]));
    hp3[a]->GetYaxis()->SetTitle("(data#minusfit)/#sigma");
    for (TAxis* ax : {hp3[a]->GetXaxis(), hp3[a]->GetYaxis()}) {
      ax->SetTitleFont(FONT); ax->SetTitleSize(FS + 2);
      ax->SetLabelFont(FONT); ax->SetLabelSize(FS);
    }
    hp3[a]->GetXaxis()->SetTitleOffset(3.3); hp3[a]->GetYaxis()->SetTitleOffset(1.8);
    hp3[a]->GetXaxis()->SetNdivisions(506); hp3[a]->GetYaxis()->SetNdivisions(504);
    hp3[a]->Draw("AXIS");
    TLine zero(0, 0, Q_PLOT, 0); zero.SetLineStyle(2); zero.SetLineColor(kGray + 1); zero.DrawClone();
    gp1[a]->Draw("P same");
    gp3[a]->Draw("P same");
    TLatex xt; xt.SetNDC(); xt.SetTextFont(FONT); xt.SetTextSize(FS + 2); xt.SetTextAlign(31);
    xt.DrawLatex(0.97, 0.13, Form("q_{%s} [GeV/c]", names[a]));   // x title (explicit, reliable)
  }
  c->SaveAs(Form("%s.png", plotBase));
  c->SaveAs(Form("%s.pdf", plotBase));
}
