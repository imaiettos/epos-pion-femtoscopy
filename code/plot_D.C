// plot_D.C -- 1D views of the 3D pair-separation distribution D(rho).
//
// For each direction (out, side, long) two curves are drawn:
//   * full projection: summed over all in-range bins of the other two axes
//   * band slice:      other two components restricted to |rho_j| < BAND fm
// Both are normalized to unit area and divided by the bin width, so they are
// probability densities in 1/fm and their shapes can be compared directly.
// All three pads share the same axis ranges.
//
// Run (from analysis_task/):
//   root -l -b -q 'code/plot_D.C+("results/D_kT200_300.root","plots/D_slices")'

#include <TFile.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <iostream>

const double BAND    = 3.0;    // fm, half-width of the band for the slices
const double X_RANGE = 60.0;   // fm, drawn range of rho_i (same on all pads)
const double Y_MIN   = 1e-5, Y_MAX = 0.5;   // 1/fm, same on all pads

// Normalize to unit area over the drawn histogram and convert to density [1/fm]
void ToDensity(TH1D* h)
{
  h->Scale(1.0 / h->Integral(), "width");
}

void SetStyle(TH1D* h, int color, int marker)
{
  h->SetLineColor(color); h->SetMarkerColor(color);
  h->SetMarkerStyle(marker); h->SetMarkerSize(0.6);
  h->GetXaxis()->SetRangeUser(-X_RANGE, X_RANGE);
  h->SetMinimum(Y_MIN); h->SetMaximum(Y_MAX);
  h->SetStats(0);
}

void plot_D(const char* infile = "results/D_kT200_300.root",
            const char* outbase = "plots/D_slices")
{
  TFile* f = TFile::Open(infile);
  TH3D* hD = f ? (TH3D*)f->Get("hD") : nullptr;
  if (!hD) { std::cerr << "hD not found in " << infile << std::endl; return; }

  const int n = hD->GetNbinsX();                 // same binning on all axes
  const int b1 = hD->GetXaxis()->FindBin(-BAND + 1e-9);
  const int b2 = hD->GetXaxis()->FindBin( BAND - 1e-9);
  const double bandLo = hD->GetXaxis()->GetBinLowEdge(b1);
  const double bandHi = hD->GetXaxis()->GetBinUpEdge(b2);
  std::cout << "band slice uses bins " << b1 << "-" << b2 << " = ["
            << bandLo << ", " << bandHi << "] fm" << std::endl;

  const char* names[3]  = {"out", "side", "long"};
  TH1D* hFull[3];
  TH1D* hBand[3];
  // in-range bins only (1..n): the overflow pairs are not part of D in our normalization
  hFull[0] = hD->ProjectionX("full_out",  1, n, 1, n);
  hFull[1] = hD->ProjectionY("full_side", 1, n, 1, n);
  hFull[2] = hD->ProjectionZ("full_long", 1, n, 1, n);
  hBand[0] = hD->ProjectionX("band_out",  b1, b2, b1, b2);
  hBand[1] = hD->ProjectionY("band_side", b1, b2, b1, b2);
  hBand[2] = hD->ProjectionZ("band_long", b1, b2, b1, b2);

  // Same publication style as the C(q) figure: pixel fonts, shared header line,
  // identical axes on the three pads (linear rho, log D).
  const int FONT = 43, FS = 24;
  gStyle->SetOptTitle(0); gStyle->SetOptStat(0); gStyle->SetErrorX(0);
  TCanvas* c = new TCanvas("c", "D slices", 1650, 560);
  c->cd();
  TLatex hdr; hdr.SetNDC(); hdr.SetTextFont(FONT); hdr.SetTextSize(FS + 1); hdr.SetTextAlign(22);
  hdr.DrawLatex(0.5, 0.955, "#pi^{+}#pi^{+}, 0.20 < k_{T} < 0.30 GeV/c,  Q_{LCMS} < 0.207 GeV/c,  each curve normalised to unit area");

  for (int i = 0; i < 3; i++) {
    c->cd();
    TPad* pad = new TPad(Form("pad%d", i), "", i/3.0, 0.0, (i + 1)/3.0, 0.91);
    pad->SetMargin(0.18, 0.03, 0.17, 0.03);
    pad->SetLogy();                      // log y only; rho axis stays linear
    pad->Draw(); pad->cd();

    std::cout << names[i] << ": full projection " << hFull[i]->Integral()
              << " pairs, band slice " << hBand[i]->Integral() << " pairs" << std::endl;
    ToDensity(hFull[i]);
    ToDensity(hBand[i]);
    SetStyle(hFull[i], kAzure + 2, 20);
    SetStyle(hBand[i], kRed + 1, 24);
    hFull[i]->SetMarkerSize(0.9); hBand[i]->SetMarkerSize(0.9);

    hFull[i]->GetXaxis()->SetTitle(Form("#rho_{%s} [fm]", names[i]));
    hFull[i]->GetYaxis()->SetTitle(Form("D(#rho_{%s})  [fm^{-1}]", names[i]));
    for (TAxis* ax : {hFull[i]->GetXaxis(), hFull[i]->GetYaxis()}) {
      ax->SetTitleFont(FONT); ax->SetTitleSize(FS + 2);
      ax->SetLabelFont(FONT); ax->SetLabelSize(FS);
    }
    hFull[i]->GetXaxis()->SetTitleOffset(1.3); hFull[i]->GetYaxis()->SetTitleOffset(1.8);
    hFull[i]->Draw("E1");
    hBand[i]->Draw("E1 same");

    TLegend* leg = new TLegend(0.20, 0.80, 0.75, 0.95);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(FONT); leg->SetTextSize(FS);
    leg->AddEntry(hFull[i], "projection", "pe");
    leg->AddEntry(hBand[i], Form("slice, |#rho_{j}| < %.1f fm", bandHi), "pe");
    leg->Draw();
  }

  c->SaveAs(Form("%s.png", outbase));
  c->SaveAs(Form("%s.pdf", outbase));
}
