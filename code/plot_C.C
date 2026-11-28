// plot_C.C -- 1D slices of the 3D correlation function C(q) through q = 0:
//   C(q_out, 0, 0), C(0, q_side, 0), C(0, 0, q_long)
// Linear q axes, identical ranges on all pads. Error bars: spread of the
// 6 hydro-event blocks / sqrt(6) (see make_C.C).
//
// Run (from analysis_task/):
//   root -l -b -q 'code/plot_C.C+("results/C_kT200_300.root","plots/C_slices")'

#include <TFile.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <iostream>

const double Q_MAX_PLOT = 0.20;            // GeV/c, same on all pads
const double C_MIN = 0.9, C_MAX = 2.1;     // same on all pads

void plot_C(const char* infile = "results/C_kT200_300.root",
            const char* outbase = "plots/C_slices")
{
  TFile* f = TFile::Open(infile);
  if (!f) { std::cerr << "cannot open " << infile << std::endl; return; }
  const char* names[3] = {"out", "side", "long"};

  gStyle->SetOptTitle(0);
  TCanvas* c = new TCanvas("c", "C slices", 1500, 500);
  c->Divide(3, 1);

  for (int i = 0; i < 3; i++) {
    TH1D* h = (TH1D*)f->Get(Form("C_%s", names[i]));
    if (!h) { std::cerr << "missing C_" << names[i] << std::endl; return; }
    c->cd(i + 1);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);

    h->SetStats(0);
    h->SetMarkerStyle(20); h->SetMarkerSize(0.7);
    h->SetLineColor(kBlue + 1); h->SetMarkerColor(kBlue + 1);
    h->GetXaxis()->SetRangeUser(0.0, Q_MAX_PLOT);
    h->SetMinimum(C_MIN); h->SetMaximum(C_MAX);
    h->GetXaxis()->SetTitle(Form("q_{%s} [GeV/c]", names[i]));
    h->GetYaxis()->SetTitle(Form("C(q_{%s}), other components = 0", names[i]));
    h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05);
    h->Draw("E1");

    TLine one(0.0, 1.0, Q_MAX_PLOT, 1.0);
    one.SetLineStyle(2); one.SetLineColor(kGray + 2);
    one.DrawClone();

    TLegend* leg = new TLegend(0.40, 0.80, 0.88, 0.89);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.035);
    leg->AddEntry(h, "FFT of D(#rho), 6-block errors", "lp");
    leg->Draw();

    TLatex tex; tex.SetNDC(); tex.SetTextSize(0.035); tex.SetTextAlign(31);
    tex.DrawLatex(0.88, 0.75, "EPOS Au+Au 200 GeV, 0-5%");
    tex.DrawLatex(0.88, 0.70, "#pi^{+}#pi^{+}, 0.20<k_{T}<0.30 GeV/c");
    tex.DrawLatex(0.88, 0.65, "C = 1 + F[D](q)/F[D](0), no FSI");
  }
  c->SaveAs(Form("%s.png", outbase));
  c->SaveAs(Form("%s.pdf", outbase));
}
