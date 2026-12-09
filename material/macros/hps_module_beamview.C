// HPS per-module material maps in the beam view (tracking-frame y-z plane, seen from downstream), from the
// material_maps.py output (trees "crossings" and "sensors").
//
// One page per layer x top/bottom x axial/stereo (28 pages); the L5-L7 hole and slot sensors are on the same page.
// Each page, per bin of the sensor crossing point (only full crossings: the maps stop at the sensor edge):
//   row 1: Geant4 X/X0 [%] (all material the mapping rule gives the sensor) | tracking geometry silicon X/X0 [%] |
//          ratio tracking silicon / Geant4 | ratio tracking silicon / expectation from the detector description
//   row 2: Geant4 own-module non-silicon X/X0 [%] (CF, Kapton, ...) | Geant4 "near" X/X0 [%] (other modules, e.g.
//          the paired half-module's hybrid) | mapped X/X0 [%] | ratio mapped / Geant4
// All X/X0 at normal incidence; per-bin means of the per-crossing values (ratios: mean of per-crossing ratios).
// Black: silicon outline, dashed: active area. Horizontal axis: -y_trk = -x_det, so the picture is the module as
// seen by an observer downstream of the SVT looking at the target (top up). Last page: per-sensor means.
//
// usage: root -l -b -q 'hps_module_beamview.C("maps.root", "module_beamview.pdf", 1.0, 0.5, "pngdir", "title")'
//        binY, binZ: bin sizes [mm] along -y_trk and z_trk; pngdir: also one PNG per page there ("" = none).
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPolyLine.h>
#include <TProfile2D.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

namespace hpsbv {

struct Sensor {
  int idx, mlayer, top, axial, hole;
  double sy[4], sz[4], ay[4], az[4];
};

std::string sensorLabel(const Sensor& s) {
  std::string l = "L" + std::to_string(s.mlayer) + (s.top ? "t" : "b") + (s.axial ? " axial" : " stereo");
  if (s.hole == 1) l += " hole";
  if (s.hole == 2) l += " slot";
  return l;
}

void outline(const double* y, const double* z, int style) {
  double px[5], py[5];
  for (int i = 0; i < 5; ++i) {
    px[i] = -y[i % 4];
    py[i] = z[i % 4];
  }
  auto* pl = new TPolyLine(5, px, py);
  pl->SetLineColor(style == 1 ? kBlack : kGray + 2);
  pl->SetLineStyle(style);
  pl->SetLineWidth(style == 1 ? 2 : 1);
  pl->Draw("same");
}

}  // namespace hpsbv

void hps_module_beamview(const char* in = "maps.root", const char* outPdf = "module_beamview.pdf", double binY = 1.0,
                         double binZ = 0.5, const char* pngDir = "", const char* title = "") {
  using namespace hpsbv;
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(1);
  gStyle->SetPalette(kBird);
  gStyle->SetNumberContours(64);
  gStyle->SetTitleFontSize(0.05);
  gStyle->SetPadRightMargin(0.16);
  gStyle->SetPadLeftMargin(0.12);

  TFile f(in);
  auto* ts = static_cast<TTree*>(f.Get("sensors"));
  auto* tc = static_cast<TTree*>(f.Get("crossings"));
  if (!ts || !tc) {
    printf("hps_module_beamview: no sensors/crossings tree in %s\n", in);
    return;
  }

  // sensors
  std::vector<Sensor> S(ts->GetEntries());
  Sensor b{};
  ts->SetBranchAddress("sensor", &b.idx);
  ts->SetBranchAddress("mlayer", &b.mlayer);
  ts->SetBranchAddress("top", &b.top);
  ts->SetBranchAddress("axial", &b.axial);
  ts->SetBranchAddress("hole", &b.hole);
  for (int i = 0; i < 4; ++i) {
    ts->SetBranchAddress(Form("sy%d", i), &b.sy[i]);
    ts->SetBranchAddress(Form("sz%d", i), &b.sz[i]);
    ts->SetBranchAddress(Form("ay%d", i), &b.ay[i]);
    ts->SetBranchAddress(Form("az%d", i), &b.az[i]);
  }
  for (Long64_t i = 0; i < ts->GetEntries(); ++i) {
    ts->GetEntry(i);
    S[b.idx] = b;
  }

  // pages: layer x top/bottom x axial/stereo
  std::map<int, std::vector<int>> groups;  // key -> sensor indices
  auto key = [](const Sensor& s) { return s.mlayer * 100 + (1 - s.top) * 10 + (1 - s.axial); };
  for (auto& s : S) groups[key(s)].push_back(s.idx);

  const char* what[8] = {"Geant4 X/X0 [%]",           "tracking silicon X/X0 [%]",
                         "tracking silicon / Geant4", "tracking silicon / expected",
                         "Geant4 own non-silicon X/X0 [%]", "Geant4 near (other modules) X/X0 [%]",
                         "mapped X/X0 [%]",           "mapped / Geant4"};
  std::map<int, std::vector<TProfile2D*>> H;
  for (auto& [k, idx] : groups) {
    double y0 = 1e9, y1 = -1e9, z0 = 1e9, z1 = -1e9;
    for (int i : idx)
      for (int j = 0; j < 4; ++j) {
        y0 = std::min(y0, -S[i].sy[j]);
        y1 = std::max(y1, -S[i].sy[j]);
        z0 = std::min(z0, S[i].sz[j]);
        z1 = std::max(z1, S[i].sz[j]);
      }
    y0 -= 2; y1 += 2; z0 -= 1; z1 += 1;
    int ny = std::max(1, int(std::lround((y1 - y0) / binY))), nz = std::max(1, int(std::lround((z1 - z0) / binZ)));
    std::string lab = sensorLabel(S[idx[0]]);
    if (idx.size() > 1) lab = lab.substr(0, lab.rfind(' ')) + " (hole+slot)";
    for (int h = 0; h < 8; ++h) {
      auto* p = new TProfile2D(Form("h%d_%d", k, h), Form("%s: %s;-y_{trk} = -x_{det} [mm];z_{trk} = y_{det} [mm]",
                                                            lab.c_str(), what[h]),
                               ny, y0, y1, nz, z0, z1);
      p->SetDirectory(nullptr);
      H[k].push_back(p);
    }
  }

  // crossings
  Int_t sensor, full;
  Double_t y, z, g4, g4si, g4near, trk, trkmap, ex;
  tc->SetBranchAddress("sensor", &sensor);
  tc->SetBranchAddress("full", &full);
  tc->SetBranchAddress("y", &y);
  tc->SetBranchAddress("z", &z);
  tc->SetBranchAddress("g4", &g4);
  tc->SetBranchAddress("g4_Silicon", &g4si);
  tc->SetBranchAddress("g4_near", &g4near);
  tc->SetBranchAddress("trk_si", &trk);
  tc->SetBranchAddress("trk_map", &trkmap);
  tc->SetBranchAddress("exp", &ex);
  bool haveMap = false;
  // per-sensor means for the summary page
  std::vector<double> n(S.size()), sr(S.size()), se(S.size()), sm(S.size()), sne(S.size()), snm(S.size());
  for (Long64_t i = 0; i < tc->GetEntries(); ++i) {
    tc->GetEntry(i);
    if (!full || g4 <= 0) continue;
    auto& h = H[key(S[sensor])];
    double Y = -y;
    h[0]->Fill(Y, z, 100 * g4);
    h[1]->Fill(Y, z, 100 * trk);
    h[2]->Fill(Y, z, trk / g4);
    if (ex > 0) h[3]->Fill(Y, z, trk / ex);
    h[4]->Fill(Y, z, 100 * (g4 - g4near - g4si));
    h[5]->Fill(Y, z, 100 * g4near);
    n[sensor] += 1;
    sr[sensor] += trk / g4;
    if (ex > 0) { se[sensor] += trk / ex; sne[sensor] += 1; }
    if (trkmap >= 0) {
      haveMap = true;
      h[6]->Fill(Y, z, 100 * trkmap);
      h[7]->Fill(Y, z, trkmap / g4);
      sm[sensor] += trkmap / g4;
      snm[sensor] += 1;
    }
  }

  TCanvas c("c", "c", 2000, 900);
  std::string pdf = outPdf;
  c.Print((pdf + "[").c_str());
  if (std::string(pngDir) != "") gSystem->mkdir(pngDir, true);
  int page = 0;
  for (auto& [k, idx] : groups) {
    c.Clear();
    c.Divide(4, 2, 0.002, 0.002);
    auto& h = H[k];
    for (int j = 0; j < 8; ++j) {
      c.cd(j + 1);
      if ((j == 6 || j == 7) && !haveMap) continue;
      if (j == 2 || j == 3) { h[j]->SetMinimum(0.6); h[j]->SetMaximum(1.1); }
      if (j == 7) { h[j]->SetMinimum(0.7); h[j]->SetMaximum(1.3); }
      if (j == 4 || j == 5) h[j]->SetMinimum(0);
      h[j]->Draw("COLZ");
      for (int i : idx) {
        outline(S[i].sy, S[i].sz, 1);
        outline(S[i].ay, S[i].az, 2);
      }
    }
    c.cd(0);
    if (std::string(title) != "") {
      TLatex t;
      t.SetNDC();
      t.SetTextSize(0.018);
      t.DrawLatex(0.005, 0.005, title);
    }
    c.Print(pdf.c_str());
    if (std::string(pngDir) != "") c.Print(Form("%s/page%02d_%d.png", pngDir, ++page, k));
  }

  // summary: per-sensor means (full crossings)
  c.Clear();
  c.cd();
  gPad->SetBottomMargin(0.22);
  gPad->SetRightMargin(0.03);
  std::vector<int> order;
  for (auto& [k, idx] : groups) for (int i : idx) order.push_back(i);
  int ns = order.size();
  auto* hr = new TH1D("sum_ratio", Form("per-sensor mean, full crossings %s;;ratio", title), ns, 0, ns);
  auto* he = new TH1D("sum_exp", "", ns, 0, ns);
  auto* hm = new TH1D("sum_map", "", ns, 0, ns);
  for (int b = 0; b < ns; ++b) {
    int i = order[b];
    hr->GetXaxis()->SetBinLabel(b + 1, sensorLabel(S[i]).c_str());
    if (n[i] > 0) hr->SetBinContent(b + 1, sr[i] / n[i]);
    if (sne[i] > 0) he->SetBinContent(b + 1, se[i] / sne[i]);
    if (snm[i] > 0) hm->SetBinContent(b + 1, sm[i] / snm[i]);
  }
  hr->SetMinimum(0.6);
  hr->SetMaximum(1.15);
  hr->GetXaxis()->LabelsOption("v");
  hr->GetXaxis()->SetLabelSize(0.03);
  for (auto [hh, col, mk] : {std::tuple{hr, kBlack, 20}, std::tuple{he, kRed, 24}, std::tuple{hm, kBlue, 21}}) {
    hh->SetMarkerStyle(mk);
    hh->SetMarkerColor(col);
    hh->SetLineColor(col);
  }
  hr->Draw("P");
  he->Draw("P same");
  if (haveMap) hm->Draw("P same");
  TLine one(0, 1, ns, 1);
  one.SetLineStyle(2);
  one.Draw();
  TLegend leg(0.13, 0.25, 0.45, 0.42);
  leg.AddEntry(hr, "tracking silicon / Geant4", "p");
  leg.AddEntry(he, "tracking silicon / expected (LCDD)", "p");
  if (haveMap) leg.AddEntry(hm, "mapped / Geant4", "p");
  leg.Draw();
  c.Print(pdf.c_str());
  if (std::string(pngDir) != "") c.Print(Form("%s/page%02d_summary.png", pngDir, ++page));
  c.Print((pdf + "]").c_str());
  printf("hps_module_beamview: %d pages + summary -> %s\n", int(groups.size()), outPdf);
}
