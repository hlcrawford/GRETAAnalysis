/**
 * Loop over tracked gammas (tree gdata, branch tracked) and fill
 * doppler-corrected spectra.
 *
 * Usage (from GRETAAnalysis directory):
 *   root -l 'printTrackGammaE.C("tracked.root")'
 */

#include "TFile.h"
#include "TTree.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TVector3.h"
#include "TMath.h"
#include "TROOT.h"

#include "include/GretaTracked.h"

#include <cstdio>

void printTrackGammaE(const char *filename = "gammas.root")
{
  gROOT->ProcessLine(".x LoadGretaLibrary.C");

  TFile *f = TFile::Open(filename);
  if (!f || f->IsZombie()) {
    printf("Could not open \"%s\"\n", filename);
    return;
  }

  TTree *t = (TTree *)f->Get("gdata");
  if (!t) {
    printf("Tree \"gdata\" not found in \"%s\"\n", filename);
    f->Close();
    return;
  }

  GretaTrackedEvent *tracked = 0;
  t->SetBranchAddress("tracked", &tracked);

  TFile *fOut = new TFile("Output.root", "RECREATE");
  TH1F *dopplerH = new TH1F("doppler", "doppler", 3000, 0, 3000);
  TH1F *stoppedH = new TH1F("stopped", "stopped", 3000, 0, 3000);
  TH2F *stoppedVsTheta = new TH2F("EvsTheta", "EvsTheta", 360, 0, 180, 3000, 0, 3000);
  TH2F *dopplerVsTheta = new TH2F("EvsThetaD", "EvsThetaD", 360, 0, 180, 3000, 0, 3000);

  const Long64_t n = t->GetEntries();
  printf("File: %s  tree: gdata  branch: tracked  entries: %lld\n\n", filename, (long long)n);

  for (Long64_t iev = 0; iev < n; iev++) {
    t->GetEntry(iev);
    if (!tracked) continue;
    Int_t ng = tracked->nGamma();

    for (Int_t i = 0; i < ng; i++) {
      Float_t en = tracked->gammas[i].eSum;
      Float_t enDopp = en * tracked->gammas[i].doppler;
      TVector3 pos(tracked->gammas[i].x0_mm, tracked->gammas[i].y0_mm, tracked->gammas[i].z0_mm);
      Float_t theta = pos.Theta() * TMath::RadToDeg();

      stoppedH->Fill(en);
      dopplerH->Fill(enDopp);
      stoppedVsTheta->Fill(theta, en);
      dopplerVsTheta->Fill(theta, enDopp);
    }
  }

  stoppedH->Write();
  dopplerH->Write();
  stoppedVsTheta->Write();
  dopplerVsTheta->Write();
  fOut->Write();
  fOut->Close();

  f->Close();
  printf("\nDone (%lld events).\n", (long long)n);
}
