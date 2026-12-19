/**
 * Loop over tracked gammas (tree gdata, branch tracked) and fill eSum
 * for gammas with fom below FOMCut.
 *
 * Usage (from GRETAAnalysis directory):
 *   root -l 'plotTrackedWithFOM.C("tracked.root")'
 * or:
 *   root -l
 *   .x plotTrackedWithFOM.C
 */

#include "TFile.h"
#include "TTree.h"
#include "TH1F.h"
#include "TROOT.h"

#include "include/GretaTracked.h"

#include <cstdio>

void plotTracked(const char *filename = "gammas.root", Float_t FOMCut=0.6)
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

  const Long64_t n = t->GetEntries();
  printf("File: %s  tree: gdata  branch: tracked  entries: %lld\n\n", filename, (long long)n);

  TFile *fOut = new TFile("Output.root", "RECREATE");
  TH1F* hist = new TH1F("hist", "hist", 3000, 0, 3000);

  for (Long64_t iev = 0; iev < n; iev++) {
    t->GetEntry(iev);
    if (!tracked) continue;
    Int_t ng = tracked->nGamma();
    if (ng == 0) continue;

    for (Int_t i = 0; i < ng; i++) {
      if (tracked->gammas[i].fom < FOMCut) {
	hist->Fill(tracked->gammas[i].eSum);
      }
    }
  } // End loop over events

  hist->Write();
  fOut->Write();
  fOut->Close();

  f->Close();
  printf("\nDone (%lld events).\n", (long long)n);
}
