/**
 * Loop over tracked gammas (tree gdata, branch tracked) and fill
 * fold spectra from the gate lookup table.
 *
 * Usage (from GRETAAnalysis directory):
 *   root -l 'gatesROOT.C("tracked.root")'
 * or:
 *   root -l
 *   .x gatesROOT.C
 */

#include "TFile.h"
#include "TTree.h"
#include "TH1F.h"
#include "TROOT.h"

#include "include/GretaTracked.h"

#include <cstdio>

void plotTracked(const char *filename = "gammas.root", Float_t FOMCut=0.6)
{
  /* define gates lookup table */
  int g1[2][10] = {{1,2,3,4,5,6,7,8,9,10},{1,2,3,4,5,6,7,8,9,10}};
  int lookup[4096];
  int i, j;

  for (i=0; i<4096; i++) { lookup[i] = 0; }
  for (i=0; i<10; i++) {
    for (j=g1[0][i]; j<g1[1][i]; j++) {
      if (j>=0 && j<4096) lookup[j] = 1;
    }
  }

  /* end define lookup table */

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
  TH1F* hist1 = new TH1F("hist1", "hist1", 3000, 0, 3000);
  TH1F* hist2 = new TH1F("hist2", "hist2", 3000, 0, 3000);
  TH1F* hist3 = new TH1F("hist3", "hist3", 3000, 0, 3000);
  TH1F* hist4 = new TH1F("hist4", "hist4", 3000, 0, 3000);
  TH1F* hist5 = new TH1F("hist5", "hist5", 3000, 0, 3000);
  TH1F* hist6 = new TH1F("hist6", "hist6", 3000, 0, 3000);
  TH1F* hist7 = new TH1F("hist7", "hist7", 3000, 0, 3000);

  /* loop over events */
  for (Long64_t iev = 0; iev < n; iev++) {
    t->GetEntry(iev);
    if (!tracked) continue;
    Int_t ng = tracked->nGamma();
    if (ng == 0) continue;
    if (ng > GRETA_TRACK_MAX_GAMMAS) ng = GRETA_TRACK_MAX_GAMMAS;

    /* how many gammas satisfy a gate */
    Int_t numingate = 0;
    Int_t ingate[GRETA_TRACK_MAX_GAMMAS];
    for (i = 0; i < ng; i++) {
      ingate[i] = 0;
      Int_t e = (Int_t)tracked->gammas[i].eSum;
      if (e>=0 && e<4096 && lookup[e]==1) {
	numingate++;
	ingate[i] = 1;
      }
    }

    /* increment spectrum according to number of gates */
    for (i = 0; i < ng; i++) {
      Int_t specid = numingate - ingate[i];
      Float_t en = tracked->gammas[i].eSum;
      if (specid > 0) {
	if(specid==1)hist1->Fill(en);
	if(specid==2)hist2->Fill(en);
	if(specid==3)hist3->Fill(en);
	if(specid==4)hist4->Fill(en);
	if(specid==5)hist5->Fill(en);
	if(specid==6)hist6->Fill(en);
	if(specid>=7)hist7->Fill(en);
      }
    }

  } // End loop over events

  hist1->Write();
  hist2->Write();
  hist3->Write();
  hist4->Write();
  hist5->Write();
  hist6->Write();
  hist7->Write();
  fOut->Write();
  fOut->Close();

  f->Close();
  printf("\nDone (%lld events).\n", (long long)n);
}
