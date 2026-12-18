#include "GretaDictionary.h"

#include <cstdio>
#include <cstdlib>

#include "TClass.h"
#include "TString.h"
#include "TSystem.h"

/** Defined in lib/GRETADict.cpp; registers all GRETA streamer dictionaries. */
extern void TriggerDictionaryInitialization_GRETADict();

bool GretaDictionaryReady()
{
  return TClass::GetClass("g2OUT")
    && TClass::GetClass("vector<TVector3>")
    && TClass::GetClass("GretaTrackedEvent");
}

void EnsureGretaDictionaryLoaded()
{
  if (GretaDictionaryReady()) return;

  const char *pwd = gSystem->WorkingDirectory();
  const TString libDir = TString::Format("%s/lib", pwd);
  gSystem->AddDynamicPath(libDir.Data());

  TString inc = gSystem->Getenv("ROOT_INCLUDE_PATH");
  if (inc.Length()) inc += ":";
  inc += libDir;
  gSystem->Setenv("ROOT_INCLUDE_PATH", inc.Data());

  const TString libPaths[] = {
    libDir + "/libGRETA",
    TString("lib/libGRETA"),
    TString("libGRETA"),
  };
  for (const TString &lp : libPaths) {
    if (gSystem->Load(lp.Data()) >= 0) break;
  }

  TriggerDictionaryInitialization_GRETADict();

  if (!GretaDictionaryReady()) {
    fprintf(stderr,
	    "GRETA ROOT dictionary not loaded (need g2OUT, GretaTrackedEvent).\n"
	    "  Run from the GRETAAnalysis directory after:  scons readGreta trackGreta\n"
	    "  Expect: %s/libGRETA.dylib (or .so) and %s/GRETADict_rdict.pcm\n",
	    libDir.Data(), libDir.Data());
    exit(1);
  }
}
