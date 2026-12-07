#ifndef EVENTSTRUCTS_H
#define EVENTSTRUCTS_H

#include "TString.h"
#include "Rtypes.h"

#include <vector>
#include <utility>

struct EventStruct {

  // weight is 1 for data and is mapped to a branch for MC
  Float_t w = 1.0f;
  Float_t vz;
  UInt_t run;
  ULong64_t event;
  UInt_t lumi;

  // generator pT-hat, MC only
  Float_t pthat = -1.0f;

  // pileup density, ggHiNtuplizer/EventTree (separate tree from vz/evt above)
  Float_t rho;

  std::vector<std::pair<TString, void *>> BranchMap(bool isMC) {
    std::vector<std::pair<TString, void *>> branches = {{"vz", &vz},
                                                        {"evt", &event}};
    if (isMC) {
      branches.insert(branches.end(), {{"weight", &w}, {"pthat", &pthat}});
    } else {
      branches.insert(branches.end(), {{"run", &run}, {"lumi", &lumi}});
    }
    return branches;
  }

  // raw MET (HiTree, 2026 reforest on): metUncor = PF MET without JEC,
  // metRawCHS = CHS-candidate MET; Type-1 is rebuilt from it with our JEC
  Float_t metRaw = 0.0f;
  Float_t metRawPhi = 0.0f;

  std::vector<std::pair<TString, void *>> MetBranchMap(const TString &raw) {
    return {{raw, &metRaw}, {raw + "Phi", &metRawPhi}};
  }

  std::vector<std::pair<TString, void *>> RhoBranchMap() {
    return {{"rho", &rho}};
  }
};

struct FiltersStruct {

  // primary vertex filter
  Int_t ppvF;
  std::vector<std::pair<TString, void *>>
  BranchMap(const TString &filterBranch) {
    return {{filterBranch, &ppvF}};
  }
};

#endif
