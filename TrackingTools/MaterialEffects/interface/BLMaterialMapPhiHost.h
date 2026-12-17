#ifndef TrackingTools_MaterialEffects_BLMaterialMapPhiHost_h
#define TrackingTools_MaterialEffects_BLMaterialMapPhiHost_h

#include <vector>

#include "RecoTracker/PixelTrackFitting/interface/BLMaterialMapHost.h"
#include "HeterogeneousCore/AlpakaInterface/interface/host.h"

struct BLMaterialMapPhiHost {

  BLMaterialMapPhiHost()
      : fullMap(cms::alpakatools::host()) {}

  // Original material map, averaged over phi
  BLMaterialMapHost fullMap;

  // Phi-segmented material maps
  std::vector<BLMaterialMapHost> maps;

};

#endif