#ifndef TrackingTools_ESProducers_PropagatorWithMaterialMapESProducer_h
#define TrackingTools_ESProducers_PropagatorWithMaterialMapESProducer_h

/** \class PropagatorWithMaterialMapESProducer
 *  ESProducer for PropagatorWithMaterial.
 *
 *  \author cerati
 */

#include "FWCore/Framework/interface/ESProducer.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/ESGetToken.h"

#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "TrackingTools/Records/interface/TrackingComponentsRecord.h"
#include "TrackingTools/GeomPropagators/interface/Propagator.h"
#include <memory>

#include "RecoTracker/PixelTrackFitting/interface/BLMaterialMapHost.h"
#include "TrackingTools/MaterialEffects/interface/BLMaterialMapPhiHost.h"
#include "Geometry/Records/interface/GlobalTrackingGeometryRecord.h"

class PropagatorWithMaterialMapESProducer : public edm::ESProducer {
public:
  PropagatorWithMaterialMapESProducer(const edm::ParameterSet &p);

  std::unique_ptr<Propagator> produce(const TrackingComponentsRecord &);

  static void fillDescriptions(edm::ConfigurationDescriptions &descriptions);

private:
  edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> mfToken_;
  edm::ESGetToken<BLMaterialMapPhiHost, GlobalTrackingGeometryRecord> mapToken_;
  const double mass_;
  const bool usePhiSegmentation_;
  const double maxDPhi_;
  const double ptMin_;
  const PropagationDirection dir_;
  const bool useRK_;
  const bool useOldAnalPropLogic_;
};

#endif
