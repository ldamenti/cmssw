#include "FWCore/Framework/interface/ESHandle.h"
#include "FWCore/Framework/interface/ESProducer.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ModuleFactory.h"
#include "FWCore/ParameterSet/interface/allowedValues.h"
#include "FWCore/Utilities/interface/ESInputTag.h"
#include "PropagatorWithMaterialMapESProducer.h"
#include "TrackingTools/MaterialEffects/interface/PropagatorWithMaterialMap.h"

#include <string>
#include <memory>

using namespace edm;

namespace {
  PropagationDirection stringToDirection(std::string const& iName) {
    PropagationDirection dir = alongMomentum;

    if (iName == "oppositeToMomentum")
      dir = oppositeToMomentum;
    if (iName == "alongMomentum")
      dir = alongMomentum;
    if (iName == "anyDirection")
      dir = anyDirection;
    return dir;
  }
}  // namespace

PropagatorWithMaterialMapESProducer::PropagatorWithMaterialMapESProducer(const edm::ParameterSet& p)
    : mass_(p.getParameter<double>("Mass")),
      usePhiSegmentation_(p.getParameter<bool>("usePhiSegmentation")),
      maxDPhi_(p.getParameter<double>("MaxDPhi")),
      ptMin_(p.getParameter<double>("ptMin")),
      dir_(stringToDirection(p.getParameter<std::string>("PropagationDirection"))),
      useRK_(p.getParameter<bool>("useRungeKutta")),
      useOldAnalPropLogic_(p.getParameter<bool>("useOldAnalPropLogic")) {

  auto cc = setWhatProduced(this, p.getParameter<std::string>("ComponentName"));

  mfToken_ = cc.consumesFrom<MagneticField, IdealMagneticFieldRecord>(edm::ESInputTag("", p.getParameter<std::string>("SimpleMagneticField")));
  mapToken_ = cc.consumesFrom<BLMaterialMapPhiHost, GlobalTrackingGeometryRecord>(edm::ESInputTag{});
}

std::unique_ptr<Propagator> PropagatorWithMaterialMapESProducer::produce(const TrackingComponentsRecord& iRecord) {

  return std::make_unique<PropagatorWithMaterialMap>(
      dir_, mass_, usePhiSegmentation_, &iRecord.get(mfToken_), &iRecord.get(mapToken_), maxDPhi_, useRK_, ptMin_, useOldAnalPropLogic_);
}

void PropagatorWithMaterialMapESProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  ParameterSetDescription desc;
  desc.ifValue(edm::ParameterDescription<std::string>("PropagationDirection", "alongMomentum", true),
               edm::allowedValues<std::string>("oppositeToMomentum", "alongMomentum", "anyDirection"));
  desc.add<std::string>("SimpleMagneticField", "");
  desc.add<std::string>("ComponentName", "");
  desc.add<double>("Mass", 0.);
  desc.add<bool>("usePhiSegmentation", false);
  desc.add<double>("MaxDPhi", 0.);
  desc.add<bool>("useRungeKutta", false);
  desc.add<bool>("useOldAnalPropLogic", true);
  desc.add<double>("ptMin", -1.0);
  descriptions.addWithDefaultLabel(desc);
}
