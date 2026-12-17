#include "TrackingTools/GeomPropagators/interface/PropagationDirectionFromPath.h"
#include "TrackingTools/MaterialEffects/interface/PropagatorWithMaterialMap.h"
#include "TrackingTools/GeomPropagators/interface/AnalyticalPropagator.h"
#include "TrackingTools/MaterialEffects/interface/MaterialMapEffectsUpdator.h"
#include "FWCore/Utilities/interface/Exception.h"
#include <string>

using namespace std;

PropagatorWithMaterialMap::~PropagatorWithMaterialMap() {}

PropagatorWithMaterialMap::PropagatorWithMaterialMap(PropagationDirection dir,
                                               const float mass,
                                               const bool usePhiSegmentation,
                                               const MagneticField* mf,
                                               const BLMaterialMapPhiHost* materialMap,
                                               const float maxDPhi,
                                               bool useRungeKutta,
                                               float ptMin,
                                               bool useOldAnalPropLogic)
    : Propagator(dir),
      rkProduct(mf, dir),
      theGeometricalPropagator(useRungeKutta ? rkProduct.propagator.clone()
                                             : new AnalyticalPropagator(mf, dir, maxDPhi, useOldAnalPropLogic)),
      theMEUpdator(new MaterialMapEffectsUpdator(mass, materialMap)),
      theMaterialLocation(atDestination),
      field(mf),
      materialMap_(materialMap),
      usePhiSegmentation_(usePhiSegmentation),
      useRungeKutta_(useRungeKutta) {}

pair<TrajectoryStateOnSurface, double> PropagatorWithMaterialMap::propagateWithPath(const FreeTrajectoryState& fts,
                                                                                 const Plane& plane) const {
  TsosWP newTsosWP = theGeometricalPropagator->propagateWithPath(fts, plane);

  std::cout << "1" << std::endl;

  // TO BE MODIFIED                                                                                
  // if ((newTsosWP.first).isValid() && !materialAtSource()) {
  //   bool updateOk = theMEUpdator->updateStateInPlace(
  //       newTsosWP.first, PropagationDirectionFromPath()(newTsosWP.second, propagationDirection()));
  //   if UNLIKELY (!updateOk)
  //     newTsosWP.first = TrajectoryStateOnSurface();
  // }


  return newTsosWP;
}

pair<TrajectoryStateOnSurface, double> PropagatorWithMaterialMap::propagateWithPath(const FreeTrajectoryState& fts,
                                                                                 const Cylinder& cylinder) const {
  TsosWP newTsosWP = theGeometricalPropagator->propagateWithPath(fts, cylinder);

  std::cout << "2" << std::endl;
                                                                                  
  // TO BE MODIFIED                                                                                 
  // if ((newTsosWP.first).isValid() && !materialAtSource()) {
  //   bool updateOk = theMEUpdator->updateStateInPlace(
  //       newTsosWP.first, PropagationDirectionFromPath()(newTsosWP.second, propagationDirection()));
  //   if UNLIKELY (!updateOk)
  //     newTsosWP.first = TrajectoryStateOnSurface();
  // }


  return newTsosWP;
}

pair<TrajectoryStateOnSurface, double> PropagatorWithMaterialMap::propagateWithPath(const TrajectoryStateOnSurface& tsos,
                                                                                 const Plane& plane) const {
  //
  // add material at starting surface, if requested
  //
  TsosWP newTsosWP(tsos, 0.);

  // std::cout << "3" << std::endl;

  // if (materialAtSource()) {
  //   bool updateOk = theMEUpdator->updateStateInPlace(newTsosWP.first, propagationDirection());
  //   if UNLIKELY (!updateOk)
  //     newTsosWP.first = TrajectoryStateOnSurface();
  // }
  // if UNLIKELY (!newTsosWP.first.isValid())
  //   return newTsosWP;
  //
  // geometrical propagation
  //
  newTsosWP = theGeometricalPropagator->propagateWithPath(newTsosWP.first, plane);
  if UNLIKELY (!newTsosWP.first.isValid() || materialAtSource())
    return newTsosWP;
  //
  // add material at destination surface, if requested
  //
  // TO BE MODIFIED 
  // bool updateOk = theMEUpdator->updateStateInPlace(
  //     newTsosWP.first, PropagationDirectionFromPath()(newTsosWP.second, propagationDirection()));
  // if UNLIKELY (!updateOk)
  //   newTsosWP.first = TrajectoryStateOnSurface();

  theMEUpdator->compute(tsos, newTsosWP, usePhiSegmentation_);
  

  
  
  return newTsosWP;
}

pair<TrajectoryStateOnSurface, double> PropagatorWithMaterialMap::propagateWithPath(const TrajectoryStateOnSurface& tsos,
                                                                                 const Cylinder& cylinder) const {
  //
  // add material at starting surface, if requested
  //
  TsosWP newTsosWP(tsos, 0.);
  // if (materialAtSource()) {
  //   bool updateOk = theMEUpdator->updateStateInPlace(newTsosWP.first, propagationDirection());
  //   if UNLIKELY (!updateOk)
  //     newTsosWP.first = TrajectoryStateOnSurface();
  // }
  // if UNLIKELY (!newTsosWP.first.isValid())
  //   return newTsosWP;
  //
  // geometrical propagation
  //

  std::cout << "4" << std::endl;
  
  newTsosWP = theGeometricalPropagator->propagateWithPath(newTsosWP.first, cylinder);
  if UNLIKELY (!(newTsosWP.first).isValid() || materialAtSource())
    return newTsosWP;
  //
  // add material at destination surface, if requested
  //
  // TO BE MODIFIED
  // bool updateOk = theMEUpdator->updateStateInPlace(
  //     newTsosWP.first, PropagationDirectionFromPath()(newTsosWP.second, propagationDirection()));
  // if UNLIKELY (!updateOk)
  //   newTsosWP.first = TrajectoryStateOnSurface();


  return newTsosWP;
}

void PropagatorWithMaterialMap::setPropagationDirection(PropagationDirection dir) {
  theGeometricalPropagator->setPropagationDirection(dir);
  Propagator::setPropagationDirection(dir);
}

bool PropagatorWithMaterialMap::materialAtSource() const {
  if UNLIKELY ((propagationDirection() == anyDirection) && (theMaterialLocation != atDestination))
    throw cms::Exception("TrackingTools/MaterialEffects",
                         "PropagatorWithMaterialMap: propagation direction = anyDirection is incompatible with adding of "
                         "material at source");

  return theMaterialLocation == atSource ||
         (theMaterialLocation == fromDirection && propagationDirection() == alongMomentum);
}
