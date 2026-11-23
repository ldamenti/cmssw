#include "TrackingTools/TrajectoryState/interface/SurfaceSideDefinition.h"
#include "TrackingTools/MaterialEffects/interface/MaterialMapEffectsUpdator.h"

using namespace SurfaceSideDefinition;

/** Constructor with explicit mass hypothesis
 */
MaterialMapEffectsUpdator::MaterialMapEffectsUpdator( float mass,const blMaterialMap::Map* materialMap):
                                                    theMass(mass),
                                                    materialMap_(materialMap) {}

MaterialMapEffectsUpdator::~MaterialMapEffectsUpdator() {}

void MaterialMapEffectsUpdator::compute(const TrajectoryStateOnSurface& init_tsos, const TsosWP& final_tsos, const PropagationDirection propDir,Effect& effect) const {

  const auto& posA = init_tsos.globalPosition();
  const auto& posB = final_tsos.first.globalPosition();

  const double r0 = std::hypot(posA.x(), posA.y());
  const double z0 = posA.z();

  const double r1 = std::hypot(posB.x(), posB.y());
  const double z1 = posB.z();

  const double path3D = std::abs(final_tsos.second);

  // Compute material integrals using the original PR implementation.
  [[maybe_unused]] const auto moments = materialMapAlpaka::runSegmentWalk(materialMap_,r0, z0,r1, z1,path3D);

  computeMS(init_tsos, propDir, effect);
  computeEL(init_tsos, propDir, effect);
}

void MaterialMapEffectsUpdator::computeMS(
    const TrajectoryStateOnSurface& tsos,
    const PropagationDirection propDir,
    Effect& effect) const {

  // TODO: Implement Multiple Scattering
}

void MaterialMapEffectsUpdator::computeEL(
    const TrajectoryStateOnSurface& tsos,
    const PropagationDirection propDir,
    Effect& effect) const {

  // TODO: Implement Energy Loss
}
