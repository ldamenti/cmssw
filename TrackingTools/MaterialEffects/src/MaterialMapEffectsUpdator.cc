#include "TrackingTools/TrajectoryState/interface/SurfaceSideDefinition.h"
#include "TrackingTools/MaterialEffects/interface/MaterialMapEffectsUpdator.h"

#include "Math/SMatrix.h"
#include "TrackingTools/AnalyticalJacobians/interface/JacobianCurvilinearToLocal.h"

using namespace SurfaceSideDefinition;
using MSMatrix = ROOT::Math::SMatrix<double, 2, 2, ROOT::Math::MatRepSym<double, 2>>;

/** Constructor with explicit mass hypothesis
 */
MaterialMapEffectsUpdator::MaterialMapEffectsUpdator( float mass,const blMaterialMap::Map* materialMap):
                                                    theMass(mass),
                                                    materialMap_(materialMap) {}

MaterialMapEffectsUpdator::~MaterialMapEffectsUpdator() {}

// void MaterialMapEffectsUpdator::compute(const TrajectoryStateOnSurface& init_tsos, const TsosWP& final_tsos, const PropagationDirection propDir,Effect& effect) const {
void MaterialMapEffectsUpdator::compute(const TrajectoryStateOnSurface& init_tsos, TsosWP& final_tsosWP) const {

  auto& final_tsos = final_tsosWP.first;

  const auto& posA = init_tsos.globalPosition();
  const auto& posB = final_tsos.globalPosition();

  const double r0 = std::hypot(posA.x(), posA.y());
  const double z0 = posA.z();

  const double r1 = std::hypot(posB.x(), posB.y());
  const double z1 = posB.z();

  const double path3D = std::abs(final_tsosWP.second);
  const double p2 = init_tsos.globalMomentum().mag2();

  // Compute material integrals using the original PR implementation.
  const auto moments = materialMapAlpaka::runSegmentWalk(materialMap_, r0, z0, r1, z1, path3D, p2);

  MSMatrix Q;
  /// NOTE: this is a first approximation of K.
  // Its definition needs to be refined.
  if (moments.W > 0.) {
      const double K = moments.theta2 / moments.W;
      Q(0, 0) = K * moments.S2;
      Q(0, 1) = K * moments.S1;
      Q(1, 1) = K * moments.W;
  }

  // The Matrix Q describes the scattering in a generic direction ortogonal to the particle's momentum 
  // see here: https://github.com/Parsifal-2045/cmssw/blob/dev_blFit/RecoTracker/PixelTrackFitting/interface/alpaka/BrokenLine.h#L387
  AlgebraicSymMatrix55 Q_curv;

  const auto& p = final_tsos.globalMomentum();
  const double cosLambda = p.perp() / p.mag();
  const double a = Q(0, 0);
  const double b = (final_tsosWP.second < 0. ? -1. : 1.) * Q(0, 1);
  const double c = Q(1, 1);

  // Position variances
  Q_curv(3, 3) = a;
  Q_curv(4, 4) = a;

  // Direction variances
  Q_curv(1, 1) = c;
  Q_curv(2, 2) = c / (cosLambda * cosLambda);

  // Position-direction covariances
  Q_curv(1, 4) = b;
  Q_curv(2, 3) = b / cosLambda;

  // Now that we have Q_curv, we can convert it into Q_local to update the covariance final state considering MS
  JacobianCurvilinearToLocal curv2Loc(final_tsos.surface(),
                                      final_tsos.localParameters(),
                                      final_tsos.globalParameters(),
                                      *final_tsos.magneticField());
  const AlgebraicMatrix55& jac = curv2Loc.jacobian();
  // Multiple scattering process noise in local coordinates
  AlgebraicSymMatrix55 Q_local = ROOT::Math::Similarity(jac, Q_curv);

puippone
  // Update the propagated TSOS covariance matrix
  // Code inspired from https://github.com/ldamenti/cmssw/blob/brokenLineMaterial/TrackingTools/MaterialEffects/src/MaterialEffectsUpdator.cc?utm_source=chatgpt.com#L55
  if (final_tsos.hasError()) {

    const AlgebraicSymMatrix55 originalCov = final_tsos.localError().matrix();  
    AlgebraicSymMatrix55 updatedCov = originalCov;

    updatedCov += Q_local;

    const auto lp = final_tsos.localParameters();
    const auto side = final_tsos.surfaceSide();

    final_tsos.update(lp, LocalTrajectoryError(updatedCov), side);
    const AlgebraicSymMatrix55 finalCov = final_tsos.localError().matrix();

    std::cout << "\n========== TSOS Covariance Update ==========\n";
    std::cout << "\nOriginal propagated covariance:\n";
    std::cout << originalCov << "\n";

    std::cout << "\nMultiple scattering contribution:\n";
    std::cout << Q_local << "\n";

    std::cout << "\nUpdated TSOS covariance:\n";
    std::cout << finalCov << "\n";

    std::cout << "\nEffective covariance increment:\n";

    const AlgebraicSymMatrix55 effectiveIncrement =
        finalCov - originalCov;

    std::cout << effectiveIncrement << "\n";

    std::cout << "============================================\n";
  }




  // computeMS(init_tsos, propDir, effect);
  // computeEL(init_tsos, propDir, effect);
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
