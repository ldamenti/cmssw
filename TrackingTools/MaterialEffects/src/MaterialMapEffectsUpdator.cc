#include "TrackingTools/TrajectoryState/interface/SurfaceSideDefinition.h"
#include "TrackingTools/MaterialEffects/interface/MaterialMapEffectsUpdator.h"

#include "Math/SMatrix.h"
#include "TrackingTools/AnalyticalJacobians/interface/JacobianCurvilinearToLocal.h"

using namespace SurfaceSideDefinition;
using MSMatrix = ROOT::Math::SMatrix<double, 2, 2, ROOT::Math::MatRepSym<double, 2>>;
constexpr double K = 0.307075e-3;
constexpr double emass = 0.511e-3;

/** Constructor with explicit mass hypothesis
 */
MaterialMapEffectsUpdator::MaterialMapEffectsUpdator( float mass, const BLMaterialMapPhiHost* materialMap):
                                                    theMass(mass),
                                                    materialMap_(materialMap) {}

MaterialMapEffectsUpdator::~MaterialMapEffectsUpdator() {}

unsigned int MaterialMapEffectsUpdator::getPhiBin(double phi) const {

  // Get the number of phi bins from the material map
  const unsigned int nPhiBins = materialMap_->maps.size();

  // Define the width of each phi bin
  const double phiBinWidth = (2.0 * pi) / nPhiBins;

  // Phi between -pi and +pi
  if (phi >= pi) {
    phi -= 2.0 * pi;
  }

  // 1) Shift phi to [0, 2*pi] (avoid negative values because we're looking for the bin index)
  // 2) Round down to the nearest bin index
  // 3) Converting to unsigned int
  const auto phiBin = static_cast<unsigned int>(std::floor((phi + pi) / phiBinWidth));

  // Safety check: if phiBin >= number of bins, return the last bin index (nPhiBins - 1)
  return std::min(phiBin, static_cast<unsigned int>(nPhiBins - 1));
}

materialMapAlpaka::Result MaterialMapEffectsUpdator::combineSegmentResults(const std::vector<SegmentResult>& segmentResults, double p2) const {

    materialMapAlpaka::Result combined{};

    double distanceToEnd = 0.0;

    // Loop from the last segment to the first one
    for (auto it = segmentResults.rbegin(); it != segmentResults.rend(); ++it) {

        const auto& m = it->material;
        const double D = distanceToEnd;

        // Total path length
        combined.L += it->path3D;

        // Multiple scattering moments
        combined.W += m.W;
        combined.S1 += m.S1 + D * m.W;

        combined.S2 += m.S2 + 2.0 * D * m.S1 + D * D * m.W;

        // Energy loss integrals
        combined.e      += m.e;
        combined.eLnI   += m.eLnI;
        combined.eLnRho += m.eLnRho;

        // Update distance to the final point B
        distanceToEnd += it->path3D;
    }

    // Compute Highland variance using the total material
    combined.theta2 = 0.0;

    if (combined.W > 0.0) {
        constexpr double kHighland = 13.6 / 1000.0;
        constexpr double kHighlandLog = 0.038;
        constexpr double m = blMaterialMap::elossMedium::kPionMass;

        const double p2b2 = p2 * p2 / (p2 + m * m);
        const double xLog = combined.W * (p2 + m * m) / p2;
        const double log1 = 1.0 + kHighlandLog * std::log(xLog);

        combined.theta2 = kHighland * kHighland / p2b2 * combined.W * log1 * log1;
    }

    return combined;
}

// void MaterialMapEffectsUpdator::compute(const TrajectoryStateOnSurface& init_tsos, const TsosWP& final_tsos, const PropagationDirection propDir,Effect& effect) const {
void MaterialMapEffectsUpdator::compute(const TrajectoryStateOnSurface& init_tsos, TsosWP& final_tsosWP, const bool usePhiSegmentation) const {

  auto& final_tsos = final_tsosWP.first;
  const double signedPath = final_tsosWP.second;

  const auto& posA = init_tsos.globalPosition();
  const auto& posB = final_tsos.globalPosition();

  const double r0 = std::hypot(posA.x(), posA.y());
  const double z0 = posA.z();

  const double r1 = std::hypot(posB.x(), posB.y());
  const double z1 = posB.z();

  const double path3D = std::abs(final_tsosWP.second);
  const double p2 = init_tsos.globalMomentum().mag2();

  materialMapAlpaka::Result moments{};
  if (usePhiSegmentation) {
    // std::cout << "Using phi segmentation" << std::endl;

    const double phiA = init_tsos.globalPosition().phi();
    const double phiB = final_tsos.globalPosition().phi();

    auto phiBinA = getPhiBin(phiA);
    auto phiBinB = getPhiBin(phiB);

    const int nPhiBins = materialMap_->maps.size();
    
    // const int diff = std::abs(static_cast<int>(phiBinA) - static_cast<int>(phiBinB));
    // const int nBoundaries = std::min(diff, nPhiBins - diff);
    // const int nSectors = nBoundaries + 1;
    // if (phiBinA != phiBinB) {
    //   std::cout << "Warning: Particle crossed phi bin boundary. Using the first bin for material effects." << std::endl;
    //   std::cout << "PhiBinA: " << phiBinA << ", PhiBinB: " << phiBinB << ", Sectors crossed: " << nSectors << std::endl;
    // } 

    // In which direction are we moving in phi?
    // Note: modulo operator (%) ensures that we wrap around the circular nature of phi bins
    const int forward = (phiBinB - phiBinA + nPhiBins) % nPhiBins;
    const int backward = (phiBinA - phiBinB + nPhiBins) % nPhiBins;
    const int step = (forward < backward) ? 1 : -1;

    std::vector<int> crossedBins;
    unsigned int currentBin = phiBinA;
    crossedBins.push_back(currentBin);
    while (currentBin != phiBinB) {
      currentBin = (currentBin + step + nPhiBins) % nPhiBins;
      crossedBins.push_back(currentBin);
    }
    
    const double dx = posB.x() - posA.x();
    const double dy = posB.y() - posA.y();
    const double dz = posB.z() - posA.z();

    std::vector<GlobalPoint> segmentPoints;
    const double phiBinWidth = (2.0 * pi) / nPhiBins;
    segmentPoints.push_back(posA);

    for (size_t i = 0; i + 1 < crossedBins.size(); ++i) {

      // We take as a reference the left edge of the bin:
      // If we move from 18 to 20, the first edge we cross is 19
      // If we move from 20 to 18, the first edge we cross is 20
      const int boundaryBin = (step == 1) ? crossedBins[i+1] : crossedBins[i];
      // Now get the phi value associated to that boundary bin
      const double phiBoundary = -pi + (boundaryBin * phiBinWidth);

      // Calculate intersection parameter
      const double sinPhi = std::sin(phiBoundary);
      const double cosPhi = std::cos(phiBoundary);
      const double denominator = dy * cosPhi - dx * sinPhi;

      if (std::abs(denominator) < 1.e-12) {
          std::cout << "Invalid intersection: parallel segment\n";
          continue;
      }

      const double t = (posA.x() * sinPhi - posA.y() * cosPhi) / denominator;

      // Calculate intersection coordinates
      const GlobalPoint cross(
          posA.x() + t * dx,
          posA.y() + t * dy,
          posA.z() + t * dz
      );

      segmentPoints.push_back(cross);
    }

    segmentPoints.push_back(posB);

    // to take into account the fact that the segment is not straight in 3D space
    const double geometricPath = (posB - posA).mag();
    const double pathScale = path3D / geometricPath;

    // Now "connect" all the segment point considering the material map of each bin section:
    std::vector<SegmentResult> segmentResults;
    segmentResults.reserve(crossedBins.size());
    double totalPath = 0.0;
    for (size_t i=0; i < crossedBins.size(); ++i) {
      const auto& start = segmentPoints[i];
      const auto& end   = segmentPoints[i+1];

      // Select the corresponding material map:
      const auto& map = &materialMap_->maps[crossedBins[i]].value();

      // Exstract the RZ coordinates of the segment:
      const double rStart = start.perp();
      const double zStart = start.z();
      const double rEnd   = end.perp();
      const double zEnd   = end.z();

      // Compute the 3D path length of the segment
      const double subPath3D = (end - start).mag() * pathScale;
      totalPath += subPath3D;

      // Run segment walk
      const auto result = materialMapAlpaka::runSegmentWalk(map, rStart, zStart, rEnd, zEnd, subPath3D, p2);

      // Store the result
      segmentResults.push_back({result, subPath3D});
    }

    moments = combineSegmentResults(segmentResults, p2);
  } else {
    const auto* map = &materialMap_->fullMap.value();
    moments = materialMapAlpaka::runSegmentWalk(map, r0, z0, r1, z1, path3D, p2);
  }
  

  const auto qMS = computeMS(final_tsosWP, moments);
  const auto [deltaP, sigp2] = computeEL(moments, p2, signedPath);

  // const double pBefore = 1. / std::abs(static_cast<double>(final_tsos.localParameters().qbp()));

  // ===== Update the propagated TSOS =====

  // Update the local trajectory parameters
  auto lp = final_tsos.localParameters();
  const auto side = final_tsos.surfaceSide();
  if (!std::isfinite(deltaP) || !std::isfinite(sigp2) || sigp2 < 0. || !lp.updateP(deltaP)) {
    std::cout << "MATFAIL invalid-material-effects\n";
    final_tsos = TrajectoryStateOnSurface();
    return;
  }

  // Update the covariance matrix
  // Code inspired from https://github.com/ldamenti/cmssw/blob/brokenLineMaterial/TrackingTools/MaterialEffects/src/MaterialEffectsUpdator.cc#L55
  if (final_tsos.hasError()) {

    const AlgebraicSymMatrix55 originalCov = final_tsos.localError().matrix();  
    AlgebraicSymMatrix55 updatedCov = originalCov;

    // Multiple scattering contribution.
    updatedCov += qMS;

    // Energy loss contribution.
    updatedCov(0, 0) += sigp2;

    final_tsos.update(lp, LocalTrajectoryError(updatedCov), side);

  } else {
    final_tsos.update(lp, side);
    std::cout << "\nTSOS has no covariance. Only momentum updated.\n";
  }

  // === DEBUG
  // const double pAfter =
  //     1. / std::abs(static_cast<double>(
  //         final_tsos.localParameters().qbp()));

  // const double effectiveDeltaP = pAfter - pBefore;

  // std::ostringstream out;

  // out << std::setprecision(12)
  //     << "MATCHECK "
  //     << std::sqrt(p2) << " "
  //     << signedPath << " "
  //     << moments.W << " "
  //     << moments.e << " "
  //     << moments.theta2 << " "
  //     << deltaP << " "
  //     << sigp2 << " "
  //     << effectiveDeltaP << "\n";

  // std::cout << out.str();
  // ===

}

AlgebraicSymMatrix55 MaterialMapEffectsUpdator::computeMS(const TsosWP& tsosWP, const materialMapAlpaka::Result& moments) const {

  auto& final_tsos = tsosWP.first;
  const double signedPath = tsosWP.second;

  if (moments.W <= 0. || signedPath == 0.)
    return AlgebraicSymMatrix55{};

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
  const double b = (signedPath < 0. ? -1. : 1.) * Q(0, 1);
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

  return Q_local;
}

std::pair<double, double> MaterialMapEffectsUpdator::computeEL(const materialMapAlpaka::Result& moments, double p2, double signedPath) const {

  // Particle kinematics
  const double m2 = mass() * mass();
  const double E2 = p2 + m2;
  const double E = std::sqrt(E2);
  const double beta2 = p2 / E2;
  const double eta2 = p2 / m2;
  const double ratio2 = emass * emass / m2;


  // BetheBlock prefactor (not corrected because we already integrate along the 3D path)
  const double xi = 0.5 * K * moments.e / beta2;
  // Emax
  const double Emax = (2 * emass * eta2) / (1 + 2 * emass * E / m2 + ratio2);
  // delta0 (using properties of real material and not supposing that everything is Si)
  const double poti = 1.e-9 * std::exp(moments.eLnI / moments.e);
  const double rhoE = std::exp(moments.eLnRho / moments.e);
  const double eplasma = 28.816e-9 * std::sqrt(rhoE);
  const double delta0 = 2. * std::log(eplasma / poti) - 1.;

  // dE and dp
  const double dE = xi * (std::log(2. * emass * Emax / (poti * poti)) - 2. * beta2 - delta0);
  const double dP = dE / std::sqrt(beta2);

  // Compute the energy and momentum variance
  const double dE2 = xi * Emax * (1. - 0.5 * beta2);
  const double sigp2 = dE2 / (beta2 * p2 * p2);

  const double deltaP = signedPath < 0. ? dP : -dP;

  return {deltaP, sigp2};
}
