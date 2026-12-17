#ifndef _CR_MaterialMapEffectsUpdator_H_
#define _CR_MaterialMapEffectsUpdator_H_

/** \class MaterialMapEffectsUpdator
 *  Interface for adding material effects during propagation.
 *  Updates to TrajectoryStateOnSurface are implemented 
 *  in this class.
 *  Ported from ORCA.
 *
 *  Moved "state" into an independent struct "Effect"
 *
 */

#include "DataFormats/GeometrySurface/interface/Surface.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateOnSurface.h"
#include "DataFormats/TrajectorySeed/interface/PropagationDirection.h"
#include <utility>

#include "TrackingTools/MaterialMapAlpaka/interface/MaterialMapAlpaka.h"
#include "TrackingTools/MaterialEffects/interface/BLMaterialMapPhiHost.h"
#include "RecoTracker/PixelTrackFitting/interface/BLMaterialMap.h"
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

namespace materialEffect {
  enum CovIndex { elos = 0, msxx = 1, msxy = 2, msyy = 3 };
  class Covariance {
  public:
    float operator[](CovIndex i) const { return data[i]; }
    float& operator[](CovIndex i) { return data[i]; }
    void add(AlgebraicSymMatrix55& cov) const {
      cov(0, 0) += data[elos];
      cov(1, 1) += data[msxx];
      cov(1, 2) += data[msxy];
      cov(2, 2) += data[msyy];
    }
    Covariance& operator+=(Covariance const& cov) {
      for (int i = 0; i != 4; ++i)
        data[i] += cov.data[i];
      return *this;
    }

  private:
    float data[4] = {0};
  };

  struct Effect {
    float weight = 1.f;
    // Change in |p| from material effects.
    float deltaP = 0;
    // Contribution to covariance matrix (in local co-ordinates) from material effects.
    Covariance deltaCov;
    void combine(Effect const& e1, Effect const& e2) {
      weight *= e1.weight * e2.weight;
      deltaP += e1.deltaP + e2.deltaP;
      deltaCov += e1.deltaCov;
      deltaCov += e2.deltaCov;
    }
  };

}  // namespace materialEffect

namespace blMaterialMap {
  struct Map;
}

class MaterialMapEffectsUpdator {
public:
  typedef std::pair<TrajectoryStateOnSurface, double> TsosWP;

  typedef materialEffect::Covariance Covariance;
  typedef materialEffect::Effect Effect;
  typedef materialEffect::CovIndex CovIndex;

  /** Constructor with explicit mass hypothesis
   */
  MaterialMapEffectsUpdator(float mass, const BLMaterialMapPhiHost* materialMap);
  virtual ~MaterialMapEffectsUpdator();

  /** Particle mass assigned at construction.
   */
  inline float mass() const { return theMass; }

  virtual MaterialMapEffectsUpdator* clone() const {
    return new MaterialMapEffectsUpdator(*this);
  }

  // here comes the actual computation of the values
  virtual void compute(const TrajectoryStateOnSurface& init_tsos, TsosWP& final_tsos, const bool usePhiSegmentation) const;
  

private:
  float theMass;
  const BLMaterialMapPhiHost* materialMap_;
  double pi = std::numbers::pi_v<double>;

  struct SegmentResult {
    materialMapAlpaka::Result material;
    double path3D;
  };

  AlgebraicSymMatrix55 computeMS(const TsosWP& tsosWP, const materialMapAlpaka::Result& moments) const;
  std::pair<double, double> computeEL(const materialMapAlpaka::Result& moments, double p2, double signedPath) const;


  unsigned int getPhiBin(double phi) const;
  materialMapAlpaka::Result combineSegmentResults(const std::vector<SegmentResult>& segmentResults, double p2) const;
};

#endif
