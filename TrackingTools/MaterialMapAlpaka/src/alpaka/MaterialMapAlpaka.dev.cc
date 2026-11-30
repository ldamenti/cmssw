#include <stdexcept>

#include <alpaka/alpaka.hpp>

#include "HeterogeneousCore/AlpakaInterface/interface/config.h"

// We only use the serial CPU backend.
#ifdef ALPAKA_ACC_CPU_B_SEQ_T_SEQ_ENABLED

#include "HeterogeneousCore/AlpakaInterface/interface/devices.h"
#include "HeterogeneousCore/AlpakaInterface/interface/workdivision.h"

#include "RecoTracker/PixelTrackFitting/interface/alpaka/BrokenLine.h"

#include "TrackingTools/MaterialMapAlpaka/interface/MaterialMapAlpaka.h"

namespace ALPAKA_ACCELERATOR_NAMESPACE {

  struct MaterialMapWalkKernel {

    ALPAKA_FN_ACC void operator()(const Acc1D& acc,
                                  const blMaterialMap::Map* map,
                                  double r0,
                                  double z0,
                                  double r1,
                                  double z1,
                                  double path3D,
                                  double p2,
                                  materialMapAlpaka::Result* result) const {

      // Call the original functions from the PR.
      const auto  moments = brokenline::segmentWalk(acc, map, r0, z0, r1, z1, path3D);
      const double theta2 = brokenline::highlandCombined(acc, moments.W, p2);

      // Copy the results.
      result->L = moments.L;
      result->W = moments.W;
      result->S1 = moments.S1;
      result->S2 = moments.S2;

      result->e = moments.col.e;
      result->eLnI = moments.col.eLnI;
      result->eLnRho = moments.col.eLnRho;

      result->theta2 = theta2;
    }
  };

}  // namespace ALPAKA_ACCELERATOR_NAMESPACE


namespace materialMapAlpaka {

  Result runSegmentWalk(const blMaterialMap::Map* map,
                        double r0,
                        double z0,
                        double r1,
                        double z1,
                        double path3D,
                        double p2) {

    if (map == nullptr) {
      throw std::invalid_argument("runSegmentWalk: null material map");
    }

    // Get the CPU device.
    const auto& device = cms::alpakatools::devices<alpaka_serial_sync::Platform>()[0];

    // Create a blocking CPU queue.
    alpaka_serial_sync::Queue queue{device};

    // Output structure.
    Result result;

    // One block, one element.
    const auto workDiv = cms::alpakatools::make_workdiv<alpaka_serial_sync::Acc1D>(1u, 1u);

    // Launch the kernel.
    alpaka::exec<alpaka_serial_sync::Acc1D>(queue,
                                            workDiv,
                                            alpaka_serial_sync::MaterialMapWalkKernel{},
                                            map,
                                            r0, z0,
                                            r1, z1,
                                            path3D,
                                            p2,
                                            &result);

    return result;
  }

}  // namespace materialMapAlpaka

#endif