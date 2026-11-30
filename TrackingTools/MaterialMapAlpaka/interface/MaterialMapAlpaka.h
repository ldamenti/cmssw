#ifndef TrackingTools_MaterialEffects_MaterialMapAlpaka_h
#define TrackingTools_MaterialEffects_MaterialMapAlpaka_h

namespace blMaterialMap {
  struct Map;
}

namespace materialMapAlpaka {

  struct Result {
    double L = 0.;
    double W = 0.;
    double S1 = 0.;
    double S2 = 0.;

    double e = 0.;
    double eLnI = 0.;
    double eLnRho = 0.;

    double theta2;  // Multiple scattering angular variance [rad^2]
  };

  Result runSegmentWalk(const blMaterialMap::Map* map, 
                        double r0, double z0, 
                        double r1, double z1, 
                        double path3D, double p2);

}  // namespace materialMapAlpaka

#endif