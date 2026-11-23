#include <algorithm>
#include <cctype>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>

#include "FWCore/Framework/interface/ESProducer.h"
#include "FWCore/Framework/interface/ModuleFactory.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Utilities/interface/FileInPath.h"
#include "Geometry/Records/interface/GlobalTrackingGeometryRecord.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "Geometry/Records/interface/IdealGeometryRecord.h"
#include "Geometry/TrackerNumberingBuilder/interface/GeometricDet.h"
#include "HeterogeneousCore/AlpakaInterface/interface/host.h"
#include "RecoTracker/PixelTrackFitting/interface/BLMaterialMapFile.h"
#include "RecoTracker/PixelTrackFitting/interface/BLMaterialMapFingerprint.h"
#include "RecoTracker/PixelTrackFitting/interface/BLMaterialMapHost.h"

// Publishes the SAME binary map format as the BrokenLine PR, but in
// GlobalTrackingGeometryRecord so TrackingComponentsRecord can consume it.
// Does not change or replace the original PR ESProducer.
class BLMaterialMapForTrackingESProducer : public edm::ESProducer {
public:
  explicit BLMaterialMapForTrackingESProducer(edm::ParameterSet const& config)
      : indexFile_(config.getParameter<edm::FileInPath>("indexFile")) {
    auto cc = setWhatProduced(this);
    geomToken_ = cc.consumesFrom<GeometricDet, IdealGeometryRecord>();
  }

  std::unique_ptr<BLMaterialMapHost> produce(GlobalTrackingGeometryRecord const& record) {
    // Only direct dependencies are traversed at each step.
    // GlobalTrackingGeometryRecord -> TrackerDigiGeometryRecord -> IdealGeometryRecord.
    auto trackerRecord = record.getRecord<TrackerDigiGeometryRecord>();
    auto idealRecord = trackerRecord.getRecord<IdealGeometryRecord>();
    const auto fingerprint = blMaterialMap::geometryFingerprint(idealRecord.get(geomToken_));

    const std::string indexPath = indexFile_.fullPath();
    std::ifstream index(indexPath);
    if (!index) {
      throw cms::Exception("BLMaterialMap") << "Cannot open material-map index: " << indexPath;
    }
    const std::string indexDir = indexPath.substr(0, indexPath.find_last_of('/') + 1);

    std::string selectedPath;
    std::string line;
    unsigned int lineNumber = 0;
    while (std::getline(index, line)) {
      ++lineNumber;
      std::istringstream stream(line);
      std::string hashText, geometryTag, beamPipeTag, version, file, extra;
      if (!(stream >> hashText) || hashText.starts_with('#')) {
        continue;
      }
      if (!(stream >> geometryTag >> beamPipeTag >> version >> file) ||
          ((stream >> extra) && !extra.starts_with('#'))) {
        throw cms::Exception("BLMaterialMap") << "Malformed map-index entry at line " << lineNumber;
      }
      const bool validHash = hashText.starts_with("0x") && hashText.size() == 18 &&
          std::all_of(hashText.begin() + 2, hashText.end(), [](unsigned char c) { return std::isxdigit(c) != 0; });
      if (!validHash) {
        throw cms::Exception("BLMaterialMap") << "Malformed fingerprint at line " << lineNumber;
      }
      if (std::stoull(hashText, nullptr, 16) != fingerprint.hash) {
        continue;
      }

      const std::string candidatePath = indexDir + file;
      const auto header = blMaterialMap::readHeader(candidatePath);
      if (header.fingerprint != fingerprint.hash) {
        throw cms::Exception("BLMaterialMap") << "Fingerprint mismatch in " << candidatePath;
      }
      if (header.sensorPositions.empty()) {
        throw cms::Exception("BLMaterialMap") << "No sensor reference positions in " << candidatePath;
      }
      if (!blMaterialMap::positionsMatch(fingerprint, header.sensorPositions)) {
        continue;
      }
      if (!selectedPath.empty()) {
        throw cms::Exception("BLMaterialMap")
            << "Multiple compatible material maps: " << selectedPath << " and " << candidatePath;
      }
      selectedPath = candidatePath;
    }
    if (selectedPath.empty()) {
      throw cms::Exception("BLMaterialMap")
          << "No map compatible with geometry " << blMaterialMap::fingerprintToHex(fingerprint.hash)
          << " in " << indexPath;
    }

    auto product = std::make_unique<BLMaterialMapHost>(cms::alpakatools::host());
    const auto header = blMaterialMap::readFile(selectedPath, product->value());
    if (header.fingerprint != fingerprint.hash ||
        !blMaterialMap::positionsMatch(fingerprint, header.sensorPositions)) {
      throw cms::Exception("BLMaterialMap") << "Loaded map differs from current geometry: " << selectedPath;
    }
    return product;
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::FileInPath>(
        "indexFile", edm::FileInPath("RecoTracker/PixelSeeding/data/BLMaterialMap/BLMaterialMap.index"));
    descriptions.addWithDefaultLabel(desc);
  }

private:
  edm::ESGetToken<GeometricDet, IdealGeometryRecord> geomToken_;
  const edm::FileInPath indexFile_;
};

DEFINE_FWK_EVENTSETUP_MODULE(BLMaterialMapForTrackingESProducer);
