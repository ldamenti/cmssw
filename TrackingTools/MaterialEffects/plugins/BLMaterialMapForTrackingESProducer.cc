#include <algorithm>
#include <cctype>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "FWCore/Framework/interface/ESProducer.h"
#include "FWCore/Framework/interface/ModuleFactory.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "Geometry/Records/interface/GlobalTrackingGeometryRecord.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "Geometry/Records/interface/IdealGeometryRecord.h"
#include "Geometry/TrackerNumberingBuilder/interface/GeometricDet.h"

#include "HeterogeneousCore/AlpakaInterface/interface/host.h"

#include "RecoTracker/PixelTrackFitting/interface/BLMaterialMapFile.h"
#include "RecoTracker/PixelTrackFitting/interface/BLMaterialMapFingerprint.h"

#include "TrackingTools/MaterialEffects/interface/BLMaterialMapPhiHost.h"


// Publishes both the full material map and the phi-segmented maps in GlobalTrackingGeometryRecord.
// Does not modify or replace the original BrokenLine PR ESProducer.

class BLMaterialMapForTrackingESProducer : public edm::ESProducer {

public:

  explicit BLMaterialMapForTrackingESProducer(edm::ParameterSet const& config)
      : indexFile_(config.getParameter<std::string>("indexFile")) {

    auto cc = setWhatProduced(this);
    geomToken_ = cc.consumesFrom<GeometricDet, IdealGeometryRecord>();
  }


  std::unique_ptr<BLMaterialMapPhiHost> produce(GlobalTrackingGeometryRecord const& record) {

    // ==================================================
    // Retrieve the geometry fingerprint
    // ==================================================
    auto trackerRecord = record.getRecord<TrackerDigiGeometryRecord>();
    auto idealRecord = trackerRecord.getRecord<IdealGeometryRecord>();

    const auto fingerprint = blMaterialMap::geometryFingerprint(idealRecord.get(geomToken_));


    // ==================================================
    // Open material map index
    // ==================================================
    const std::string indexPath = indexFile_;
    std::ifstream index(indexPath);

    if (!index) {
      throw cms::Exception("BLMaterialMap") << "Cannot open material-map index: " << indexPath;
    }

    const std::string indexDir = indexPath.substr(0, indexPath.find_last_of('/') + 1);


    // ==================================================
    // Store compatible map paths
    // ==================================================
    struct PhiMapEntry {
      int phiMin;
      int phiMax;
      std::string path;
    };

    std::string fullMapPath;
    std::vector<PhiMapEntry> phiMaps;

    std::string line;
    unsigned int lineNumber = 0;


    // ==================================================
    // Read the index
    // ==================================================

    while (std::getline(index, line)) {

      ++lineNumber;

      std::istringstream stream(line);

      std::string hashText;
      std::string geometryTag;
      std::string beamPipeTag;
      std::string version;
      std::string file;
      std::string extra;

      int phiMin;
      int phiMax;

      // Skip empty lines and comments
      if (!(stream >> hashText) || hashText.starts_with('#')) {
        continue;
      }

      // Expected format:
      // fingerprint geometry beamPipe version file phiMin phiMax

      if (!(stream >> geometryTag
                   >> beamPipeTag
                   >> version
                   >> file
                   >> phiMin
                   >> phiMax) ||
          ((stream >> extra) && !extra.starts_with('#'))) {

        throw cms::Exception("BLMaterialMap") << "Malformed map-index entry at line " << lineNumber;
      }


      // Validate fingerprint format
      const bool validHash = hashText.starts_with("0x") && hashText.size() == 18 &&
          std::all_of(
              hashText.begin() + 2,
              hashText.end(),
              [](unsigned char c) {
                return std::isxdigit(c) != 0;
              });

      if (!validHash) {
        throw cms::Exception("BLMaterialMap") << "Malformed fingerprint at line " << lineNumber;
      }

      // Skip maps belonging to different geometries
      if (std::stoull(hashText, nullptr, 16) != fingerprint.hash) {
        continue;
      }

      // Validate the azimuthal interval
      if (phiMin < -180 || phiMax > 180 || phiMin >= phiMax) {

        throw cms::Exception("BLMaterialMap") << "Invalid phi interval at line " << lineNumber << ": [" << phiMin << ", " << phiMax << ")";
      }


      // Construct the binary file path
      const std::string candidatePath = indexDir + file;
      const auto header = blMaterialMap::readHeader(candidatePath);

      // Validate map fingerprint
      if (header.fingerprint != fingerprint.hash) {
        throw cms::Exception("BLMaterialMap") << "Fingerprint mismatch in " << candidatePath;
      }

      // Validate sensor reference positions
      if (header.sensorPositions.empty()) {
        throw cms::Exception("BLMaterialMap") << "No sensor reference positions in " << candidatePath;
      }

      if (!blMaterialMap::positionsMatch(fingerprint, header.sensorPositions)) {
        continue;
      }


      // ==================================================
      // Distinguish full map from phi-segmented maps
      // ==================================================

      if (phiMin == -180 && phiMax == 180) {

        // Full material map
        if (!fullMapPath.empty()) {
          throw cms::Exception("BLMaterialMap") << "Multiple compatible full material maps: " << fullMapPath << " and " << candidatePath;
        }

        fullMapPath = candidatePath;

      } else {

        // Phi-segmented material map
        phiMaps.push_back({phiMin, phiMax, candidatePath});
      }
    }


    // ==================================================
    // Check that the full map exists
    // ==================================================

    if (fullMapPath.empty()) {

      throw cms::Exception("BLMaterialMap") << "No full material map compatible with geometry " << blMaterialMap::fingerprintToHex(fingerprint.hash) << " in " << indexPath;
    }

    // ==================================================
    // Check that phi maps exist
    // ==================================================

    if (phiMaps.empty()) {

      throw cms::Exception("BLMaterialMap") << "No compatible phi-segmented material maps in " << indexPath;
    }

    // ==================================================
    // Sort phi maps by increasing phi
    // ==================================================

    std::sort(phiMaps.begin(), phiMaps.end(),
        [](const PhiMapEntry& a, const PhiMapEntry& b) {
          return a.phiMin < b.phiMin;
        });


    // ==================================================
    // Validate phi segmentation
    // ==================================================

    const int phiBinWidth = phiMaps.front().phiMax - phiMaps.front().phiMin;

    int expectedPhiMin = -180;

    for (const auto& entry : phiMaps) {

      if (entry.phiMin != expectedPhiMin) {

        throw cms::Exception("BLMaterialMap") << "Missing or overlapping phi sectors at " << entry.path;
      }

      if (entry.phiMax - entry.phiMin != phiBinWidth) {

        throw cms::Exception("BLMaterialMap") << "Non-uniform phi segmentation at " << entry.path;
      }

      expectedPhiMin = entry.phiMax;
    }

    if (expectedPhiMin != 180) {

      throw cms::Exception("BLMaterialMap") << "Phi segmentation does not cover the full azimuth";
    }


    // ==================================================
    // Create EventSetup product
    // ==================================================

    auto product = std::make_unique<BLMaterialMapPhiHost>();


    // ==================================================
    // Load the full material map
    // ==================================================

    const auto fullHeader = blMaterialMap::readFile(fullMapPath, product->fullMap.value());

    if (fullHeader.fingerprint != fingerprint.hash ||
        fullHeader.sensorPositions.empty() ||
        !blMaterialMap::positionsMatch(
            fingerprint, fullHeader.sensorPositions)) {

      throw cms::Exception("BLMaterialMap") << "Loaded full map differs from current geometry: " << fullMapPath;
    }


    // ==================================================
    // Load all phi-segmented material maps
    // ==================================================

    product->maps.reserve(phiMaps.size());

    for (const auto& entry : phiMaps) {

      product->maps.emplace_back(cms::alpakatools::host());

      const auto phiHeader = blMaterialMap::readFile(entry.path, product->maps.back().value());

      if (phiHeader.fingerprint != fingerprint.hash ||
          phiHeader.sensorPositions.empty() ||
          !blMaterialMap::positionsMatch(
              fingerprint, phiHeader.sensorPositions)) {

        throw cms::Exception("BLMaterialMap") << "Loaded phi map differs from current geometry: " << entry.path;
      }
    }

    return product;
  }


  // ==================================================
  // Configuration
  // ==================================================

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {

    edm::ParameterSetDescription desc;

    desc.add<std::string>("indexFile", "");

    descriptions.addWithDefaultLabel(desc);
  }


private:

  edm::ESGetToken<GeometricDet, IdealGeometryRecord> geomToken_;
  const std::string indexFile_;
};


DEFINE_FWK_EVENTSETUP_MODULE(BLMaterialMapForTrackingESProducer);