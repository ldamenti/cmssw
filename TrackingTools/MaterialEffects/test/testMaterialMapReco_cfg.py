
import FWCore.ParameterSet.Config as cms

from Configuration.Eras.Era_Phase2C22I13M9_cff import Phase2C22I13M9
from Configuration.AlCa.GlobalTag import GlobalTag

process = cms.Process("RECO", Phase2C22I13M9)

# ============================================================
# INPUT: STEP2
# ============================================================
globalPath = ("/eos/user/s/sguazzon/Lorenzithon/DatasetFarm_files/Phase2/Muons/")
filename = ("step2Ph2_Np100_Pt500GeV_Muons_etaNeg0p2toPos0p2_PhiNegPitoPosPi_CMSSW20.root")

process.source = cms.Source("PoolSource",
    fileNames=cms.untracked.vstring("root://eosuser.cern.ch/" + globalPath + filename)
)

# Number of events to reconstruct
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(1))

process.options.numberOfThreads = cms.untracked.uint32(1)
process.options.numberOfStreams = cms.untracked.uint32(1)

# ============================================================
# STANDARD PHASE-2 RECONSTRUCTION
# ============================================================
process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.Geometry.GeometryExtendedRun4D121Reco_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
process.GlobalTag = GlobalTag(process.GlobalTag, "auto:phase2_realistic_T35_13TeV","")
process.load("Configuration.StandardSequences.RawToDigi_cff")
process.load("Configuration.StandardSequences.L1Reco_cff")
process.load("Configuration.StandardSequences.Reconstruction_cff")

# ============================================================
# BL MATERIAL MAP
# ============================================================
# This producer is the one implemented in our package.
# Its parameters must match the local C++ implementation.
process.BLMaterialMapForTracking = cms.ESProducer("BLMaterialMapForTrackingESProducer",
    indexFile=cms.FileInPath(
        "RecoTracker/PixelSeeding/data/"
        "BLMaterialMap/BLMaterialMap.index"
    )
)

# ============================================================
# CUSTOM PROPAGATOR FOR THE REFIT
# ============================================================
process.MaterialMapRefitPropagator = cms.ESProducer(
    "PropagatorWithMaterialMapESProducer",
    ComponentName = cms.string("PropagatorWithMaterialMapForRefit"),
    SimpleMagneticField = cms.string(""),
    Mass = cms.double(0.105),
    MaxDPhi = cms.double(1.6),
    ptMin = cms.double(-1.0),
    PropagationDirection = cms.string("alongMomentum"),
    useRungeKutta = cms.bool(False),
    useOldAnalPropLogic = cms.bool(True)
)

# ============================================================
# CUSTOM KALMAN FITTER AND SMOOTHER
# ============================================================
from TrackingTools.TrackFitters.RungeKuttaFitters_cff import (RKTrajectoryFitter, RKTrajectorySmoother, KFFittingSmootherWithOutliersRejectionAndRK)

process.MaterialMapKFFitter = RKTrajectoryFitter.clone(
    ComponentName = "MaterialMapKFFitter",
    Propagator = "PropagatorWithMaterialMapForRefit"
)

process.MaterialMapKFSmoother = RKTrajectorySmoother.clone(
    ComponentName = "MaterialMapKFSmoother",
    Propagator = "PropagatorWithMaterialMapForRefit"
)

process.MaterialMapKFFittingSmoother = (KFFittingSmootherWithOutliersRejectionAndRK.clone(
        ComponentName = "MaterialMapKFFittingSmoother",
        Fitter = "MaterialMapKFFitter",
        Smoother = "MaterialMapKFSmoother"
    )
)

# ============================================================
# TRACK REFITTER USING THE MATERIAL MAP
# ============================================================
from RecoTracker.TrackProducer.TrackRefitter_cfi import TrackRefitter

process.materialMapTrackRefitter = TrackRefitter.clone(
    src = cms.InputTag("generalTracks"),
    Fitter = "MaterialMapKFFittingSmoother",
    Propagator = "PropagatorWithMaterialMapForRefit",
    TrajectoryInEvent = True
)

# ============================================================
# RECONSTRUCTION + MATERIAL MAP REFIT
# ============================================================
process.materialMapRefit_step = cms.Path(
    process.RawToDigi *
    process.L1Reco *
    process.reconstruction *
    process.materialMapTrackRefitter
)

process.schedule = cms.Schedule(process.materialMapRefit_step)
