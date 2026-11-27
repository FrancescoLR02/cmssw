import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing
#from Configuration.Eras.Modifier_run3_2024_L1T_cff import run3_2024_L1T
import math

run3_2024_L1T = cms.Modifier()

options = VarParsing.VarParsing ('analysis')

#selbx = "DoubleMuPt0Qual8" #FIXME
selbx = ""

Iter = False

Corr = True

if Corr:
  #corrPhi   = cms.vdouble(-0.59514803, -0.48229959, -0.37514584, -0.38901191, -0.32108205,  1.04851068, 0.59031127,  0.63723116, -0.08377291,  0.92968746,  0.83946792, -0.77652998)
  corrPhi   = cms.vdouble(-1.04331867, -0.61126514, -0.38214926, -0.59613379, -0.28442719,  0.91188657, 0.71530155,  0.69336817,  0.44876618,  0.529084 ,   0.49547251, -0.86292103)
  corrEta   = cms.vdouble(-0.88924872, -0.35696988, -0.03268775,  0.88462755,  0.91915538)
  corrNStub = cms.vdouble(-0.30855431,  0.52883375, -0.12513358)
else:
  corrPhi   = cms.vdouble(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  corrEta   = cms.vdouble(0, 0, 0, 0, 0)
  corrNStub = cms.vdouble(0, 0, 0)



options.parseArguments()

process = cms.Process( "DUMP", run3_2024_L1T )


process.maxEvents = cms.untracked.PSet(
  input = cms.untracked.int32(-1) #FIXME was -1
)

process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 1000
process.options = cms.untracked.PSet(wantSummary = cms.untracked.bool(True))
# process.options.numberOfThreads = cms.untracked.uint32(4)
# process.options.numberOfStreams = cms.untracked.uint32(4)

process.load('L1Trigger.L1TMuon.fakeGmtParams_cff')

process.source = cms.Source("PoolSource",
  fileNames = cms.untracked.vstring(options.inputFiles)
)

####Event Setup Producer
process.load('L1Trigger.L1TMuonBarrel.fakeBmtfParams_cff')
process.esProd = cms.EDAnalyzer("EventSetupRecordDataGetter",
   toGet = cms.VPSet(
      cms.PSet(record = cms.string('L1TMuonBarrelParamsRcd'),
               data = cms.vstring('L1TMuonBarrelParams'))
                   ),
   verbose = cms.untracked.bool(True)
)

bmtfKalmanTrackingSettings = cms.PSet(
  verbose = cms.bool(False),  #
  lutFile = cms.string("L1Trigger/L1TMuon/data/bmtf_luts/kalmanLUTs_v302.root"),
  initialK = cms.vdouble(-1.196,-1.581,-2.133,-2.263),
  initialK2 = cms.vdouble(-3.26e-4,-7.165e-4,2.305e-3,-5.63e-3),
  #eLoss = cms.vdouble(+0.000765,0, 0, 0),
  eLoss = cms.vdouble(+0.000765,0.00016,0.00016,0.00016),

  aPhi = cms.vdouble(1.942, .01511, .01476, .009799),
  aPhiB = cms.vdouble(-1.508,-0.1237,-0.1496,-0.1333),
  aPhiBNLO = cms.vdouble(0.000331,0,0,0),

  bPhi = cms.vdouble(-1,.18245,.20898,.17286),
  bPhiB = cms.vdouble(-1,1.18245,1.20898,1.17286),
  phiAt2 = cms.double(0.15918),
  etaLUT0 = cms.vdouble(8.946,7.508,6.279,6.399),
  etaLUT1 = cms.vdouble(0.159,0.116,0.088,0.128),
  #generic cuts
  chiSquare = cms.vdouble(0.0,0.109375,0.234375,0.359375),
  chiSquareCutPattern = cms.vint32(7,11,13,14,15),
  chiSquareCutCurvMax = cms.vint32(2500,2500,2500,2500,2500),
  chiSquareCut = cms.vint32(126,126,126,126,126),


  #vertex cuts
  trackComp = cms.vdouble(1.75,1.25,0.625,0.250),
  trackCompErr1 = cms.vdouble(2.0,2.0,2.0,2.0),
  trackCompErr2 = cms.vdouble(0.218750,0.218750,0.218750,0.3125),
  trackCompCutPattern = cms.vint32(3,5,6,9,10,12),
  trackCompCutCurvMax = cms.vint32(34,34,34,34,34,34),   #this is shifted<<4
  trackCompCut        = cms.vint32(15,15,15,15,15,15),
  chiSquareCutTight   = cms.vint32(40,126,60,126,126,126),

  combos4=cms.vint32(9,10,11,12,13,14,15),
  combos3=cms.vint32(5,6,7),
  combos2=cms.vint32(3),
  combos1=cms.vint32(), #for future possible usage

  useOfflineAlgo = cms.bool(False),
  ###Only for the offline algo -not in firmware --------------------
  mScatteringPhi = cms.vdouble(2.49e-3,5.47e-5,3.49e-5,1.37e-5),
  mScatteringPhiB = cms.vdouble(7.22e-3,3.461e-3,4.447e-3,4.12e-3),
  pointResolutionPhi = cms.double(1.),
  pointResolutionPhiB = cms.double(500.),
  pointResolutionPhiBH = cms.vdouble(151., 173., 155., 153.),
  pointResolutionPhiBL = cms.vdouble(17866., 19306., 23984., 23746.),
  pointResolutionVertex = cms.double(1.),
  Iterative = cms.bool(Iter),

  #! Misalignment correction factors for the simulation

  kCorrPhi   = corrPhi,
  kCorrEta   = corrEta,
  kCorrNStub = corrNStub,

  useNewQualityCalculation = cms.bool(False),
)

bmtfKalmanTrackingOfflineSettings = cms.PSet(
  verbose = cms.bool(False),  #
  lutFile = cms.string("L1Trigger/L1TMuon/data/bmtf_luts/kalmanLUTs_v302.root"),
  initialK = cms.vdouble(-1.196,-1.581,-2.133,-2.263),
  initialK2 = cms.vdouble(-3.26e-4,-7.165e-4,2.305e-3,-5.63e-3),
  #eLoss = cms.vdouble(+0.000765,0, 0, 0),
  eLoss = cms.vdouble(+0.000765,0.00016,0.00016,0.00016),


  aPhi = cms.vdouble(1.942, .01511, .01476, .009799),
  aPhiB = cms.vdouble(-1.508,-0.1237,-0.1496,-0.1333),
  aPhiBNLO = cms.vdouble(0.000331,0,0,0),

  bPhi = cms.vdouble(-1,.18245,.20898,.17286),
  bPhiB = cms.vdouble(-1,1.18245,1.20898,1.17286),
  phiAt2 = cms.double(0.15918),
  etaLUT0 = cms.vdouble(8.946,7.508,6.279,6.399),
  etaLUT1 = cms.vdouble(0.159,0.116,0.088,0.128),
  #generic cuts
  chiSquare = cms.vdouble(0.0,0.109375,0.234375,0.359375),
  chiSquareCutPattern = cms.vint32(7,11,13,14,15),
  chiSquareCutCurvMax = cms.vint32(2500,2500,2500,2500,2500),
  chiSquareCut = cms.vint32(126,126,126,126,126),

  #vertex cuts
  trackComp = cms.vdouble(1.75,1.25,0.625,0.250),
  trackCompErr1 = cms.vdouble(2.0,2.0,2.0,2.0),
  trackCompErr2 = cms.vdouble(0.218750,0.218750,0.218750,0.3125),
  trackCompCutPattern = cms.vint32(3,5,6,9,10,12),
  trackCompCutCurvMax = cms.vint32(34,34,34,34,34,34),   #this is shifted<<4
  trackCompCut        = cms.vint32(15,15,15,15,15,15),
  chiSquareCutTight   = cms.vint32(40,126,60,126,126,126),

  combos4=cms.vint32(9,10,11,12,13,14,15),
  combos3=cms.vint32(5,6,7),
  combos2=cms.vint32(3),
  combos1=cms.vint32(), #for future possible usage

  useOfflineAlgo = cms.bool(True),
  ###Only for the offline algo -not in firmware --------------------
  mScatteringPhi = cms.vdouble(2.49e-3,5.47e-5,3.49e-5,1.37e-5),
  mScatteringPhiB = cms.vdouble(7.22e-3,3.461e-3,4.447e-3,4.12e-3),
  pointResolutionPhi = cms.double(1.),
  pointResolutionPhiB = cms.double(500.),
  pointResolutionPhiBH = cms.vdouble(151., 173., 155., 153.),
  pointResolutionPhiBL = cms.vdouble(17866., 19306., 23984., 23746.),
  # pointResolutionPhiBH = cms.vdouble(15., 17., 15., 15.),
  # pointResolutionPhiBL = cms.vdouble(1786., 1930., 2398., 2374.),
  pointResolutionVertex = cms.double(1.),
  Iterative = cms.bool(Iter),

  #! Misalignment correction factors for the simulation
  kCorrPhi   = corrPhi,
  kCorrEta   = corrEta,
  kCorrNStub = corrNStub,

  useNewQualityCalculation = cms.bool(False),
)

run3_2024_L1T.toModify(
  bmtfKalmanTrackingSettings,
  useNewQualityCalculation = cms.bool(True),
)

run3_2024_L1T.toModify(
  bmtfKalmanTrackingOfflineSettings,
  useNewQualityCalculation = cms.bool(True),
)

#process.kbmtfConvert = cms.EDProducer("convertToL1MuKBMTCombinedStub",
#  src = cms.InputTag("FinalBxSelectorBMTFStub" if selbx else "l1ScBMTFUnpacker", "BMTFStub", "SCHLP"),
#  bxMin = cms.int32(1),
#  bxMax = cms.int32(3564),
#  cotTheta_1 = cms.vint32(105,101,97,93,88,84,79,69,64,58,52,46,40,34,21,14,7,0,-7,-14,-21,-34,-40,-46,-52,-58,-64,-69,-79,-84,-88,-93,-97,-101,-105),
#  cotTheta_2 = cms.vint32(93,89,85,81,77,73,68,60,55,50,45,40,34,29,17,12,6,0,-6,-12,-17,-29,-34,-40,-45,-50,-55,-60,-68,-73,-77,-81,-85,-89,-93),
#  cotTheta_3 = cms.vint32(81,77,74,70,66,62,58,51,46,42,38,33,29,24,15,10,5,0,-5,-10,-15,-24,-29,-33,-38,-42,-46,-51,-58,-62,-66,-70,-74,-77,-81),
#  debug = cms.bool(False)
#)

process.kbmtfConvert = cms.EDProducer("L1TMuonBarrelKalmanStubProducer",
    verbose = cms.int32(0),
    #srcPhi = cms.InputTag("simTwinMuxDigis"),
    #srcTheta = cms.InputTag("simDtTriggerPrimitiveDigis"),
    srcPhi = cms.InputTag("bmtfDigis", "", "RECO"),
    srcTheta = cms.InputTag("bmtfDigis", "", "RECO"),
    minPhiQuality = cms.int32(0),
    minThetaQuality = cms.int32(0),
    minBX = cms.int32(-10),#FIXME
    maxBX = cms.int32(10), #FIXME
    disableMasks = cms.bool(False),
    cotTheta_1=cms.vint32(105,101,97,93,88,84,79,69,64,58,52,46,40,34,21,14,7,0,-7,-14,-21,-34,-40,-46,-52,-58,-64,-69,-79,-84,-88,-93,-97,-101,-105),
    cotTheta_2=cms.vint32(93,89,85,81,77,73,68,60,55,50,45,40,34,29,17,12,6,0,-6,-12,-17,-29,-34,-40,-45,-50,-55,-60,-68,-73,-77,-81,-85,-89,-93),
    cotTheta_3=cms.vint32(81,77,74,70,66,62,58,51,46,42,38,33,29,24,15,10,5,0,-5,-10,-15,-24,-29,-33,-38,-42,-46,-51,-58,-62,-66,-70,-74,-77,-81),
)



# new version
# process.kbmtfEmulation = cms.EDProducer("L1TMuonBarrelScoutingKalmanTrackProducer",
#  src = cms.InputTag("kbmtfConvert"),
#  algoSettings = bmtfKalmanTrackingOfflineSettings,
#  trackFinderSettings = cms.PSet(
#    sectorsToProcess = cms.vint32(0,1,2,3,4,5,6,7,8,9,10,11),
#    verbose = cms.int32(0),
#    sectorSettings = cms.PSet(
#      verbose = cms.int32(1),
#      wheelsToProcess = cms.vint32(-2,-1,0,1,2),
#      regionSettings = cms.PSet(
#        verbose=cms.int32(0)
#      )
#    )
#  ),
#  gmtSrc = cms.InputTag("FinalBxSelectorMuon" if selbx else "l1ScGmtUnpacker", "Muon"),
#  matchGmt = cms.bool(False), #FIXME change collection
#  drCut = cms.double(0.1),
#  phiMult = cms.double(576./(2*math.pi)),
#  etaMult = cms.double(1./0.010875),
#  debug = cms.bool(False)
# )

process.kbmtfEmulation = cms.EDProducer("L1TMuonBarrelKalmanTrackProducer",
    src = cms.InputTag("kbmtfConvert"),
    bx = cms.vint32(-1,0,1,2,3,4,5,6,7,8),
    bxL = cms.int32(1), # between -10 and +10
    bxH = cms.int32(9),
    #bx = cms.vint32(0),
    algoSettings = bmtfKalmanTrackingOfflineSettings,
    trackFinderSettings = cms.PSet(
        sectorsToProcess = cms.vint32(0,1,2,3,4,5,6,7,8,9,10,11),
        verbose = cms.int32(0),
        sectorSettings = cms.PSet(
            verbose = cms.int32(0),
            wheelsToProcess = cms.vint32(-2,-1,0,1,2),
            regionSettings = cms.PSet(
                verbose=cms.int32(0)
            )
        )
    )
)

process.kbmtfOfflineEmulation = cms.EDProducer("L1TMuonBarrelKalmanTrackProducer",
    src = cms.InputTag("kbmtfConvert"),
    bx = cms.vint32(-1,0,1,2,3,4,5,6,7,8),
#    bx = cms.vint32(0),
    bxL = cms.int32(1),
    bxH = cms.int32(9),
    algoSettings = bmtfKalmanTrackingOfflineSettings,
    trackFinderSettings = cms.PSet(
        sectorsToProcess = cms.vint32(0,1,2,3,4,5,6,7,8,9,10,11),
        verbose = cms.int32(0),
        sectorSettings = cms.PSet(
            verbose = cms.int32(0),
            wheelsToProcess = cms.vint32(-2,-1,0,1,2),
            regionSettings = cms.PSet(
                verbose=cms.int32(0)
            )
        )
    )
)

#process.kbmtfOfflineEmulation = cms.EDProducer("L1TMuonBarrelScoutingKalmanTrackProducer",
#  src = cms.InputTag("kbmtfConvert"),
#  algoSettings = bmtfKalmanTrackingOfflineSettings,
#  trackFinderSettings = cms.PSet(
#    sectorsToProcess = cms.vint32(0,1,2,3,4,5,6,7,8,9,10,11),
#    verbose = cms.int32(1),
#    sectorSettings = cms.PSet(
#      # verbose = cms.int32(1),
#      verbose = cms.int32(1),
#      wheelsToProcess = cms.vint32(-2,-1,0,1,2),
#      regionSettings = cms.PSet(
#        verbose=cms.int32(1)
#      )
#    )
#  ),
#  gmtSrc = cms.InputTag("l1ScGmtUnpacker", "Muon"),
#  matchGmt = cms.bool(False), #FIXME
#  drCut = cms.double(0.1),
#  phiMult = cms.double(576./(2*math.pi)),
#  etaMult = cms.double(1./0.010875),
#  debug = cms.bool(True)
#)


process.scMuonTable = cms.EDProducer("ConverterMuonsToFlatTable",
  src = cms.InputTag("gmtStage2Digis", "Muon"),
  name = cms.string("SkimmedL1Mu"),
  doc = cms.string("Muons from GMT"),
)

process.scEtSumTable = cms.EDProducer("ConverterEtSumToFlatTable",
  src = cms.InputTag("gtStage2Digis", "EtSum"),
  name = cms.string("L1MET"),
  doc = cms.string("EtSum kMissingEt"),
)

process.stubTable = cms.EDProducer("ConverterStubsToFlatTable",
  #src = cms.InputTag("kbmtfEmulation", "L1MuKBMTrack"),
  src = cms.InputTag("kbmtfConvert", ""),
  #src = cms.InputTag("kbmtfEmulation"),
  name = cms.string("L1Stubs"),
  doc = cms.string("Converted stubs"),
  #algoSettings = bmtfKalmanTrackingSettings,
  #addStubs = cms.bool(True)
)

process.kbmtfTable = cms.EDProducer("ConverterKbmtfTracksToFlatTable",
  #src = cms.InputTag("kbmtfEmulation", "L1MuKBMTrack"),
  src = cms.InputTag("kbmtfEmulation", ""),
  #src = cms.InputTag("kbmtfEmulation"),
  name = cms.string("L1KBMTFSkimmed"),
  doc = cms.string("Re-emulated KBMTF muons"),
  algoSettings = bmtfKalmanTrackingSettings,
  addStubs = cms.bool(True)
)
# process.kbmtfOfflineTable = cms.EDProducer("ConverterKbmtfTracksToFlatTable",
#   #src = cms.InputTag("kbmtfOfflineEmulation", "L1MuKBMTrack"),
#   src = cms.InputTag("kbmtfOfflineEmulation", ""),
#   name = cms.string("L1KBMTFOff"),
#   doc = cms.string("Re-emulated KBMTF muons with offline propagation"),
#   algoSettings = bmtfKalmanTrackingOfflineSettings,
#   addStubs = cms.bool(True)
# )

process.genTable = cms.EDProducer("ConverterGenParticlesToFlatTable",
  src = cms.InputTag("genParticles"),
  name = cms.string("Gen"),
  doc = cms.string("Generated particles with status 1")
)

process.hltTable = cms.EDProducer("ConverterHLTToFlatTable",
  triggerBits = cms.InputTag("TriggerResults","","HLT"),
  name = cms.string("HLT"),
  doc = cms.string("HLT decisions")
)

process.triggerObjectsTable = cms.EDProducer("ConverterTriggerObjectsToFlatTable",
  objects = cms.InputTag("selectedPatTrigger"),
  bits = cms.InputTag("TriggerResults","","HLT"),
  name = cms.string("TriggerObjects"),
  doc = cms.string("HLT decisions")
)

process.p = cms.Path(
  process.esProd + 
  process.scMuonTable + 
  process.scEtSumTable +
  # process.scKbmtfTable
  #process.scJetTable +
  #process.scEgammaTable +
  #process.scTauTable +
  # process.scStubsTable +
  process.kbmtfConvert +
  process.kbmtfEmulation +
  process.kbmtfOfflineEmulation +
  process.stubTable +
  process.kbmtfTable +
  #!!!!!! CHECK IF IT IS NEEDED! process.kbmtfOfflineTable + 
  process.genTable + 
  process.hltTable + 
  process.triggerObjectsTable 
  #process.scSumTable
)

# process.p.replace(process.scKbmtfTable, process.kbmtfConvert + process.kbmtfEmulation + process.scKbmtfTable)

#process.out = cms.OutputModule("PoolOutputModule",
#  fileName = cms.untracked.string(options.outputFile),
#  outputCommands = cms.untracked.vstring(
#    "keep *",
#    # "keep *_CaloUnpacker_*_*",
#    # "keep *_*_BMTF_*"
#  ),
#  #compressionLevel = cms.untracked.int32(1)
#)

process.out = cms.OutputModule("NanoAODOutputModule",
    fileName = cms.untracked.string(options.outputFile),
    #skipEmptyBXs = cms.bool(True),
    SelectEvents = cms.untracked.PSet(SelectEvents = cms.vstring('p')),
    #outputCommands = cms.untracked.vstring("drop *", "keep *_*_kbmtf*_*"),
    #outputCommands = cms.untracked.vstring("keep *"),
    outputCommands = cms.untracked.vstring("drop *", "keep l1ScoutingRun3*_*_*_*", "keep nanoaodFlatTable_*Table_*_*"),
    compressionLevel = cms.untracked.int32(5),
    compressionAlgorithm = cms.untracked.string("ZSTD"),
)

process.o = cms.EndPath(
  process.out
)