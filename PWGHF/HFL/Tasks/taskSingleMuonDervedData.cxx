// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \brief Reads reduced muons from MC and real-data TableMaker outputs.
/// \author Contact: cornelius.johannes.de.villiers@cern.ch

#include "PWGDQ/Core/AnalysisCut.h"
#include "PWGDQ/Core/CutsLibrary.h"
#include "PWGDQ/Core/VarManager.h"
#include "PWGDQ/DataModel/ReducedInfoTables.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/runDataProcessing.h>

#include <TAxis.h>
#include <THnSparse.h>

#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>

using namespace o2;
using namespace o2::framework;

namespace o2::aod
{
namespace muonreader
{
DECLARE_SOA_COLUMN(NAssociations, nAssociations, int);
DECLARE_SOA_COLUMN(DcaXY, dcaXY, float);
} // namespace muonreader

DECLARE_SOA_TABLE(MuonInfo, "AOD", "MUINF",
                  o2::soa::Index<>,
                  reducedmuon::FilteringFlags,
                  reducedmuon::Pt, reducedmuon::Eta, reducedmuon::Phi, reducedmuon::Sign,
                  muonreader::NAssociations,
                  reducedmuon::Px<reducedmuon::Pt, reducedmuon::Phi>,
                  reducedmuon::Py<reducedmuon::Pt, reducedmuon::Phi>,
                  reducedmuon::Pz<reducedmuon::Pt, reducedmuon::Eta>,
                  reducedmuon::P<reducedmuon::Pt, reducedmuon::Eta>,
                  fwdtrack::PDca, fwdtrack::RAtAbsorberEnd,
                  fwdtrack::Chi2, fwdtrack::Chi2MatchMCHMID, fwdtrack::Chi2MatchMCHMFT,
                  fwdtrack::MatchScoreMCHMFT, fwdtrack::TrackType,
                  reducedmuon::FwdDcaX, reducedmuon::FwdDcaY, muonreader::DcaXY,
                  fwdtrack::TrackTime, fwdtrack::TrackTimeRes,
                  fwdtrack::X, fwdtrack::Y, fwdtrack::Z, reducedmuon::RawPhi, fwdtrack::Tgl, fwdtrack::Signed1Pt,
                  fwdtrack::CXX, fwdtrack::CYY, fwdtrack::CPhiPhi,
                  fwdtrack::CTglTgl, fwdtrack::C1Pt21Pt2,
                  collision::CovXX, collision::CovYY,
                  reducedmuonlabel::McMask, reducedtrackMC::McReducedFlags);
} // namespace o2::aod

using MyMuonTracksMC = soa::Join<aod::ReducedMuons, aod::ReducedMuonsExtra,
                                 aod::ReducedMuonsCov, aod::ReducedMuonsLabels>;
using MyMuonTracksRD = soa::Join<aod::ReducedMuons, aod::ReducedMuonsExtra, aod::ReducedMuonsCov>;
using MyEventsVtxCov = soa::Join<aod::ReducedEvents, aod::ReducedEventsVtxCov>;

constexpr uint32_t gkMuonFillMap = VarManager::ObjTypes::ReducedMuon |
                                   VarManager::ObjTypes::ReducedMuonExtra;

struct MuonVariables {
  float pt;
  float eta;
  float phi;
  int sign;
  uint8_t trackType;
  float chi2;
  float chi2MatchMCHMID;
  float chi2MatchMCHMFT;
  float matchScoreMCHMFT;
  float dcaX;
  float dcaY;
  float dcaXY;
};

template <typename Muon>
MuonVariables extractMuonVariables(Muon const& muon)
{
  // Shared quantities used by the output table and template histogram.
  const auto dcaX = muon.fwdDcaX();
  const auto dcaY = muon.fwdDcaY();
  return {muon.pt(), muon.eta(), muon.phi(), muon.sign(), muon.trackType(),
          muon.chi2(), muon.chi2MatchMCHMID(), muon.chi2MatchMCHMFT(),
          muon.matchScoreMCHMFT(), dcaX, dcaY, std::hypot(dcaX, dcaY)};
}

struct MuonReader {
  Produces<aod::MuonInfo> muonInfo;

  std::unique_ptr<AnalysisCut> muonQualityCut;

  Configurable<std::string> cfgMuonQualityCut{"cfgMuonQualityCut", "matchedQualityCutsMFTeta",
                                              "Muon quality cut"};
  ConfigurableAxis axisPt{"axisPt", {80, 0.0, 20.0}, "p_{T} (GeV/c)"};
  ConfigurableAxis axisDCAxy{"axisDCAxy", {1000, 0.0, 5.0}, "DCA_{XY} (cm)"};
  ConfigurableAxis axisMcReducedFlags{"axisMcReducedFlags", {67, -1.5, 65.5}, "MC reduced flags (-1 for real data)"};
  ConfigurableAxis axisNAssociations{"axisNAssociations", {20, -0.5, 19.5}, "Number of muon-collision associations"};

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  void init(InitContext const&)
  {
    // Use the shared DQ cut definition and tell VarManager which inputs it needs.
    muonQualityCut.reset(o2::aod::dqcuts::getAnalysisCut(cfgMuonQualityCut.value.c_str()));
    // FillTrack below must populate every variable used by this CutsLibrary cut.
    VarManager::SetUseVars(AnalysisCut::fgUsedVars);

    histos.add("hMuonTemplate",
               "Muon template; p_{T} (GeV/c); DCA_{XY} (cm); MC reduced flags; number of associations",
               HistType::kTHnSparseF, {axisPt, axisDCAxy, axisMcReducedFlags, axisNAssociations});
    auto histogram = histos.get<THnSparse>(HIST("hMuonTemplate"));
    histogram->GetAxis(2)->SetBinLabel(1, "real data");
  }

  template <typename Muon>
  bool passesMuonQualityCut(Muon const& muon)
  {
    VarManager::FillTrack<gkMuonFillMap>(muon);
    return muonQualityCut->isSelected(VarManager::fgValues);
  }

  template <typename Muon>
  bool isGlobalMuon(Muon const& muon) const
  {
    return muon.trackType() == 0;
  }

  struct MuonAssociationInfo {
    int nAssociations = 0;
    int64_t firstReducedEventId = -1;
    std::unordered_set<int64_t> reducedEventIds;
  };

  std::unordered_map<int64_t, MuonAssociationInfo> collectMuonAssociations(
    aod::ReducedMuonsAssoc const& associations) const
  {
    std::unordered_map<int64_t, MuonAssociationInfo> associationInfoByMuon;
    for (auto const& association : associations) {
      auto& info = associationInfoByMuon[association.reducedmuonId()];
      const auto eventId = association.reducedeventId();
      if (info.reducedEventIds.insert(eventId).second) {
        if (info.nAssociations == 0) {
          // Keep the first association in table order for the collision covariance output.
          info.firstReducedEventId = eventId;
        }
        ++info.nAssociations;
      }
    }
    return associationInfoByMuon;
  }

  MuonAssociationInfo const* getMuonAssociationInfo(
    std::unordered_map<int64_t, MuonAssociationInfo> const& associationInfoByMuon, int64_t muonId) const
  {
    const auto it = associationInfoByMuon.find(muonId);
    return it == associationInfoByMuon.end() ? nullptr : &it->second;
  }

  template <bool isMC, typename Muons>
  void processMuons(Muons const& muons, aod::ReducedMuonsAssoc const& associations,
                    MyEventsVtxCov const& eventVtxCov)
  {
    const auto associationInfoByMuon = collectMuonAssociations(associations);
    for (auto const& muon : muons) {
      if (!passesMuonQualityCut(muon)) {
        continue;
      }
      const auto* associationInfo = getMuonAssociationInfo(associationInfoByMuon, muon.globalIndex());
      const int nAssociations = associationInfo ? associationInfo->nAssociations : 0;
      int mcMask = 0;
      int mcReducedFlags = 0;
      if constexpr (isMC) {
        mcMask = muon.mcMask();
        mcReducedFlags = muon.mcReducedFlags();
      }

      float eventCovXX = -999.f;
      float eventCovYY = -999.f;
      const auto eventOffset = static_cast<int64_t>(eventVtxCov.offset());
      const auto localEventId = associationInfo ? associationInfo->firstReducedEventId - eventOffset : -1;
      if (localEventId >= 0 && localEventId < static_cast<int64_t>(eventVtxCov.size())) {
        const auto eventCov = eventVtxCov.iteratorAt(localEventId);
        eventCovXX = eventCov.covXX();
        eventCovYY = eventCov.covYY();
      }

      const auto v = extractMuonVariables(muon);
      // The dynamic momentum columns are derived from pT/eta/phi, so the writer receives only stored columns.
      muonInfo(muon.filteringFlags(), v.pt, v.eta, v.phi, v.sign, nAssociations,
               muon.pDca(), muon.rAtAbsorberEnd(),
               v.chi2, v.chi2MatchMCHMID, v.chi2MatchMCHMFT, v.matchScoreMCHMFT,
               v.trackType, v.dcaX, v.dcaY, v.dcaXY,
               muon.trackTime(), muon.trackTimeRes(), muon.x(), muon.y(), muon.z(),
               muon.rawPhi(), muon.tgl(), muon.signed1Pt(),
               muon.cXX(), muon.cYY(), muon.cPhiPhi(), muon.cTglTgl(), muon.c1Pt21Pt2(),
               eventCovXX, eventCovYY, mcMask, mcReducedFlags);

      // Keep the existing histogram's global-muon selection and real-data label.
      if (isGlobalMuon(muon)) {
        histos.fill(HIST("hMuonTemplate"), v.pt, v.dcaXY, isMC ? mcReducedFlags : -1, nAssociations);
      }
    }
  }

  void processMC(MyMuonTracksMC const& muons, aod::ReducedMuonsAssoc const& associations,
                 MyEventsVtxCov const& eventVtxCov)
  {
    processMuons<true>(muons, associations, eventVtxCov);
  }

  void processData(MyMuonTracksRD const& muons, aod::ReducedMuonsAssoc const& associations,
                   MyEventsVtxCov const& eventVtxCov)
  {
    processMuons<false>(muons, associations, eventVtxCov);
  }

  PROCESS_SWITCH(MuonReader, processMC, "Process MC muons", false);
  PROCESS_SWITCH(MuonReader, processData, "Process real-data muons", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<MuonReader>(cfgc)};
}
