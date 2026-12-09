#ifndef SimDataFormats_Associations_MtdRecoMergedClusterToSimMergedClusterAssociatorBaseImpl_h
#define SimDataFormats_Associations_MtdRecoMergedClusterToSimMergedClusterAssociatorBaseImpl_h

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/FTLRecHit/interface/MTDClusterCollections.h"
#include "SimDataFormats/CaloAnalysis/interface/MtdSimMergedCluster.h"
#include "SimDataFormats/CaloAnalysis/interface/MtdSimMergedClusterFwd.h"
#include "SimDataFormats/Associations/interface/MtdRecoMergedClusterToSimMergedClusterAssociationMap.h"
#include "SimDataFormats/Associations/interface/MtdSimMergedClusterToRecoMergedClusterAssociationMap.h"

namespace reco {

  using MergedRecoToSimCollectionMtd = MtdRecoMergedClusterToSimMergedClusterAssociationMap;
  using MergedSimToRecoCollectionMtd = MtdSimMergedClusterToRecoMergedClusterAssociationMap;

  class MtdRecoMergedClusterToSimMergedClusterAssociatorBaseImpl {
  public:
    /// Constructor
    MtdRecoMergedClusterToSimMergedClusterAssociatorBaseImpl();
    /// Destructor
    virtual ~MtdRecoMergedClusterToSimMergedClusterAssociatorBaseImpl();

    /// Associate MtdRecoMergedCluster to MtdSimMergedClusters
    virtual reco::MergedRecoToSimCollectionMtd associateRecoToSim(
        const edm::Handle<MTDClusterCollection> &btlRecoClusH,
        const edm::Handle<MTDClusterCollection> &etlRecoClusH,
        const edm::Handle<edmNew::DetSetVector<std::vector<FTLClusterRef>>> &btlConstituentsH,
        const edm::Handle<edmNew::DetSetVector<std::vector<FTLClusterRef>>> &etlConstituentsH,
        const edm::Handle<MtdSimMergedClusterCollection> &simClusH) const;

    /// Associate MtdSimMergedClusters to MtdRecoMergedClusters
    virtual reco::MergedSimToRecoCollectionMtd associateSimToReco(
        const edm::Handle<MTDClusterCollection> &btlRecoClusH,
        const edm::Handle<MTDClusterCollection> &etlRecoClusH,
        const edm::Handle<edmNew::DetSetVector<std::vector<FTLClusterRef>>> &btlConstituentsH,
        const edm::Handle<edmNew::DetSetVector<std::vector<FTLClusterRef>>> &etlConstituentsH,
        const edm::Handle<MtdSimMergedClusterCollection> &simClusH) const;
  };
}  // namespace reco

#endif
