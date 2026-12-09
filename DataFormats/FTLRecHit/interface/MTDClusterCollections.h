#ifndef DataFormats_FTLRecHit_MTDClusterCollections_H
#define DataFormats_FTLRecHit_MTDClusterCollections_H

#include "DataFormats/Common/interface/DetSetVector.h"
#include "DataFormats/Common/interface/DetSetVectorNew.h"
#include "DataFormats/Common/interface/DetSetRefVector.h"
#include "DataFormats/Common/interface/Ref.h"
#include "DataFormats/Common/interface/RefVector.h"

#include "DataFormats/FTLRecHit/interface/MTDCluster.h"

typedef edmNew::DetSetVector<MTDCluster> MTDClusterCollection;
typedef edm::Ref<MTDClusterCollection, MTDCluster> MTDClusterRef;

typedef edm::RefProd<MTDClusterCollection> MTDClustersRef;

#endif
