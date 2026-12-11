/**
 *  @file   larpandoracontent/LArTwoDReco/ThirdViewTrackReclusteringAlgorithm.h
 *  @brief  Conservative two-view-constrained third-view track cluster repair.
 */
#ifndef LAR_THIRD_VIEW_TRACK_RECLUSTERING_ALGORITHM_H
#define LAR_THIRD_VIEW_TRACK_RECLUSTERING_ALGORITHM_H

#include "Pandora/Algorithm.h"
#include "Pandora/AlgorithmHeaders.h"
#include "larpandoracontent/LArHelpers/LArCaloMatchingHelper.h"

#include <array>
#include <vector>

namespace lar_content
{

class ThirdViewTrackReclusteringAlgorithm : public pandora::Algorithm
{
private:
    typedef std::array<pandora::ClusterVector, 3> ViewClusters;

    struct Pair
    {
        const pandora::Cluster *m_first{nullptr}, *m_second{nullptr};
        unsigned int m_firstView{0}, m_secondView{0}, m_missingView{0};
        float m_minX{0.f}, m_maxX{0.f};
        pandora::CartesianPointVector m_template;
        pandora::CaloHitList m_firstHits, m_secondHits;
        LArCaloMatchingHelper::CaloPairResult m_caloResult;
        unsigned int m_nBins{0};
    };

    struct Repair
    {
        const pandora::Cluster *m_first{nullptr}, *m_second{nullptr};
        const Pair *m_pair{nullptr};
        pandora::CaloHitList m_trackHits, m_residualHits;
    };

    pandora::StatusCode Run() override;
    pandora::StatusCode ReadSettings(const pandora::TiXmlHandle xmlHandle) override;
    pandora::StatusCode GetClusters(ViewClusters &clusters) const;
    bool BuildPair(const pandora::Cluster *const pFirst, const pandora::Cluster *const pSecond,
        const unsigned int firstView, const unsigned int secondView, Pair &pair) const;
    bool PassesPair(const LArCaloMatchingHelper::Trajectory &trajectory, const unsigned int firstView,
        const unsigned int secondView, LArCaloMatchingHelper::CaloPairResult &result, unsigned int &nBins) const;
    bool PassesThirdView(const Pair &pair, const pandora::CaloHitList &hits) const;
    bool IsCompatible(const Pair &pair, const pandora::CaloHitList &hits, const float minFraction) const;
    bool HasCoverage(const Pair &pair, const pandora::CaloHitList &hits) const;
    void FindRepairs(const ViewClusters &clusters, const std::vector<Pair> &pairs, std::vector<Repair> &repairs) const;
    bool IsUnambiguous(const Pair &pair, const std::vector<Pair> &pairs) const;
    bool Conflicts(const Repair &repair, const Repair &other) const;
    pandora::StatusCode ApplyRepair(const Repair &repair) const;

    std::array<std::string, 3> m_clusterListNames;
    unsigned int m_minClusterHits{12}, m_minFragmentHits{5}, m_minBins{8}, m_slidingFitWindow{10}, m_maxRepairs{20};
    unsigned int m_nPermutations{1000};
    float m_minXSpan{5.f}, m_minXOverlapFraction{0.85f}, m_samplingStep{0.5f}, m_binSize{1.f};
    float m_maxHitDistance{0.6f}, m_minHitFraction{0.9f}, m_minCorrelation{0.6f}, m_maxPValue{0.05f};
    float m_minThirdViewCoverage{0.85f}, m_maxMergeGap{2.f}, m_minTailExtent{1.f};
    bool m_applyChanges{false};
};

} // namespace lar_content

#endif // #ifndef LAR_THIRD_VIEW_TRACK_RECLUSTERING_ALGORITHM_H
