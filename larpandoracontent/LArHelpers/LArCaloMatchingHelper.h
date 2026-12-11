/**
 *  @file   larpandoracontent/LArHelpers/LArCaloMatchingHelper.h
 *  @brief  Shared trajectory binning and calorimetric comparison.
 */
#ifndef LAR_CALO_MATCHING_HELPER_H
#define LAR_CALO_MATCHING_HELPER_H

#include "Pandora/AlgorithmHeaders.h"
#include "larpandoracontent/LArObjects/LArDiscreteProbabilityVector.h"

#include <limits>
#include <map>
#include <memory>
#include <random>

namespace lar_content
{

class LArCaloMatchingHelper
{
public:
    struct TrajectorySegment
    {
        TrajectorySegment(const pandora::CartesianVector &start3D, const pandora::CartesianVector &end3D, const float pathLength3D) :
            m_start3D(start3D),
            m_end3D(end3D),
            m_pathLength3D(pathLength3D)
        {
        }

        pandora::CartesianVector m_start3D, m_end3D;
        float m_pathLength3D;
        float m_chargeU{0.f}, m_chargeV{0.f}, m_chargeW{0.f};
    };

    typedef std::map<int, std::unique_ptr<TrajectorySegment>> Trajectory;

    struct CaloPairResult
    {
        float m_correlation{0.f};
        float m_pValue{1.f};
    };

    // Fill a single view of a shared 3D binning and return the number of assigned hits.
    // The infinite default preserves the original three-view tool's assignment behaviour.
    static unsigned int ProjectTrajectory(const pandora::Pandora &pandora, const pandora::CartesianPointVector &trajectoryTemplate,
        const pandora::CaloHitList &refHits, const float binSize, Trajectory &trajectory,
        const float maxDistance = std::numeric_limits<float>::infinity());

    static CaloPairResult CompareProfiles(const DiscreteProbabilityVector &a, const DiscreteProbabilityVector &b,
        std::mt19937 &randomNumberGenerator, const unsigned int nPermutations);

    // Select bins using only the two specified views.
    static bool ComparePair(const Trajectory &trajectory, const pandora::HitType view1, const pandora::HitType view2,
        CaloPairResult &result, unsigned int &nBins, const unsigned int nPermutations = 1000);

    static float GetCharge(const TrajectorySegment &segment, const pandora::HitType view);
};

} // namespace lar_content

#endif // #ifndef LAR_CALO_MATCHING_HELPER_H
