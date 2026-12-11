/**
 *  @file   larpandoracontent/LArThreeDReco/LArTransverseTrackMatching/CaloMatchTool.cc
 *
 *  @brief  Implementation of the calorimetric matching tool class.
 *
 *  $Log: $
 */

#include "Pandora/AlgorithmHeaders.h"

#include "larpandoracontent/LArHelpers/LArClusterHelper.h"
#include "larpandoracontent/LArHelpers/LArDiscreteProbabilityHelper.h"
#include "larpandoracontent/LArHelpers/LArGeometryHelper.h"
#include "larpandoracontent/LArHelpers/LArPcaHelper.h"
#include "larpandoracontent/LArObjects/LArDiscreteProbabilityVector.h"
#include "larpandoracontent/LArThreeDReco/LArTransverseTrackMatching/CaloMatchTool.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>

using namespace pandora;

namespace lar_content
{

CaloMatchTool::CaloMatchTool() :
    m_planeContextObject(nullptr),
    m_planeSolverContextName("PlaneContext")
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool CaloMatchTool::Run(ThreeViewTransverseTracksAlgorithm *const pAlgorithm, TensorType &overlapTensor)
{
    if (false)
    {
    PANDORA_MONITORING_API(SetEveDisplayParameters(this->GetPandora(), true, DETECTOR_VIEW_XZ, -1, 1, 1));
    }

    if (PandoraContentApi::GetSettings(*pAlgorithm)->ShouldDisplayAlgorithmInfo())
        std::cout << "----> Running Algorithm Tool: " << this->GetInstanceName() << ", " << this->GetType() << std::endl;

    m_planeContextObject = dynamic_cast<const LArPlaneContextObject *>(PandoraContentApi::GetEventContextObject(*pAlgorithm, m_planeSolverContextName));

    if (!m_planeContextObject)
        return false;

    ProtoParticleVector protoParticleVector;
    ClusterSet examinedClusters, usedClusters;

    ClusterVector keyClusters;
    overlapTensor.GetSortedKeyClusters(keyClusters);

    for (const Cluster *const pKeyCluster : keyClusters)
    {
        if (!pKeyCluster->IsAvailable() || examinedClusters.count(pKeyCluster))
            continue;

        unsigned int nU(0), nV(0), nW(0);
        TensorType::ElementList elementList;
        overlapTensor.GetConnectedElements(pKeyCluster, true, elementList, nU, nV, nW);

        IteratorList goodMatches;
        // Identify calorimetrically consistent tensor elements
        for (auto iter = elementList.cbegin(); iter != elementList.cend(); ++iter)
        {
            const Cluster *const pClusterU(iter->GetClusterU());
            const Cluster *const pClusterV(iter->GetClusterV());
            const Cluster *const pClusterW(iter->GetClusterW());

            examinedClusters.insert(pClusterU);

            if (usedClusters.count(pClusterU) || usedClusters.count(pClusterV) || usedClusters.count(pClusterW))
                continue;

            Trajectory trajectory;
            if (!this->Construct3DTrajectoryTemplates(pClusterU, pClusterV, pClusterW, trajectory))
                continue;

            CaloMatchResult caloResult;
            if (!this->CompareChargeProfiles(trajectory, caloResult))
                continue;

            /*std::cout << "Match: " << pClusterU->GetNCaloHits() << " U, " << pClusterV->GetNCaloHits() << " V, " << pClusterW->GetNCaloHits() << " W, "
                << caloResult.m_nBins << " bins, "
                << caloResult.m_uv.m_correlation << " UV correlation, "
                << caloResult.m_uw.m_correlation << " UW correlation, "
                << caloResult.m_vw.m_correlation << " VW correlation, "
                << caloResult.m_uv.m_pValue << " UV p-value, "
                << caloResult.m_uw.m_pValue << " UW p-value, "
                << caloResult.m_vw.m_pValue << " VW p-value, "
                << (caloResult.m_isGoodMatch ? "good match" : "bad match") << std::endl;*/

            if (!caloResult.m_isGoodMatch)
                continue;

            goodMatches.push_back(iter);

            if(false)
            {
                const ClusterList clustersU({pClusterU}), clustersV({pClusterV}), clustersW({pClusterW});
                PANDORA_MONITORING_API(VisualizeClusters(this->GetPandora(), &clustersU, "U Hits", RED));
                PANDORA_MONITORING_API(VisualizeClusters(this->GetPandora(), &clustersV, "V Hits", GREEN));
                PANDORA_MONITORING_API(VisualizeClusters(this->GetPandora(), &clustersW, "W Hits", BLUE));
                PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));
            }
        }

        // Identify calorimetrically unambiguous matches
        for (const auto &iter : goodMatches)
        {
            const Cluster *const pClusterU(iter->GetClusterU());
            const Cluster *const pClusterV(iter->GetClusterV());
            const Cluster *const pClusterW(iter->GetClusterW());

            bool ambiguous(false);

            for (const auto &other : goodMatches)
            {
                if (iter == other)
                    continue;

                if ((pClusterU == other->GetClusterU()) || (pClusterV == other->GetClusterV()) || (pClusterW == other->GetClusterW()))
                {
                    ambiguous = true;
                    break;
                }
            }

            if (ambiguous)
                continue;

            ProtoParticle protoParticle;
            protoParticle.m_clusterList.push_back(pClusterU);
            protoParticle.m_clusterList.push_back(pClusterV);
            protoParticle.m_clusterList.push_back(pClusterW);
            protoParticleVector.push_back(protoParticle);

            usedClusters.insert(pClusterU);
            usedClusters.insert(pClusterV);
            usedClusters.insert(pClusterW);
            //std::cout << "Matched clusters" << std::endl;
        }
    }

    return pAlgorithm->CreateThreeDParticles(protoParticleVector);
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool CaloMatchTool::Construct3DTrajectoryTemplates(const pandora::Cluster *const pClusterU, const pandora::Cluster *const pClusterV,
    const pandora::Cluster *const pClusterW, Trajectory &trajectory) const
{
    CaloHitList refHitsU, refHitsV, refHitsW;
    CartesianPointVector refPositions3D;
    LArClusterHelper::GetAllHits(pClusterU, refHitsU);
    LArClusterHelper::GetAllHits(pClusterV, refHitsV);
    LArClusterHelper::GetAllHits(pClusterW, refHitsW);
    if (refHitsU.empty() || refHitsV.empty() || refHitsW.empty())
        return false;
    
    this->Estimate3DTrajectory(refHitsU, refHitsV, refHitsW, refPositions3D);
    if (refPositions3D.size() < 2)
        return false;

    CartesianPointVector trajectoryTemplate;
    const unsigned int nKeyPoints = 10;
    this->SparsifyTrajectory(refPositions3D, nKeyPoints, trajectoryTemplate, refHitsW);

    if (trajectoryTemplate.size() < 2)
        return false;

    const float binSize = 1.f;
    this->ProjectTrajectory(trajectoryTemplate, refHitsW, binSize, trajectory);
    this->ProjectTrajectory(trajectoryTemplate, refHitsU, binSize, trajectory);
    this->ProjectTrajectory(trajectoryTemplate, refHitsV, binSize, trajectory);

    if(false)
    {
    PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &refHitsU, "U Hits", RED));
    PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &refHitsV, "V Hits", GREEN));
    PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &refHitsW, "W Hits", BLUE));
    PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));
    }
    return !trajectory.empty();
}

//------------------------------------------------------------------------------------------------------------------------------------------

void CaloMatchTool::Estimate3DTrajectory(const CaloHitList &refHitsU, const CaloHitList &refHitsV, const CaloHitList &refHitsW,
    CartesianPointVector &refPositions3D) const
{
    for (const CaloHit *const pCaloHit : refHitsW)
    {
        const LArPlaneContextObject::HitTriplet *const pHitTriplet(m_planeContextObject->GetHitTriplet(pCaloHit));
        if (pHitTriplet && pHitTriplet->m_chi2 < 1.f)
        {
            const CaloHit *pHitU(nullptr), *pHitV(nullptr);
            if (std::find(refHitsU.begin(), refHitsU.end(), pHitTriplet->m_uHit) != refHitsU.end())
                pHitU = pHitTriplet->m_uHit;
            if (std::find(refHitsV.begin(), refHitsV.end(), pHitTriplet->m_vHit) != refHitsV.end())
                pHitV = pHitTriplet->m_vHit;
            if (pHitTriplet->m_nHits == 3 && pHitU && pHitV)
            {
                CartesianVector position3D(0.f, 0.f, 0.f);
                float chi2(0.f);
                LArGeometryHelper::MergeThreePositions3D(this->GetPandora(), TPC_VIEW_U, TPC_VIEW_V, TPC_VIEW_W,
                    pHitU->GetPositionVector(), pHitV->GetPositionVector(), pCaloHit->GetPositionVector(), position3D, chi2);
                refPositions3D.emplace_back(position3D);
            }
            else
            {
                const CaloHit *pOtherHit(pHitU ? pHitU : pHitV);
                if (!pOtherHit)
                    continue;
                CartesianVector position3D(0.f, 0.f, 0.f);
                float chi2(0.f);
                LArGeometryHelper::MergeTwoPositions3D(this->GetPandora(), TPC_VIEW_W, pOtherHit->GetHitType(),
                    pHitTriplet->m_wHit->GetPositionVector(), pOtherHit->GetPositionVector(), position3D, chi2);
                refPositions3D.emplace_back(position3D);
            }
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

void CaloMatchTool::SparsifyTrajectory(const CartesianPointVector &refPositions3D, const unsigned int nKeyPoints,
    CartesianPointVector &trajectoryTemplate, const CaloHitList &refHitsW) const
{
    CartesianVector centroid(0.f, 0.f, 0.f);
    LArPcaHelper::EigenValues eigenValues(0.f, 0.f, 0.f);
    LArPcaHelper::EigenVectors eigenVectors;
    LArPcaHelper::RunPca(refPositions3D, centroid, eigenValues, eigenVectors);
    LArPcaHelper::ProjectedPointVector projectedPoints(LArPcaHelper::GetOrderedPoints(refPositions3D));

    // Order using the 3D principal axis projected into the W view,
    const LArTransformationPlugin *const pTransform{this->GetPandora().GetPlugins()->GetLArTransformationPlugin()};

    const auto getW = [&](const CartesianVector &p) -> float
    {
        return static_cast<float>(pTransform->YZtoW(p.GetY(), p.GetZ()));
    };

    const float centroidW = getW(centroid);
    float axisX = eigenVectors[0].GetX();
    float axisW = getW(centroid + eigenVectors[0]) - centroidW;

    // Fix the arbitrary PCA sign using the dominant component in the W-view projection.
    const bool reverseAxis = (std::abs(axisW) >= std::abs(axisX)) ? (axisW < 0.f) : (axisX < 0.f);
    if (reverseAxis)
    {
        axisX = -axisX;
        axisW = -axisW;
    }

    for (auto &[l, position3D] : projectedPoints)
        l = (position3D.GetX() - centroid.GetX()) * axisX + (getW(position3D) - centroidW) * axisW;

    std::stable_sort(projectedPoints.begin(), projectedPoints.end(),
        [](const auto &a, const auto &b)
        {
            return a.first < b.first;
        });

    if (false)
    {
    for (const auto &[l, position3D] : projectedPoints)
    {
        PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &position3D, "Pos: " + std::to_string(l), BLUE, 2));
    }
    CartesianVector start(centroid - eigenVectors[0] * 20);
    CartesianVector end(centroid + eigenVectors[0] * 20);
    PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &refHitsW, "2D Hits", RED));
    PANDORA_MONITORING_API(AddLineToVisualization(this->GetPandora(), &start, &end, "Fit", BLACK, 3, 1));

    PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));
    }

    // Extract a spread of points along the ordered trajectory
    if (projectedPoints.size() > nKeyPoints && nKeyPoints >= 2)
    {
        const float tMin = projectedPoints.front().first;
        const float tMax = projectedPoints.back().first;

        size_t firstAllowed(0);

        for (unsigned int i = 0; i < nKeyPoints; ++i)
        {
            const float target = tMin + (tMax - tMin) * static_cast<float>(i) / static_cast<float>(nKeyPoints - 1);

            // Leave sufficient points for all remaining selections
            const size_t lastAllowed = projectedPoints.size() - (nKeyPoints - i);

            size_t bestIndex(firstAllowed);
            float bestDelta(std::numeric_limits<float>::max());

            for (size_t j = firstAllowed; j <= lastAllowed; ++j)
            {
                const float delta = std::abs(projectedPoints[j].first - target);
                if (delta < bestDelta)
                {
                    bestDelta = delta;
                    bestIndex = j;
                }
            }

            trajectoryTemplate.emplace_back(projectedPoints[bestIndex].second);

            // Future selections must use subsequent points
            firstAllowed = bestIndex + 1;
        }
    }
    else
    {
        for (const auto &[l, position3D] : projectedPoints)
            trajectoryTemplate.emplace_back(position3D);
    }

    if (false)
    {
    for (const CartesianVector &position3D : trajectoryTemplate)
    {
        PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &position3D, "Template", BLUE, 2));
    }
    PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &refHitsW, "2D Hits", RED));
    PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

void CaloMatchTool::ProjectTrajectory(const CartesianPointVector &trajectoryTemplate, const CaloHitList &refHits, const float binSize, Trajectory &trajectory) const
{
    LArCaloMatchingHelper::ProjectTrajectory(this->GetPandora(), trajectoryTemplate, refHits, binSize, trajectory);
}

//------------------------------------------------------------------------------------------------------------------------------------------


bool CaloMatchTool::CompareChargeProfiles(const Trajectory &trajectory, CaloMatchResult &result) const
{
    const unsigned int minBins = 4;
    const unsigned int nPermutations = 1000;
    const float minCorrelation = 0.4f;
    const float maxPValue = 0.05f;

    DiscreteProbabilityVector::AllFloatInputData inputU, inputV, inputW;

    inputU.reserve(trajectory.size());
    inputV.reserve(trajectory.size());
    inputW.reserve(trajectory.size());

    float pathLength = 0.f;
    float totalU = 0.f, totalV = 0.f, totalW = 0.f;

    for (const auto &[index, pSegment] : trajectory)
    {
        const float length = pSegment->m_pathLength3D;
        if (length <= 0.f)
            return false;

        // Only include bins where at least one view has charge
        if (pSegment->m_chargeU + pSegment->m_chargeV + pSegment->m_chargeW > 0.f)
        {
            inputU.emplace_back(pathLength, pSegment->m_chargeU);
            inputV.emplace_back(pathLength, pSegment->m_chargeV);
            inputW.emplace_back(pathLength, pSegment->m_chargeW);

            totalU += pSegment->m_chargeU;
            totalV += pSegment->m_chargeV;
            totalW += pSegment->m_chargeW;
        }

        pathLength += length;
    }

    result.m_nBins = static_cast<unsigned int>(inputU.size());
    if (result.m_nBins < minBins)
        return false;

    // The probability-vector constructor requires a positive normalisation for every view.
    const float epsilon = std::numeric_limits<float>::epsilon();
    if (totalU <= epsilon || totalV <= epsilon || totalW <= epsilon)
        return false;

    try
    {
        const DiscreteProbabilityVector profileU(inputU, pathLength, false);
        const DiscreteProbabilityVector profileV(inputV, pathLength, false);
        const DiscreteProbabilityVector profileW(inputW, pathLength, false);

        std::mt19937 randomNumberGenerator(42);
        result.m_uv = LArCaloMatchingHelper::CompareProfiles(profileU, profileV, randomNumberGenerator, nPermutations);
        result.m_uw = LArCaloMatchingHelper::CompareProfiles(profileU, profileW, randomNumberGenerator, nPermutations);
        result.m_vw = LArCaloMatchingHelper::CompareProfiles(profileV, profileW, randomNumberGenerator, nPermutations);

        const float minR = std::min({result.m_uv.m_correlation, result.m_uw.m_correlation, result.m_vw.m_correlation});
        const float maxP = std::max({result.m_uv.m_pValue, result.m_uw.m_pValue, result.m_vw.m_pValue});
        result.m_isGoodMatch = std::isfinite(minR) && std::isfinite(maxP) && minR >= minCorrelation && maxP <= maxPValue;

        return true;
    }
    catch (const pandora::StatusCodeException &)
    {
        return false;
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode CaloMatchTool::ReadSettings(const TiXmlHandle xmlHandle)
{
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "PlaneSolverContextName",
        m_planeSolverContextName));

    return STATUS_CODE_SUCCESS;
}

} // namespace lar_content
