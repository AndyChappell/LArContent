/**
 *  @file   larpandoracontent/LArHelpers/LArCaloMatchingHelper.cc
 *  @brief  Shared trajectory binning and calorimetric comparison.
 */
#include "larpandoracontent/LArHelpers/LArCaloMatchingHelper.h"
#include "larpandoracontent/LArHelpers/LArDiscreteProbabilityHelper.h"

#include <algorithm>
#include <cmath>
#include <vector>

using namespace pandora;

namespace lar_content
{

unsigned int LArCaloMatchingHelper::ProjectTrajectory(const Pandora &pandora, const CartesianPointVector &trajectoryTemplate,
    const CaloHitList &refHits, const float binSize, Trajectory &trajectory, const float maxDistance)
{
    if (refHits.empty() || trajectoryTemplate.size() < 2 || binSize <= 0.f)
        return 0;

    const HitType view = refHits.front()->GetHitType();
    if (view != TPC_VIEW_U && view != TPC_VIEW_V && view != TPC_VIEW_W)
        return 0;

    const LArTransformationPlugin *const pTransform{pandora.GetPlugins()->GetLArTransformationPlugin()};

    // Project a 3D point into the requested 2D view.
    const auto project = [&](const CartesianVector &p) -> CartesianVector
    {
        float coordinate(0.f);
        switch (view)
        {
            case TPC_VIEW_U:
                coordinate = static_cast<float>(pTransform->YZtoU(p.GetY(), p.GetZ()));
                break;
            case TPC_VIEW_V:
                coordinate = static_cast<float>(pTransform->YZtoV(p.GetY(), p.GetZ()));
                break;
            case TPC_VIEW_W:
                coordinate = static_cast<float>(pTransform->YZtoW(p.GetY(), p.GetZ()));
                break;
            default:
                break;
        }

        return CartesianVector(p.GetX(), 0.f, coordinate);
    };

    // Piece3D describes one straight portion of the trajectory. Multiple pieces can belong to the same bin (e.g. around initial template point).
    // BinGeometry describes the complete bin, whose endpoints may span one or more changes in trajectory direction.
    struct Piece3D
    {
        CartesianVector m_start;
        CartesianVector m_end;
        int m_binIndex;
    };

    struct BinGeometry
    {
        CartesianVector m_start;
        CartesianVector m_end;
        double m_pathLength;
    };

    std::vector<Piece3D> pieces3D;
    std::vector<BinGeometry> binDefinitions;

    const double targetLength = static_cast<double>(binSize);

    const double tolerance = 1.e-3;
    double distanceInBin(0.);
    int binIndex(0);

    // Build the trajectory pieces and bin geometry in 3D (view-independent).
    for (size_t i = 1; i < trajectoryTemplate.size(); ++i)
    {
        const CartesianVector &start3D = trajectoryTemplate[i - 1];
        const CartesianVector &end3D = trajectoryTemplate[i];
        const double dx = static_cast<double>(end3D.GetX()) - start3D.GetX();
        const double dy = static_cast<double>(end3D.GetY()) - start3D.GetY();
        const double dz = static_cast<double>(end3D.GetZ()) - start3D.GetZ();
        const double segmentLength = std::sqrt(dx * dx + dy * dy + dz * dz);

        if (segmentLength <= 0.)
            continue;

        const auto interpolate = [&](const double t) -> CartesianVector
        {
            return CartesianVector(static_cast<float>(start3D.GetX() + dx * t), static_cast<float>(start3D.GetY() + dy * t),
                static_cast<float>(start3D.GetZ() + dz * t));
        };

        double distanceInSegment(0.);
        while (distanceInSegment < segmentLength)
        {
            const double segmentRemaining = segmentLength - distanceInSegment;
            const double binRemaining = targetLength - distanceInBin;

            // If the template vertex is very close to the next bin boundary, snap the boundary onto that vertex.
            const bool atBoundary = std::abs(segmentRemaining - binRemaining) <= tolerance;
            const double step = atBoundary ? segmentRemaining : std::min(segmentRemaining, binRemaining);
            const bool completesBin = (segmentRemaining >= binRemaining - tolerance);

            // Interpolate the piece endpoints along the current straight section of the original 3D trajectory.
            const double t0 = distanceInSegment / segmentLength;
            const double t1 = (distanceInSegment + step) / segmentLength;

            const CartesianVector p0(interpolate(t0));
            const CartesianVector p1(interpolate(t1));
            pieces3D.push_back({p0, p1, binIndex});

            // Construct or extend the corresponding complete 3D bin.
            if (static_cast<size_t>(binIndex) == binDefinitions.size())
            {
                binDefinitions.push_back({p0, p1, step});
            }
            else
            {
                BinGeometry &bin = binDefinitions.at(binIndex);
                bin.m_end = p1;
                bin.m_pathLength += step;
            }

            if (step >= segmentRemaining)
                distanceInSegment = segmentLength;
            else
                distanceInSegment += step;

            if (completesBin)
            {
                // The next piece belongs to the next bin.
                ++binIndex;
                distanceInBin = 0.;
            }
            else
            {
                // Continue this bin across the template vertex.
                distanceInBin += step;
            }
        }
    }

    // Initialise the shared trajectory on the first call. On subsequent calls, ensure the supplied 3D template and bin size generate matching bin geometry.
    if (trajectory.empty())
    {
        for (size_t i = 0; i < binDefinitions.size(); ++i)
        {
            const BinGeometry &bin = binDefinitions[i];
            trajectory.emplace(static_cast<int>(i), std::make_unique<TrajectorySegment>(bin.m_start, bin.m_end, static_cast<float>(bin.m_pathLength)));
        }
    }
    else
    {
        if (trajectory.size() != binDefinitions.size())
            throw StatusCodeException(STATUS_CODE_INVALID_PARAMETER);

        constexpr float geometryTolerance = 1.e-3f;

        for (size_t i = 0; i < binDefinitions.size(); ++i)
        {
            const auto iter = trajectory.find(static_cast<int>(i));

            if (iter == trajectory.end())
                throw StatusCodeException(STATUS_CODE_NOT_FOUND);

            const TrajectorySegment &existing = *iter->second;
            const BinGeometry &expected = binDefinitions[i];

            const float startDifference = (existing.m_start3D - expected.m_start).GetMagnitude();
            const float endDifference = (existing.m_end3D - expected.m_end).GetMagnitude();

            const double lengthDifference = std::abs(static_cast<double>(existing.m_pathLength3D) - expected.m_pathLength);

            if (startDifference > geometryTolerance || endDifference > geometryTolerance || lengthDifference > geometryTolerance)
                throw StatusCodeException(STATUS_CODE_INVALID_PARAMETER);
        }
    }

    // Project the individual 3D pieces into the requested view.
    struct Piece2D
    {
        CartesianVector m_start;
        CartesianVector m_end;
        int m_binIndex;
    };

    std::vector<Piece2D> pieces2D;
    pieces2D.reserve(pieces3D.size());

    for (const Piece3D &piece : pieces3D)
        pieces2D.push_back({project(piece.m_start), project(piece.m_end), piece.m_binIndex});

    // Reset only the charge belonging to this view.
    for (auto &[index, pSegment] : trajectory)
    {
        switch (view)
        {
            case TPC_VIEW_U:
                pSegment->m_chargeU = 0.f;
                break;
            case TPC_VIEW_V:
                pSegment->m_chargeV = 0.f;
                break;
            case TPC_VIEW_W:
                pSegment->m_chargeW = 0.f;
                break;
            default:
                break;
        }
    }

    unsigned int nAssigned(0);
    // Associate each hit with the nearest projected piece.
    for (const CaloHit *const pCaloHit : refHits)
    {
        if (pCaloHit->GetHitType() != view)
            continue;

        const CartesianVector &position(pCaloHit->GetPositionVector());
        float bestDistanceSquared(std::numeric_limits<float>::max());
        int bestBinIndex(-1);
        for (const Piece2D &piece : pieces2D)
        {
            const CartesianVector delta(piece.m_end - piece.m_start);
            const float lengthSquared = delta.GetMagnitudeSquared();
            float t(0.f);

            if (lengthSquared > 1.e-10f)
            {
                // Project onto the finite straight piece.
                t = (position - piece.m_start).GetDotProduct(delta) / lengthSquared;
                t = std::clamp(t, 0.f, 1.f);
            }

            const CartesianVector closestPoint(piece.m_start + delta * t);
            const float distanceSquared = (position - closestPoint).GetMagnitudeSquared();

            if (distanceSquared < bestDistanceSquared)
            {
                bestDistanceSquared = distanceSquared;
                bestBinIndex = piece.m_binIndex;
            }
        }

        if (bestBinIndex < 0 || bestDistanceSquared > maxDistance * maxDistance)
            continue;

        ++nAssigned;

        // The selected bin is shared across all three views.
        TrajectorySegment &bin = *trajectory.at(bestBinIndex);
        const float charge = pCaloHit->GetInputEnergy();
        switch (view)
        {
            case TPC_VIEW_U:
                bin.m_chargeU += charge;
                break;
            case TPC_VIEW_V:
                bin.m_chargeV += charge;
                break;
            case TPC_VIEW_W:
                bin.m_chargeW += charge;
                break;
            default:
                break;
        }
    }

    return nAssigned;
}

LArCaloMatchingHelper::CaloPairResult LArCaloMatchingHelper::CompareProfiles(const DiscreteProbabilityVector &a,
    const DiscreteProbabilityVector &b, std::mt19937 &randomNumberGenerator, const unsigned int nPermutations)
{
    CaloPairResult result;
    result.m_correlation = LArDiscreteProbabilityHelper::CalculateCorrelationCoefficient(a, b);
    result.m_pValue = LArDiscreteProbabilityHelper::CalculateCorrelationCoefficientPValueFromPermutationTest(a, b, randomNumberGenerator, nPermutations);
    return result;
}

float LArCaloMatchingHelper::GetCharge(const TrajectorySegment &segment, const HitType view)
{
    switch (view)
    {
        case TPC_VIEW_U: return segment.m_chargeU;
        case TPC_VIEW_V: return segment.m_chargeV;
        case TPC_VIEW_W: return segment.m_chargeW;
        default: throw StatusCodeException(STATUS_CODE_INVALID_PARAMETER);
    }
}

bool LArCaloMatchingHelper::ComparePair(const Trajectory &trajectory, const HitType view1, const HitType view2,
    CaloPairResult &result, unsigned int &nBins, const unsigned int nPermutations)
{
    result = CaloPairResult();
    nBins = 0;
    if (view1 == view2 || !nPermutations)
        return false;

    DiscreteProbabilityVector::AllFloatInputData input1, input2;
    float pathLength(0.f), total1(0.f), total2(0.f);
    for (const auto &[index, pSegment] : trajectory)
    {
        const float length(pSegment->m_pathLength3D);
        const float charge1(GetCharge(*pSegment, view1)), charge2(GetCharge(*pSegment, view2));
        if (!std::isfinite(length) || length <= 0.f || !std::isfinite(charge1) || !std::isfinite(charge2) || charge1 < 0.f || charge2 < 0.f)
            return false;
        if (charge1 + charge2 > 0.f)
        {
            input1.emplace_back(pathLength, charge1);
            input2.emplace_back(pathLength, charge2);
            total1 += charge1;
            total2 += charge2;
        }
        pathLength += length;
    }
    nBins = static_cast<unsigned int>(input1.size());
    if (nBins < 4 || total1 <= std::numeric_limits<float>::epsilon() || total2 <= std::numeric_limits<float>::epsilon())
        return false;
    try
    {
        const DiscreteProbabilityVector profile1(input1, pathLength, false), profile2(input2, pathLength, false);
        std::mt19937 randomNumberGenerator(42);
        result = CompareProfiles(profile1, profile2, randomNumberGenerator, nPermutations);
        return std::isfinite(result.m_correlation) && std::isfinite(result.m_pValue);
    }
    catch (const StatusCodeException &)
    {
        return false;
    }
}

} // namespace lar_content
