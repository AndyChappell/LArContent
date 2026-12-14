/**
 *  @file   larpandoracontent/LArTwoDReco/ThirdViewTrackReclusteringAlgorithm.cc
 *  @brief  Conservative two-view-constrained third-view track cluster repair.
 */
#include "larpandoracontent/LArTwoDReco/ThirdViewTrackReclusteringAlgorithm.h"
#include "larpandoracontent/LArHelpers/LArClusterHelper.h"
#include "larpandoracontent/LArHelpers/LArGeometryHelper.h"
#include "larpandoracontent/LArObjects/LArTwoDSlidingFitResult.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <utility>

using namespace pandora;

namespace lar_content
{

namespace
{
const std::array<HitType, 3> VIEWS{{TPC_VIEW_U, TPC_VIEW_V, TPC_VIEW_W}};

void GetXRange(const CaloHitList &hits, float &minX, float &maxX)
{
    minX = std::numeric_limits<float>::max();
    maxX = -minX;
    for (const CaloHit *const pHit : hits)
    {
        const float x(pHit->GetPositionVector().GetX());
        minX = std::min(minX, x);
        maxX = std::max(maxX, x);
    }
}
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode ThirdViewTrackReclusteringAlgorithm::Run()
{
    PANDORA_MONITORING_API(SetEveDisplayParameters(this->GetPandora(), true, DETECTOR_VIEW_XZ, -1, 1, 1));

    // After one modification, discard all cluster pointers and pair results and start again.
    for (unsigned int iteration = 0; iteration < m_maxRepairs; ++iteration)
    {
        ViewClusters clusters;
        PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, this->GetClusters(clusters));

        std::vector<Pair> pairs;
        for (unsigned int a = 0; a < VIEWS.size(); ++a)
        {
            for (unsigned int b = a + 1; b < VIEWS.size(); ++b)
            {
                for (const Cluster *const pFirst : clusters[a])
                {
                    if (pFirst->GetNCaloHits() < m_minClusterHits)
                        continue;
                    for (const Cluster *const pSecond : clusters[b])
                    {
                        if (pSecond->GetNCaloHits() < m_minClusterHits)
                            continue;
                        Pair pair;
                        if (this->BuildPair(pFirst, pSecond, a, b, pair))
                            pairs.emplace_back(std::move(pair));
                    }
                }
            }
        }

        std::vector<Repair> repairs;
        this->FindRepairs(clusters, pairs, repairs);
        if (!m_applyChanges || PandoraContentApi::GetSettings(*this)->ShouldDisplayAlgorithmInfo())
            std::cout << "ThirdViewTrackReclustering: " << pairs.size() << " accepted pairs, " << repairs.size()
                      << " candidate repairs before conflict veto" << std::endl;

        bool changed(false);
        for (const Repair &repair : repairs)
        {
			if (std::any_of(repairs.begin(), repairs.end(),	[&](const Repair &other) {
					return &other != &repair &&	this->Conflicts(repair, other);
				}))
			{
				std::cout << "[VETO] Repair conflicts with another proposed repair"
						  << "\nRepair type: "
						  << (repair.m_second ? "MERGE" : "SPLIT")
						  << "\nTarget clusters: " << repair.m_first
						  << ", " << repair.m_second
						  << std::endl;

				for (const Repair &other : repairs)
				{
					if (&other != &repair && this->Conflicts(repair, other))
					{
						std::cout << "Conflicting repair: "
								  << (other.m_second ? "MERGE" : "SPLIT")
								  << ", clusters " << other.m_first
								  << ", " << other.m_second
								  << std::endl;
					}
				}

				continue;
			}
            std::cout << "[PASS] Repair survives conflict veto" << std::endl;

            if (!m_applyChanges || PandoraContentApi::GetSettings(*this)->ShouldDisplayAlgorithmInfo())
                std::cout << "ThirdViewTrackReclustering: " << (repair.m_second ? "merge" : "split")
                          << ", view " << VIEWS[repair.m_pair->m_missingView] << ", track hits " << repair.m_trackHits.size()
                          << ", residual hits " << repair.m_residualHits.size() << ", reference r " << repair.m_pair->m_caloResult.m_correlation
                          << ", p " << repair.m_pair->m_caloResult.m_pValue << (m_applyChanges ? "" : " (diagnostic only)") << std::endl;

            if (!m_applyChanges)
                continue;

            PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, this->ApplyRepair(repair));
            changed = true;
            break;
        }

        if (!changed)
            break;
    }
    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode ThirdViewTrackReclusteringAlgorithm::GetClusters(ViewClusters &clusters) const
{
    for (unsigned int i = 0; i < VIEWS.size(); ++i)
    {
        const ClusterList *pList(nullptr);
        const StatusCode status(PandoraContentApi::GetList(*this, m_clusterListNames[i], pList));
        if (STATUS_CODE_NOT_FOUND == status || STATUS_CODE_NOT_INITIALIZED == status)
            continue;
        PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, status);
        for (const Cluster *const pCluster : *pList)
        {
            if (pCluster->IsAvailable() && pCluster->GetNCaloHits() >= m_minFragmentHits &&
                LArClusterHelper::GetClusterHitType(pCluster) == VIEWS[i])
                clusters[i].push_back(pCluster);
        }
        std::stable_sort(clusters[i].begin(), clusters[i].end(), LArClusterHelper::SortByNHits);
    }
    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------


bool ThirdViewTrackReclusteringAlgorithm::BuildPair(
    const Cluster *const pFirst, const Cluster *const pSecond,
    const unsigned int firstView, const unsigned int secondView,
    Pair &pair) const
{
    const char *viewNames[] = {"U", "V", "W"};

    std::cout << "\n========================================"
              << "\nConsidering " << viewNames[firstView]
              << viewNames[secondView] << " pair"
              << "\n========================================"
              << std::endl;

    // Print a measured value and its selection threshold.
    const auto check = [](const std::string &name, const float value,
                          const float threshold, const bool lowerBound = true)
    {
        const bool pass(lowerBound ? value >= threshold : value <= threshold);

        std::cout << (pass ? "[PASS] " : "[FAIL] ")
                  << name << ": " << value
                  << (lowerBound ? " (min: " : " (max: ")
                  << threshold << ")" << std::endl;

        return pass;
    };

    // Display the pair immediately before returning the decision.
    const auto finish = [&](const bool pass)
    {
        std::cout << "\nPair decision: "
                  << (pass ? "ACCEPTED" : "REJECTED")
                  << "\n========================================"
                  << std::endl;


        PANDORA_MONITORING_API(VisualizeCaloHits(
            this->GetPandora(), &pair.m_firstHits,
            viewNames[firstView], RED));

        PANDORA_MONITORING_API(VisualizeCaloHits(
            this->GetPandora(), &pair.m_secondHits,
            viewNames[secondView], GREEN));

        PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));

        return pass;
    };

    try
    {
        LArClusterHelper::GetAllHits(pFirst, pair.m_firstHits);
        LArClusterHelper::GetAllHits(pSecond, pair.m_secondHits);

        check("Cluster 1 nHits", pFirst->GetNCaloHits(), m_minClusterHits);
        check("Cluster 2 nHits", pSecond->GetNCaloHits(), m_minClusterHits);

        float aMin, aMax, bMin, bMax;
        GetXRange(pair.m_firstHits, aMin, aMax);
        GetXRange(pair.m_secondHits, bMin, bMax);

        const float span1(aMax - aMin);
        const float span2(bMax - bMin);

        const bool passSpan1(check("Cluster 1 X span", span1, m_minXSpan));
        const bool passSpan2(check("Cluster 2 X span", span2, m_minXSpan));

        if (!passSpan1 || !passSpan2)
            return finish(false);

        const float hitOverlap(std::min(aMax, bMax) - std::max(aMin, bMin));
        const float hitOverlapFraction(hitOverlap / std::max(span1, span2));

        if (!check("Hit X overlap fraction", hitOverlapFraction, m_minXOverlapFraction))
            return finish(false);

        std::cout << "Sliding fit window: " << m_slidingFitWindow << std::endl;

        const TwoDSlidingFitResult fit1(pFirst, m_slidingFitWindow,
            LArGeometryHelper::GetWirePitch(this->GetPandora(), VIEWS[firstView]));

        const TwoDSlidingFitResult fit2(pSecond, m_slidingFitWindow,
            LArGeometryHelper::GetWirePitch(this->GetPandora(), VIEWS[secondView]));

        float fitMin1, fitMax1, fitMin2, fitMax2;
        fit1.GetMinAndMaxX(fitMin1, fitMax1);
        fit2.GetMinAndMaxX(fitMin2, fitMax2);

        pair.m_minX = std::max({aMin, bMin, fitMin1, fitMin2});
        pair.m_maxX = std::min({aMax, bMax, fitMax1, fitMax2});

        const float span(pair.m_maxX - pair.m_minX);
        const float fitOverlapFraction(span / std::max(span1, span2));

        const bool passFitSpan(check("Common fitted X span", span, m_minXSpan));
        const bool passFitOverlap(check("Fitted X overlap fraction",
            fitOverlapFraction, m_minXOverlapFraction));

        if (!passFitSpan || !passFitOverlap)
            return finish(false);

        // Construct the two-view trajectory.
        std::cout << "Sampling step: " << m_samplingStep << std::endl;

        const double nStepsDouble(std::ceil(static_cast<double>(span) / m_samplingStep));

        if (!std::isfinite(nStepsDouble) || nStepsDouble < 1. || nStepsDouble > 10000.)
        {
            std::cout << "[FAIL] Invalid number of sampling steps: "
                      << nStepsDouble << std::endl;
            return finish(false);
        }

        const unsigned int nSteps(static_cast<unsigned int>(nStepsDouble));

		for (unsigned int i = 0; i < nSteps; ++i)
		{
		    const float x(pair.m_minX +
        		span * (static_cast<float>(i) + 0.5f) / static_cast<float>(nSteps));

            CartesianPointVector positions1, positions2;

            const StatusCode status1(fit1.GetGlobalFitPositionListAtX(x, positions1));
            const StatusCode status2(fit2.GetGlobalFitPositionListAtX(x, positions2));

			if (STATUS_CODE_SUCCESS != status1 ||
				STATUS_CODE_SUCCESS != status2 ||
				positions1.size() != 1 || positions2.size() != 1)
			{
				std::cout << "[FAIL] Sliding fit sampling at X = " << x
						  << "\n       View " << viewNames[firstView]
						  << ": " << positions1.size() << " solutions, status " << status1
						  << "\n       View " << viewNames[secondView]
						  << ": " << positions2.size() << " solutions, status " << status2
						  << std::endl;

				// Additional diagnostic information
				std::cout << "Sampling point: " << i << " / " << nSteps
						  << "\nCommon X range: " << pair.m_minX
						  << " to " << pair.m_maxX
						  << "\nFit 1 X range: " << fitMin1 << " to " << fitMax1
						  << "\nFit 2 X range: " << fitMin2 << " to " << fitMax2
						  << std::endl;

				std::cout << "Fit 1 segments:" << std::endl;
				for (const FitSegment &segment : fit1.GetFitSegmentList())
				{
					std::cout << "  X range: " << segment.GetMinX()
							  << " to " << segment.GetMaxX() << std::endl;
				}

				std::cout << "Fit 2 segments:" << std::endl;
				for (const FitSegment &segment : fit2.GetFitSegmentList())
				{
					std::cout << "  X range: " << segment.GetMinX()
							  << " to " << segment.GetMaxX() << std::endl;
				}

				return finish(false);
			}


            CartesianVector position3D(0.f, 0.f, 0.f);
            float chi2(0.f);

            LArGeometryHelper::MergeTwoPositions3D(
                this->GetPandora(), VIEWS[firstView], VIEWS[secondView],
                positions1.front(), positions2.front(), position3D, chi2);

            if (!std::isfinite(position3D.GetX()) ||
                !std::isfinite(position3D.GetY()) ||
                !std::isfinite(position3D.GetZ()))
            {
                std::cout << "[FAIL] Invalid 3D position at X = "
                          << x << std::endl;
                return finish(false);
            }

            pair.m_template.push_back(position3D);
        }

        std::cout << "[PASS] Unique sliding fit solutions at all "
                  << nSteps + 1 << " sampling points" << std::endl;

        // Project the trajectory and measure hit association.
        std::cout << "Bin size: " << m_binSize
                  << "\nMaximum hit distance: " << m_maxHitDistance
                  << std::endl;

        LArCaloMatchingHelper::Trajectory trajectory;

        LArCaloMatchingHelper::ProjectTrajectory(
            this->GetPandora(), pair.m_template, pair.m_firstHits,
            m_binSize, trajectory, m_maxHitDistance);

        LArCaloMatchingHelper::ProjectTrajectory(
            this->GetPandora(), pair.m_template, pair.m_secondHits,
            m_binSize, trajectory, m_maxHitDistance);

		// Evaluate spatial compatibility only over the region in which the reference trajectory has been constructed.
		const auto getMatchedFraction = [&](const CaloHitList &hits,
										   const char *name)
		{
			const float minX(pair.m_template.front().GetX());
			const float maxX(pair.m_template.back().GetX());

			CaloHitList overlapHits;

			for (const CaloHit *const pHit : hits)
			{
				const float x(pHit->GetPositionVector().GetX());

				if (x >= minX && x <= maxX)
					overlapHits.push_back(pHit);
			}

			if (overlapHits.empty())
				return 0.f;

			LArCaloMatchingHelper::Trajectory diagnosticTrajectory;

			const unsigned int nMatched(
				LArCaloMatchingHelper::ProjectTrajectory(
					this->GetPandora(), pair.m_template, overlapHits,
					m_binSize, diagnosticTrajectory, m_maxHitDistance));

			std::cout << name
					  << "\n  Hits within trajectory X range: "
					  << overlapHits.size() << " / " << hits.size()
					  << "\n  Associated hits within X range: "
					  << nMatched << " / " << overlapHits.size()
					  << std::endl;

			return static_cast<float>(nMatched) / overlapHits.size();
		};

		const float fraction1(getMatchedFraction(
			pair.m_firstHits, "Reference view 1"));

		const float fraction2(getMatchedFraction(
			pair.m_secondHits, "Reference view 2"));

		const float templateMinX(pair.m_template.front().GetX());
		const float templateMaxX(pair.m_template.back().GetX());

		const auto reportEndpoints = [&](const CaloHitList &hits,
										 const char *name)
		{
			unsigned int nOutside(0), nBeyondTolerance(0);

			for (const CaloHit *const pHit : hits)
			{
				const float x(pHit->GetPositionVector().GetX());

				if (x < templateMinX || x > templateMaxX)
					++nOutside;

				if (x < templateMinX - m_maxHitDistance ||
					x > templateMaxX + m_maxHitDistance)
					++nBeyondTolerance;
			}

			std::cout << name
					  << "\n  Total hits: " << hits.size()
					  << "\n  Hits outside trajectory X range: "
					  << nOutside
					  << "\n  Hits beyond endpoint tolerance: "
					  << nBeyondTolerance
					  << std::endl;
		};

		std::cout << "Actual trajectory X range: "
				  << templateMinX << " to " << templateMaxX
				  << std::endl;

		reportEndpoints(pair.m_firstHits, "Reference view 1");
		reportEndpoints(pair.m_secondHits, "Reference view 2");

        const bool passFraction1(check("View 1 matched hit fraction within overlap",
            fraction1, m_minHitFraction));

        const bool passFraction2(check("View 2 matched hit fraction within overlap",
            fraction2, m_minHitFraction));

        if (!passFraction1 || !passFraction2)
            return finish(false);

        // Evaluate the calorimetric comparison and its individual cuts.
        std::cout << "Number of permutations: "
                  << m_nPermutations << std::endl;

        const bool validComparison(LArCaloMatchingHelper::ComparePair(
            trajectory, VIEWS[firstView], VIEWS[secondView],
            pair.m_caloResult, pair.m_nBins, m_nPermutations));

        const bool passBins(check("Populated bins", pair.m_nBins, m_minBins));

        if (!validComparison)
        {
            std::cout << "[FAIL] Unable to calculate calorimetric comparison"
                      << "\n       Correlation and p-value unavailable"
                      << std::endl;
            return finish(false);
        }

        const bool passCorrelation(check("Correlation",
            pair.m_caloResult.m_correlation, m_minCorrelation));

        const bool passPValue(check("P-value",
            pair.m_caloResult.m_pValue, m_maxPValue, false));

        if (!passBins || !passCorrelation || !passPValue)
            return finish(false);

        pair.m_first = pFirst;
        pair.m_second = pSecond;
        pair.m_firstView = firstView;
        pair.m_secondView = secondView;
        pair.m_missingView = 3 - firstView - secondView;

        return finish(true);
    }
    catch (const StatusCodeException &exception)
    {
        std::cout << "[FAIL] StatusCodeException: "
                  << exception.GetStatusCode() << std::endl;

        if (STATUS_CODE_FAILURE == exception.GetStatusCode())
        {
            finish(false);
            throw;
        }

        return finish(false);
    }
}

/*
bool ThirdViewTrackReclusteringAlgorithm::BuildPair(const Cluster *const pFirst, const Cluster *const pSecond,
    const unsigned int firstView, const unsigned int secondView, Pair &pair) const
{
    try
    {
        LArClusterHelper::GetAllHits(pFirst, pair.m_firstHits);
        LArClusterHelper::GetAllHits(pSecond, pair.m_secondHits);
        float aMin, aMax, bMin, bMax;
        GetXRange(pair.m_firstHits, aMin, aMax);
        GetXRange(pair.m_secondHits, bMin, bMax);
        if (std::min(aMax - aMin, bMax - bMin) < m_minXSpan)
            return false;
        const float hitOverlap(std::min(aMax, bMax) - std::max(aMin, bMin));
        if (hitOverlap < m_minXOverlapFraction * std::max(aMax - aMin, bMax - bMin))
            return false;

        const TwoDSlidingFitResult fit1(pFirst, m_slidingFitWindow, LArGeometryHelper::GetWirePitch(this->GetPandora(), VIEWS[firstView]));
        const TwoDSlidingFitResult fit2(pSecond, m_slidingFitWindow, LArGeometryHelper::GetWirePitch(this->GetPandora(), VIEWS[secondView]));
        float fitMin1, fitMax1, fitMin2, fitMax2;
        fit1.GetMinAndMaxX(fitMin1, fitMax1);
        fit2.GetMinAndMaxX(fitMin2, fitMax2);
        pair.m_minX = std::max({aMin, bMin, fitMin1, fitMin2});
        pair.m_maxX = std::min({aMax, bMax, fitMax1, fitMax2});
        const float span(pair.m_maxX - pair.m_minX);
        if (span < m_minXSpan || span < m_minXOverlapFraction * std::max(aMax - aMin, bMax - bMin))
            return false;

        // Sample only the two sliding fits; reject ambiguous or discontinuous fits.
        const double nStepsDouble(std::ceil(static_cast<double>(span) / m_samplingStep));
        if (!std::isfinite(nStepsDouble) || nStepsDouble < 1. || nStepsDouble > 10000.)
            return false;
        const unsigned int nSteps(static_cast<unsigned int>(nStepsDouble));
        for (unsigned int i = 0; i <= nSteps; ++i)
        {
            const float x(i == nSteps ? pair.m_maxX : pair.m_minX + span * static_cast<float>(i) / static_cast<float>(nSteps));
            CartesianPointVector positions1, positions2;
            if (STATUS_CODE_SUCCESS != fit1.GetGlobalFitPositionListAtX(x, positions1) ||
                STATUS_CODE_SUCCESS != fit2.GetGlobalFitPositionListAtX(x, positions2) ||
                positions1.size() != 1 || positions2.size() != 1)
                return false;

            CartesianVector position3D(0.f, 0.f, 0.f);
            float chi2(0.f);
            LArGeometryHelper::MergeTwoPositions3D(this->GetPandora(), VIEWS[firstView], VIEWS[secondView], positions1.front(),
                positions2.front(), position3D, chi2);
            if (!std::isfinite(position3D.GetX()) || !std::isfinite(position3D.GetY()) || !std::isfinite(position3D.GetZ()))
                return false;
            pair.m_template.push_back(position3D);
        }

        LArCaloMatchingHelper::Trajectory trajectory;
        const unsigned int n1(LArCaloMatchingHelper::ProjectTrajectory(this->GetPandora(), pair.m_template, pair.m_firstHits,
            m_binSize, trajectory, m_maxHitDistance));
        const unsigned int n2(LArCaloMatchingHelper::ProjectTrajectory(this->GetPandora(), pair.m_template, pair.m_secondHits,
            m_binSize, trajectory, m_maxHitDistance));

        if (n1 < m_minHitFraction * pair.m_firstHits.size() || n2 < m_minHitFraction * pair.m_secondHits.size() ||
            !this->PassesPair(trajectory, firstView, secondView, pair.m_caloResult, pair.m_nBins))
            return false;

        pair.m_first = pFirst;
        pair.m_second = pSecond;
        pair.m_firstView = firstView;
        pair.m_secondView = secondView;
        pair.m_missingView = 3 - firstView - secondView;
        return true;
    }
    catch (const StatusCodeException &exception)
    {
        if (STATUS_CODE_FAILURE == exception.GetStatusCode())
            throw;
        return false;
    }
}*/

//------------------------------------------------------------------------------------------------------------------------------------------

bool ThirdViewTrackReclusteringAlgorithm::PassesPair(const LArCaloMatchingHelper::Trajectory &trajectory,
    const unsigned int firstView, const unsigned int secondView, LArCaloMatchingHelper::CaloPairResult &result, unsigned int &nBins) const
{
    return LArCaloMatchingHelper::ComparePair(trajectory, VIEWS[firstView], VIEWS[secondView], result, nBins, m_nPermutations) &&
        nBins >= m_minBins && result.m_correlation >= m_minCorrelation && result.m_pValue <= m_maxPValue;
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool ThirdViewTrackReclusteringAlgorithm::IsCompatible(
    const Pair &pair, const CaloHitList &hits,
    const float minFraction) const
{
    if (hits.empty())
        return false;

    LArCaloMatchingHelper::Trajectory trajectory;

    const unsigned int n(
        LArCaloMatchingHelper::ProjectTrajectory(
            this->GetPandora(), pair.m_template, hits,
            m_binSize, trajectory, m_maxHitDistance));

    const bool pass(n >= minFraction * hits.size());

    std::cout << (pass ? "[PASS]" : "[FAIL]")
              << " Fragment matched hit fraction: "
              << static_cast<float>(n) / hits.size()
              << " (min: " << minFraction << ")"
              << "\nAssociated hits: " << n
              << " / " << hits.size()
              << std::endl;

    return pass;
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool ThirdViewTrackReclusteringAlgorithm::HasCoverage(const Pair &pair, const CaloHitList &hits) const
{
    if (hits.empty())
        return false;
    float minX, maxX;
    GetXRange(hits, minX, maxX);
    const float span(pair.m_maxX - pair.m_minX);
    return std::min(maxX, pair.m_maxX) - std::max(minX, pair.m_minX) >= m_minThirdViewCoverage * span;
}

//------------------------------------------------------------------------------------------------------------------------------------------


bool ThirdViewTrackReclusteringAlgorithm::PassesThirdView(
    const Pair &pair, const CaloHitList &hits) const
{
    const char *viewNames[] = {"U", "V", "W"};

    const auto check = [](const std::string &name, const float value,
                          const float threshold, const bool lowerBound = true)
    {
        const bool pass(lowerBound ? value >= threshold : value <= threshold);

        std::cout << (pass ? "[PASS] " : "[FAIL] ")
                  << name << ": " << value
                  << (lowerBound ? " (min: " : " (max: ")
                  << threshold << ")" << std::endl;

        return pass;
    };

    std::cout << "\nEvaluating third-view hit population"
              << "\nView: " << viewNames[pair.m_missingView]
              << "\nNumber of hits: " << hits.size()
              << "\nReference r: " << pair.m_caloResult.m_correlation
              << "\nReference p: " << pair.m_caloResult.m_pValue
              << std::endl;

    if (hits.empty())
    {
        std::cout << "[FAIL] Empty hit population" << std::endl;
        return false;
    }

    // Geometrical coverage in X.
    float minX, maxX;
    GetXRange(hits, minX, maxX);

    const float span(pair.m_maxX - pair.m_minX);

    const float overlap(std::min(maxX, pair.m_maxX) -
                        std::max(minX, pair.m_minX));

    std::cout << "Reference X range: " << pair.m_minX
              << " to " << pair.m_maxX
              << "\nCandidate X range: " << minX
              << " to " << maxX << std::endl;

    check("X coverage fraction", overlap / span,
        m_minThirdViewCoverage);

    if (!this->HasCoverage(pair, hits))
        return false;

    // Construct the three charge profiles using the fixed
    // two-view reference trajectory.
    LArCaloMatchingHelper::Trajectory trajectory;

    LArCaloMatchingHelper::ProjectTrajectory(
        this->GetPandora(), pair.m_template, pair.m_firstHits,
        m_binSize, trajectory, m_maxHitDistance);

    LArCaloMatchingHelper::ProjectTrajectory(
        this->GetPandora(), pair.m_template, pair.m_secondHits,
        m_binSize, trajectory, m_maxHitDistance);

    const unsigned int n(LArCaloMatchingHelper::ProjectTrajectory(
        this->GetPandora(), pair.m_template, hits,
        m_binSize, trajectory, m_maxHitDistance));

    std::cout << "Associated hits: " << n
              << " / " << hits.size()
              << "\nMaximum hit distance: " << m_maxHitDistance
              << std::endl;

    check("Third-view matched hit fraction",
        static_cast<float>(n) / hits.size(), m_minHitFraction);

    if (n < m_minHitFraction * hits.size())
        return false;

    // Examine the calorimetric coverage.
    unsigned int nReference(0), nCovered(0);

    for (const auto &[index, segment] : trajectory)
    {
        if (LArCaloMatchingHelper::GetCharge(
                *segment, VIEWS[pair.m_firstView]) <= 0.f ||
            LArCaloMatchingHelper::GetCharge(
                *segment, VIEWS[pair.m_secondView]) <= 0.f)
            continue;

        ++nReference;

        if (LArCaloMatchingHelper::GetCharge(
                *segment, VIEWS[pair.m_missingView]) > 0.f)
            ++nCovered;
    }

    const float coverage(nReference ?
        static_cast<float>(nCovered) / nReference : 0.f);

    check("Reference bins populated in both views",
        nReference, m_minBins);

    std::cout << "Third-view covered reference bins: "
              << nCovered << " / " << nReference << std::endl;

    check("Calorimetric coverage fraction",
        coverage, m_minThirdViewCoverage);

    if (nReference < m_minBins ||
        nCovered < m_minThirdViewCoverage * nReference)
        return false;

    // Compare the third view with each reference view.
    const auto compare = [&](const unsigned int referenceView)
    {
        LArCaloMatchingHelper::CaloPairResult result;
        unsigned int nBins(0);

        std::cout << "\nCalorimetric comparison: "
                  << viewNames[referenceView]
                  << viewNames[pair.m_missingView]
                  << std::endl;

        const bool valid(LArCaloMatchingHelper::ComparePair(
            trajectory, VIEWS[referenceView],
            VIEWS[pair.m_missingView],
            result, nBins, m_nPermutations));

        const bool passBins(check("Populated bins", nBins, m_minBins));

        if (!valid)
        {
            std::cout << "[FAIL] Invalid calorimetric comparison"
                      << std::endl;
            return false;
        }

        const bool passR(check("Correlation",
            result.m_correlation, m_minCorrelation));

        const bool passP(check("P-value",
            result.m_pValue, m_maxPValue, false));

        return passBins && passR && passP;
    };

    const bool pass1(compare(pair.m_firstView));
    const bool pass2(compare(pair.m_secondView));

    const bool pass(pass1 && pass2);

    std::cout << "\nThird-view decision: "
              << (pass ? "ACCEPTED" : "REJECTED")
              << std::endl;

    return pass;
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool ThirdViewTrackReclusteringAlgorithm::IsUnambiguous(const Pair &pair, const std::vector<Pair> &pairs) const
{
    for (const Pair &other : pairs)
    {
        if (&other != &pair && pair.m_firstView == other.m_firstView && pair.m_secondView == other.m_secondView &&
            (pair.m_first == other.m_first || pair.m_second == other.m_second))
            return false;
    }
    return true;
}

//------------------------------------------------------------------------------------------------------------------------------------------


void ThirdViewTrackReclusteringAlgorithm::FindRepairs(
    const ViewClusters &clusters, const std::vector<Pair> &pairs,
    std::vector<Repair> &repairs) const
{
    const char *viewNames[] = {"U", "V", "W"};

    for (const Pair &pair : pairs)
    {
        std::cout << "\n========================================"
                  << "\nFIND REPAIRS: "
                  << viewNames[pair.m_firstView]
                  << viewNames[pair.m_secondView]
                  << "\nReference clusters: " << pair.m_first
                  << ", " << pair.m_second
                  << "\nReference correlation: "
                  << pair.m_caloResult.m_correlation
                  << "\nInvestigating view "
                  << viewNames[pair.m_missingView]
                  << "\n========================================"
                  << std::endl;

        // Common display function for all third-view hypotheses.
        const auto display = [&](const CaloHitList &trackHits,
                                 const CaloHitList *pResidualHits = nullptr)
        {
            PANDORA_MONITORING_API(VisualizeCaloHits(
                this->GetPandora(), &pair.m_firstHits,
                "Reference 1", RED));

            PANDORA_MONITORING_API(VisualizeCaloHits(
                this->GetPandora(), &pair.m_secondHits,
                "Reference 2", GREEN));

            if (!trackHits.empty())
            {
                PANDORA_MONITORING_API(VisualizeCaloHits(
                    this->GetPandora(), &trackHits,
                    "Third view", BLUE));
            }

            if (pResidualHits && !pResidualHits->empty())
            {
                PANDORA_MONITORING_API(VisualizeCaloHits(
                    this->GetPandora(), pResidualHits,
                    "Residual hits", MAGENTA));
            }

            PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));
        };

        if (!this->IsUnambiguous(pair, pairs))
        {
            std::cout << "[FAIL] Reference pair is ambiguous"
                      << std::endl;

            for (const Pair &other : pairs)
            {
                if (&other != &pair &&
                    pair.m_firstView == other.m_firstView &&
                    pair.m_secondView == other.m_secondView &&
                    (pair.m_first == other.m_first ||
                     pair.m_second == other.m_second))
                {
                    std::cout << "Competing pair: "
                              << other.m_first << ", "
                              << other.m_second
                              << ", r = "
                              << other.m_caloResult.m_correlation
                              << std::endl;
                }
            }

            display(CaloHitList());
            continue;
        }

        std::cout << "[PASS] Reference pair is unambiguous"
                  << std::endl;

        // Protect clusters participating in other accepted pairs.
        const auto isProtected = [&](const Cluster *const pCluster)
        {
            return std::any_of(pairs.begin(), pairs.end(),
                [&](const Pair &other)
                {
                    return other.m_first == pCluster ||
                           other.m_second == pCluster;
                });
        };

        struct Fragment
        {
            const Cluster *m_cluster;
            CaloHitList m_hits;
            float m_minX, m_maxX;
        };

        std::vector<Fragment> fragments;
        std::vector<Repair> localRepairs;
        bool intactMatch(false);

        unsigned int candidateIndex(0);

        for (const Cluster *const pCluster :
            clusters[pair.m_missingView])
        {
            CaloHitList hits;
            LArClusterHelper::GetAllHits(pCluster, hits);

            std::cout << "\n----------------------------------------"
                      << "\nThird-view candidate " << ++candidateIndex
                      << "\nCluster: " << pCluster
                      << "\nHits: " << hits.size()
                      << "\nTesting intact cluster"
                      << std::endl;

            const bool intact(this->PassesThirdView(pair, hits));

            std::cout << (intact ? "[PASS]" : "[FAIL]")
                      << " Intact third-view cluster"
                      << std::endl;

            display(hits);

            if (intact)
            {
                std::cout << "DECISION: Existing cluster is satisfactory."
                          << "\nNo repair required for this pair."
                          << std::endl;

                intactMatch = true;
                break;
            }

            if (isProtected(pCluster))
            {
                std::cout << "[VETO] Cluster participates in another "
                          << "accepted two-view pair"
                          << std::endl;

                for (const Pair &other : pairs)
                {
                    if (other.m_first == pCluster ||
                        other.m_second == pCluster)
                    {
                        std::cout << "Protected by "
                                  << viewNames[other.m_firstView]
                                  << viewNames[other.m_secondView]
                                  << " pair, clusters "
                                  << other.m_first << ", "
                                  << other.m_second
                                  << ", r = "
                                  << other.m_caloResult.m_correlation
                                  << std::endl;
                    }
                }

                continue;
            }

            std::cout << "[PASS] Candidate is not protected"
                      << std::endl;

            float minX, maxX;
            GetXRange(hits, minX, maxX);

            // ----------------------------------------
            // Investigate a possible split.
            // ----------------------------------------

            const float lowExtent(pair.m_minX - minX);
            const float highExtent(maxX - pair.m_maxX);

            const bool lowTail(lowExtent >= m_minTailExtent);
            const bool highTail(highExtent >= m_minTailExtent);

            std::cout << "\nSPLIT INVESTIGATION"
                      << "\nLow-X excess extent: " << lowExtent
                      << "\nHigh-X excess extent: " << highExtent
                      << "\nMinimum tail extent: " << m_minTailExtent
                      << "\nLow tail: " << lowTail
                      << "\nHigh tail: " << highTail
                      << std::endl;

            if (lowTail != highTail)
            {
                Repair repair;
                repair.m_first = pCluster;
                repair.m_pair = &pair;

                const float boundary(lowTail ?
                    pair.m_minX : pair.m_maxX);

                std::cout << "[PASS] Single-ended overshoot"
                          << "\nProposed split at X = " << boundary
                          << std::endl;

                for (const CaloHit *const pHit : hits)
                {
                    const float x(pHit->GetPositionVector().GetX());

                    ((lowTail ? x < boundary : x > boundary) ?
                        repair.m_residualHits :
                        repair.m_trackHits).push_back(pHit);
                }

                const CaloHitList &isolated(
                    pCluster->GetIsolatedCaloHitList());

                const auto countOrdinary = [&](const CaloHitList &list)
                {
                    return std::count_if(list.begin(), list.end(),
                        [&](const CaloHit *const pHit)
                        {
                            return std::find(
                                isolated.begin(), isolated.end(), pHit)
                                == isolated.end();
                        });
                };

                const auto nTrack(countOrdinary(repair.m_trackHits));
                const auto nResidual(countOrdinary(repair.m_residualHits));

                const bool passTrack(nTrack >= m_minClusterHits);
                const bool passResidual(nResidual >= m_minFragmentHits);

                std::cout << (passTrack ? "[PASS]" : "[FAIL]")
                          << " Ordinary track hits: " << nTrack
                          << " (min: " << m_minClusterHits << ")"
                          << "\n" << (passResidual ? "[PASS]" : "[FAIL]")
                          << " Ordinary residual hits: " << nResidual
                          << " (min: " << m_minFragmentHits << ")"
                          << std::endl;

                const bool passSplit(passTrack && passResidual &&
                    this->PassesThirdView(pair, repair.m_trackHits));

                std::cout << (passSplit ? "[PASS]" : "[FAIL]")
                          << " Proposed split" << std::endl;

                display(repair.m_trackHits, &repair.m_residualHits);

                if (passSplit)
                    localRepairs.push_back(std::move(repair));
            }
            else
            {
                std::cout << "[FAIL] Single-ended overshoot: "
                          << (lowTail ? "both ends extend beyond reference" :
                                       "neither end extends sufficiently")
                          << std::endl;
            }

            // ----------------------------------------
            // Investigate a possible merge fragment.
            // ----------------------------------------

            const bool contained(
                minX >= pair.m_minX - m_maxHitDistance &&
                maxX <= pair.m_maxX + m_maxHitDistance);

            std::cout << "\nMERGE FRAGMENT INVESTIGATION"
                      << "\nCandidate X range: " << minX
                      << " to " << maxX
                      << "\nAllowed X range: "
                      << pair.m_minX - m_maxHitDistance
                      << " to "
                      << pair.m_maxX + m_maxHitDistance
                      << "\n" << (contained ? "[PASS]" : "[FAIL]")
                      << " Fragment containment"
                      << std::endl;

            if (contained)
            {
                const bool compatible(
                    this->IsCompatible(pair, hits, m_minHitFraction));

                std::cout << (compatible ? "[PASS]" : "[FAIL]")
                          << " Fragment spatial compatibility"
                          << std::endl;

                if (compatible)
                {
                    const bool incomplete(
                        !this->HasCoverage(pair, hits));

                    std::cout << (incomplete ? "[PASS]" : "[FAIL]")
                              << " Incomplete longitudinal coverage"
                              << std::endl;

                    if (incomplete)
                    {
                        std::cout << "[PASS] Retaining merge fragment"
                                  << std::endl;

                        fragments.push_back(
                            {pCluster, std::move(hits), minX, maxX});
                    }
                }
            }
        }

        if (intactMatch)
            continue;

        // ----------------------------------------
        // Consider combinations of merge fragments.
        // ----------------------------------------

        std::cout << "\nMERGE COMBINATION INVESTIGATION"
                  << "\nNumber of eligible fragments: "
                  << fragments.size()
                  << std::endl;

        for (size_t i = 0; i < fragments.size(); ++i)
        {
            for (size_t j = i + 1; j < fragments.size(); ++j)
            {
                const Fragment &a(fragments[i]), &b(fragments[j]);

                const float gap(
                    std::max(a.m_minX, b.m_minX) -
                    std::min(a.m_maxX, b.m_maxX));

                const bool passGap(gap >= 0.f &&
                                   gap <= m_maxMergeGap);

                std::cout << "\nConsidering merge: "
                          << a.m_cluster << ", " << b.m_cluster
                          << "\n" << (passGap ? "[PASS]" : "[FAIL]")
                          << " Fragment gap: " << gap
                          << " (allowed: 0 to "
                          << m_maxMergeGap << ")"
                          << std::endl;

                if (!passGap)
                    continue;

                Repair repair;
                repair.m_first = a.m_cluster;
                repair.m_second = b.m_cluster;
                repair.m_pair = &pair;

                repair.m_trackHits = a.m_hits;

                repair.m_trackHits.insert(
                    repair.m_trackHits.end(),
                    b.m_hits.begin(), b.m_hits.end());

                const bool passHits(
                    repair.m_trackHits.size() >= m_minClusterHits);

                std::cout << (passHits ? "[PASS]" : "[FAIL]")
                          << " Combined hit count: "
                          << repair.m_trackHits.size()
                          << " (min: " << m_minClusterHits << ")"
                          << std::endl;

                const bool passMerge(passHits &&
                    this->PassesThirdView(pair, repair.m_trackHits));

                std::cout << (passMerge ? "[PASS]" : "[FAIL]")
                          << " Proposed merge" << std::endl;

                display(repair.m_trackHits);

                if (passMerge)
                    localRepairs.push_back(std::move(repair));
            }
        }

        // ----------------------------------------
        // Final decision for this reference pair.
        // ----------------------------------------

        std::cout << "\nNumber of credible repairs: "
                  << localRepairs.size() << std::endl;

        if (localRepairs.size() == 1)
        {
            std::cout << "[PASS] Unique repair identified: "
                      << (localRepairs.front().m_second ?
                          "MERGE" : "SPLIT")
                      << std::endl;

            repairs.push_back(std::move(localRepairs.front()));
        }
        else if (localRepairs.empty())
        {
            std::cout << "[FAIL] No satisfactory repair found"
                      << std::endl;
        }
        else
        {
            std::cout << "[VETO] Multiple competing repairs"
                      << std::endl;
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool ThirdViewTrackReclusteringAlgorithm::Conflicts(const Repair &repair, const Repair &other) const
{
    const auto touches = [](const Repair &r, const Cluster *const pCluster) {
        return pCluster && (r.m_first == pCluster || r.m_second == pCluster ||
            r.m_pair->m_first == pCluster || r.m_pair->m_second == pCluster);
    };
    return touches(other, repair.m_first) || touches(other, repair.m_second) ||
        touches(repair, other.m_first) || touches(repair, other.m_second);
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode ThirdViewTrackReclusteringAlgorithm::ApplyRepair(const Repair &repair) const
{
    const std::string &listName(m_clusterListNames[repair.m_pair->m_missingView]);
    if (repair.m_second)
        return PandoraContentApi::MergeAndDeleteClusters(*this, repair.m_first, repair.m_second, listName, listName);

    // Pandora fragmentation operates on the current list. Restore the incoming list on completion.
    std::string currentListName, originalListName, fragmentListName;
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetCurrentListName<Cluster>(*this, currentListName));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::ReplaceCurrentList<Cluster>(*this, listName));
    const ClusterList clusterList(1, repair.m_first);
    const StatusCode initStatus(PandoraContentApi::InitializeFragmentation(*this, clusterList, originalListName, fragmentListName));
    if (STATUS_CODE_SUCCESS != initStatus)
    {
        PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::ReplaceCurrentList<Cluster>(*this, currentListName));
        return initStatus;
    }

    const auto create = [&](const CaloHitList &hits) {
        PandoraContentApi::Cluster::Parameters parameters;
        const CaloHitList &isolated(repair.m_first->GetIsolatedCaloHitList());
        for (const CaloHit *const pHit : hits)
        {
            if (std::find(isolated.begin(), isolated.end(), pHit) != isolated.end())
                parameters.m_isolatedCaloHitList.push_back(pHit);
            else
                parameters.m_caloHitList.push_back(pHit);
        }
        if (parameters.m_caloHitList.empty())
            return STATUS_CODE_NOT_ALLOWED;
        const Cluster *pNewCluster(nullptr);
        return PandoraContentApi::Cluster::Create(*this, parameters, pNewCluster);
    };

    StatusCode status(create(repair.m_trackHits));
    if (STATUS_CODE_SUCCESS == status)
        status = create(repair.m_residualHits);

    if (STATUS_CODE_SUCCESS == status)
    {
        PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::EndFragmentation(*this, fragmentListName, originalListName));
    }
    else
    {
        PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::EndFragmentation(*this, originalListName, fragmentListName));
    }

    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::ReplaceCurrentList<Cluster>(*this, currentListName));
    return status;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode ThirdViewTrackReclusteringAlgorithm::ReadSettings(const TiXmlHandle xmlHandle)
{
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "InputClusterListNameU", m_clusterListNames[0]));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "InputClusterListNameV", m_clusterListNames[1]));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "InputClusterListNameW", m_clusterListNames[2]));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinClusterHits", m_minClusterHits));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinFragmentHits", m_minFragmentHits));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinBins", m_minBins));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "SlidingFitWindow", m_slidingFitWindow));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MaxRepairs", m_maxRepairs));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "NPermutations", m_nPermutations));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinXSpan", m_minXSpan));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinXOverlapFraction", m_minXOverlapFraction));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "SamplingStep", m_samplingStep));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "BinSize", m_binSize));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MaxHitDistance", m_maxHitDistance));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinHitFraction", m_minHitFraction));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinCorrelation", m_minCorrelation));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MaxPValue", m_maxPValue));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinThirdViewCoverage", m_minThirdViewCoverage));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MaxMergeGap", m_maxMergeGap));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinTailExtent", m_minTailExtent));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "ApplyChanges", m_applyChanges));

    const auto fraction = [](const float value) { return std::isfinite(value) && value > 0.f && value <= 1.f; };
    const auto positive = [](const float value) { return std::isfinite(value) && value > 0.f; };
    if (m_clusterListNames[0].empty() || m_clusterListNames[1].empty() || m_clusterListNames[2].empty() ||
        m_clusterListNames[0] == m_clusterListNames[1] || m_clusterListNames[0] == m_clusterListNames[2] ||
        m_clusterListNames[1] == m_clusterListNames[2] || m_minFragmentHits < 2 || m_minClusterHits < m_minFragmentHits ||
        m_minBins < 4 || !m_slidingFitWindow || !m_maxRepairs || !m_nPermutations ||
        !positive(m_minXSpan) || !positive(m_samplingStep) || !positive(m_binSize) || !positive(m_maxHitDistance) ||
        !positive(m_maxMergeGap) || !positive(m_minTailExtent) || !fraction(m_minXOverlapFraction) ||
        !fraction(m_minHitFraction) || !fraction(m_minCorrelation) || !fraction(m_maxPValue) || !fraction(m_minThirdViewCoverage))
        return STATUS_CODE_INVALID_PARAMETER;

    return STATUS_CODE_SUCCESS;
}

} // namespace lar_content
