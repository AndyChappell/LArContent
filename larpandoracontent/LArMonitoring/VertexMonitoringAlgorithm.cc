/**
 *  @file   larpandoracontent/LArMonitoring/VertexMonitoringAlgorithm.cc
 *
 *  @brief  Implementation of the particle visualisation algorithm.
 *
 *  $Log: $
 */

#include "Pandora/AlgorithmHeaders.h"

#include "larpandoracontent/LArMonitoring/VertexMonitoringAlgorithm.h"

#include "larpandoracontent/LArHelpers/LArGeometryHelper.h"
#include "larpandoracontent/LArHelpers/LArInteractionTypeHelper.h"
#include "larpandoracontent/LArHelpers/LArMCParticleHelper.h"
#include "larpandoracontent/LArHelpers/LArPfoHelper.h"
#include "larpandoracontent/LArHelpers/LArVertexHelper.h"
#include "larpandoracontent/LArObjects/LArEventTopology.h"

using namespace pandora;

namespace lar_content
{

VertexMonitoringAlgorithm::VertexMonitoringAlgorithm() :
    m_visualize{true}
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

VertexMonitoringAlgorithm::~VertexMonitoringAlgorithm()
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode VertexMonitoringAlgorithm::Run()
{
    std::cout << "New event" << std::endl;
    if (m_visualize)
    {
        PANDORA_MONITORING_API(SetEveDisplayParameters(this->GetPandora(), true, DETECTOR_VIEW_XZ, -1, 1, 1));
    }

    const LArTPCMap &larTPCMap(this->GetPandora().GetGeometry()->GetLArTPCMap());
    float tpcMinX{std::numeric_limits<float>::max()}, tpcMaxX{-std::numeric_limits<float>::max()};
    float tpcMinY{std::numeric_limits<float>::max()}, tpcMaxY{-std::numeric_limits<float>::max()};
    float tpcMinZ{std::numeric_limits<float>::max()}, tpcMaxZ{-std::numeric_limits<float>::max()};

    for (const auto &[volumeId, pLArTPC] : larTPCMap)
    {
        const float centreX{pLArTPC->GetCenterX()}, halfWidthX{0.5f * pLArTPC->GetWidthX()};
        const float centreY{pLArTPC->GetCenterY()}, halfWidthY{0.5f * pLArTPC->GetWidthY()};
        const float centreZ{pLArTPC->GetCenterZ()}, halfWidthZ{0.5f * pLArTPC->GetWidthZ()};
        tpcMinX = std::min(tpcMinX, centreX - halfWidthX);
        tpcMaxX = std::max(tpcMaxX, centreX + halfWidthX);
        tpcMinY = std::min(tpcMinY, centreY - halfWidthY);
        tpcMaxY = std::max(tpcMaxY, centreY + halfWidthY);
        tpcMinZ = std::min(tpcMinZ, centreZ - halfWidthZ);
        tpcMaxZ = std::max(tpcMaxZ, centreZ + halfWidthZ);
    }

    const MCParticleList *pMCParticleList{nullptr};
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetCurrentList(*this, pMCParticleList));
    const VertexList *pVertexList{nullptr};
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, m_vertexListName, pVertexList));
    std::cout << "Number of vertices: " << pVertexList->size() << std::endl;
    const CaloHitList* pHitListU{nullptr}, *pHitListV{nullptr}, *pHitListW{nullptr};
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, "CaloHitListU", pHitListU));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, "CaloHitListV", pHitListV));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, "CaloHitListW", pHitListW));

    MCParticleList neutrinos;
    for (const MCParticle *const pMC : *pMCParticleList)
    {
        if (!pMC->GetParentList().empty())
            continue;
        const int pdg{std::abs(pMC->GetParticleId())};
        if (pdg == 12 || pdg == 14 || pdg == 16)
        {
            const CartesianVector &vertex{pMC->GetVertex()};
            std::cout << "Found a neutrino... ";
            if (vertex.GetX() < tpcMinX || vertex.GetX() > tpcMaxX ||
                vertex.GetY() < tpcMinY || vertex.GetY() > tpcMaxY ||
                vertex.GetZ() < tpcMinZ || vertex.GetZ() > tpcMaxZ)
            {
                std::cout << "Dirt" << std::endl;
                continue;
            }
            neutrinos.emplace_back(pMC);
            std::cout << "Beam" << std::endl;
        }
    }
    CaloHitList cosmicHitsU, cosmicHitsV, cosmicHitsW;
    for (const CaloHit *const pCaloHit : *pHitListU)
    {
        try
        {
            const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
            const MCParticle *pRoot{pMC};
            while (!pRoot->GetParentList().empty())
                pRoot = pRoot->GetParentList().front();
            if (std::find(neutrinos.begin(), neutrinos.end(), pRoot) == neutrinos.end())
                cosmicHitsU.emplace_back(pCaloHit);
        }
        catch (StatusCodeException &e)
        {
        }
    }
    for (const CaloHit *const pCaloHit : *pHitListV)
    {
        try
        {
            const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
            const MCParticle *pRoot{pMC};
            while (!pRoot->GetParentList().empty())
                pRoot = pRoot->GetParentList().front();
            if (std::find(neutrinos.begin(), neutrinos.end(), pRoot) == neutrinos.end())
                cosmicHitsV.emplace_back(pCaloHit);
        }
        catch (StatusCodeException &e)
        {
        }
    }
    for (const CaloHit *const pCaloHit : *pHitListW)
    {
        try
        {
            const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
            const MCParticle *pRoot{pMC};
            while (!pRoot->GetParentList().empty())
                pRoot = pRoot->GetParentList().front();
            if (std::find(neutrinos.begin(), neutrinos.end(), pRoot) == neutrinos.end())
                cosmicHitsW.emplace_back(pCaloHit);
        }
        catch (StatusCodeException &e)
        {
        }
    }
    for (const MCParticle *const pNu : neutrinos)
    {
        const LArTransformationPlugin *pTransform{this->GetPandora().GetPlugins()->GetLArTransformationPlugin()};
        const CartesianVector &trueVertex{pNu->GetVertex()};
        const CartesianVector tu(trueVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoU(trueVertex.GetY(), trueVertex.GetZ())));
        const CartesianVector tv(trueVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoV(trueVertex.GetY(), trueVertex.GetZ())));
        const CartesianVector tw(trueVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoW(trueVertex.GetY(), trueVertex.GetZ())));

        CaloHitList nuHitsU, nuHitsV, nuHitsW;
        for (const CaloHit *const pCaloHit : *pHitListU)
        {
            try
            {
                const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
                const MCParticle *pRoot{pMC};
                while (!pRoot->GetParentList().empty())
                    pRoot = pRoot->GetParentList().front();
                if (pNu == pRoot)
                    nuHitsU.emplace_back(pCaloHit);
            }
            catch (StatusCodeException &e)
            {
            }
        }
        for (const CaloHit *const pCaloHit : *pHitListV)
        {
            try
            {
                const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
                const MCParticle *pRoot{pMC};
                while (!pRoot->GetParentList().empty())
                    pRoot = pRoot->GetParentList().front();
                if (pNu == pRoot)
                    nuHitsV.emplace_back(pCaloHit);
            }
            catch (StatusCodeException &e)
            {
            }
        }
        for (const CaloHit *const pCaloHit : *pHitListW)
        {
            try
            {
                const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
                const MCParticle *pRoot{pMC};
                while (!pRoot->GetParentList().empty())
                    pRoot = pRoot->GetParentList().front();
                if (pNu == pRoot)
                    nuHitsW.emplace_back(pCaloHit);
            }
            catch (StatusCodeException &e)
            {
            }
        }
        std::cout << "Found a neutrino with:" << std::endl;
        std::cout << "   PDG: " << pNu->GetParticleId() << " E: " << pNu->GetEnergy() << std::endl;
        std::cout << "   Vtx: (" << trueVertex.GetX() << "," << trueVertex.GetY() << "," << trueVertex.GetZ() << ")" << std::endl;
        std::cout << "   (" << nuHitsU.size() << "," << nuHitsV.size() << "," << nuHitsW.size() << ") hits" << std::endl;

        if (m_visualize)
        {
            Color color{RED};
            if (m_vertexListName.find("Pass") != std::string::npos)
                color = GREEN;
            CartesianPointVector recoVerticesU, recoVerticesV, recoVerticesW;
            for (const Vertex *const pVertex : *pVertexList)
            {
                // Don't use the loop if we're back in the master instance
                if (m_vertexListName == "RecreatedVertices")
                    continue;
                const CartesianVector &recoVertex{pVertex->GetPosition()};
                recoVerticesU.emplace_back(CartesianVector(recoVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoU(recoVertex.GetY(), recoVertex.GetZ()))));
                recoVerticesV.emplace_back(CartesianVector(recoVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoV(recoVertex.GetY(), recoVertex.GetZ()))));
                recoVerticesW.emplace_back(CartesianVector(recoVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoW(recoVertex.GetY(), recoVertex.GetZ()))));
            }

            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &nuHitsU, "nu_hits_u", BLACK));
            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &cosmicHitsU, "cosmic_hits_u", GRAY));
            PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &tu, "tvx_u", BLUE, 2));
            if (!recoVerticesU.empty())
            {
                int i{0};
                for (const CartesianVector &r : recoVerticesU)
                {
                    PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &r, std::to_string(i) + ": rvx_u", color, 2));
                    ++i;
                }
            }
            PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));

            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &nuHitsV, "nu_hits_v", BLACK));
            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &cosmicHitsV, "cosmic_hits_v", GRAY));
            PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &tv, "tvx_v", BLUE, 2));
            if (!recoVerticesV.empty())
            {
                int i{0};
                for (const CartesianVector &r : recoVerticesV)
                {
                    PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &r, std::to_string(i) + ": rvx_v", color, 2));
                    ++i;
                }
            }

            PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));

            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &nuHitsW, "nu_hits_w", BLACK));
            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &cosmicHitsW, "cosmic_hits_w", GRAY));
            PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &tw, "tvx_w", BLUE, 2));
            if (!recoVerticesW.empty())
            {
                int i{0};
                for (const CartesianVector &r : recoVerticesW)
                {
                    PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &r, std::to_string(i) + ": rvx_w", color, 2));
                    ++i;
                }
            }

            PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));
        }
    }

    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode VertexMonitoringAlgorithm::ReadSettings(const TiXmlHandle xmlHandle)
{
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "Visualize", m_visualize));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "VertexListName", m_vertexListName));

    return STATUS_CODE_SUCCESS;
}

} // namespace lar_content
