/**
 *  @file   larpandoracontent/LArMonitoring/VertexMonitoringAlgorithm.h
 *
 *  @brief  Header file for the particle visualisation algorithm.
 *
 *  $Log: $
 */
#ifndef LAR_VERTEX_MONITORING_ALGORITHM_H
#define LAR_VERTEX_MONITORING_ALGORITHM_H 1

#include "Pandora/Algorithm.h"

namespace lar_content
{

/**
 *  @brief  VertexMonitoringAlgorithm class
 */
class VertexMonitoringAlgorithm : public pandora::Algorithm
{
public:
    /**
   *  @brief  Default constructor
   */
    VertexMonitoringAlgorithm();

    virtual ~VertexMonitoringAlgorithm();

private:
    pandora::StatusCode Run();
    pandora::StatusCode ReadSettings(const pandora::TiXmlHandle xmlHandle);

    bool m_visualize;                ///< Whether to produce visual monitoring output
    std::string m_vertexListName; ///< The name of the list containing the vertices
};

} // namespace lar_content

#endif // LAR_VERTEX_MONITORING_ALGORITHM_H
