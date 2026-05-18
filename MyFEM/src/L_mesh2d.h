#pragma once
#include <vector>
#include <Eigen/Dense>

using namespace Eigen;

class Mesh2D{
public:
    size_t node_count;                  // 网格节点总数
    size_t element_count;               // 网格单元总数
    size_t vertices_per_element;        // 每个单元包含的节点数， T3：3，Q4：4

    std::vector<Vector2d> nodes;        // 节点全局坐标（物理位置）的容器
    std::vector<VectorXi> elements;     // 单元全部的节点全局编号容器

    std::vector<std::vector<Vector2i>> incident_element;  // 事件单元记录全局节点标号对应在哪个单元的局部节点位置

    static Mesh2D UnitSquareTriangularGrid(const int grid_size, const double spacing);
};
