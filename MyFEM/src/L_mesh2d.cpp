#include "L_mesh2d.h"

Mesh2D Mesh2D::UnitSquareTriangularGrid(const int grid_size, const double spacing){
    Mesh2D mesh;

    // ===== 确定网格整体规模 =====  // 
    mesh.node_count =  grid_size * grid_size;
    mesh.element_count = 2 * (grid_size - 1) * (grid_size - 1);
    mesh.vertices_per_element = 3;


    // ===== 生成节点和单元全局坐标信息 ===== //
    // 生成节点全局物理坐标位置
    mesh.nodes.resize(mesh.node_count);  // 初始化大小
    for(size_t i = 0; i < grid_size; i++){
        for(size_t j = 0; j < grid_size; j++){
            mesh.nodes[i * grid_size + j] = Vector2d(i * spacing, j * spacing);
        }
    }

    // 生成单元全局坐标
    mesh.elements.resize(mesh.element_count);
    for(size_t i = 0; i < grid_size; i++){
        for(size_t j = 0; j < grid_size; j++){
            size_t q = (grid_size  - 1) * i + j;  // 划分的正方形小单元全局标号
            // 讲正方形划分成两个小三角形网格，局部节点坐标为逆时针排列
            // 做一个这样的三角形
            /*D ---- C
            |      |
            A ---- B*/
            // mesh[2*q] -> BCA 从右下对角点开始编号
            mesh.elements[2 * q].resize(3);  // 三角形单元
            mesh.elements[2 * q] << (i + 1) * grid_size + j, (i + 1) * grid_size + j + 1, i * grid_size + j;
            // mesh[2*q + 1] -> DAC 
            mesh.elements[2 * q + 1].resize(3);
            mesh.elements[2 * q + 1] << i * grid_size + j + 1, i * grid_size + j, (i + 1) * grid_size + j + 1;
        }
    }

    // ===== 构建全局节点和单元的反向链接表 ===== //
    mesh.incident_element.resize(mesh.node_count);
    for(size_t e = 0; e < mesh.element_count; e++){
        for(size_t local_coo = 0; local_coo < mesh.vertices_per_element; local_coo++){
            mesh.incident_element[mesh.elements[e][local_coo]].push_back(Vector2i(e, local_coo)); // elements[e][local_coo] =>  e节点对应的第几个节点的全局坐标
        }
    }
    return mesh;
};