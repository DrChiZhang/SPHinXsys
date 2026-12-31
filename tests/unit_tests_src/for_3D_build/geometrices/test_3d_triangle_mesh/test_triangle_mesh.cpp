#include "triangle_mesh_generator.h"

#include <gtest/gtest.h>
#include <map>

using namespace SPH;

/** Every edge is used once in each direction, i.e. the mesh is closed and consistently oriented. */
void checkClosed(const TriangleMeshData &mesh)
{
    std::map<std::pair<int, int>, int> edges;
    std::vector<int> used(mesh.vertices_.size(), 0);
    for (const auto &face : mesh.faces_)
        for (int i = 0; i != 3; ++i)
        {
            edges[{face[i], face[(i + 1) % 3]}]++;
            used[face[i]]++;
        }
    for (const auto &[edge, count] : edges)
    {
        ASSERT_EQ(count, 1);
        ASSERT_EQ(edges.count({edge.second, edge.first}), 1u);
    }
    for (int count : used)
        ASSERT_GT(count, 0);
}

/** Positive if the normals are outwards. */
double volume(const TriangleMeshData &mesh)
{
    double sum = 0.0;
    for (const auto &face : mesh.faces_)
        sum += mesh.vertices_[face[0]].dot(mesh.vertices_[face[1]].cross(mesh.vertices_[face[2]])) / 6.0;
    return sum;
}

TEST(triangle_mesh, brick)
{
    for (int resolution : {0, 1, 5, 20})
    {
        TriangleMeshData mesh = generateBrickMesh({0.5, 0.1, 1.3}, resolution);
        checkClosed(mesh);
        EXPECT_NEAR(volume(mesh), 8.0 * 0.5 * 0.1 * 1.3, 1.0e-12);
    }
}

TEST(triangle_mesh, sphere)
{
    const double exact = 4.0 / 3.0 * EIGEN_PI * 8.0;
    for (int resolution : {0, 1, 2, 5})
    {
        TriangleMeshData mesh = generateSphereMesh(2.0, resolution);
        checkClosed(mesh);
        EXPECT_EQ(mesh.faces_.size(), size_t(8) << (2 * resolution));
        for (const auto &vertex : mesh.vertices_)
            ASSERT_NEAR(vertex.norm(), 2.0, 1.0e-12);
        EXPECT_GT(volume(mesh), 0.0);
        EXPECT_LT(volume(mesh), exact);
    }
    EXPECT_NEAR(volume(generateSphereMesh(2.0, 5)) / exact, 1.0, 2.0e-3);
}

TEST(triangle_mesh, cylinder)
{
    for (const Eigen::Vector3d &axis : {Eigen::Vector3d(1, 0, 0), Eigen::Vector3d(0, 3, 0),
                                        Eigen::Vector3d(0, 0, -1), Eigen::Vector3d(1, -2, 0.5)})
        for (int resolution : {0, 1, 4, 20})
        {
            TriangleMeshData mesh = generateCylinderMesh(axis, 0.7, 1.5, resolution);
            checkClosed(mesh);
            const int n = 6 * (resolution + 1);
            const double base_area = 0.5 * n * 0.49 * std::sin(2.0 * EIGEN_PI / n);
            EXPECT_NEAR(volume(mesh), base_area * 3.0, 1.0e-12);
            for (const auto &vertex : mesh.vertices_)
                ASSERT_LE(std::abs(vertex.dot(axis.normalized())), 1.5 + 1.0e-12);
        }
}

TEST(triangle_mesh, invalid_parameters)
{
    EXPECT_THROW(generateBrickMesh({0.5, 0.0, 1.0}, 1), std::invalid_argument);
    EXPECT_THROW(generateSphereMesh(1.0, -1), std::invalid_argument);
    EXPECT_THROW(generateCylinderMesh({0, 0, 0}, 1.0, 1.0, 1), std::invalid_argument);
}
