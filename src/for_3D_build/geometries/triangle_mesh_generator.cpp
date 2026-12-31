#include "triangle_mesh_generator.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace SPH
{
namespace
{
//=================================================================================================//
using GridIndex = std::tuple<int, int, int>;
//=================================================================================================//
void checkMeshParameters(bool is_valid, const std::string &shape)
{
    if (!is_valid)
        throw std::invalid_argument(shape + " mesh: the sizes must be positive and the resolution not negative.");
}
//=================================================================================================//
Eigen::Matrix3d rotationFromZAxis(const Eigen::Vector3d &axis)
{
    // the x axis is perpendicular to the given axis and the coordinate axis least aligned with it
    const Eigen::Vector3d z = axis / axis.norm();
    const Eigen::Vector3d u = z.cwiseAbs();
    const int min_axis = u[0] <= u[1] ? (u[0] <= u[2] ? 0 : 2) : (u[1] <= u[2] ? 1 : 2);
    Eigen::Vector3d x = z.cross(Eigen::Vector3d::Unit(min_axis));
    x /= x.norm();
    Eigen::Vector3d y = z.cross(x);
    y /= y.norm();

    Eigen::Matrix3d rotation;
    rotation << x, y, z;
    return rotation;
}
//=================================================================================================//
} // namespace
//=================================================================================================//
TriangleMeshData generateBrickMesh(const Eigen::Vector3d &halfsize, int resolution)
{
    checkMeshParameters(halfsize.minCoeff() > 0.0 && resolution >= 0, "Brick");

    const Eigen::Vector3d size = 2.0 * halfsize;
    const double target_spacing = size.maxCoeff() / (resolution + 1);
    int n[3]; // number of edges in each direction
    Eigen::Vector3d spacing;
    for (int d = 0; d != 3; ++d)
    {
        n[d] = std::max(int(size[d] / target_spacing + 0.49), 1);
        spacing[d] = size[d] / n[d];
    }

    TriangleMeshData mesh;
    std::map<GridIndex, int> grid;
    for (int i = 0; i <= n[0]; ++i)
        for (int j = 0; j <= n[1]; ++j)
            for (int k = 0; k <= n[2]; ++k)
            {
                bool is_surface = i == 0 || i == n[0] || j == 0 || j == n[1] || k == 0 || k == n[2];
                if (is_surface)
                {
                    grid[{i, j, k}] = int(mesh.vertices_.size());
                    mesh.vertices_.push_back({i * spacing[0] - halfsize[0],
                                              j * spacing[1] - halfsize[1],
                                              k * spacing[2] - halfsize[2]});
                }
            }
    auto v = [&](int i, int j, int k)
    { return grid.at({i, j, k}); };

    for (int j = 0; j != n[1]; ++j)
        for (int k = 0; k != n[2]; ++k)
            mesh.addQuad(v(0, j, k + 1), v(0, j + 1, k + 1), v(0, j + 1, k), v(0, j, k));
    for (int j = 0; j != n[1]; ++j)
        for (int k = 0; k != n[2]; ++k)
            mesh.addQuad(v(n[0], j, k), v(n[0], j + 1, k), v(n[0], j + 1, k + 1), v(n[0], j, k + 1));
    for (int i = 0; i != n[0]; ++i)
        for (int k = 0; k != n[2]; ++k)
            mesh.addQuad(v(i, 0, k), v(i + 1, 0, k), v(i + 1, 0, k + 1), v(i, 0, k + 1));
    for (int i = 0; i != n[0]; ++i)
        for (int k = 0; k != n[2]; ++k)
            mesh.addQuad(v(i, n[1], k + 1), v(i + 1, n[1], k + 1), v(i + 1, n[1], k), v(i, n[1], k));
    for (int i = 0; i != n[0]; ++i)
        for (int j = 0; j != n[1]; ++j)
            mesh.addQuad(v(i, j + 1, 0), v(i + 1, j + 1, 0), v(i + 1, j, 0), v(i, j, 0));
    for (int i = 0; i != n[0]; ++i)
        for (int j = 0; j != n[1]; ++j)
            mesh.addQuad(v(i, j, n[2]), v(i + 1, j, n[2]), v(i + 1, j + 1, n[2]), v(i, j + 1, n[2]));
    return mesh;
}
//=================================================================================================//
TriangleMeshData generateSphereMesh(double radius, int resolution)
{
    checkMeshParameters(radius > 0.0 && resolution >= 0, "Sphere");

    TriangleMeshData mesh;
    mesh.vertices_ = {{radius, 0, 0}, {-radius, 0, 0}, {0, radius, 0}, {0, -radius, 0}, {0, 0, radius}, {0, 0, -radius}};
    mesh.faces_ = {{0, 2, 4}, {4, 2, 1}, {1, 2, 5}, {5, 2, 0}, {4, 3, 0}, {1, 3, 4}, {5, 3, 1}, {0, 3, 5}};

    for (int level = 0; level != resolution; ++level)
    {
        std::map<std::pair<int, int>, int> middle_vertices; // shared by the two faces of an edge
        auto middle = [&](int v0, int v1)
        {
            auto [iter, is_new] = middle_vertices.insert({std::minmax({v0, v1}), int(mesh.vertices_.size())});
            if (is_new)
            {
                const Eigen::Vector3d sum = mesh.vertices_[v0] + mesh.vertices_[v1];
                mesh.vertices_.push_back(radius * (sum / sum.norm()));
            }
            return iter->second;
        };

        const size_t number_of_faces = mesh.faces_.size();
        for (size_t i = 0; i != number_of_faces; ++i)
        {
            const auto [v0, v1, v2] = mesh.faces_[i];
            const int a = middle(v0, v2);
            const int b = middle(v0, v1);
            const int c = middle(v1, v2);
            mesh.faces_[i] = {v0, b, a};
            mesh.faces_.push_back({a, b, c});
            mesh.faces_.push_back({c, v2, a});
            mesh.faces_.push_back({b, v1, c});
        }
    }
    return mesh;
}
//=================================================================================================//
TriangleMeshData generateCylinderMesh(const Eigen::Vector3d &axis, double radius,
                                      double halflength, int resolution)
{
    checkMeshParameters(axis.norm() > 0.0 && radius > 0.0 && halflength > 0.0 && resolution >= 0, "Cylinder");

    const int n_around = 6 * (resolution + 1);
    const double angle = 2.0 * EIGEN_PI / n_around;
    const int n_radial = int(radius / (2.0 * radius * std::sin(angle / 2.0)) + 0.5);
    const double radial_spacing = radius / n_radial;
    const int n_along = std::max(int(halflength / radial_spacing + 0.5), 1);
    const double axial_spacing = 2.0 * halflength / n_along;
    const Eigen::Matrix3d rotation = rotationFromZAxis(axis);

    TriangleMeshData mesh;
    std::map<GridIndex, int> grid;
    auto addVertex = [&](int r, int a, int k, const Eigen::Vector3d &position)
    {
        grid[{r, a, k}] = int(mesh.vertices_.size());
        mesh.vertices_.push_back(rotation * position);
    };
    for (int k = 0; k <= n_along; ++k)
    {
        const bool is_end = k == 0 || k == n_along;
        for (int a = 0; a != n_around; ++a)
        {
            const double x = radial_spacing * std::sin(a * angle);
            const double y = radial_spacing * std::cos(a * angle);
            for (int r = is_end ? 1 : n_radial; r <= n_radial; ++r)
                addVertex(r, a, k, {r * x, r * y, k * axial_spacing - halflength});
        }
    }
    addVertex(0, 0, 0, {0, 0, -halflength});
    addVertex(0, 0, n_along, {0, 0, halflength});
    // the angle increases clockwise when seen from the positive axis
    auto v = [&](int r, int a, int k)
    { return grid.at({r, r == 0 ? 0 : a % n_around, k}); };

    for (int a = 0; a != n_around; ++a)
        for (int k = 0; k != n_along; ++k)
            mesh.addQuad(v(n_radial, a, k), v(n_radial, a, k + 1), v(n_radial, a + 1, k + 1), v(n_radial, a + 1, k));
    for (int a = 0; a != n_around; ++a)
    {
        mesh.faces_.push_back({v(0, a, 0), v(1, a, 0), v(1, a + 1, 0)});
        mesh.faces_.push_back({v(0, a, n_along), v(1, a + 1, n_along), v(1, a, n_along)});
    }
    for (int a = 0; a != n_around; ++a)
        for (int r = 1; r < n_radial; ++r)
        {
            mesh.addQuad(v(r, a, 0), v(r + 1, a, 0), v(r + 1, a + 1, 0), v(r, a + 1, 0));
            mesh.addQuad(v(r, a + 1, n_along), v(r + 1, a + 1, n_along), v(r + 1, a, n_along), v(r, a, n_along));
        }
    return mesh;
}
//=================================================================================================//
} // namespace SPH
