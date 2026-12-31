#include "triangle_mesh_shape.h"

#include "io_environment.h"
#include "sph_system.h"
namespace SPH
{
//=================================================================================================//
TriangleMeshShape::TriangleMeshShape(const std::string &shape_name) : Shape(shape_name) {}
//=================================================================================================//
void TriangleMeshShape::writTriangleMeshShapeToVtp(Transform transform, Real scale_factor)
{
    std::string filefullpath = IO::getEnvironment().OutputFolder() + "/Shape" + name_ + ".vtp";

    if (fs::exists(filefullpath))
    {
        fs::remove(filefullpath);
    }
    std::ofstream out_file(filefullpath.c_str(), std::ios::trunc);

    // begin of the XML file
    out_file << "<?xml version=\"1.0\"?>\n";
    out_file << "<VTKFile type=\"PolyData\" version=\"1.0\" byte_order=\"LittleEndian\">\n";
    out_file << "<PolyData>\n";

    // Write point data
    out_file << "<Piece NumberOfPoints=\"" << vertices_.size()
             << "\" NumberOfVerts=\"0\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\""
             << faces_.size() << "\">\n";
    out_file << "<Points>\n";
    out_file << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";

    for (const auto &vertex : vertices_)
    {
        Vecd transformed_vertex = transform.shiftFrameStationToBase(Vecd(vertex[0], vertex[1], vertex[2]));
        out_file << transformed_vertex[0] * scale_factor << " "
                 << transformed_vertex[1] * scale_factor << " "
                 << transformed_vertex[2] * scale_factor << "\n";
    }

    out_file << "</DataArray>\n";
    out_file << "</Points>\n";

    // Write face data
    out_file << "<Polys>\n";
    out_file << "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";

    for (const auto &face : faces_)
    {
        for (const auto &vertex : face)
        {
            out_file << vertex << " ";
        }
        out_file << "\n";
    }

    out_file << "</DataArray>\n";
    out_file << "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";

    size_t offset = 0;
    for (const auto &face : faces_)
    {
        offset += face.size();
        out_file << offset << " ";
    }

    out_file << "\n</DataArray>\n";
    out_file << "</Polys>\n";

    // Write file footer
    out_file << "</Piece>\n";
    out_file << "</PolyData>\n";
    out_file << "</VTKFile>\n";

    out_file.close();
}
//=================================================================================================//
void TriangleMeshShape::initializeFromMeshData(const TriangleMeshData &mesh_data, const Vec3d &translation)
{
    vertices_.reserve(mesh_data.vertices_.size());
    for (const auto &vertex : mesh_data.vertices_)
    {
        const Eigen::Vector3d position = vertex + translation.cast<double>();
        vertices_.push_back({Real(position[0]), Real(position[1]), Real(position[2])});
    }
    faces_ = mesh_data.faces_;
    triangle_mesh_distance_.construct(vertices_, faces_);
}
//=================================================================================================//
void TriangleMeshShape::initializeFromSTLMesh(
    const std::string &file_path_name, const Transform &transform, Real scale_factor)
{
    std::vector<float> coords, normals;
    std::vector<size_t> tris, solids;
    stl_reader::ReadStlFile(file_path_name.c_str(), coords, normals, tris, solids);
    const size_t numVertices = coords.size() / 3;
    const size_t numTriangles = tris.size() / 3;

    vertices_.reserve(numVertices);
    for (size_t i = 0; i < numVertices; i++)
    {
        Vec3d scaled = Vec3d(coords[i * 3], coords[i * 3 + 1], coords[i * 3 + 2]) * scale_factor;
        Vec3d transformed = transform.shiftFrameStationToBase(scaled);
        vertices_.push_back({transformed[0], transformed[1], transformed[2]});
    }

    faces_.reserve(numTriangles);
    for (size_t i = 0; i < numTriangles; i++)
    {
        size_t f1 = tris[i * 3];
        size_t f2 = tris[i * 3 + 1];
        size_t f3 = tris[i * 3 + 2];
        faces_.push_back({int(f1), int(f2), int(f3)});
    }
    triangle_mesh_distance_.construct(vertices_, faces_);
}
//=================================================================================================//
bool TriangleMeshShape::checkContain(const Vec3d &probe_point, bool BOUNDARY_INCLUDED)
{
    Real distance = triangle_mesh_distance_.signed_distance(probe_point).distance;

    return distance < 0.0;
}
//=================================================================================================//
Vecd TriangleMeshShape::findClosestPoint(const Vecd &probe_point)
{
    auto closest_pnt = triangle_mesh_distance_.signed_distance(probe_point).nearest_point;
    return Vecd(closest_pnt[0], closest_pnt[1], closest_pnt[2]);
}
//=================================================================================================//
BoundingBoxd TriangleMeshShape::findBounds()
{
    // initial reference values
    Vec3d lower_bound = MaxReal * Vec3d::Ones();
    Vec3d upper_bound = MinReal * Vec3d::Ones();
    for (size_t i = 0; i != vertices_.size(); ++i)
    {
        Vec3d vertex_position = Vec3d(vertices_[i][0], vertices_[i][1], vertices_[i][2]);
        for (int j = 0; j != 3; ++j)
        {
            lower_bound[j] = SMIN(lower_bound[j], vertex_position[j]);
            upper_bound[j] = SMAX(upper_bound[j], vertex_position[j]);
        }
    }
    return BoundingBoxd(lower_bound, upper_bound);
}
//=================================================================================================//
TriangleMeshShapeBrick::TriangleMeshShapeBrick(Vecd halfsize, int resolution, Vecd translation,
                                               const std::string &shape_name)
    : TriangleMeshShape(shape_name)
{
    initializeFromMeshData(generateBrickMesh(halfsize.cast<double>(), resolution), translation);
}
//=================================================================================================//
TriangleMeshShapeBrick::TriangleMeshShapeBrick(
    const TriangleMeshShapeBrick::ShapeParameters &shape_parameters, const std::string &shape_name)
    : TriangleMeshShapeBrick(shape_parameters.halfsize_, shape_parameters.resolution_,
                             shape_parameters.translation_, shape_name) {}
//=================================================================================================//
TriangleMeshShapeSphere::TriangleMeshShapeSphere(Real radius, int resolution, Vec3d translation,
                                                 const std::string &shape_name)
    : TriangleMeshShape(shape_name)
{
    initializeFromMeshData(generateSphereMesh(radius, resolution), translation);
}
//=================================================================================================//
TriangleMeshShapeCylinder::TriangleMeshShapeCylinder(
    Vecd axis, Real radius, Real halflength, int resolution,
    Vecd translation, const std::string &shape_name)
    : TriangleMeshShape(shape_name)
{
    initializeFromMeshData(generateCylinderMesh(axis.cast<double>(), radius, halflength, resolution), translation);
}
//=================================================================================================//
TriangleMeshShapeSTL::TriangleMeshShapeSTL(const std::string &file_name, const Transform &transform,
                                           Real scale_factor, const std::string &shape_name)
    : TriangleMeshShape(shape_name)
{
    IO::initEnvironment();
    IOEnvironment &io_env = IO::getEnvironment();
    std::string file_path_name = io_env.InputFolder() + "/" + file_name;
    if (!fs::exists(file_path_name))
    {
        std::cout << "\n Error: the input file:" << file_path_name << " is not exists" << std::endl;
        std::cout << __FILE__ << ':' << __LINE__ << std::endl;
        throw;
    }
    initializeFromSTLMesh(file_path_name, transform, scale_factor);
}
//=================================================================================================//
} // namespace SPH
