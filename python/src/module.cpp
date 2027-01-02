/**
 * @file 	module.cpp
 * @brief 	The compiled part of the Python package, see hyle/__init__.py for the user interface.
 * @author	Chi Zhang and Xiangyu Hu
 */
#include "fluid_environments.h"
#include "geometric_shape.h"
#include "geometric_element_and_shape_3d.h"
#include "io_environment.h"
#include "sphinxsys_error.h"
#include "triangle_mesh_shape.h"

#include <pybind11/eigen.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_sinks.h>

namespace py = pybind11;
using namespace SPH;

//----------------------------------------------------------------------
//	Structures of the DLPack protocol (https://github.com/dmlc/dlpack), version without own version number.
//----------------------------------------------------------------------
struct DLDevice
{
    std::int32_t device_type; // 1: host, 2: CUDA
    std::int32_t device_id;
};
struct DLDataType
{
    std::uint8_t code; // 0: integer, 2: floating point
    std::uint8_t bits;
    std::uint16_t lanes;
};
struct DLTensor
{
    void *data;
    DLDevice device;
    std::int32_t ndim;
    DLDataType dtype;
    std::int64_t *shape;
    std::int64_t *strides;
    std::uint64_t byte_offset;
};
struct DLManagedTensor
{
    DLTensor dl_tensor;
    void *manager_ctx;
    void (*deleter)(DLManagedTensor *self);
};
//----------------------------------------------------------------------
//	Data of a simulation, which exists as long as the array or a tensor using its memory.
//----------------------------------------------------------------------
struct Array
{
    std::shared_ptr<FluidEnvironments> owner;
    DataDescription view;

    std::pair<int, int> device() const
    {
        return view.device_id < 0 ? std::make_pair(1, 0) : std::make_pair(2, view.device_id);
    };

    py::capsule dlpack() const
    {
        struct Managed
        {
            Array array;
            DLManagedTensor tensor;
        };
        auto *managed = new Managed{*this, {}};
        DataDescription &data = managed->array.view;
        auto [device_type, device_id] = device();
        managed->tensor.dl_tensor = DLTensor{
            data.data, {device_type, device_id}, std::int32_t(data.shape.size()),
            {std::uint8_t(data.is_integer ? 0 : 2), std::uint8_t(8 * data.bytes), 1},
            data.shape.data(), data.strides.data(), 0};
        managed->tensor.manager_ctx = managed;
        managed->tensor.deleter = [](DLManagedTensor *self)
        {
            py::gil_scoped_acquire acquire; // the simulation may be deleted here
            delete static_cast<Managed *>(self->manager_ctx);
        };
        return py::capsule(&managed->tensor, "dltensor",
                           [](PyObject *capsule)
                           {
                               if (!PyCapsule_IsValid(capsule, "dltensor"))
                                   return; // now owned by the consumer
                               auto *tensor = static_cast<DLManagedTensor *>(PyCapsule_GetPointer(capsule, "dltensor"));
                               tensor->deleter(tensor);
                           });
    };

    py::dtype dtype() const
    {
        return py::dtype(std::string(view.is_integer ? "i" : "f") + std::to_string(view.bytes));
    };

    py::array numpy() const
    {
        py::array result(dtype(), view.shape);
        copyToHost(view, result.mutable_data());
        return result;
    };

    void assign(const py::object &values)
    {
        py::module_ np = py::module_::import("numpy");
        // the order of the last index first and with the type and shape of the data
        py::array source = np.attr("array")(np.attr("broadcast_to")(values, view.shape), dtype(), py::arg("order") = "C");
        copyFromHost(view, source.data());
    };
};
//----------------------------------------------------------------------
//	Shapes.
//----------------------------------------------------------------------
using ShapePtr = std::shared_ptr<Shape>;

/** Joined shapes, which exist as long as the combination. */
class CombinedShape : public BinaryShapes
{
    StdVec<ShapePtr> shapes_;

  public:
    CombinedShape(const ShapePtr &first, const ShapePtr &second, bool is_added)
        : BinaryShapes("CombinedShape"), shapes_{first, second}
    {
        add(first.get());
        if (is_added)
            add(second.get());
        else
            subtract(second.get());
    };

  protected:
    /** Without the subtracted shape, which may be larger. */
    virtual BoundingBoxd findBounds() override
    {
        return sub_shapes_and_ops_.back().second == GeometricOps::add ? BinaryShapes::findBounds() : shapes_[0]->getBounds();
    };
};

void requirePositive(Real value, const std::string &name)
{
    if (!(value > 0.0))
        throw SPHError(__FILE__, __LINE__) << "the " << name << " has to be positive, but is " << value;
}

ShapePtr createBox(const Vecd &lower, const Vecd &upper)
{
    requirePositive((upper - lower).minCoeff(), "size of the box");
    return std::make_shared<GeometricShapeBox>(Transform(Vecd(0.5 * (lower + upper))), 0.5 * (upper - lower), "Box");
}

ShapePtr createSphere(const Vecd &center, Real radius)
{
    requirePositive(radius, "radius");
    return std::make_shared<GeometricShapeBall>(center, radius, "Sphere");
}

ShapePtr createCylinder(const Vecd &start, const Vecd &end, Real radius)
{
    Vecd axis = end - start;
    requirePositive(axis.norm(), "length of the cylinder");
    requirePositive(radius, "radius");
    Rotation rotation(Eigen::Quaternion<Real>::FromTwoVectors(Vecd::UnitX(), axis));
    return std::make_shared<GeometricShapeCylinder>(
        Transform(rotation, Vecd(0.5 * (start + end))), radius, 0.5 * axis.norm(), "Cylinder");
}

ShapePtr createMesh(const std::string &file, const Vecd &translation, Real scale)
{
    requirePositive(scale, "scale");
    if (!fs::exists(file))
        throw SPHError(__FILE__, __LINE__) << "there is no file '" << file << "'";
    return std::make_shared<TriangleMeshShapeSTL>(file, Transform(translation), scale, "Mesh");
}
//----------------------------------------------------------------------
//	The library is quiet by default, other than in a stand-alone program.
//----------------------------------------------------------------------
void setLog(const std::string &level, const std::string &file)
{
    auto sink = file.empty() ? spdlog::sink_ptr(std::make_shared<spdlog::sinks::stderr_sink_mt>())
                             : spdlog::sink_ptr(std::make_shared<spdlog::sinks::basic_file_sink_mt>(file));
    auto logger = std::make_shared<spdlog::logger>("hyle", sink);
    logger->set_level(spdlog::level::from_str(level));
    IO::setLogger(logger);
}

PYBIND11_MODULE(_hyle, m)
{
    setLog("warning", "");
    m.def("set_log", &setLog, py::arg("level") = "warning", py::arg("file") = "");
    m.attr("uses_gpu") = bool(SPHINXSYS_USE_SYCL);

    static py::handle error = py::exception<SPHError>(m, "Error", PyExc_RuntimeError).release();
    static py::handle divergence_error = py::exception<DivergenceError>(m, "DivergenceError", error).release();
    py::register_exception_translator(
        [](std::exception_ptr p)
        {
            try
            {
                if (p)
                    std::rethrow_exception(p);
            }
            catch (const DivergenceError &e)
            {
                py::object instance = py::reinterpret_borrow<py::object>(divergence_error)(e.what());
                instance.attr("environments") = py::cast(e.environments_);
                PyErr_SetObject(divergence_error.ptr(), instance.ptr());
            }
            catch (const SPHError &e)
            {
                PyErr_SetString(error.ptr(), e.what());
            }
        });

    py::class_<Shape, ShapePtr>(m, "Shape")
        .def("contains", [](Shape &self, const Vecd &position)
             { return self.checkContain(position); })
        .def_property_readonly("bounds", [](Shape &self)
                               { BoundingBoxd bounds = self.getBounds(); return std::make_pair(bounds.lower_, bounds.upper_); })
        .def("__add__", [](const ShapePtr &self, const ShapePtr &other) -> ShapePtr
             { return std::make_shared<CombinedShape>(self, other, true); })
        .def("__sub__", [](const ShapePtr &self, const ShapePtr &other) -> ShapePtr
             { return std::make_shared<CombinedShape>(self, other, false); });
    m.def("box", &createBox, py::arg("lower"), py::arg("upper"));
    m.def("sphere", &createSphere, py::arg("center"), py::arg("radius"));
    m.def("cylinder", &createCylinder, py::arg("start"), py::arg("end"), py::arg("radius"));
    m.def("mesh", &createMesh, py::arg("file"), py::arg("translation") = Vecd(Vecd::Zero()), py::arg("scale") = Real(1));

    py::class_<SceneDescription>(m, "SceneDescription")
        .def(py::init<>())
        .def("set_bounds", [](SceneDescription &self, const Vecd &lower, const Vecd &upper)
             { self.bounds = BoundingBoxd(lower, upper); })
        .def_property_readonly("bounds", [](SceneDescription &self)
                               { return std::make_pair(self.bounds.lower_, self.bounds.upper_); })
        .def_property_readonly("has_soft_body", [](SceneDescription &self)
                               { return self.soft_body.shape != nullptr; })
        .def_readwrite("spacing", &SceneDescription::spacing)
        .def_readwrite("environments", &SceneDescription::environments)
        .def_readwrite("gap", &SceneDescription::gap)
        .def_readwrite("fluid", &SceneDescription::fluid)
        .def_readwrite("density", &SceneDescription::density)
        .def_readwrite("max_speed", &SceneDescription::max_speed)
        .def_readwrite("viscosity", &SceneDescription::viscosity)
        .def_readwrite("is_granular", &SceneDescription::is_granular)
        .def_readwrite("friction_angle", &SceneDescription::friction_angle)
        .def_readwrite("cohesion", &SceneDescription::cohesion)
        .def_readwrite("poisson_ratio", &SceneDescription::poisson_ratio)
        .def_readwrite("gravity", &SceneDescription::gravity)
        .def_readwrite("has_forces", &SceneDescription::has_forces)
        .def_readwrite("friction", &SceneDescription::friction)
        .def("set_soft_body", [](SceneDescription &self, const ShapePtr &shape, const ShapePtr &fixed, Real density,
                                 Real youngs_modulus, Real poisson_ratio, Real friction, Real damping)
             { self.soft_body = {shape, fixed, density, youngs_modulus, poisson_ratio, friction, damping}; })
        .def("add_solid", [](SceneDescription &self, const std::string &name, const ShapePtr &shape, bool is_moving,
                             const Vecd &center, Real density, Real max_force, Real max_torque)
             { self.solids.push_back({name, shape, is_moving, center, density, max_force, max_torque}); })
        .def("add_joint", [](SceneDescription &self, const std::string &type, const std::string &child, const std::string &parent,
                             const Vecd &position, const Vecd &axis, Real damping)
             { self.joints.push_back({type, child, parent, position, axis, damping}); })
        .def("add_inlet", [](SceneDescription &self, const std::string &name, const Vecd &position, const Vecd &direction,
                             Real radius, Real volume, Real speed)
             { self.inlets.push_back({name, position, direction, radius, volume, speed}); })
        .def("add_outlet", [](SceneDescription &self, const Vecd &lower, const Vecd &upper)
             { self.outlets.push_back(BoundingBoxd(lower, upper)); });

    py::class_<Array>(m, "Array")
        .def_property_readonly("shape", [](const Array &self)
                               { return py::tuple(py::cast(self.view.shape)); })
        .def_property_readonly("dtype", &Array::dtype)
        .def("numpy", &Array::numpy)
        .def("assign", &Array::assign)
        .def("__array__", [](const Array &self, const py::object &dtype, const py::object &)
             { py::object result = self.numpy(); return dtype.is_none() ? result : result.attr("astype")(dtype); },
             py::arg("dtype") = py::none(), py::arg("copy") = py::none())
        .def("__dlpack_device__", &Array::device)
        .def("__dlpack__", [](const Array &self, const py::kwargs &)
             { return self.dlpack(); });

    using Simulation = FluidEnvironments;
    using Release = py::call_guard<py::gil_scoped_release>;
    py::class_<Simulation, std::shared_ptr<Simulation>>(m, "Simulation")
        .def(py::init<const SceneDescription &>(), Release())
        .def("step", &Simulation::step, Release())
        .def("update", &Simulation::update, Release())
        .def("save_state", &Simulation::saveState, Release())
        .def("overwrite_state", &Simulation::overwriteState, Release())
        .def("restore", &Simulation::restore, Release())
        .def("particle_data", [](const std::shared_ptr<Simulation> &self, const std::string &body, const std::string &name)
             { return Array{self, self->particleData(body, name)}; })
        .def("particle_data_names", &Simulation::particleDataNames)
        .def("ordered_particle_data", [](const std::shared_ptr<Simulation> &self, const std::string &body, const std::string &name)
             { return Array{self, self->orderedParticleData(body, name)}; })
        .def("environment_data", [](const std::shared_ptr<Simulation> &self, const std::string &name)
             { return Array{self, self->environmentData(name)}; })
        .def("mechanical_energies", &Simulation::mechanicalEnergies, Release())
        .def("maximum_speeds", &Simulation::maximumSpeeds, Release())
        .def_property_readonly("body_names", &Simulation::bodyNames)
        .def("average_positions", &Simulation::averagePositions, Release())
        .def("environment_times", &Simulation::environmentTimes)
        .def_property_readonly("time", &Simulation::time)
        .def_property_readonly("spacing", &Simulation::spacing)
        .def_property_readonly("sound_speed", &Simulation::soundSpeed)
        .def_property_readonly("advection_steps", &Simulation::advectionSteps)
        .def_property_readonly("acoustic_steps", &Simulation::acousticSteps)
        .def_property_readonly("num_envs", &Simulation::environments)
        .def("particles", &Simulation::particles)
        .def("inlet_area", &Simulation::inletArea)
        .def("write_vtp", &Simulation::writeVtp, Release());
}
