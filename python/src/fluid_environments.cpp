#include "fluid_environments.h"

#include "all_continuum_dynamics_ck.h"
#include "sphinxsys.h"

#include <cstring>
#include <set>

namespace SPH
{
namespace
{
using Policy = MainExecutionPolicy;
//=================================================================================================//
void synchronize()
{
#if SPHINXSYS_USE_SYCL
    execution_instance.getQueue().wait_and_throw();
#endif
}
//=================================================================================================//
int getDeviceID()
{
#if SPHINXSYS_USE_SYCL
    // the same numbers as in CUDA, because all visible devices are listed in the same order
    static const int device_id = []()
    {
        int index = 0;
        for (auto &platform : sycl::platform::get_platforms())
        {
            if (platform.get_backend() != sycl::backend::ext_oneapi_cuda)
                continue;
            for (auto &device : platform.get_devices())
            {
                if (device == execution_instance.getQueue().get_device())
                    return index;
                ++index;
            }
        }
        throw SPHError(__FILE__, __LINE__) << "the Python interface needs a CUDA device";
    }();
    return device_id;
#else
    return -1;
#endif
}
//=================================================================================================//
/** All solids of an environment in one body. They are the components of its motion. */
class SolidsShape : public Shape
{
    StdVec<SolidDescription> solids_;

  public:
    explicit SolidsShape(const StdVec<SolidDescription> &solids) : Shape("Solids"), solids_(solids) {};
    virtual ~SolidsShape() {};

    /** The first one which contains the position. The number of solids if there is none. */
    UnsignedInt findSolid(const Vecd &position)
    {
        UnsignedInt index = 0;
        while (index != solids_.size() && !solids_[index].shape->checkContain(position))
            ++index;
        return index;
    };

    virtual bool checkContain(const Vecd &probe_point, bool BOUNDARY_INCLUDED = true) override
    {
        return findSolid(probe_point) != solids_.size();
    };

    /** On the surface of the solid which contains the position, also if it touches another one. */
    virtual Vecd findClosestPoint(const Vecd &probe_point) override
    {
        UnsignedInt index = findSolid(probe_point);
        if (index != solids_.size())
            return solids_[index].shape->findClosestPoint(probe_point);

        Vecd closest_point = solids_[0].shape->findClosestPoint(probe_point);
        for (auto &solid : solids_)
        {
            Vecd point = solid.shape->findClosestPoint(probe_point);
            if ((point - probe_point).norm() < (closest_point - probe_point).norm())
                closest_point = point;
        }
        return closest_point;
    };

  protected:
    virtual BoundingBoxd findBounds() override
    {
        BoundingBoxd bounds = solids_[0].shape->getBounds();
        for (auto &solid : solids_)
        {
            bounds.lower_ = bounds.lower_.cwiseMin(solid.shape->getBounds().lower_);
            bounds.upper_ = bounds.upper_.cwiseMax(solid.shape->getBounds().upper_);
        }
        return bounds;
    };
};
//=================================================================================================//
/** The liquid fills its shape without the parts occupied by solids and by the nozzles of inlets. Can be empty. */
class LiquidShape : public Shape
{
    SharedPtr<Shape> shape_;
    SolidsShape &solids_;
    const EnvironmentInlets &inlets_;
    BoundingBoxd scene_bounds_;

  public:
    LiquidShape(SharedPtr<Shape> shape, SolidsShape &solids, const EnvironmentInlets &inlets, const BoundingBoxd &scene_bounds)
        : Shape("Fluid"), shape_(shape), solids_(solids), inlets_(inlets), scene_bounds_(scene_bounds) {};
    virtual ~LiquidShape() {};

    virtual bool checkContain(const Vecd &probe_point, bool BOUNDARY_INCLUDED = true) override
    {
        return shape_ && shape_->checkContain(probe_point) && !solids_.checkContain(probe_point) && !inlets_.isInNozzle(probe_point);
    };
    virtual Vecd findClosestPoint(const Vecd &probe_point) override
    {
        return shape_ ? shape_->findClosestPoint(probe_point) : probe_point;
    };

  protected:
    virtual BoundingBoxd findBounds() override { return shape_ ? shape_->getBounds() : scene_bounds_; };
};
//=================================================================================================//
const SceneDescription &checkScene(const SceneDescription &scene)
{
    auto require = [](bool condition, const std::string &message)
    {
        if (!condition)
            throw SPHError(__FILE__, __LINE__) << message;
    };
    require(scene.fluid != nullptr || !scene.inlets.empty(), "the scene has no fluid");
    require(!scene.solids.empty(), "the scene has no solid");
    require(scene.density > 0.0 && scene.max_speed > 0.0, "the density and the maximum speed have to be positive");
    require(scene.viscosity >= 0.0, "the viscosity must not be negative");
    require(scene.friction >= 0.0, "the friction must not be negative");
    if (scene.is_granular)
    {
        require(scene.friction_angle > 0.0 && scene.friction_angle < 0.5 * Pi, "the friction angle has to be between 0 and 90 degrees");
        require(scene.cohesion >= 0.0, "the cohesion must not be negative");
        require(scene.poisson_ratio >= 0.0 && scene.poisson_ratio < 0.5, "the Poisson ratio has to be between 0 and 0.5");
        require(scene.inlets.empty(), "inlets are only possible for liquids");
    }
    std::set<std::string> names;
    for (const SolidDescription &solid : scene.solids)
    {
        require(solid.shape != nullptr, "solid '" + solid.name + "' has no shape");
        require(names.insert(solid.name).second, "there are two solids with the name '" + solid.name + "'");
        require(solid.density >= 0.0, "the density of solid '" + solid.name + "' must not be negative");
        BoundingBoxd bounds = solid.shape->getBounds();
        Real tolerance = 1.0e-3 * scene.spacing;
        require((bounds.lower_ - scene.bounds.lower_).minCoeff() > -tolerance &&
                    (scene.bounds.upper_ - bounds.upper_).minCoeff() > -tolerance,
                "solid '" + solid.name + "' is not inside of the bounds of the environment");
    }
    StdVec<std::string> types{"fixed", "hinge", "slider", "ball"};
    for (const JointDescription &joint : scene.joints)
    {
        require(std::find(types.begin(), types.end(), joint.type) != types.end(), "there is no joint type '" + joint.type + "'");
        require(names.count(joint.child) == 1, "there is no solid '" + joint.child + "' for the joint");
        require(joint.parent.empty() || names.count(joint.parent) == 1, "there is no solid '" + joint.parent + "' for the joint");
        require(joint.parent != joint.child, "solid '" + joint.child + "' can not be connected to itself");
        require(joint.axis.norm() > 0.0, "the axis of a joint must not be zero");
        require(joint.damping >= 0.0, "the damping of a joint must not be negative");
    }
    std::set<std::string> inlet_names;
    for (const InletDescription &inlet : scene.inlets)
    {
        require(inlet_names.insert(inlet.name).second, "there are two inlets with the name '" + inlet.name + "'");
        require(inlet.direction.norm() > 0.0, "the direction of inlet '" + inlet.name + "' must not be zero");
        Vecd direction = inlet.direction.normalized();
        Vecd start = inlet.position - Real(EnvironmentInlets::guided_layers_) * scene.spacing * direction;
        for (int d = 0; d != Dimensions; ++d)
        {
            Real extent = inlet.radius * math::sqrt(SMAX(Real(1) - direction[d] * direction[d], Real(0)));
            require(SMIN(inlet.position[d], start[d]) - extent >= scene.bounds.lower_[d] &&
                        SMAX(inlet.position[d], start[d]) + extent <= scene.bounds.upper_[d],
                    "the nozzle of inlet '" + inlet.name + "', which begins 4 spacings before the opening, " +
                        "is not inside of the bounds of the environment");
        }
    }
    for (const BoundingBoxd &outlet : scene.outlets)
        require((outlet.upper_ - outlet.lower_).minCoeff() > 0.0, "the size of an outlet has to be positive");
    return scene;
}
//=================================================================================================//
StdVec<EnvironmentInlet> getInlets(const SceneDescription &scene)
{
    StdVec<EnvironmentInlet> inlets;
    for (const InletDescription &inlet : scene.inlets)
        inlets.push_back({inlet.position, inlet.direction, inlet.radius, inlet.volume, inlet.speed});
    return inlets;
}
//=================================================================================================//
template <typename DataType>
struct ArrayType
{
    static constexpr bool is_supported = false;
};
template <>
struct ArrayType<UnsignedInt>
{
    static constexpr bool is_supported = true;
};
template <>
struct ArrayType<int> : ArrayType<UnsignedInt>
{
};
template <>
struct ArrayType<Real> : ArrayType<UnsignedInt>
{
};
template <>
struct ArrayType<Vec3d> : ArrayType<UnsignedInt>
{
};
template <>
struct ArrayType<Mat3d> : ArrayType<UnsignedInt>
{
};
//=================================================================================================//
/** The size is the product of the first indexes. */
template <typename DataType>
DataDescription getView(DiscreteVariable<DataType> &variable, const std::vector<std::int64_t> &first_indexes)
{
    DataDescription view;
    view.data = variable.DelegatedData(Policy{});
    view.device_id = getDeviceID();
    view.shape = first_indexes;
    std::vector<std::int64_t> last_strides;
    std::int64_t numbers = 1;
    if constexpr (std::is_arithmetic_v<DataType>)
    {
        view.is_integer = std::is_integral_v<DataType>;
        view.bytes = sizeof(DataType);
    }
    else
    {
        view.bytes = sizeof(Real);
        numbers = DataType::SizeAtCompileTime;
        view.shape.push_back(DataType::RowsAtCompileTime);
        last_strides.push_back(1);
        if (DataType::ColsAtCompileTime != 1) // stored by columns
        {
            view.shape.push_back(DataType::ColsAtCompileTime);
            last_strides.push_back(DataType::RowsAtCompileTime);
        }
    }
    view.strides.resize(first_indexes.size());
    for (size_t k = first_indexes.size(); k-- != 0;)
    {
        view.strides[k] = numbers;
        numbers *= first_indexes[k];
    }
    view.strides.insert(view.strides.end(), last_strides.begin(), last_strides.end());
    return view;
}
//=================================================================================================//
bool isContiguous(const DataDescription &view)
{
    std::int64_t stride = 1;
    for (size_t k = view.shape.size(); k-- != 0;)
    {
        if (view.shape[k] != 1 && view.strides[k] != stride)
            return false;
        stride *= view.shape[k];
    }
    return true;
}
//=================================================================================================//
/** Between the order of the view and that with the last index first. */
template <class CopyNumber>
void forAllNumbers(const DataDescription &view, const CopyNumber &copy_number)
{
    size_t size = view.size();
    for (size_t n = 0; n != size; ++n)
    {
        size_t rest = n, offset = 0;
        for (size_t k = view.shape.size(); k-- != 0;)
        {
            offset += (rest % view.shape[k]) * view.strides[k];
            rest /= view.shape[k];
        }
        copy_number(n * view.bytes, offset * view.bytes);
    }
}
} // namespace
//=================================================================================================//
size_t DataDescription::size() const
{
    size_t result = 1;
    for (std::int64_t n : shape)
        result *= size_t(n);
    return result;
}
//=================================================================================================//
void copyToHost(const DataDescription &view, void *host_data)
{
    synchronize();
    size_t bytes = view.size() * view.bytes;
    std::vector<char> buffer;
    char *target = static_cast<char *>(host_data);
    if (!isContiguous(view))
    {
        buffer.resize(bytes);
        target = buffer.data();
    }
#if SPHINXSYS_USE_SYCL
    copyFromDevice(target, static_cast<const char *>(view.data), bytes);
#else
    std::memcpy(target, view.data, bytes);
#endif
    if (!buffer.empty())
    {
        forAllNumbers(view, [&](size_t to, size_t from)
                      { std::memcpy(static_cast<char *>(host_data) + to, buffer.data() + from, view.bytes); });
    }
}
//=================================================================================================//
void copyFromHost(const DataDescription &view, const void *host_data)
{
    size_t bytes = view.size() * view.bytes;
    std::vector<char> buffer;
    const char *source = static_cast<const char *>(host_data);
    if (!isContiguous(view))
    {
        buffer.resize(bytes);
        forAllNumbers(view, [&](size_t from, size_t to)
                      { std::memcpy(buffer.data() + to, source + from, view.bytes); });
        source = buffer.data();
    }
#if SPHINXSYS_USE_SYCL
    copyToDevice(source, static_cast<char *>(view.data), bytes);
#else
    std::memcpy(view.data, source, bytes);
#endif
}
//=================================================================================================//
DivergenceError::DivergenceError(const StdVec<UnsignedInt> &environments)
    : message_("the simulation diverged or the material is faster than the speed of sound in the environments"),
      environments_(environments)
{
    for (UnsignedInt environment : environments)
        message_ += " " + std::to_string(environment);
}
//=================================================================================================//
namespace
{
/** The part of the time integration which depends on the material. */
class MaterialDynamics
{
  public:
    virtual ~MaterialDynamics() {};
    virtual void beforeAcousticSteps() {}; /**< once for each advection step */
    virtual void firstHalf(Real dt) = 0;
    virtual void secondHalf(Real dt) = 0;
    /** Of the material on the solids, changing with the acoustic steps and only with the advection steps. */
    virtual StdVec<std::string> defineForces(Contact<> &solids_contact) = 0;
    virtual void acousticForces(Real dt) = 0;
    virtual void advectionForces() {};
};
//=================================================================================================//
class LiquidDynamics : public MaterialDynamics
{
    bool is_viscous_;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep1stHalfWithWallRiemannCK> first_half_;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep2ndHalfWithWallRiemannCK> second_half_;
    InteractionDynamicsCK<Policy, fluid_dynamics::FreeSurfaceIndicationComplexSpatialTemporalCK> indicator_;
    UniquePtr<InteractionDynamicsCK<Policy, fluid_dynamics::ViscousForceWithWallCK>> viscous_force_;
    UniquePtr<InteractionDynamicsCK<Policy, FSI::PressureForceOnStructure<fluid_dynamics::AcousticStep2ndHalf<
                                                Contact<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>>>>>
        pressure_force_on_solids_;
    UniquePtr<InteractionDynamicsCK<Policy, FSI::ViscousForceFromFluid<Contact<WithUpdate, Viscosity, NoKernelCorrectionCK>>>>
        viscous_force_on_solids_;

  public:
    LiquidDynamics(Inner<> &inner, Contact<> &contact, bool is_viscous)
        : is_viscous_(is_viscous), first_half_(inner, contact), second_half_(inner, contact), indicator_(inner, contact)
    {
        if (is_viscous)
            viscous_force_ = makeUnique<typename decltype(viscous_force_)::element_type>(inner, contact);
    };
    virtual void beforeAcousticSteps() override
    {
        indicator_.exec();
        if (viscous_force_)
            viscous_force_->exec();
    };
    virtual void firstHalf(Real dt) override { first_half_.exec(dt); };
    virtual void secondHalf(Real dt) override { second_half_.exec(dt); };
    virtual StdVec<std::string> defineForces(Contact<> &solids_contact) override
    {
        pressure_force_on_solids_ = makeUnique<typename decltype(pressure_force_on_solids_)::element_type>(solids_contact);
        if (!is_viscous_)
            return {"PressureForceFromFluid"};
        viscous_force_on_solids_ = makeUnique<typename decltype(viscous_force_on_solids_)::element_type>(solids_contact);
        return {"PressureForceFromFluid", "ViscousForceFromFluid"};
    };
    virtual void acousticForces(Real dt) override { pressure_force_on_solids_->exec(dt); };
    virtual void advectionForces() override
    {
        if (viscous_force_on_solids_)
            viscous_force_on_solids_->exec();
    };
};
//=================================================================================================//
class GranularDynamics : public MaterialDynamics
{
    using Riemann = RiemannSolver<PlasticContinuum, PlasticContinuum, TruncatedLinear>;
    InteractionDynamicsCK<Policy, continuum_dynamics::PlasticAcousticStep1stHalfWithWallRiemannCK> first_half_;
    InteractionDynamicsCK<Policy, continuum_dynamics::PlasticAcousticStep2ndHalfWithWallRiemannCK> second_half_;
    InteractionDynamicsCK<Policy, continuum_dynamics::StressDiffusionInnerCK> stress_diffusion_;
    UniquePtr<InteractionDynamicsCK<Policy, continuum_dynamics::ForceFromGranularCK<Contact<WithUpdate, Riemann>>>> force_on_solids_;

  public:
    GranularDynamics(Inner<> &inner, Contact<> &contact)
        : first_half_(inner, contact), second_half_(inner, contact), stress_diffusion_(inner) {};
    virtual void firstHalf(Real dt) override
    {
        stress_diffusion_.exec();
        first_half_.exec(dt);
    };
    virtual void secondHalf(Real dt) override { second_half_.exec(dt); };
    virtual StdVec<std::string> defineForces(Contact<> &solids_contact) override
    {
        force_on_solids_ = makeUnique<typename decltype(force_on_solids_)::element_type>(solids_contact);
        return {"ForceFromGranular"};
    };
    virtual void acousticForces(Real dt) override { force_on_solids_->exec(dt); };
};
} // namespace
//=================================================================================================//
class FluidEnvironments::Implementation
{
  public:
    SceneDescription scene_;
    Real sound_speed_;
    EnvironmentTiling tiling_;
    SPHSystem system_;
    SolidsShape solids_shape_;
    EnvironmentInlets inlets_;
    LiquidShape liquid_shape_;
    FluidBody fluid_;
    SolidBody solids_;
    Environments environments_;
    Inner<> inner_;
    Contact<> contact_;
    UpdateCellLinkedList<Policy, RealBody> fluid_cells_, solid_cells_;
    UpdateRelation<Policy, Inner<>, Contact<>> update_relation_;
    ParticleSortCK<Policy> sort_;
    StateDynamics<Policy, EnvironmentGravityForceCK> gravity_;
    StateDynamics<Policy, fluid_dynamics::AdvectionStepSetup> setup_;
    StateDynamics<Policy, fluid_dynamics::UpdateParticlePosition> update_position_;
    UniquePtr<MaterialDynamics> dynamics_;
    InteractionDynamicsCK<Policy, fluid_dynamics::CompressionSummation<Inner<>, Contact<>>> summation_;
    StateDynamics<Policy, fluid_dynamics::DensityRegularization<SPHBody, WeaklyCompressibleFluid, FreeSurface>> regularization_;
    ReduceDynamicsCK<Policy, fluid_dynamics::AdvectionTimeStepCK> advection_dt_;
    ReduceDynamicsCK<Policy, fluid_dynamics::AcousticTimeStepCK<WeaklyCompressibleFluid>> acoustic_dt_;
    EnvironmentReduceCK<Policy, EnvironmentMechanicalEnergyCK> energies_;
    EnvironmentReduceCK<Policy, MaximumNorm<Vecd>> maximum_speeds_;
    EnvironmentReduceCK<Policy, QuantityAverage<Vecd>> average_positions_;
    EnvironmentMotionCK<Policy> motion_;
    struct Forces /**< of the material on the solids */
    {
        Contact<> contact_;
        UpdateRelation<Policy, Contact<>> update_relation_;
        UniquePtr<EnvironmentForceCK<Policy>> total_;

        Forces(SolidBody &solids, FluidBody &fluid, EnvironmentMotionCK<Policy> &motion, MaterialDynamics &dynamics)
            : contact_(solids, fluid), update_relation_(contact_),
              total_(makeUnique<EnvironmentForceCK<Policy>>(motion, dynamics.defineForces(contact_))) {};
    };
    UniquePtr<Forces> forces_;
    UniquePtr<EnvironmentContactCK<Policy>> contact_force_; /**< with free solids */
    UniquePtr<EnvironmentForceCK<Policy>> total_contact_force_;
    UniquePtr<EnvironmentFlowCK<Policy>> flow_; /**< with inlets or outlets */
    UniquePtr<BodyStatesRecordingToVtpCK<Policy>> recording_;

    struct BodyData
    {
        BaseParticles *particles_;
        UnsignedInt particles_per_environment_;
        UniquePtr<DiscreteVariable<UnsignedInt>> dv_place_; /**< in the ordered arrays, from the original ID */
        DataContainerUniquePtrAssemble<DiscreteVariable> ordered_ptrs_;
        DiscreteVariables ordered_;
    };
    BodyData fluid_data_, solids_data_;
    StdVec<UniquePtr<EnvironmentState<Policy>>> states_;

    bool is_any_moving_ = false, is_changed_ = false;
    double time_ = 0.0;
    size_t advection_steps_ = 0, acoustic_steps_ = 0;
    Real reference_acoustic_dt_ = 0.0;

    template <class MaterialType, class BodyType, typename... Args>
    BodyType &withParticles(BodyType &body, Args &&...args)
    {
        body.template defineMatterMaterial<MaterialType>(std::forward<Args>(args)...);
        if (std::is_same_v<BodyType, FluidBody> && scene_.viscosity > 0.0)
            body.template addMaterialProperty<Viscosity>(scene_.viscosity);
        if (std::is_same_v<BodyType, FluidBody>)
            body.template generateParticles<BaseParticles, Lattice, EnvironmentInlets>(tiling_, inlets_);
        else
            body.template generateParticles<BaseParticles, Lattice>();
        if (body.getBaseParticles().TotalRealParticles() == 0)
        {
            throw SPHError(__FILE__, __LINE__) << "there is no particle in '" << body.Name()
                                               << "', the shape may be smaller than the spacing";
        }
        environments_.addBody(body);
        return body;
    };

    SolidBody &withNormal(SolidBody &body)
    {
        withParticles<Solid>(body);
        StateDynamics<ParallelPolicy, NormalFromBodyShapeCK>(body).exec();
        return body;
    };

    StdVec<Vecd> Centers() const
    {
        StdVec<Vecd> centers;
        for (const SolidDescription &solid : scene_.solids)
            centers.push_back(solid.center);
        return centers;
    };

    FluidBody &withMaterial(FluidBody &body)
    {
        if (!scene_.is_granular)
            return withParticles<WeaklyCompressibleFluid>(body, scene_.density, sound_speed_);
        Real bulk_modulus = scene_.density * sound_speed_ * sound_speed_;
        return withParticles<PlasticContinuum>(
            body, scene_.density, sound_speed_, Real(3) * bulk_modulus * (Real(1) - Real(2) * scene_.poisson_ratio),
            scene_.poisson_ratio, scene_.friction_angle, scene_.cohesion);
    };

    UniquePtr<MaterialDynamics> createDynamics()
    {
        if (scene_.is_granular)
            return makeUnique<GranularDynamics>(inner_, contact_);
        return makeUnique<LiquidDynamics>(inner_, contact_, scene_.viscosity > 0.0);
    };

    /** That of a granular material at rest, which increases with the depth below the surface of the initial shape. */
    void setInitialStress()
    {
        BaseParticles &particles = fluid_.getBaseParticles();
        Vecd *pos = particles.getVariableByName<Vecd>("Position")->Data();
        Mat3d *stress = particles.getVariableByName<Mat3d>("StressTensor3D")->Data();
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles)->Data();
        const Real gravity = scene_.gravity.norm();
        if (gravity == Real(0))
            return;
        const Vecd direction = scene_.gravity / gravity;
        const Real lateral_ratio = Real(1) - math::sin(scene_.friction_angle);
        const Mat3d ratio = lateral_ratio * Mat3d::Identity() + (Real(1) - lateral_ratio) * direction * direction.transpose();
        const Real interval = Real(0.5) * scene_.spacing;
        for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
        {
            const Vecd position = pos[i] - tiling_.Offset(environment_id[i]);
            Real depth = interval;
            while (liquid_shape_.checkContain(position - depth * direction))
                depth += interval;
            stress[i] = -scene_.density * gravity * (depth - Real(0.5) * interval) * ratio;
        }
    };

    explicit Implementation(const SceneDescription &scene)
        : scene_(checkScene(scene)), sound_speed_(Real(10) * scene.max_speed),
          tiling_(scene.bounds, scene.environments, scene.spacing, scene.gap),
          system_(tiling_.SystemBounds(), scene.spacing),
          solids_shape_(scene.solids), inlets_(getInlets(scene), scene.spacing),
          liquid_shape_(scene.fluid, solids_shape_, inlets_, scene.bounds),
          fluid_(system_, makeShared<EnvironmentShape>(tiling_, liquid_shape_)),
          solids_(system_, makeShared<EnvironmentShape>(tiling_, solids_shape_)),
          environments_(system_, tiling_),
          inner_(withMaterial(fluid_)),
          contact_(fluid_, withNormal(solids_)),
          fluid_cells_(fluid_), solid_cells_(solids_), update_relation_(inner_, contact_), sort_(fluid_),
          gravity_(fluid_, environments_, scene.gravity), setup_(fluid_), update_position_(fluid_),
          dynamics_(createDynamics()), summation_(inner_, contact_),
          regularization_(fluid_),
          advection_dt_(fluid_, ReferenceSpeed()), acoustic_dt_(fluid_, AcousticCFL()),
          energies_(environments_, fluid_, environments_), maximum_speeds_(environments_, fluid_, "Velocity"),
          average_positions_(environments_, fluid_, "Position"),
          motion_(environments_, solids_, Centers(), [&](const Vecd &position)
                  { return solids_shape_.findSolid(position); })
    {
        if (scene_.is_granular)
            setInitialStress();
        bool is_any_free = false;
        for (size_t n = 0; n != scene_.solids.size(); ++n)
        {
            if (scene_.solids[n].density > 0.0)
            {
                is_any_free = scene_.has_forces = true;
                motion_.setFree(n, motion_.computeMassProperties(n, scene_.solids[n].density));
                if (scene_.solids[n].is_moving)
                    motion_.setDriven(n, scene_.solids[n].center, scene_.solids[n].max_force, scene_.solids[n].max_torque);
            }
        }
        setupJoints();
        if (scene_.has_forces)
            forces_ = makeUnique<Forces>(solids_, fluid_, motion_, *dynamics_);
        if (is_any_free)
        {
            contact_force_ = makeUnique<EnvironmentContactCK<Policy>>(motion_, scene_.density, sound_speed_, scene_.friction);
            total_contact_force_ = makeUnique<EnvironmentForceCK<Policy>>(
                motion_, StdVec<std::string>{"ContactForce"}, "Contact", true);
        }
        for (const SolidDescription &solid : scene_.solids)
            is_any_moving_ = is_any_moving_ || solid.is_moving || solid.density > 0.0;
        setupBodyData(fluid_data_, fluid_);
        setupBodyData(solids_data_, solids_);
        if (!scene_.inlets.empty() || !scene_.outlets.empty())
        {
            flow_ = makeUnique<EnvironmentFlowCK<Policy>>(
                environments_, fluid_, inlets_, scene_.outlets, scene_.bounds, sound_speed_);
            flow_->partition();
            flow_->guideVelocity();
        }
        reference_acoustic_dt_ = AcousticCFL() * fluid_.getSPHAdaptation().MinimumSmoothingLength() / sound_speed_;
        gravity_.exec();
        solid_cells_.exec();
        update();
        saveState();
    };

    /** Smaller for a granular material, in which waves are faster because of the shear stiffness. */
    Real AcousticCFL() const { return scene_.is_granular ? Real(0.4) : Real(0.6); };

    Real ReferenceSpeed()
    {
        Real viscous_speed = scene_.viscosity / scene_.density / fluid_.getSPHAdaptation().MinimumSmoothingLength();
        return SMAX(scene_.max_speed, viscous_speed);
    };

    void setupJoints()
    {
        auto find_solid = [&](const std::string &name)
        {
            for (UnsignedInt n = 0; n != scene_.solids.size(); ++n)
                if (scene_.solids[n].name == name)
                    return n;
            return MaxUnsignedInt;
        };
        StdVec<EnvironmentJoint> joints;
        for (const JointDescription &joint : scene_.joints)
        {
            EnvironmentJointType type = joint.type == "hinge"    ? EnvironmentJointType::Hinge
                                        : joint.type == "slider" ? EnvironmentJointType::Slider
                                        : joint.type == "ball"   ? EnvironmentJointType::Ball
                                                                 : EnvironmentJointType::Fixed;
            joints.push_back({type, find_solid(joint.child), find_solid(joint.parent),
                              joint.position, joint.axis.normalized(), joint.damping});
        }
        if (!joints.empty())
            motion_.setJoints(joints);
    };

    void setupBodyData(BodyData &data, SPHBody &body)
    {
        data.particles_ = &body.getBaseParticles();
        UnsignedInt total = data.particles_->TotalRealParticles();
        UnsignedInt number = environments_.NumberOfEnvironments();
        data.particles_per_environment_ = total / number;
        data.dv_place_ = makeUnique<DiscreteVariable<UnsignedInt>>("PlaceInEnvironment", total);
        UnsignedInt *environment_id = environments_.dvEnvironmentID(*data.particles_)->Data();
        StdVec<UnsignedInt> counters(number, 0);
        for (UnsignedInt i = 0; i != total; ++i) // the original IDs are still the indexes
        {
            UnsignedInt k = environment_id[i];
            data.dv_place_->Data()[i] = k * data.particles_per_environment_ + counters[k]++;
        }
        for (UnsignedInt counter : counters)
        {
            if (counter != data.particles_per_environment_)
            {
                throw SPHError(__FILE__, __LINE__) << "the environments have different numbers of particles in '"
                                                   << body.Name() << "', a surface may be just at the center of a lattice cell";
            }
        }
    };

    BodyData &getBodyData(const std::string &body)
    {
        if (body == "fluid")
            return fluid_data_;
        if (body == "solids")
            return solids_data_;
        throw SPHError(__FILE__, __LINE__) << "there is no body '" << body << "', but 'fluid' and 'solids'";
    };

    void update()
    {
        if (is_any_moving_)
            solid_cells_.exec();
        fluid_cells_.exec();
        update_relation_.exec();
        if (forces_)
            forces_->update_relation_.exec();
        if (contact_force_)
            contact_force_->updateConfiguration();
        is_changed_ = false;
    };

    /** All liquid has been removed. */
    bool isEmpty() { return fluid_.getBaseParticles().TotalRealParticles() == 0; };

    void checkDivergence()
    {
        StdVec<UnsignedInt> diverged;
        StdVec<Indexed<Real>> speeds = maximum_speeds_.exec();
        for (UnsignedInt k = 0; k != speeds.size(); ++k)
        {
            if (!(speeds[k].first <= sound_speed_)) // also if it is not a number
                diverged.push_back(k);
        }
        if (!diverged.empty())
        {
            is_changed_ = true;
            system_.svPhysicalTime().setValue(Real(time_));
            throw DivergenceError(diverged);
        }
    };

    /** Equal parts of the interval, not longer than the limit. */
    static double divide(double interval, Real limit, bool &is_last)
    {
        double parts = std::ceil(interval / double(limit) * (1.0 - 1.0e-6));
        is_last = parts <= 1.0;
        return is_last ? interval : interval / parts;
    };

    void step(double duration)
    {
        if (!(duration > 0.0) || !std::isfinite(duration))
        {
            throw SPHError(__FILE__, __LINE__) << "the duration has to be positive, but is " << duration;
        }
        if (is_changed_)
            update();
        gravity_.exec();
        if (flow_)
            flow_->guideVelocity(); // the speed may have been changed
        if (forces_)
            forces_->total_->startAverage();
        if (total_contact_force_)
            total_contact_force_->startAverage();
        motion_.startAverage();

        bool is_last = false;
        for (double remaining = duration; !is_last;)
        {
            summation_.exec();
            regularization_.exec();
            setup_.exec();
            double advection_dt = divide(remaining, isEmpty() ? reference_acoustic_dt_ : advection_dt_.exec(), is_last);
            remaining -= advection_dt;
            dynamics_->beforeAcousticSteps();
            if (forces_)
                dynamics_->advectionForces();

            bool is_last_acoustic = false;
            for (double relaxation = advection_dt; !is_last_acoustic;)
            {
                Real limit = isEmpty() ? reference_acoustic_dt_ : acoustic_dt_.exec();
                if (!(limit > Real(0.05) * reference_acoustic_dt_))
                {
                    checkDivergence();
                    throw SPHError(__FILE__, __LINE__) << "the time step " << limit << " is too small, compared to "
                                                       << reference_acoustic_dt_ << " for a liquid at rest";
                }
                double dt = divide(relaxation, limit, is_last_acoustic);
                relaxation -= dt;
                dynamics_->firstHalf(Real(dt));
                if (flow_)
                    flow_->guideVelocity();
                if (is_any_moving_)
                    motion_.exec(Real(dt));
                dynamics_->secondHalf(Real(dt));
                if (forces_)
                {
                    dynamics_->acousticForces(Real(dt));
                    forces_->total_->exec(Real(dt));
                }
                if (contact_force_)
                {
                    contact_force_->exec(Real(dt));
                    total_contact_force_->exec(Real(dt));
                }
                time_ += dt;
                ++acoustic_steps_;
            }
            update_position_.exec();
            if (flow_ && flow_->exec(Real(advection_dt)))
                gravity_.exec(); // for the new particles
            if (++advection_steps_ % 100 == 0)
                sort_.exec();
            update();
        }
        if (forces_)
            forces_->total_->finishAverage();
        if (total_contact_force_)
            total_contact_force_->finishAverage();
        motion_.finishAverage();
        system_.svPhysicalTime().setValue(Real(time_));
        checkDivergence();
        synchronize(); // the data may be used by other libraries
    };

    size_t saveState()
    {
        states_.push_back(makeUnique<EnvironmentState<Policy>>(environments_));
        states_.back()->save();
        return states_.size() - 1;
    };

    EnvironmentState<Policy> &getState(size_t state)
    {
        if (state >= states_.size())
        {
            throw SPHError(__FILE__, __LINE__) << "there is no state " << state << ", the number of states is " << states_.size();
        }
        return *states_[state];
    };

    /** Call the function with the variable of the given name and a supported type. */
    template <class FunctionType>
    DataDescription findVariable(DiscreteVariables &variables, const std::string &name, const FunctionType &function)
    {
        DataDescription view;
        auto search = [&](auto &typed_variables)
        {
            using DataType = typename std::remove_pointer_t<
                typename std::decay_t<decltype(typed_variables)>::value_type>::ContainedDataType;
            if constexpr (ArrayType<DataType>::is_supported)
            {
                for (DiscreteVariable<DataType> *variable : typed_variables)
                {
                    if (variable->Name() == name)
                        view = function(*variable);
                }
            }
        };
        std::apply([&](auto &...typed_variables)
                   { (search(typed_variables), ...); }, variables);
        if (view.data == nullptr)
        {
            throw SPHError(__FILE__, __LINE__) << "there is no variable '" << name << "'";
        }
        synchronize(); // the data may be used by other libraries
        return view;
    };

    DataDescription particleData(const std::string &body, const std::string &name)
    {
        BodyData &data = getBodyData(body);
        return findVariable(data.particles_->AllDiscreteVariables(), name, [&](auto &variable)
                            {
                                checkParticleVariable(data, variable);
                                return getView(variable, {std::int64_t(data.particles_->TotalRealParticles())}); });
    };

    template <typename DataType>
    void checkParticleVariable(BodyData &data, DiscreteVariable<DataType> &variable)
    {
        if (variable.getTotalSize() != data.particles_->ParticlesBound())
        {
            throw SPHError(__FILE__, __LINE__) << "'" << variable.Name() << "' does not have one value for each particle";
        }
    };

    DataDescription orderedParticleData(const std::string &body, const std::string &name)
    {
        BodyData &data = getBodyData(body);
        return findVariable(data.particles_->AllDiscreteVariables(), name, [&](auto &variable)
                            {
                                checkParticleVariable(data, variable);
                                return order(data, variable); });
    };

    template <typename DataType>
    DataDescription order(BodyData &data, DiscreteVariable<DataType> &variable)
    {
        UnsignedInt total = data.particles_per_environment_ * environments_.NumberOfEnvironments();
        DiscreteVariable<DataType> *ordered = registerVariable<DiscreteVariable, DataType>(
            data.ordered_, data.ordered_ptrs_, variable.Name(), total);
        DataType *source = variable.DelegatedData(Policy{});
        DataType *target = ordered->DelegatedData(Policy{});
        UnsignedInt *place = data.dv_place_->DelegatedData(Policy{});
        UnsignedInt *original_id =
            data.particles_->template getVariableByName<UnsignedInt>("OriginalID")->DelegatedData(Policy{});
        if constexpr (std::is_same_v<DataType, Vecd>)
        {
            if (variable.Name() == "Position" || variable.Name() == "InitialPosition")
            {
                UnsignedInt *environment_id = environments_.dvEnvironmentID(*data.particles_)->DelegatedData(Policy{});
                Vecd *origin = environments_.dvOrigin()->DelegatedData(Policy{});
                generic_for(Policy{}, IndexRange(0, total), [=](size_t i)
                            { target[place[original_id[i]]] = source[i] - origin[environment_id[i]]; });
                return getView(*ordered, {std::int64_t(environments_.NumberOfEnvironments()), std::int64_t(data.particles_per_environment_)});
            }
        }
        const UnsignedInt active = std::is_same_v<DataType, UnsignedInt> ? total : data.particles_->TotalRealParticles();
        const DataType zero = ZeroData<DataType>::value;
        generic_for(Policy{}, IndexRange(0, total), [=](size_t i)
                    { target[place[original_id[i]]] = i < active ? source[i] : zero; });
        return getView(*ordered, {std::int64_t(environments_.NumberOfEnvironments()), std::int64_t(data.particles_per_environment_)});
    };

    DataDescription environmentData(const std::string &name)
    {
        std::int64_t number = environments_.NumberOfEnvironments();
        if (name == "Origin" || name == "Gravity")
        {
            DataDescription view = getView(name == "Origin" ? *environments_.dvOrigin() : *gravity_.dvGravity(), {number});
            synchronize();
            return view;
        }
        const std::string prefix = name.rfind("Inlet", 0) == 0 ? "" : solids_.Name();
        return findVariable(environments_.AllVariables(), prefix + name, [&](auto &variable)
                            { return getView(variable, {number, std::int64_t(variable.getWidth())}); });
    };

    void writeVtp(const std::string &folder)
    {
        system_.getIOEnvironment().resetOutputFolder(folder);
        if (!recording_)
        {
            recording_ = makeUnique<BodyStatesRecordingToVtpCK<Policy>>(system_);
            recording_->addToWrite<Vecd>(fluid_, "Velocity");
            recording_->addToWrite<Real>(fluid_, "Pressure");
        }
        recording_->writeToFile();
    };
};
//=================================================================================================//
FluidEnvironments::FluidEnvironments(const SceneDescription &scene)
    : implementation_(std::make_unique<Implementation>(scene)) {}
//=================================================================================================//
FluidEnvironments::~FluidEnvironments() = default;
//=================================================================================================//
void FluidEnvironments::step(double duration) { implementation_->step(duration); }
//=================================================================================================//
void FluidEnvironments::update()
{
    implementation_->update();
    synchronize();
}
//=================================================================================================//
size_t FluidEnvironments::saveState()
{
    size_t state = implementation_->saveState();
    synchronize();
    return state;
}
//=================================================================================================//
void FluidEnvironments::overwriteState(size_t state)
{
    implementation_->getState(state).save();
    synchronize();
}
//=================================================================================================//
void FluidEnvironments::restore(const StdVec<UnsignedInt> &environments, size_t state)
{
    implementation_->getState(state).restore(environments);
    if (implementation_->flow_)
        implementation_->flow_->partition();
    implementation_->update();
    synchronize();
}
//=================================================================================================//
DataDescription FluidEnvironments::particleData(const std::string &body, const std::string &name)
{
    return implementation_->particleData(body, name);
}
//=================================================================================================//
StdVec<std::string> FluidEnvironments::particleDataNames(const std::string &body)
{
    StdVec<std::string> names;
    BaseParticles &particles = *implementation_->getBodyData(body).particles_;
    auto collect = [&](auto &typed_variables)
    {
        using DataType = typename std::remove_pointer_t<
            typename std::decay_t<decltype(typed_variables)>::value_type>::ContainedDataType;
        for (auto *variable : typed_variables)
        {
            if (ArrayType<DataType>::is_supported && variable->getTotalSize() == particles.ParticlesBound())
                names.push_back(variable->Name());
        }
    };
    std::apply([&](auto &...typed_variables)
               { (collect(typed_variables), ...); }, particles.AllDiscreteVariables());
    std::sort(names.begin(), names.end());
    return names;
}
//=================================================================================================//
DataDescription FluidEnvironments::orderedParticleData(const std::string &body, const std::string &name)
{
    return implementation_->orderedParticleData(body, name);
}
//=================================================================================================//
DataDescription FluidEnvironments::environmentData(const std::string &name) { return implementation_->environmentData(name); }
//=================================================================================================//
StdVec<Real> FluidEnvironments::mechanicalEnergies() { return implementation_->energies_.exec(); }
//=================================================================================================//
StdVec<Real> FluidEnvironments::maximumSpeeds()
{
    StdVec<Real> speeds;
    for (auto &speed : implementation_->maximum_speeds_.exec())
        speeds.push_back(speed.first);
    return speeds;
}
//=================================================================================================//
StdVec<Vecd> FluidEnvironments::averagePositions()
{
    StdVec<Vecd> positions = implementation_->average_positions_.exec();
    for (UnsignedInt k = 0; k != positions.size(); ++k)
        positions[k] -= implementation_->tiling_.Offset(k);
    return positions;
}
//=================================================================================================//
StdVec<Real> FluidEnvironments::environmentTimes()
{
    StdVec<Real> times;
    for (UnsignedInt k = 0; k != environments(); ++k)
        times.push_back(implementation_->environments_.EnvironmentTime(k));
    return times;
}
//=================================================================================================//
double FluidEnvironments::time() const { return implementation_->time_; }
//=================================================================================================//
Real FluidEnvironments::spacing() const { return implementation_->scene_.spacing; }
//=================================================================================================//
Real FluidEnvironments::soundSpeed() const { return implementation_->sound_speed_; }
//=================================================================================================//
size_t FluidEnvironments::advectionSteps() const { return implementation_->advection_steps_; }
//=================================================================================================//
size_t FluidEnvironments::acousticSteps() const { return implementation_->acoustic_steps_; }
//=================================================================================================//
UnsignedInt FluidEnvironments::environments() const { return implementation_->tiling_.NumberOfEnvironments(); }
//=================================================================================================//
UnsignedInt FluidEnvironments::particles(const std::string &body) const
{
    return implementation_->getBodyData(body).particles_per_environment_;
}
//=================================================================================================//
Real FluidEnvironments::inletArea(UnsignedInt inlet) const { return implementation_->inlets_.Area(inlet); }
//=================================================================================================//
const StdVec<SolidDescription> &FluidEnvironments::solids() const { return implementation_->scene_.solids; }
//=================================================================================================//
void FluidEnvironments::writeVtp(const std::string &folder) { implementation_->writeVtp(folder); }
//=================================================================================================//
} // namespace SPH
