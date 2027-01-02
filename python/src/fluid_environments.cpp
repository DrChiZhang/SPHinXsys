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
/** The liquid fills its shape without the parts occupied by solids, the soft body and the nozzles of inlets. Can be empty. */
class LiquidShape : public Shape
{
    SharedPtr<Shape> shape_, soft_shape_;
    SolidsShape &solids_;
    const EnvironmentInlets &inlets_;
    BoundingBoxd scene_bounds_;

  public:
    LiquidShape(SharedPtr<Shape> shape, SharedPtr<Shape> soft_shape, SolidsShape &solids, const EnvironmentInlets &inlets,
                const BoundingBoxd &scene_bounds)
        : Shape("Fluid"), shape_(shape), soft_shape_(soft_shape), solids_(solids), inlets_(inlets), scene_bounds_(scene_bounds) {};
    virtual ~LiquidShape() {};

    virtual bool checkContain(const Vecd &probe_point, bool BOUNDARY_INCLUDED = true) override
    {
        return shape_ && shape_->checkContain(probe_point) && !solids_.checkContain(probe_point) &&
               !(soft_shape_ && soft_shape_->checkContain(probe_point)) && !inlets_.isInNozzle(probe_point);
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
    require(scene.fluid != nullptr || !scene.inlets.empty() || scene.soft_body.shape != nullptr,
            "the scene has no fluid, granular material or soft body");
    if (const SoftBodyDescription &soft = scene.soft_body; soft.shape != nullptr)
    {
        require(!scene.is_granular, "a soft body together with a granular material is not supported yet");
        require(soft.density > 0.0 && soft.youngs_modulus > 0.0, "the density and Young's modulus of the soft body have to be positive");
        require(soft.poisson_ratio >= 0.0 && soft.poisson_ratio < 0.5, "the Poisson ratio has to be between 0 and 0.5");
        require(soft.friction >= 0.0, "the friction must not be negative");
        require(soft.damping >= 0.0 && soft.damping <= 1.0, "the damping has to be between 0 and 1");
    }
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
    virtual StdVec<std::string> defineForces(Contact<> &solids_contact, EnvironmentMotionCK<Policy> &motion) = 0;
    virtual void acousticForces(Real dt) = 0;
    virtual void advectionForces() {};
    /** Of the soft body, in addition to the solids. */
    virtual void addContact(Contact<> &soft_contact) = 0;
};
//=================================================================================================//
class LiquidDynamics : public MaterialDynamics
{
    bool is_viscous_;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep1stHalfWithWallRiemannCK> first_half_;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep2ndHalfWithWallRiemannCK> second_half_;
    InteractionDynamicsCK<Policy, fluid_dynamics::FreeSurfaceIndicationComplexSpatialTemporalCK> indicator_;
    UniquePtr<InteractionDynamicsCK<Policy, fluid_dynamics::ViscousForceWithWallCK>> viscous_force_;
    UniquePtr<InteractionDynamicsCK<Policy, EnvironmentPressureForceCK<Contact<RigidSurface>>>> pressure_force_on_solids_;
    UniquePtr<InteractionDynamicsCK<Policy, FSI::ViscousForceFromFluid<Contact<WithUpdate, Viscosity, NoKernelCorrectionCK>>>>
        viscous_force_on_solids_;

  public:
    LiquidDynamics(Inner<> &inner, Contact<> &contact, bool is_viscous)
        : is_viscous_(is_viscous), first_half_(inner, contact), second_half_(inner, contact), indicator_(inner, contact)
    {
        if (is_viscous)
            viscous_force_ = makeUnique<typename decltype(viscous_force_)::element_type>(inner, contact);
    };
    virtual void addContact(Contact<> &soft_contact) override
    {
        first_half_.addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(soft_contact);
        second_half_.addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(soft_contact);
        indicator_.addPostContactInteraction(soft_contact);
        if (viscous_force_)
            viscous_force_->addPostContactInteraction<Wall, Viscosity, NoKernelCorrectionCK>(soft_contact);
    };
    virtual void beforeAcousticSteps() override
    {
        indicator_.exec();
        if (viscous_force_)
            viscous_force_->exec();
    };
    virtual void firstHalf(Real dt) override { first_half_.exec(dt); };
    virtual void secondHalf(Real dt) override { second_half_.exec(dt); };
    virtual StdVec<std::string> defineForces(Contact<> &solids_contact, EnvironmentMotionCK<Policy> &motion) override
    {
        pressure_force_on_solids_ = makeUnique<typename decltype(pressure_force_on_solids_)::element_type>(solids_contact, RigidSurface(motion));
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
    virtual void addContact(Contact<> &soft_contact) override
    {
        throw SPHError(__FILE__, __LINE__) << "there is no contact of a granular material with a soft body";
    };
    virtual void firstHalf(Real dt) override
    {
        stress_diffusion_.exec();
        first_half_.exec(dt);
    };
    virtual void secondHalf(Real dt) override { second_half_.exec(dt); };
    virtual StdVec<std::string> defineForces(Contact<> &solids_contact, EnvironmentMotionCK<Policy> &motion) override
    {
        force_on_solids_ = makeUnique<typename decltype(force_on_solids_)::element_type>(solids_contact);
        return {"ForceFromGranular"};
    };
    virtual void acousticForces(Real dt) override { force_on_solids_->exec(dt); };
};
//=================================================================================================//
/** An elastic body with large deformation, in total Lagrangian formulation. */
class SoftBodyDynamics
{
    using Material = NeoHookeanSolid;
    static constexpr Real acoustic_cfl_ = 0.5;
    static constexpr size_t steps_between_corrections_ = 20; /**< of the deformation gradient */
    size_t steps_ = 0;

    SolidBody &withParticles(SolidBody &body, Environments &environments, const EnvironmentTiling &tiling,
                             SolidsShape &solids_shape, const SoftBodyDescription &description)
    {
        body.defineMatterMaterial<Material>(description.density, description.youngs_modulus, description.poisson_ratio);
        body.generateParticles<BaseParticles, Lattice>();
        BaseParticles &particles = body.getBaseParticles();
        if (particles.TotalRealParticles() == 0)
            throw SPHError(__FILE__, __LINE__) << "there is no particle in the soft body, the shape may be smaller than the spacing";
        environments.addBody(body);
        StateDynamics<ParallelPolicy, NormalFromBodyShapeCK>(body).exec();

        dv_is_fixed_ = particles.registerDiscreteVariable<UnsignedInt>("Fixed", particles.ParticlesBound());
        particles.addEvolvingVariable<UnsignedInt>("Fixed");
        UnsignedInt *environment_id = environments.dvEnvironmentID(particles)->Data();
        Vecd *pos = particles.getVariableByName<Vecd>("Position")->Data();
        for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
        {
            const Vecd position = tiling.LocalPosition(pos[i], environment_id[i]);
            if (solids_shape.checkContain(position))
                throw SPHError(__FILE__, __LINE__) << "the soft body overlaps with a solid at (" << position.transpose() << ")";
            dv_is_fixed_->Data()[i] = description.fixed && description.fixed->checkContain(position) ? 1 : 0;
            is_any_fixed_ = is_any_fixed_ || dv_is_fixed_->Data()[i] != 0;
        }
        return body;
    };

  public:
    DiscreteVariable<UnsignedInt> *dv_is_fixed_ = nullptr;
    bool is_any_fixed_ = false;
    Real friction_;
    SolidBody body_;
    Inner<> inner_;
    InteractionDynamicsCK<Policy, LinearCorrectionMatrix<Inner<WithUpdate>>> correction_matrix_;
    InteractionDynamicsCK<Policy, solid_dynamics::StructureIntegration1stHalf<Inner<OneLevel, Material, NoKernelCorrectionCK>>> first_half_;
    InteractionDynamicsCK<Policy, solid_dynamics::StructureIntegration2ndHalf<Inner<OneLevel>>> second_half_;
    EnvironmentDisplacementCK<Policy> displacement_;
    InteractionDynamicsCK<Policy, EnvironmentDeformationCK<Inner<>>> deformation_;
    StateDynamics<Policy, EnvironmentGravityForceCK> gravity_;
    UpdateCellLinkedList<Policy, RealBody> cells_;
    StateDynamics<Policy, solid_dynamics::UpdateElasticNormalDirectionCK> normal_;
    ReduceDynamicsCK<Policy, solid_dynamics::AcousticTimeStepCK> acoustic_dt_;
    EnvironmentReduceCK<Policy, MaximumNorm<Vecd>> maximum_speeds_;
    EnvironmentReduceCK<Policy, QuantityAverage<Vecd>> average_positions_;
    UniquePtr<EnvironmentSoftContactCK<Policy>> contact_;

    SoftBodyDynamics(SPHSystem &system, Environments &environments, const EnvironmentTiling &tiling,
                     SolidsShape &solids_shape, const SoftBodyDescription &description, const Vecd &gravity)
        : friction_(description.friction),
          body_(system, makeShared<EnvironmentShape>(tiling, *description.shape), "Soft"),
          inner_(withParticles(body_, environments, tiling, solids_shape, description), ConfigType::Lagrangian),
          correction_matrix_(inner_), first_half_(inner_, description.damping), second_half_(inner_),
          displacement_(body_, environments), deformation_(inner_), gravity_(body_, environments, gravity), cells_(body_), normal_(body_), acoustic_dt_(body_, acoustic_cfl_),
          maximum_speeds_(environments, body_, "Velocity"), average_positions_(environments, body_, "Position")
    {
        // the neighbors and the correction are those of the initial configuration
        cells_.exec();
        UpdateRelation<Policy, Inner<>>(inner_).exec();
        correction_matrix_.exec();
    };

    /** The surface which the liquid touches, before its neighbors are searched. */
    void updateSurface()
    {
        cells_.exec();
        normal_.exec();
    };

    Real Density() { return DynamicCast<Material>(this, body_.getMatterMaterial()).ReferenceDensity(); };
    Real SoundSpeed() { return DynamicCast<Material>(this, body_.getMatterMaterial()).ReferenceSoundSpeed(); };
    Real ReferenceTimeStep() { return acoustic_cfl_ * body_.getSPHAdaptation().MinimumSmoothingLength() / SoundSpeed(); };

    void defineContact(EnvironmentMotionCK<Policy> &motion, const StdVec<Shape *> &shapes, bool is_added)
    {
        contact_ = makeUnique<EnvironmentSoftContactCK<Policy>>(body_, motion, shapes, friction_, is_added);
    };

    /** So that a simulation after a reset is the same as before. */
    void startSteps() { steps_ = 0; };

    void firstHalf(Real dt)
    {
        displacement_.addHalfStep(dt);
        first_half_.exec(dt);
        if (!is_any_fixed_)
            return;
        UnsignedInt *is_fixed = dv_is_fixed_->DelegatedData(Policy{});
        Vecd *vel = body_.getBaseParticles().getVariableByName<Vecd>("Velocity")->DelegatedData(Policy{});
        generic_for(Policy{}, IndexRange(0, body_.getBaseParticles().TotalRealParticles()), [=](size_t i)
                    {
                        if (is_fixed[i] != 0)
                            vel[i] = Vecd::Zero(); });
    };

    void secondHalf(Real dt)
    {
        second_half_.exec(dt);
        displacement_.finishStep(dt);
        if (++steps_ % steps_between_corrections_ == 0)
        {
            displacement_.mergeIncrement();
            deformation_.exec();
        }
    };
};
} // namespace
//=================================================================================================//
/** The contact of the liquid with the soft body, in both directions. */
class LiquidSoftCoupling
{
    SolidBody &soft_;
    Contact<> contact_of_liquid_, contact_of_soft_;
    UpdateRelation<Policy, Contact<>> update_contact_of_liquid_, update_contact_of_soft_;
    UniquePtr<InteractionDynamicsCK<Policy, EnvironmentPressureForceCK<Contact<DeformedSurface>>>> pressure_force_;
    UniquePtr<StateDynamics<Policy, EnvironmentAppliedForceCK>> applied_force_;
    UniquePtr<InteractionDynamicsCK<Policy, FSI::ViscousForceFromFluid<Contact<WithUpdate, Viscosity, NoKernelCorrectionCK>>>>
        viscous_force_;
    DiscreteVariable<Vecd> *dv_vel_, *dv_vel_ave_, *dv_acc_ave_, *dv_previous_vel_;

    DiscreteVariable<Vecd> *registerVariable(const std::string &name)
    {
        BaseParticles &particles = soft_.getBaseParticles();
        DiscreteVariable<Vecd> *variable = particles.registerStateVariable<Vecd>(name, Vecd(Vecd::Zero()));
        particles.addEvolvingVariable<Vecd>(name);
        return variable;
    };

  public:
    LiquidSoftCoupling(FluidBody &liquid, SolidBody &soft, Environments &environments, bool is_viscous)
        : soft_(soft), contact_of_liquid_(liquid, soft), contact_of_soft_(soft, liquid),
          update_contact_of_liquid_(contact_of_liquid_), update_contact_of_soft_(contact_of_soft_),
          dv_vel_(soft.getBaseParticles().getVariableByName<Vecd>("Velocity")),
          dv_vel_ave_(registerVariable("AverageVelocity")), dv_acc_ave_(registerVariable("AverageAcceleration")),
          dv_previous_vel_(registerVariable("PreviousVelocity"))
    {
        pressure_force_ = makeUnique<typename decltype(pressure_force_)::element_type>(
            contact_of_soft_, DeformedSurface(soft, environments));
        applied_force_ = makeUnique<StateDynamics<Policy, EnvironmentAppliedForceCK>>(soft);
        if (is_viscous)
            viscous_force_ = makeUnique<typename decltype(viscous_force_)::element_type>(contact_of_soft_);
    };

    Contact<> &contactOfLiquid() { return contact_of_liquid_; };

    void updateConfiguration()
    {
        update_contact_of_liquid_.exec();
        update_contact_of_soft_.exec();
    };

    /** For the liquid, the soft body is a wall moving with its current velocity. */
    void updateVelocity()
    {
        Vecd *vel = dv_vel_->DelegatedData(Policy{});
        Vecd *vel_ave = dv_vel_ave_->DelegatedData(Policy{});
        generic_for(Policy{}, IndexRange(0, soft_.getBaseParticles().TotalRealParticles()), [=](size_t i)
                    { vel_ave[i] = vel[i]; });
    };

    /** The acceleration is the mean one in the last advection step, without the noise of the acoustic steps. */
    void updateAcceleration(Real advection_dt)
    {
        Vecd *vel = dv_vel_->DelegatedData(Policy{});
        Vecd *previous = dv_previous_vel_->DelegatedData(Policy{});
        Vecd *acc_ave = dv_acc_ave_->DelegatedData(Policy{});
        generic_for(Policy{}, IndexRange(0, soft_.getBaseParticles().TotalRealParticles()), [=](size_t i)
                    {
                        acc_ave[i] = (vel[i] - previous[i]) / advection_dt;
                        previous[i] = vel[i]; });
    };

    /** To be balanced before it is applied. */
    void acousticForce(Real dt) { pressure_force_->exec(dt); };
    void applyForce() { applied_force_->exec(); };
    void advectionForce()
    {
        if (viscous_force_)
            viscous_force_->exec();
    };
};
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
    SolidBody solids_;
    Environments environments_;
    UpdateCellLinkedList<Policy, RealBody> solid_cells_;
    EnvironmentMotionCK<Policy> motion_;
    struct Medium /**< the liquid or the granular material */
    {
        LiquidShape shape_;
        FluidBody fluid_;
        Inner<> inner_;
        Contact<> contact_;
        UpdateCellLinkedList<Policy, RealBody> fluid_cells_;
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

        explicit Medium(Implementation &owner)
            : shape_(owner.scene_.fluid, owner.scene_.soft_body.shape, owner.solids_shape_, owner.inlets_, owner.scene_.bounds),
              fluid_(owner.system_, makeShared<EnvironmentShape>(owner.tiling_, shape_)),
              inner_(owner.withMaterial(fluid_)), contact_(fluid_, owner.solids_),
              fluid_cells_(fluid_), update_relation_(inner_, contact_), sort_(fluid_),
              gravity_(fluid_, owner.environments_, owner.scene_.gravity), setup_(fluid_), update_position_(fluid_),
              dynamics_(owner.createDynamics(inner_, contact_)), summation_(inner_, contact_), regularization_(fluid_),
              advection_dt_(fluid_, owner.ReferenceSpeed(fluid_)), acoustic_dt_(fluid_, owner.AcousticCFL()),
              energies_(owner.environments_, fluid_, owner.environments_),
              maximum_speeds_(owner.environments_, fluid_, "Velocity"),
              average_positions_(owner.environments_, fluid_, "Position") {};

        /** All of it has been removed. */
        bool isEmpty() { return fluid_.getBaseParticles().TotalRealParticles() == 0; };
    };
    UniquePtr<Medium> medium_;
    UniquePtr<SoftBodyDynamics> soft_;
    UniquePtr<LiquidSoftCoupling> liquid_soft_;
    struct Forces /**< of the material on the solids */
    {
        Contact<> contact_;
        UpdateRelation<Policy, Contact<>> update_relation_;
        UniquePtr<EnvironmentForceCK<Policy>> total_;

        Forces(SolidBody &solids, FluidBody &fluid, EnvironmentMotionCK<Policy> &motion, MaterialDynamics &dynamics)
            : contact_(solids, fluid), update_relation_(contact_),
              total_(makeUnique<EnvironmentForceCK<Policy>>(motion, dynamics.defineForces(contact_, motion))) {};
    };
    UniquePtr<Forces> forces_; /**< also with a soft body in a liquid, for the balance */
    UniquePtr<EnvironmentForceBalanceCK<Policy>> force_balance_;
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
    BodyData fluid_data_, solids_data_, soft_data_;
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

    UniquePtr<MaterialDynamics> createDynamics(Inner<> &inner, Contact<> &contact)
    {
        if (scene_.is_granular)
            return makeUnique<GranularDynamics>(inner, contact);
        return makeUnique<LiquidDynamics>(inner, contact, scene_.viscosity > 0.0);
    };

    /** That of a granular material at rest, which increases with the depth below the surface of the initial shape. */
    void setInitialStress()
    {
        BaseParticles &particles = medium_->fluid_.getBaseParticles();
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
            while (medium_->shape_.checkContain(position - depth * direction))
                depth += interval;
            stress[i] = -scene_.density * gravity * (depth - Real(0.5) * interval) * ratio;
        }
    };

    explicit Implementation(const SceneDescription &scene)
        : scene_(checkScene(scene)), sound_speed_(Real(10) * scene.max_speed),
          tiling_(scene.bounds, scene.environments, scene.spacing, scene.gap),
          system_(tiling_.SystemBounds(), scene.spacing),
          solids_shape_(scene.solids), inlets_(getInlets(scene), scene.spacing),
          solids_(system_, makeShared<EnvironmentShape>(tiling_, solids_shape_)),
          environments_(system_, tiling_), solid_cells_(withNormal(solids_)),
          motion_(environments_, solids_, Centers(), [&](const Vecd &position)
                  { return solids_shape_.findSolid(position); })
    {
        if (scene_.fluid || !scene_.inlets.empty())
            medium_ = makeUnique<Medium>(*this);
        if (scene_.is_granular)
            setInitialStress();
        if (scene_.soft_body.shape)
            soft_ = makeUnique<SoftBodyDynamics>(system_, environments_, tiling_, solids_shape_, scene_.soft_body, scene_.gravity);
        if (medium_ && soft_)
        {
            liquid_soft_ = makeUnique<LiquidSoftCoupling>(medium_->fluid_, soft_->body_, environments_, scene_.viscosity > 0.0);
            medium_->dynamics_->addContact(liquid_soft_->contactOfLiquid());
            medium_->summation_.addPostContactInteraction(liquid_soft_->contactOfLiquid());
        }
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
        if ((scene_.has_forces || liquid_soft_) && medium_)
            forces_ = makeUnique<Forces>(solids_, medium_->fluid_, motion_, *medium_->dynamics_);
        if (forces_ && !scene_.is_granular)
        {
            StdVec<SPHBody *> bodies{&solids_};
            if (soft_)
                bodies.push_back(&soft_->body_);
            force_balance_ = makeUnique<EnvironmentForceBalanceCK<Policy>>(bodies, environments_);
        }
        if (soft_)
        {
            StdVec<Shape *> shapes;
            for (const SolidDescription &solid : scene_.solids)
                shapes.push_back(solid.shape.get());
            soft_->defineContact(motion_, shapes, forces_ != nullptr);
        }
        if (is_any_free)
        {
            contact_force_ = makeUnique<EnvironmentContactCK<Policy>>(
                motion_, medium_ ? scene_.density : soft_->Density(), medium_ ? sound_speed_ : soft_->SoundSpeed(), scene_.friction);
            total_contact_force_ = makeUnique<EnvironmentForceCK<Policy>>(
                motion_, StdVec<std::string>{"ContactForce"}, "Contact", true);
        }
        for (const SolidDescription &solid : scene_.solids)
            is_any_moving_ = is_any_moving_ || solid.is_moving || solid.density > 0.0;
        if (medium_)
            setupBodyData(fluid_data_, medium_->fluid_);
        if (soft_)
            setupBodyData(soft_data_, soft_->body_);
        setupBodyData(solids_data_, solids_);
        if (medium_ && (!scene_.inlets.empty() || !scene_.outlets.empty()))
        {
            flow_ = makeUnique<EnvironmentFlowCK<Policy>>(
                environments_, medium_->fluid_, inlets_, scene_.outlets, scene_.bounds, sound_speed_);
            flow_->partition();
            flow_->guideVelocity();
        }
        reference_acoustic_dt_ = AcousticCFL() * solids_.getSPHAdaptation().MinimumSmoothingLength() / sound_speed_;
        setGravity();
        solid_cells_.exec();
        update();
        saveState();
    };

    /** Smaller for a granular material, in which waves are faster because of the shear stiffness. */
    Real AcousticCFL() const { return scene_.is_granular ? Real(0.4) : Real(0.6); };

    void setGravity()
    {
        if (medium_)
            medium_->gravity_.exec();
        if (soft_)
            soft_->gravity_.exec();
    };

    Real ReferenceSpeed(FluidBody &fluid)
    {
        Real viscous_speed = scene_.viscosity / scene_.density / fluid.getSPHAdaptation().MinimumSmoothingLength();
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
        if (body == "fluid" && medium_)
            return fluid_data_;
        if (body == "soft" && soft_)
            return soft_data_;
        if (body == "solids")
            return solids_data_;
        throw SPHError(__FILE__, __LINE__) << "there is no body '" << body << "' in this scene";
    };

    void update()
    {
        if (is_any_moving_ && (medium_ || contact_force_))
            solid_cells_.exec();
        if (medium_)
        {
            medium_->fluid_cells_.exec();
            medium_->update_relation_.exec();
        }
        if (liquid_soft_)
        {
            soft_->updateSurface();
            liquid_soft_->updateConfiguration();
        }
        if (forces_)
            forces_->update_relation_.exec();
        if (contact_force_)
            contact_force_->updateConfiguration();
        is_changed_ = false;
    };

    StdVec<Real> maximumSpeeds(const std::string &body)
    {
        getBodyData(body); // it exists
        StdVec<Real> speeds;
        for (auto &speed : body == "soft" ? soft_->maximum_speeds_.exec() : medium_->maximum_speeds_.exec())
            speeds.push_back(speed.first);
        return speeds;
    };

    void checkDivergence()
    {
        StdVec<UnsignedInt> diverged;
        StdVec<Real> speeds = medium_ ? maximumSpeeds("fluid") : StdVec<Real>(environments_.NumberOfEnvironments(), 0.0);
        StdVec<Real> soft_speeds = soft_ ? maximumSpeeds("soft") : StdVec<Real>(speeds.size(), 0.0);
        for (UnsignedInt k = 0; k != speeds.size(); ++k)
        {
            // also if it is not a number
            if (!(speeds[k] <= sound_speed_) || !(soft_speeds[k] <= (soft_ ? soft_->SoundSpeed() : Real(1))))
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

    Real AdvectionLimit()
    {
        Real limit = MaxReal;
        if (medium_)
            limit = medium_->isEmpty() ? reference_acoustic_dt_ : medium_->advection_dt_.exec();
        else if (contact_force_) // the particles of its lists may move by a part of the spacing
            limit = Real(0.15) * scene_.spacing / scene_.max_speed;
        return limit;
    };

    Real AcousticLimit()
    {
        Real limit = MaxReal;
        if (medium_)
            limit = checkLimit(medium_->isEmpty() ? reference_acoustic_dt_ : medium_->acoustic_dt_.exec(), reference_acoustic_dt_);
        if (soft_)
            limit = SMIN(limit, checkLimit(soft_->acoustic_dt_.exec(), soft_->ReferenceTimeStep()));
        return limit;
    };

    Real checkLimit(Real limit, Real reference)
    {
        if (!(limit > Real(0.05) * reference))
        {
            checkDivergence();
            throw SPHError(__FILE__, __LINE__) << "the time step " << limit << " is too small, compared to "
                                               << reference << " for a material at rest";
        }
        return limit;
    };

    void step(double duration)
    {
        if (!(duration > 0.0) || !std::isfinite(duration))
        {
            throw SPHError(__FILE__, __LINE__) << "the duration has to be positive, but is " << duration;
        }
        if (is_changed_)
            update();
        setGravity();
        if (flow_)
            flow_->guideVelocity(); // the speed may have been changed
        if (forces_)
            forces_->total_->startAverage();
        if (total_contact_force_)
            total_contact_force_->startAverage();
        if (soft_)
        {
            soft_->startSteps();
            soft_->contact_->startAverage();
        }
        motion_.startAverage();

        bool is_last = false;
        for (double remaining = duration; !is_last;)
        {
            if (medium_)
            {
                medium_->summation_.exec();
                medium_->regularization_.exec();
                medium_->setup_.exec();
            }
            double advection_dt = divide(remaining, AdvectionLimit(), is_last);
            remaining -= advection_dt;
            if (medium_)
                medium_->dynamics_->beforeAcousticSteps();
            if (forces_)
                medium_->dynamics_->advectionForces();
            if (liquid_soft_)
                liquid_soft_->advectionForce();

            bool is_last_acoustic = false;
            for (double relaxation = advection_dt; !is_last_acoustic;)
            {
                double dt = divide(relaxation, AcousticLimit(), is_last_acoustic);
                relaxation -= dt;
                if (medium_)
                    medium_->dynamics_->firstHalf(Real(dt));
                if (soft_)
                    soft_->firstHalf(Real(dt));
                if (liquid_soft_)
                    liquid_soft_->updateVelocity();
                if (flow_)
                    flow_->guideVelocity();
                if (is_any_moving_)
                    motion_.exec(Real(dt));
                if (medium_)
                    medium_->dynamics_->secondHalf(Real(dt));
                if (soft_)
                    soft_->secondHalf(Real(dt));
                if (forces_)
                    medium_->dynamics_->acousticForces(Real(dt));
                if (liquid_soft_)
                    liquid_soft_->acousticForce(Real(dt));
                if (force_balance_)
                    force_balance_->exec();
                if (forces_)
                    forces_->total_->exec(Real(dt));
                if (liquid_soft_)
                    liquid_soft_->applyForce();
                if (soft_)
                    soft_->contact_->exec(Real(dt));
                if (contact_force_)
                {
                    contact_force_->exec(Real(dt));
                    total_contact_force_->exec(Real(dt));
                }
                time_ += dt;
                ++acoustic_steps_;
            }
            if (liquid_soft_)
                liquid_soft_->updateAcceleration(Real(advection_dt));
            if (medium_)
                medium_->update_position_.exec();
            if (flow_ && flow_->exec(Real(advection_dt)))
                medium_->gravity_.exec(); // for the new particles
            if (++advection_steps_ % 100 == 0 && medium_)
                medium_->sort_.exec();
            update();
        }
        if (soft_)
            soft_->contact_->finishAverage();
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
            DataDescription view = getView(name == "Origin" ? *environments_.dvOrigin() : *environments_.getVariableByName<Vecd>("Gravity"), {number});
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
            if (medium_)
            {
                recording_->addToWrite<Vecd>(medium_->fluid_, "Velocity");
                recording_->addToWrite<Real>(medium_->fluid_, "Pressure");
            }
            if (soft_)
                recording_->addToWrite<Vecd>(soft_->body_, "Velocity");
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
StdVec<std::string> FluidEnvironments::bodyNames() const
{
    StdVec<std::string> names{"solids"};
    if (implementation_->medium_)
        names.push_back("fluid");
    if (implementation_->soft_)
        names.push_back("soft");
    return names;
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
StdVec<Real> FluidEnvironments::mechanicalEnergies()
{
    implementation_->getBodyData("fluid"); // it exists
    return implementation_->medium_->energies_.exec();
}
//=================================================================================================//
StdVec<Real> FluidEnvironments::maximumSpeeds(const std::string &body) { return implementation_->maximumSpeeds(body); }
//=================================================================================================//
StdVec<Vecd> FluidEnvironments::averagePositions(const std::string &body)
{
    implementation_->getBodyData(body); // it exists
    StdVec<Vecd> positions = body == "soft" ? implementation_->soft_->average_positions_.exec()
                                            : implementation_->medium_->average_positions_.exec();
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
