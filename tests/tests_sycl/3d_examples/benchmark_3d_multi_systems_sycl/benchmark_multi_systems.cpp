/**
 * @file benchmark_multi_systems.cpp
 * @brief Throughput of several 3D dambreak systems on one device.
 * @details usage: benchmark_3d_multi_systems_sycl [spacing] [number of systems] [advection steps] [mode] [start]
 * modes: turns    the systems are advanced one after another by one advection step,
 *        merged   one system with the width of all systems together, which is the upper limit
 *                 of what can be gained by computing the systems with the same kernels,
 *        tiled    one system with the tanks as environments, each with its own walls,
 *        controlled  as tiled, and in each advection step, the gravity of each environment is set
 *                    and its energy is obtained. One environment is reset every 10 steps.
 * start: wait until this time (seconds since the epoch) after the warm-up, for starting several processes together.
 */
#include "sphinxsys.h"
#include <chrono>
#include <memory>
#include <thread>
using namespace SPH;
//----------------------------------------------------------------------
//	Basic geometry parameters and numerical setup.
//----------------------------------------------------------------------
Real dp = 0.05;     // particle spacing
Real BW = dp * 4;   // boundary width
Real DL = 5.366;    // tank length
Real DH = 2.0;      // tank height
Real LL = 2.0;      // liquid length
Real LH = 1.0;      // liquid height
Real unit_width = 0.5; // tank and liquid width of one system
//----------------------------------------------------------------------
//	Material parameters.
//----------------------------------------------------------------------
Real rho0_f = 1.0;
Real gravity_g = 1.0;
Real U_f = 2.0 * sqrt(gravity_g * LH);
Real c_f = 10.0 * U_f;
//----------------------------------------------------------------------
//	Geometric shapes used in this case.
//----------------------------------------------------------------------
class WaterBlock : public ComplexShape
{
  public:
    WaterBlock(const std::string &shape_name, Real width) : ComplexShape(shape_name)
    {
        Vecd halfsize_water(0.5 * LL, 0.5 * LH, 0.5 * width);
        add<GeometricShapeBox>(Transform(halfsize_water), halfsize_water);
    }
};

class WallBoundary : public ComplexShape //	define the static solid wall boundary shape
{
  public:
    WallBoundary(const std::string &shape_name, Real width) : ComplexShape(shape_name)
    {
        Vecd halfsize_outer(0.5 * DL + BW, 0.5 * DH + BW, 0.5 * width + BW);
        Vecd halfsize_inner(0.5 * DL, 0.5 * DH, 0.5 * width);
        add<GeometricShapeBox>(Transform(halfsize_inner), halfsize_outer);
        subtract<GeometricShapeBox>(Transform(halfsize_inner), halfsize_inner);
    }
};
//----------------------------------------------------------------------
//	One system with its numerical methods, which are those of the dambreak test.
//----------------------------------------------------------------------
class Dambreak
{
    using Policy = MainExecutionPolicy;
    EnvironmentTiling tiling_;
    SPHSystem system_;
    FluidBody water_;
    SolidBody wall_;
    Environments environments_;
    Inner<> inner_;
    Contact<> contact_;
    UpdateCellLinkedList<Policy, RealBody> water_cells_, wall_cells_;
    UpdateRelation<Policy, Inner<>, Contact<>> update_relation_;
    ParticleSortCK<Policy> sort_;
    StateDynamics<Policy, EnvironmentGravityForceCK> gravity_;
    StateDynamics<ParallelPolicy, NormalFromBodyShapeCK> wall_normal_;
    StateDynamics<Policy, fluid_dynamics::AdvectionStepSetup> setup_;
    StateDynamics<Policy, fluid_dynamics::UpdateParticlePosition> update_position_;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep1stHalfWithWallRiemannCK> first_half_;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep2ndHalfWithWallRiemannCK> second_half_;
    InteractionDynamicsCK<Policy, fluid_dynamics::CompressionSummation<Inner<>, Contact<>>> summation_;
    StateDynamics<Policy, fluid_dynamics::DensityRegularization<SPHBody, WeaklyCompressibleFluid, FreeSurface>> regularization_;
    InteractionDynamicsCK<Policy, fluid_dynamics::FreeSurfaceIndicationComplexSpatialTemporalCK> indicator_;
    ReduceDynamicsCK<Policy, fluid_dynamics::AdvectionTimeStepCK> advection_dt_;
    ReduceDynamicsCK<Policy, fluid_dynamics::AcousticTimeStepCK<WeaklyCompressibleFluid>> acoustic_dt_;
    EnvironmentReduceCK<Policy, EnvironmentMechanicalEnergyCK> energies_;
    EnvironmentState<Policy> initial_state_;
    size_t steps_ = 0, acoustic_steps_ = 0;

    template <class MaterialType, class BodyType, typename... Args>
    BodyType &withParticles(BodyType &body, Args &&...args)
    {
        body.template defineMatterMaterial<MaterialType>(std::forward<Args>(args)...);
        body.template generateParticles<BaseParticles, Lattice>();
        environments_.addBody(body);
        return body;
    }

  public:
    Dambreak(Real width, UnsignedInt environments)
        : tiling_(BoundingBoxd(Vecd(-BW, -BW, -BW), Vecd(DL + BW, DH + BW, width + BW)), environments, dp),
          system_(tiling_.SystemBounds(), dp),
          water_(system_, EnvironmentShape::create<WaterBlock>(tiling_, "WaterBody", width)),
          wall_(system_, EnvironmentShape::create<WallBoundary>(tiling_, "WallBoundary", width)),
          environments_(system_, tiling_),
          inner_(withParticles<WeaklyCompressibleFluid>(water_, rho0_f, c_f)),
          contact_(water_, withParticles<Solid>(wall_)),
          water_cells_(water_), wall_cells_(wall_), update_relation_(inner_, contact_), sort_(water_),
          gravity_(water_, environments_, Vec3d(0.0, -gravity_g, 0.0)), wall_normal_(wall_),
          setup_(water_), update_position_(water_), first_half_(inner_, contact_), second_half_(inner_, contact_),
          summation_(inner_, contact_), regularization_(water_), indicator_(inner_, contact_),
          advection_dt_(water_, U_f), acoustic_dt_(water_), energies_(environments_, water_, environments_),
          initial_state_(environments_)
    {
        wall_normal_.exec();
        gravity_.exec();
        water_cells_.exec();
        wall_cells_.exec();
        update_relation_.exec();
        initial_state_.save();
    }

    void control()
    {
        UnsignedInt number = environments_.NumberOfEnvironments();
        StdVec<Vecd> gravities(number, Vecd(0.0, -gravity_g, 0.0));
        environments_.setValues(Policy{}, gravity_.dvGravity(), gravities);
        gravity_.exec();
        energies_.exec();
        if (steps_ % 10 == 0)
        {
            initial_state_.restore({UnsignedInt(steps_ / 10) % number});
            water_cells_.exec();
            update_relation_.exec();
        }
    }

    void advance()
    {
        summation_.exec();
        regularization_.exec();
        setup_.exec();
        Real advection_dt = advection_dt_.exec();
        indicator_.exec();
        Real relaxation_time = 0.0;
        while (relaxation_time < advection_dt)
        {
            Real dt = acoustic_dt_.exec();
            first_half_.exec(dt);
            second_half_.exec(dt);
            relaxation_time += dt;
            system_.svPhysicalTime().incrementValue(dt);
            acoustic_steps_++;
        }
        update_position_.exec();
        if (++steps_ % 100 == 0)
            sort_.exec();
        water_cells_.exec();
        update_relation_.exec();
    }

    size_t AcousticSteps() const { return acoustic_steps_; }
    size_t FluidParticles() { return water_.getBaseParticles().TotalRealParticles(); }
    StdVec<Real> Energies() { return energies_.exec(); }
    Real Time() { return system_.svPhysicalTime().getValue(); }
};
//----------------------------------------------------------------------
void synchronize()
{
#if SPHINXSYS_USE_SYCL
    execution_instance.getQueue().wait_and_throw();
#endif
}
//----------------------------------------------------------------------
//	Main program starts here.
//----------------------------------------------------------------------
int main(int ac, char *av[])
{
    dp = ac > 1 ? Real(std::atof(av[1])) : Real(0.05);
    int systems = ac > 2 ? std::atoi(av[2]) : 1;
    size_t steps = ac > 3 ? std::atoi(av[3]) : 200;
    std::string mode = ac > 4 ? av[4] : "turns";
    double start_time = ac > 5 ? std::atof(av[5]) : 0.0;
    BW = dp * 4;

    if (mode != "turns" && mode != "merged" && mode != "tiled" && mode != "controlled")
    {
        std::cout << "Error: unknown mode " << mode << std::endl;
        return 1;
    }

    bool is_one_system = mode != "turns";
    Real width = mode == "merged" ? unit_width * Real(systems) : unit_width;
    bool is_controlled = mode == "controlled";
    UnsignedInt environments = mode == "tiled" || is_controlled ? systems : 1;
    auto advance = [&](Dambreak &item)
    {
        if (is_controlled)
            item.control();
        item.advance();
    };
    const size_t warm_up_steps = 10; // memory allocation and compilation of the kernels

    StdVec<std::unique_ptr<Dambreak>> cases;
    for (int i = 0; i != (is_one_system ? 1 : systems); ++i)
    {
        cases.push_back(std::make_unique<Dambreak>(width, environments));
        for (size_t n = 0; n != warm_up_steps; ++n)
            advance(*cases.back());
    }
    auto count_acoustic_steps = [&]()
    {
        size_t acoustic_steps = 0;
        for (auto &item : cases)
            acoustic_steps += item->AcousticSteps();
        return acoustic_steps;
    };
    size_t steps_before = count_acoustic_steps();
    synchronize();
    if (start_time > 0.0)
        std::this_thread::sleep_until(std::chrono::system_clock::from_time_t(time_t(start_time)));

    TickCount start = TickCount::now();
    for (size_t n = 0; n != steps; ++n)
        for (auto &item : cases)
            advance(*item);
    synchronize();
    TimeInterval interval = TickCount::now() - start;

    size_t particles = 0;
    StdVec<Real> energies; // one value for merged systems
    for (auto &item : cases)
    {
        particles += item->FluidParticles();
        for (Real energy : item->Energies())
            energies.push_back(mode == "merged" ? energy / Real(systems) : energy);
    }
    Real mean_energy = std::accumulate(energies.begin(), energies.end(), Real(0)) / Real(energies.size());
    auto range = std::minmax_element(energies.begin(), energies.end());
    // the acoustic steps of one system with all tanks advance all of them
    double system_steps = double(count_acoustic_steps() - steps_before) * (is_one_system ? systems : 1);
    std::cout << "RESULT mode " << mode << " systems " << systems << " particles " << particles
              << " seconds " << interval.seconds() << " system_steps_per_second " << system_steps / interval.seconds()
              << " mean_energy " << mean_energy << " range " << *range.first << " " << *range.second
              << " time " << cases.front()->Time() << std::endl;
    return 0;
}
