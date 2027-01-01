/**
 * @file benchmark_multi_systems.cpp
 * @brief Throughput of several 3D dambreak systems on one device.
 * @details usage: benchmark_3d_multi_systems_sycl [spacing] [number of systems] [advection steps] [mode] [start]
 * modes: turns    the systems are advanced one after another by one advection step,
 *        merged   one system with the width of all systems together, which is the upper limit
 *                 of what can be gained by computing the systems with the same kernels,
 *        tiled    one system with separated tanks side by side, each with its own walls.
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
int tiles = 1;         // number of separated tanks in one system
Real pitch() { return unit_width + 2.0 * BW; }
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
        for (int i = 0; i != tiles; ++i)
            add<GeometricShapeBox>(Transform(Vecd(halfsize_water + Vecd(0, 0, Real(i) * pitch()))), halfsize_water);
    }
};

class WallBoundary : public ComplexShape //	define the static solid wall boundary shape
{
  public:
    WallBoundary(const std::string &shape_name, Real width) : ComplexShape(shape_name)
    {
        Vecd halfsize_outer(0.5 * DL + BW, 0.5 * DH + BW, 0.5 * width + BW);
        Vecd halfsize_inner(0.5 * DL, 0.5 * DH, 0.5 * width);
        for (int i = 0; i != tiles; ++i)
            add<GeometricShapeBox>(Transform(Vecd(halfsize_inner + Vecd(0, 0, Real(i) * pitch()))), halfsize_outer);
        for (int i = 0; i != tiles; ++i)
            subtract<GeometricShapeBox>(Transform(Vecd(halfsize_inner + Vecd(0, 0, Real(i) * pitch()))), halfsize_inner);
    }
};
//----------------------------------------------------------------------
//	One system with its numerical methods, which are those of the dambreak test.
//----------------------------------------------------------------------
class Dambreak
{
    using Policy = MainExecutionPolicy;
    SPHSystem system_;
    WaterBlock water_shape_;
    FluidBody water_;
    SolidBody wall_;
    Inner<> inner_;
    Contact<> contact_;
    UpdateCellLinkedList<Policy, RealBody> water_cells_, wall_cells_;
    UpdateRelation<Policy, Inner<>, Contact<>> update_relation_;
    ParticleSortCK<Policy> sort_;
    Gravity gravity_;
    StateDynamics<Policy, GravityForceCK<Gravity>> constant_gravity_;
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
    ReduceDynamicsCK<Policy, TotalMechanicalEnergyCK> energy_;
    size_t steps_ = 0, acoustic_steps_ = 0;

    template <class MaterialType, class BodyType, typename... Args>
    static BodyType &withParticles(BodyType &body, Args &&...args)
    {
        body.template defineMatterMaterial<MaterialType>(std::forward<Args>(args)...);
        body.template generateParticles<BaseParticles, Lattice>();
        return body;
    }

  public:
    explicit Dambreak(Real width)
        : system_(BoundingBoxd(Vecd(-BW, -BW, -BW), Vecd(DL + BW, DH + BW, width + BW + Real(tiles - 1) * pitch())), dp),
          water_shape_("WaterBody", width), water_(system_, water_shape_),
          wall_(system_, makeShared<WallBoundary>("WallBoundary", width)),
          inner_(withParticles<WeaklyCompressibleFluid>(water_, rho0_f, c_f)),
          contact_(water_, withParticles<Solid>(wall_)),
          water_cells_(water_), wall_cells_(wall_), update_relation_(inner_, contact_), sort_(water_),
          gravity_(Vec3d(0.0, -gravity_g, 0.0)), constant_gravity_(water_, gravity_), wall_normal_(wall_),
          setup_(water_), update_position_(water_), first_half_(inner_, contact_), second_half_(inner_, contact_),
          summation_(inner_, contact_), regularization_(water_), indicator_(inner_, contact_),
          advection_dt_(water_, U_f), acoustic_dt_(water_), energy_(water_, gravity_)
    {
        wall_normal_.exec();
        constant_gravity_.exec();
        water_cells_.exec();
        wall_cells_.exec();
        update_relation_.exec();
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
    Real Energy() { return energy_.exec(); }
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

    if (mode != "turns" && mode != "merged" && mode != "tiled")
    {
        std::cout << "Error: unknown mode " << mode << std::endl;
        return 1;
    }

    bool is_one_system = mode != "turns";
    Real width = mode == "merged" ? unit_width * Real(systems) : unit_width;
    tiles = mode == "tiled" ? systems : 1;
    const size_t warm_up_steps = 10; // memory allocation and compilation of the kernels

    StdVec<std::unique_ptr<Dambreak>> cases;
    for (int i = 0; i != (is_one_system ? 1 : systems); ++i)
    {
        cases.push_back(std::make_unique<Dambreak>(width));
        for (size_t n = 0; n != warm_up_steps; ++n)
            cases.back()->advance();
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
            item->advance();
    synchronize();
    TimeInterval interval = TickCount::now() - start;

    size_t particles = 0;
    Real energy = 0.0;
    for (auto &item : cases)
    {
        particles += item->FluidParticles();
        energy += item->Energy() / Real(systems);
    }
    // the acoustic steps of one system with all tanks advance all of them
    double system_steps = double(count_acoustic_steps() - steps_before) * (is_one_system ? systems : 1);
    std::cout << "RESULT mode " << mode << " systems " << systems << " particles " << particles
              << " seconds " << interval.seconds() << " system_steps_per_second " << system_steps / interval.seconds()
              << " mean_energy " << energy << " time " << cases.front()->Time() << std::endl;
    return 0;
}
