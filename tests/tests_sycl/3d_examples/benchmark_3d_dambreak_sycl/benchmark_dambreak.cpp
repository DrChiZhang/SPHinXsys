/**
 * @file benchmark_dambreak.cpp
 * @brief Run time of the 3D dambreak case, in total and for each part of the time step.
 * @details usage: benchmark_3d_dambreak_sycl [particle spacing] [advection steps] [0 or 1: time each part]
 * Timing each part needs a synchronization after each part, so that the total is larger than without.
 */
#include "sphinxsys.h"
#include <map>
using namespace SPH;
//----------------------------------------------------------------------
//	Basic geometry parameters and numerical setup.
//----------------------------------------------------------------------
Real global_resolution = 0.05;   // particle spacing
Real BW = global_resolution * 4; // boundary width
Real DL = 5.366;                 // tank length
Real DH = 2.0;                   // tank height
Real DW = 0.5;                   // tank width
Real LL = 2.0;                   // liquid length
Real LH = 1.0;                   // liquid height
Real LW = 0.5;                   // liquid width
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
    explicit WaterBlock(const std::string &shape_name) : ComplexShape(shape_name)
    {
        Vecd halfsize_water(0.5 * LL, 0.5 * LH, 0.5 * LW);
        Transform translation_water(halfsize_water);
        add<GeometricShapeBox>(Transform(translation_water), halfsize_water);
    }
};

class WallBoundary : public ComplexShape //	define the static solid wall boundary shape
{
  public:
    explicit WallBoundary(const std::string &shape_name) : ComplexShape(shape_name)
    {
        Vecd halfsize_outer(0.5 * DL + BW, 0.5 * DH + BW, 0.5 * DW + BW);
        Vecd halfsize_inner(0.5 * DL, 0.5 * DH, 0.5 * DW);
        Transform translation_wall(halfsize_inner);
        add<GeometricShapeBox>(Transform(translation_wall), halfsize_outer);
        subtract<GeometricShapeBox>(Transform(translation_wall), halfsize_inner);
    }
};
//----------------------------------------------------------------------
//	A group of observation points.
//----------------------------------------------------------------------
StdVec<Vecd> createObservationPoints()
{
    StdVec<Vecd> observation_points;
    observation_points.push_back(Vecd(DL, 0.01, 0.5 * DW));
    observation_points.push_back(Vecd(DL, 0.1, 0.5 * DW));
    observation_points.push_back(Vecd(DL, 0.2, 0.5 * DW));
    observation_points.push_back(Vecd(DL, 0.24, 0.5 * DW));
    observation_points.push_back(Vecd(DL, 0.252, 0.5 * DW));
    observation_points.push_back(Vecd(DL, 0.266, 0.5 * DW));
    return observation_points;
};
//----------------------------------------------------------------------
//	Accumulated wall time of each part.
//----------------------------------------------------------------------
class PartTimer
{
    struct Record
    {
        size_t calls = 0;
        double seconds = 0.0;
    };
    bool enabled_;
    std::map<std::string, Record> records_;

    struct Finish // also works for functions without return value
    {
        PartTimer &timer;
        std::string name;
        TickCount start;
        ~Finish()
        {
            if (timer.enabled_)
            {
                synchronize();
                TimeInterval interval = TickCount::now() - start;
                timer.records_[name].calls++;
                timer.records_[name].seconds += interval.seconds();
            }
        }
    };

  public:
    explicit PartTimer(bool enabled) : enabled_(enabled) {}
    void clear() { records_.clear(); }

    static void synchronize()
    {
#if SPHINXSYS_USE_SYCL
        execution_instance.getQueue().wait_and_throw();
#endif
    }

    template <class Function>
    auto operator()(const std::string &name, const Function &function)
    {
        Finish finish{*this, name, TickCount::now()};
        return function();
    }

    void report()
    {
        for (auto &[name, record] : records_)
            std::cout << std::left << std::setw(24) << name << std::right << std::setw(8) << record.calls
                      << std::setw(12) << record.seconds << " s" << std::setw(12)
                      << record.seconds / double(record.calls) * 1.0e6 << " us/call\n";
    }
};
//----------------------------------------------------------------------
//	Main program starts here.
//----------------------------------------------------------------------
int main(int ac, char *av[])
{
    global_resolution = ac > 1 ? Real(std::atof(av[1])) : Real(0.05);
    size_t total_steps = ac > 2 ? std::atoi(av[2]) : 300;
    PartTimer timer(ac > 3 && std::atoi(av[3]) != 0);
    BW = global_resolution * 4;
    BoundingBoxd system_domain_bounds(Vecd(-BW, -BW, -BW), Vecd(DL + BW, DH + BW, DW + BW));
    SPHSystem sph_system(system_domain_bounds, global_resolution);
    //----------------------------------------------------------------------
    //	Creating bodies with corresponding materials and particles.
    //----------------------------------------------------------------------
    WaterBlock initial_water_block("WaterBody");
    FluidBody water_block(sph_system, initial_water_block);
    water_block.defineMatterMaterial<WeaklyCompressibleFluid>(rho0_f, c_f);
    water_block.generateParticles<BaseParticles, Lattice>();

    SolidBody wall_boundary(sph_system, makeShared<WallBoundary>("WallBoundary"));
    wall_boundary.defineMatterMaterial<Solid>();
    wall_boundary.generateParticles<BaseParticles, Lattice>();

    ObserverBody fluid_observer(sph_system, "FluidObserver");
    fluid_observer.generateParticles<ObserverParticles>(createObservationPoints());
    //----------------------------------------------------------------------
    //	Define body relation map.
    //	The contact map gives the topological connections between the bodies.
    //	Basically the the range of bodies to build neighbor particle lists.
    //  Generally, we first define all the inner relations, then the contact relations.
    //----------------------------------------------------------------------
    Inner<> water_block_inner(water_block);
    Contact<> water_wall_contact(water_block, wall_boundary);
    Contact<> fluid_observer_contact(fluid_observer, water_block);
    //----------------------------------------------------------------------
    // Define the numerical methods used in the simulation.
    // Note that there may be data dependence on the sequence of constructions.
    // Generally, the configuration dynamics, such as update cell linked list,
    // update body relations, are defined first.
    // Then the geometric models or simple objects without data dependencies,
    // such as gravity, initialized normal direction.
    // After that, the major physical particle dynamics model should be introduced.
    // Finally, the auxiliary models such as time step estimator, initial condition,
    // boundary condition and other constraints should be defined.
    //----------------------------------------------------------------------
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> water_cell_linked_list(water_block);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> wall_cell_linked_list(wall_boundary);
    UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>> water_block_update_complex_relation(water_block_inner, water_wall_contact);
    UpdateRelation<MainExecutionPolicy, Contact<>> fluid_observer_contact_relation(fluid_observer_contact);
    ParticleSortCK<MainExecutionPolicy> particle_sort(water_block);

    Gravity gravity(Vec3d(0.0, -gravity_g, 0.0));
    StateDynamics<MainExecutionPolicy, GravityForceCK<Gravity>> constant_gravity(water_block, gravity);
    StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK> wall_boundary_normal_direction(wall_boundary); // run on CPU
    StateDynamics<MainExecutionPolicy, fluid_dynamics::AdvectionStepSetup> water_advection_step_setup(water_block);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::UpdateParticlePosition> water_update_particle_position(water_block);

    InteractionDynamicsCK<MainExecutionPolicy, LinearCorrectionMatrixComplex>
        fluid_linear_correction_matrix(DynamicsArgs(water_block_inner, 0.5), water_wall_contact);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticStep1stHalfWithWallRiemannCorrectionCK>
        fluid_acoustic_step_1st_half(water_block_inner, water_wall_contact);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticStep2ndHalfWithWallRiemannCorrectionCK>
        fluid_acoustic_step_2nd_half(water_block_inner, water_wall_contact);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::CompressionSummation<Inner<>, Contact<>>>
        fluid_density_summation(water_block_inner, water_wall_contact);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::DensityRegularization<SPHBody, WeaklyCompressibleFluid, FreeSurface>>
        fluid_density_regularization(water_block);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::FreeSurfaceIndicationComplexSpatialTemporalCK>
        fluid_boundary_indicator(water_block_inner, water_wall_contact);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AdvectionTimeStepCK> fluid_advection_time_step(water_block, U_f);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticTimeStepCK<WeaklyCompressibleFluid>> fluid_acoustic_time_step(water_block);
    //----------------------------------------------------------------------
    //	Define the methods for I/O operations, observations
    //	and regression tests of the simulation.
    //----------------------------------------------------------------------
    ReduceDynamicsCK<MainExecutionPolicy, TotalMechanicalEnergyCK>
        water_mechanical_energy(water_block, gravity);
    ObservedQuantityRecording<MainExecutionPolicy, Real>
        fluid_observer_pressure(fluid_observer_contact, "Pressure");
    //----------------------------------------------------------------------
    //	Prepare the simulation with cell linked list, configuration
    //	and case specified initial condition if necessary.
    //----------------------------------------------------------------------
    SingleVariable<Real> *sv_physical_time = sph_system.getSystemVariableByName<Real>("PhysicalTime");
    wall_boundary_normal_direction.exec(); // run particle dynamics with host kernels first
    constant_gravity.exec();

    water_cell_linked_list.exec();
    wall_cell_linked_list.exec();
    water_block_update_complex_relation.exec();
    fluid_observer_contact_relation.exec();
    //----------------------------------------------------------------------
    //	Main loop, the same as in the dambreak test.
    //----------------------------------------------------------------------
    std::cout << "fluid particles " << water_block.getBaseParticles().TotalRealParticles()
              << ", wall particles " << wall_boundary.getBaseParticles().TotalRealParticles() << std::endl;
    std::cout << "initial mechanical energy " << water_mechanical_energy.exec() << std::endl;

    size_t warm_up_steps = 10; // memory allocation and compilation of the kernels
    size_t acoustic_steps = 0;
    TickCount start = TickCount::now();
    for (size_t step = 0; step != total_steps + warm_up_steps; ++step)
    {
        if (step == warm_up_steps)
        {
            PartTimer::synchronize();
            timer.clear();
            acoustic_steps = 0;
            start = TickCount::now();
        }

        timer("density summation", [&]()
              { fluid_density_summation.exec(); });
        timer("density regularization", [&]()
              { fluid_density_regularization.exec(); });
        timer("advection setup", [&]()
              { water_advection_step_setup.exec(); });
        Real advection_dt = timer("advection dt", [&]()
                                  { return fluid_advection_time_step.exec(); });
        timer("surface indication", [&]()
              { fluid_boundary_indicator.exec(); });
        timer("correction matrix", [&]()
              { fluid_linear_correction_matrix.exec(); });

        Real relaxation_time = 0.0;
        size_t inner_steps = 0;
        while (relaxation_time < advection_dt)
        {
            Real acoustic_dt = timer("acoustic dt", [&]()
                                     { return fluid_acoustic_time_step.exec(); });
            timer("acoustic 1st half", [&]()
                  { fluid_acoustic_step_1st_half.exec(acoustic_dt); });
            timer("acoustic 2nd half", [&]()
                  { fluid_acoustic_step_2nd_half.exec(acoustic_dt); });
            relaxation_time += acoustic_dt;
            sv_physical_time->incrementValue(acoustic_dt);
            acoustic_steps++;
            if (++inner_steps == 1000)
            {
                std::cout << "Error: the time step is too small at step " << step << ", advection dt " << advection_dt
                          << ", acoustic dt " << acoustic_dt << ", physical time " << sv_physical_time->getValue() << std::endl;
                exit(1);
            }
        }
        timer("update position", [&]()
              { water_update_particle_position.exec(); });
        if ((step + 1) % 100 == 0)
        {
            timer("particle sort", [&]()
                  { particle_sort.exec(); });
        }
        timer("cell linked list", [&]()
              { water_cell_linked_list.exec(); });
        timer("fluid relation", [&]()
              { water_block_update_complex_relation.exec(); });
        timer("observer relation", [&]()
              { fluid_observer_contact_relation.exec(); });
        timer("observer output", [&]()
              { fluid_observer_pressure.writeToFile(step); });
    }
    PartTimer::synchronize();
    TimeInterval interval = TickCount::now() - start;

    timer.report();
    std::cout << "advection steps " << total_steps << ", acoustic steps " << acoustic_steps
              << ", physical time " << sv_physical_time->getValue()
              << ", mechanical energy " << water_mechanical_energy.exec() << std::endl;
    std::cout << "Total wall time " << interval.seconds() << " s" << std::endl;
    return 0;
}
