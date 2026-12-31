/**
 * @file 	free_floating_box.cpp
 * @brief 	A box with all six degrees of freedom is released above its equilibrium draft.
 * @details It should settle at the hydrostatic draft and stay upright.
 * 			The box is flat, so that its upright position is stable.
 */
#include "simbody_system.h"
#include "sphinxsys.h"
#include <gtest/gtest.h>
using namespace SPH;
//----------------------------------------------------------------------
//	Geometry and numerical setup.
//----------------------------------------------------------------------
Real DL = 2.4;                   /**< Tank length and width. */
Real DH = 1.6;                   /**< Tank height. */
Real WH = 1.0;                   /**< Initial water level. */
Vec3d box_size(0.8, 0.8, 0.4);   /**< Size of the floating box. */
Real initial_draft = 0.15;       /**< Draft at release. */
Real particle_spacing_ref = 0.05;
Real BW = particle_spacing_ref * 4.0;
BoundingBoxd system_domain_bounds(-BW *Vec3d::Ones(), Vec3d(DL + BW, DL + BW, DH + BW));
Vec3d box_center(0.5 * DL, 0.5 * DL, WH - initial_draft + 0.5 * box_size[2]);
//----------------------------------------------------------------------
//	Material and physical parameters.
//----------------------------------------------------------------------
Real rho0_f = 1000.0;
Real rho0_s = 600.0;
Real gravity_g = 9.81;
Real U_f = 2.0 * sqrt(WH * gravity_g);
Real c_f = 10.0 * U_f;
Real mu_f = 1.0e-3;
Real release_time = 0.5; /**< The box is fixed before, so that the water can settle. */
Real end_time = 8.0;
Real averaging_time = 4.0; /**< The last period over which the heave motion is averaged. */
//----------------------------------------------------------------------
//	Hydrostatic equilibrium in the closed tank.
//----------------------------------------------------------------------
Real tank_area = DL * DL;
Real box_area = box_size[0] * box_size[1];
Real equilibrium_draft = box_size[2] * rho0_s / rho0_f;
Real equilibrium_level = WH + box_area * (equilibrium_draft - initial_draft) / tank_area;
Real equilibrium_height = equilibrium_level - equilibrium_draft + 0.5 * box_size[2];

class WaterBlock : public ComplexShape
{
  public:
    explicit WaterBlock(const std::string &shape_name) : ComplexShape(shape_name)
    {
        Vec3d halfsize(0.5 * DL, 0.5 * DL, 0.5 * WH);
        add<GeometricShapeBox>(Transform(halfsize), halfsize);
        subtract<GeometricShapeBox>(Transform(box_center), 0.5 * box_size);
    }
};

class WallBoundary : public ComplexShape
{
  public:
    explicit WallBoundary(const std::string &shape_name) : ComplexShape(shape_name)
    {
        Vec3d halfsize(0.5 * DL, 0.5 * DL, 0.5 * DH);
        add<GeometricShapeBox>(Transform(halfsize), halfsize + BW * Vec3d::Ones());
        subtract<GeometricShapeBox>(Transform(halfsize), halfsize);
    }
};

Real mean_height = 0.0;
Real max_tilt_angle = 0.0;
Real max_horizontal_drift = 0.0;

TEST(FreeFloatingBox, SettlesAtHydrostaticDraft)
{
    EXPECT_NEAR(mean_height, equilibrium_height, 0.5 * particle_spacing_ref);
}

TEST(FreeFloatingBox, StaysUpright)
{
    EXPECT_LT(max_tilt_angle, 5.0 / 180.0 * Pi);
    EXPECT_LT(max_horizontal_drift, 2.0 * particle_spacing_ref);
}

int main(int ac, char *av[])
{
    testing::InitGoogleTest(&ac, av);
    SPHSystem sph_system(system_domain_bounds, particle_spacing_ref);
    sph_system.handleCommandlineOptions(ac, av);
    //----------------------------------------------------------------------
    //	Bodies, materials and particles.
    //----------------------------------------------------------------------
    FluidBody water_block(sph_system, makeShared<WaterBlock>("WaterBody"));
    water_block.defineMatterMaterial<WeaklyCompressibleFluid>(rho0_f, c_f);
    water_block.addMaterialProperty<Viscosity>(mu_f);
    water_block.generateParticles<BaseParticles, Lattice>();

    SolidBody wall_boundary(sph_system, makeShared<WallBoundary>("WallBoundary"));
    wall_boundary.defineMatterMaterial<Solid>();
    wall_boundary.generateParticles<BaseParticles, Lattice>();

    GeometricShapeBox box_shape(Transform(box_center), 0.5 * box_size, "FloatingBox");
    SolidBody box(sph_system, box_shape);
    box.defineMatterMaterial<Solid>(rho0_s);
    box.generateParticles<BaseParticles, Lattice>();
    //----------------------------------------------------------------------
    //	Body relations.
    //----------------------------------------------------------------------
    Inner<> water_inner(water_block);
    Contact<> water_wall_contact(water_block, wall_boundary);
    Contact<> water_box_contact(water_block, box);
    Contact<> box_water_contact(box, water_block);
    //----------------------------------------------------------------------
    //	Numerical methods.
    //----------------------------------------------------------------------
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> water_cell_linked_list(water_block);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> wall_cell_linked_list(wall_boundary);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> box_cell_linked_list(box);
    UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>, Contact<>>
        update_water_relation(water_inner, water_wall_contact, water_box_contact);
    UpdateRelation<MainExecutionPolicy, Contact<>> update_box_relation(box_water_contact);
    ParticleSortCK<MainExecutionPolicy> particle_sort(water_block);

    Gravity gravity(Vec3d(0.0, 0.0, -gravity_g));
    StateDynamics<MainExecutionPolicy, GravityForceCK<Gravity>> constant_gravity(water_block, gravity);
    StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK> wall_normal_direction(wall_boundary);
    StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK> box_normal_direction(box);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::AdvectionStepSetup> advection_step_setup(water_block);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::UpdateParticlePosition> update_particle_position(water_block);

    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticStep1stHalf<Inner<OneLevel, AcousticRiemannSolverCK, NoKernelCorrectionCK>>>
        acoustic_step_1st_half(water_inner);
    acoustic_step_1st_half
        .addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(water_wall_contact)
        .addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(water_box_contact);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticStep2ndHalf<Inner<OneLevel, AcousticRiemannSolverCK, NoKernelCorrectionCK>>>
        acoustic_step_2nd_half(water_inner);
    acoustic_step_2nd_half
        .addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(water_wall_contact)
        .addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(water_box_contact)
        .addGeneralPostInteraction<FSI::PressureForceFromFluid, WithUpdate, AcousticRiemannSolverCK, NoKernelCorrectionCK>(
            box_water_contact);

    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::CompressionSummation<Inner<>, Contact<>, Contact<>>>
        density_summation(water_inner, water_wall_contact, water_box_contact);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::DensityRegularization<SPHBody, WeaklyCompressibleFluid, FreeSurface>>
        density_regularization(water_block);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::ViscousForceCK<Inner<WithUpdate, Viscosity, NoKernelCorrectionCK>>>
        viscous_force(water_inner);
    viscous_force
        .addPostContactInteraction<Wall, Viscosity, NoKernelCorrectionCK>(water_wall_contact)
        .addPostContactInteraction<Wall, Viscosity, NoKernelCorrectionCK>(water_box_contact)
        .addGeneralPostInteraction<FSI::ViscousForceFromFluid, WithUpdate, Viscosity, NoKernelCorrectionCK>(
            box_water_contact);

    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AdvectionTimeStepCK> advection_time_step(water_block, U_f);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticTimeStepCK<WeaklyCompressibleFluid>> acoustic_time_step(water_block);
    //----------------------------------------------------------------------
    //	Rigid body and its coupling with the water.
    //----------------------------------------------------------------------
    SimbodySystem simbody_system;
    SolidBodyPartForSimbodyCK box_part(box, box_shape);
    std::string box_name = simbody_system.createRigidBody(box_part);
    simbody_system.createMobilizedBody(box_name, "Ground", "Free");
    simbody_system.addUniformGravity(Vec3d(0.0, 0.0, -gravity_g));
    simbody_system.initializeStateForIntegrator();
    UnsignedInt box_index = simbody_system.getBodyIndexByName(box_name);
    ReduceDynamicsCK<MainExecutionPolicy, solid_dynamics::TotalForceOnBodyPartForSimBodyCK>
        force_on_box(box_part, simbody_system);
    StateDynamics<MainExecutionPolicy, solid_dynamics::ConstraintBodyPartBySimBodyCK>
        constrain_box(box_part, simbody_system);
    BodyStatesRecordingToVtpCK<MainExecutionPolicy> write_states(sph_system);
    //----------------------------------------------------------------------
    //	Initial configuration.
    //----------------------------------------------------------------------
    wall_normal_direction.exec();
    box_normal_direction.exec();
    constant_gravity.exec();
    water_cell_linked_list.exec();
    wall_cell_linked_list.exec();
    box_cell_linked_list.exec();
    update_water_relation.exec();
    update_box_relation.exec();
    write_states.writeToFile();
    //----------------------------------------------------------------------
    //	Time stepping.
    //----------------------------------------------------------------------
    SingleVariable<Real> *sv_physical_time = sph_system.getSystemVariableByName<Real>("PhysicalTime");
    std::ofstream motion_file("BoxMotion.dat");
    motion_file << "time height tilt drift\n";
    Real averaged_period = 0.0;
    Real output_interval = 0.1;
    size_t iterations = 0;
    TickCount start = TickCount::now();
    while (sv_physical_time->getValue() < end_time)
    {
        Real integrated_time = 0.0;
        while (integrated_time < output_interval)
        {
            density_summation.exec();
            density_regularization.exec();
            advection_step_setup.exec();
            Real advection_dt = advection_time_step.exec();
            viscous_force.exec();

            Real relaxation_time = 0.0;
            while (relaxation_time < advection_dt)
            {
                Real dt = acoustic_time_step.exec();
                acoustic_step_1st_half.exec(dt);
                acoustic_step_2nd_half.exec(dt);
                if (sv_physical_time->getValue() >= release_time)
                {
                    simbody_system.updateForceOnBody(box_index, force_on_box.exec());
                    simbody_system.stepSimbodySystemBy(dt);
                    constrain_box.exec();
                }
                relaxation_time += dt;
                integrated_time += dt;
                sv_physical_time->incrementValue(dt);
            }
            update_particle_position.exec();

            SimbodyState state = simbody_system.getSimbodyState(box_part.getInitialMassCenter(), box_index);
            Real tilt = std::acos(SMAX(Real(-1), SMIN(Real(1), state.rotation_(2, 2))));
            Vec3d displacement = state.origin_location_ - box_center;
            Real drift = Vec2d(displacement[0], displacement[1]).norm();
            max_tilt_angle = SMAX(max_tilt_angle, tilt);
            max_horizontal_drift = SMAX(max_horizontal_drift, drift);
            if (sv_physical_time->getValue() > end_time - averaging_time)
            {
                mean_height += state.origin_location_[2] * relaxation_time;
                averaged_period += relaxation_time;
            }
            if (iterations % 10 == 0)
            {
                motion_file << sv_physical_time->getValue() << " " << state.origin_location_[2]
                            << " " << tilt << " " << drift << "\n";
            }

            iterations++;
            if (iterations % 100 == 0)
            {
                particle_sort.exec();
            }
            water_cell_linked_list.exec();
            box_cell_linked_list.exec();
            update_water_relation.exec();
            update_box_relation.exec();
        }
        write_states.writeToFile();
    }
    mean_height /= averaged_period;
    std::cout << "Mean height " << mean_height << ", hydrostatic " << equilibrium_height
              << ", max tilt " << max_tilt_angle << ", max drift " << max_horizontal_drift
              << ", wall time " << (TickCount::now() - start).seconds() << " s" << std::endl;
    return RUN_ALL_TESTS();
}
