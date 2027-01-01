/**
 * @brief Repeat a simulation in the same process, by restoring the saved state
 * and by building up the system again, and run systems at the same time.
 */
#include "sphinxsys.h"
#include <gtest/gtest.h>
#include <random>

#include <tbb/global_control.h>

using namespace SPH;

const Real dp = 0.1, BW = 4 * dp, rho0 = 1.0, c0 = 20.0;
const Vecd tank(2.0, 1.0, 0.5), water(1.0, 0.8, 0.5);

class WallShape : public ComplexShape
{
  public:
    explicit WallShape(const std::string &name) : ComplexShape(name)
    {
        add<GeometricShapeBox>(Transform(0.5 * tank), 0.5 * tank + BW * Vecd::Ones());
        subtract<GeometricShapeBox>(Transform(0.5 * tank), 0.5 * tank);
    }
};

class Dambreak
{
  public:
    using Policy = MainExecutionPolicy;
    SPHSystem system;
    GeometricShapeBox water_shape;
    FluidBody fluid;
    SolidBody wall;
    Inner<> inner;
    Contact<> contact;
    UpdateCellLinkedList<Policy, RealBody> fluid_cells, wall_cells;
    UpdateRelation<Policy, Inner<>, Contact<>> update_relation;
    ParticleSortCK<Policy> sort;
    Gravity gravity;
    StateDynamics<Policy, GravityForceCK<Gravity>> constant_gravity;
    StateDynamics<ParallelPolicy, NormalFromBodyShapeCK> wall_normal;
    StateDynamics<Policy, fluid_dynamics::AdvectionStepSetup> setup;
    StateDynamics<Policy, fluid_dynamics::UpdateParticlePosition> update_position;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep1stHalfWithWallRiemannCK> first_half;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep2ndHalfWithWallRiemannCK> second_half;
    InteractionDynamicsCK<Policy, fluid_dynamics::CompressionSummation<Inner<>, Contact<>>> summation;
    StateDynamics<Policy, fluid_dynamics::DensityRegularization<SPHBody, WeaklyCompressibleFluid, FreeSurface>> regularization;
    InteractionDynamicsCK<Policy, fluid_dynamics::FreeSurfaceIndicationComplexSpatialTemporalCK> indicator;
    ReduceDynamicsCK<Policy, fluid_dynamics::AcousticTimeStepCK<WeaklyCompressibleFluid>> acoustic_dt;
    ReduceDynamicsCK<Policy, TotalMechanicalEnergyCK> energy;
    SystemState<Policy> state;

    static FluidBody &withParticles(FluidBody &body)
    {
        body.defineMatterMaterial<WeaklyCompressibleFluid>(rho0, c0);
        body.generateParticles<BaseParticles, Lattice>();
        return body;
    }

    static SolidBody &withParticles(SolidBody &body)
    {
        body.defineMatterMaterial<Solid>();
        body.generateParticles<BaseParticles, Lattice>();
        return body;
    }

    Dambreak()
        : system(BoundingBoxd(-BW * Vecd::Ones(), tank + BW * Vecd::Ones()), dp),
          water_shape(Transform(0.5 * water), 0.5 * water, "Water"),
          fluid(system, water_shape), wall(system, makeShared<WallShape>("Wall")),
          inner(withParticles(fluid)), contact(fluid, withParticles(wall)),
          fluid_cells(fluid), wall_cells(wall), update_relation(inner, contact), sort(fluid),
          gravity(Vecd(0.0, -1.0, 0.0)), constant_gravity(fluid, gravity), wall_normal(wall),
          setup(fluid), update_position(fluid), first_half(inner, contact), second_half(inner, contact),
          summation(inner, contact), regularization(fluid), indicator(inner, contact),
          acoustic_dt(fluid), energy(fluid, gravity), state(system)
    {
        wall_normal.exec();
        constant_gravity.exec();
        wall_cells.exec();
        updateConfiguration();
        state.save();
    }

    void updateConfiguration()
    {
        fluid_cells.exec();
        update_relation.exec();
    }

    void restore()
    {
        state.restore();
        updateConfiguration();
    }

    /** energies, time and finally the positions */
    StdVec<Real> run(int steps = 60)
    {
        StdVec<Real> results;
        for (int n = 1; n <= steps; ++n)
        {
            summation.exec();
            regularization.exec();
            setup.exec();
            indicator.exec();
            for (int k = 0; k != 4; ++k)
            {
                Real dt = acoustic_dt.exec();
                first_half.exec(dt);
                second_half.exec(dt);
                system.svPhysicalTime().incrementValue(dt);
            }
            update_position.exec();
            if (n % 20 == 0)
            {
                sort.exec();
                results.push_back(energy.exec());
            }
            updateConfiguration();
        }
        results.push_back(system.svPhysicalTime().getValue());
        DiscreteVariable<Vecd> *dv_pos = fluid.getBaseParticles().dvParticlePosition();
        dv_pos->prepareForOutput(Policy{});
        for (UnsignedInt i = 0; i != fluid.getBaseParticles().TotalRealParticles(); ++i)
            for (int d = 0; d != 3; ++d)
                results.push_back(dv_pos->Data()[i][d]);
        return results;
    }
};

/** The order of parallel computing changes the round-off errors. With one thread on the host, the results
 *  are the same bit by bit. On the device, they only agree within a tolerance for the short time here. */
#if SPHINXSYS_USE_SYCL
const Real tolerance = 2.0e-5;
#else
const Real tolerance = 0.0;
#endif

/** The limit is kept between the tests, because that of a system is released together with the system
 *  and additional threads may then be active for a short time. */
class OneThread : public ::testing::Environment
{
    tbb::global_control limit_{tbb::global_control::max_allowed_parallelism, 1};
};
const ::testing::Environment *one_thread = ::testing::AddGlobalTestEnvironment(new OneThread);

void expectSame(const StdVec<Real> &result, const StdVec<Real> &reference)
{
    ASSERT_EQ(result.size(), reference.size());
    Real difference = 0.0;
    for (size_t i = 0; i != result.size(); ++i)
        difference = SMAX(difference, ABS(result[i] - reference[i]));
    EXPECT_LE(difference, tolerance);
}

TEST(system_state, repeat_after_restore)
{
    Dambreak dambreak;
    StdVec<Real> reference = dambreak.run();
    EXPECT_GT(reference[3], 0.0); // physical time
    for (int i = 0; i != 3; ++i)
    {
        dambreak.restore();
        EXPECT_EQ(dambreak.system.svPhysicalTime().getValue(), 0.0);
        expectSame(dambreak.run(), reference);
    }
}

TEST(system_state, build_up_again)
{
    StdVec<Real> reference = Dambreak().run();
    for (int i = 0; i != 3; ++i)
        expectSame(Dambreak().run(), reference);
}

TEST(system_state, two_systems_by_turns)
{
    StdVec<Real> reference = Dambreak().run();
    Dambreak first, second;
    first.run(7);
    expectSame(second.run(), reference);
    first.restore();
    expectSame(first.run(), reference);
}

TEST(system_state, errors)
{
    SPHSystem system(BoundingBoxd(Vecd::Zero(), Vecd::Ones()), 0.1);
    SolidBody body(system, makeShared<GeometricShapeBox>(Transform(), 0.5 * Vecd::Ones(), "Box"));
    body.defineMatterMaterial<Solid>();
    body.generateParticles<BaseParticles, Lattice>();
    SystemState<MainExecutionPolicy> state(system);
    EXPECT_THROW(state.restore(), SPHError);
    state.save();
    body.getBaseParticles().registerStateVariable<Real>("NewVariable");
    EXPECT_THROW(state.restore(), SPHError);
}

TEST(system_state, rigid_bodies)
{
    SPHSystem system(BoundingBoxd(Vecd::Zero(), Vecd::Ones()), 0.1);
    RigidBodySystem &rigid_bodies = system.getRigidBodySystem();
    RigidBodyMassProperties mass_properties;
    mass_properties.mass_ = 1.0;
    mass_properties.mass_center_ = Vec3d::Zero();
    mass_properties.inertia_ = Mat3d::Identity();
    UnsignedInt index = rigid_bodies.addBody("Body", mass_properties, JointType::Free);
    rigid_bodies.setGravity(Vec3d(0.0, -1.0, 0.0));
    SystemState<MainExecutionPolicy> state(system);
    state.save();
    Vec3d initial = rigid_bodies.getOriginLocation(index);
    rigid_bodies.stepBy(0.5);
    Vec3d moved = rigid_bodies.getOriginLocation(index);
    EXPECT_GT((moved - initial).norm(), 0.1);
    state.restore();
    EXPECT_EQ((rigid_bodies.getOriginLocation(index) - initial).norm(), 0.0);
    EXPECT_EQ(rigid_bodies.getSystemTime(), 0.0);
    rigid_bodies.stepBy(0.5);
    EXPECT_EQ((rigid_bodies.getOriginLocation(index) - moved).norm(), 0.0);
}

TEST(io_environment, folders_of_systems)
{
    fs::path folder = fs::path("test_io_environment_" + std::to_string(std::random_device{}()));
    ASSERT_FALSE(fs::exists(folder));
    BoundingBoxd bounds(Vecd::Zero(), Vecd::Ones());
    {
        SPHSystem first(bounds, 0.1);
        first.getIOEnvironment().resetOutputFolder((folder / "first").string());
        {
            SPHSystem second(bounds, 0.1);
            EXPECT_EQ(&IO::getEnvironment(), &second.getIOEnvironment());
            EXPECT_EQ(second.getIOEnvironment().OutputFolderName(), "./output");
            second.getIOEnvironment().resetOutputFolder((folder / "second").string());
            EXPECT_FALSE(fs::exists(folder)); // nothing is written yet
            first.writeSystemDomainShapeToVtp();
            EXPECT_TRUE(fs::exists(folder / "first" / "ShapeSPHSystemDomain.vtp"));
            EXPECT_FALSE(fs::exists(folder / "second"));
        }
        EXPECT_EQ(&IO::getEnvironment(), &first.getIOEnvironment());
    }
    std::ofstream(folder / "first" / "data_of_user.txt") << "data";
    {
        SPHSystem again(bounds, 0.1);
        again.getIOEnvironment().resetOutputFolder((folder / "first").string());
        again.writeSystemDomainShapeToVtp();
    }
    EXPECT_TRUE(fs::exists(folder / "first" / "data_of_user.txt"));
    fs::remove_all(folder); // created by this test
}
