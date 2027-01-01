/**
 * @brief Small dambreak cases in tanks which can be moved, computed together in one system.
 */
#ifndef ENVIRONMENTS_CASE_H
#define ENVIRONMENTS_CASE_H

#include "sphinxsys.h"
#include <gtest/gtest.h>

using namespace SPH;

const Real dp = 0.1, BW = 4 * dp, rho0 = 1.0, c0 = 20.0;
const Vecd tank(1.0, 1.0, 0.6), water(0.6, 0.6, 0.6);
const Vecd default_gravity(0.0, -1.0, 0.0);

class TankShape : public ComplexShape
{
  public:
    TankShape() : ComplexShape("Tank")
    {
        add<GeometricShapeBox>(Transform(0.5 * tank), 0.5 * tank + BW * Vecd::Ones());
        subtract<GeometricShapeBox>(Transform(0.5 * tank), 0.5 * tank);
    }
};

inline EnvironmentTiling tilingOfTanks(UnsignedInt number)
{
    return EnvironmentTiling(BoundingBoxd(-BW * Vecd::Ones(), tank + BW * Vecd::Ones()), number, dp);
}

class Tanks
{
  public:
    using Policy = MainExecutionPolicy;
    EnvironmentTiling tiling;
    SPHSystem system;
    FluidBody fluid;
    SolidBody wall;
    Environments environments;
    Inner<> inner;
    Contact<> contact;
    UpdateCellLinkedList<Policy, RealBody> fluid_cells, wall_cells;
    UpdateRelation<Policy, Inner<>, Contact<>> update_relation;
    ParticleSortCK<Policy> sort;
    StateDynamics<Policy, EnvironmentGravityForceCK> gravity;
    StateDynamics<Policy, fluid_dynamics::AdvectionStepSetup> setup;
    StateDynamics<Policy, fluid_dynamics::UpdateParticlePosition> update_position;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep1stHalfWithWallRiemannCK> first_half;
    InteractionDynamicsCK<Policy, fluid_dynamics::AcousticStep2ndHalfWithWallRiemannCK> second_half;
    InteractionDynamicsCK<Policy, fluid_dynamics::CompressionSummation<Inner<>, Contact<>>> summation;
    StateDynamics<Policy, fluid_dynamics::DensityRegularization<SPHBody, WeaklyCompressibleFluid, FreeSurface>> regularization;
    InteractionDynamicsCK<Policy, fluid_dynamics::FreeSurfaceIndicationComplexSpatialTemporalCK> indicator;
    ReduceDynamicsCK<Policy, TotalKineticEnergyCK> kinetic_energy;
    EnvironmentReduceCK<Policy, TotalKineticEnergyCK> kinetic_energies;
    EnvironmentReduceCK<Policy, EnvironmentMechanicalEnergyCK> energies;
    EnvironmentReduceCK<Policy, QuantityAverage<Vecd>> average_positions;
    EnvironmentMotionCK<Policy> motion;
    EnvironmentState<Policy> state;
    StdVec<UnsignedInt> lattice_order; // original IDs in the same order for all environments
    int steps = 0;

    FluidBody &withParticles(FluidBody &body)
    {
        body.defineMatterMaterial<WeaklyCompressibleFluid>(rho0, c0);
        body.generateParticles<BaseParticles, Lattice>();
        environments.addBody(body);
        return body;
    }

    SolidBody &withParticles(SolidBody &body)
    {
        body.defineMatterMaterial<Solid>();
        body.generateParticles<BaseParticles, Lattice>();
        environments.addBody(body);
        StateDynamics<ParallelPolicy, NormalFromBodyShapeCK>(body).exec();
        return body;
    }

    explicit Tanks(UnsignedInt number)
        : tiling(tilingOfTanks(number)), system(tiling.SystemBounds(), dp),
          fluid(system, EnvironmentShape::create<GeometricShapeBox>(tiling, Transform(0.5 * water), 0.5 * water, "Water")),
          wall(system, EnvironmentShape::create<TankShape>(tiling)), environments(system, tiling),
          inner(withParticles(fluid)), contact(fluid, withParticles(wall)),
          fluid_cells(fluid), wall_cells(wall), update_relation(inner, contact), sort(fluid),
          gravity(fluid, environments, default_gravity),
          setup(fluid), update_position(fluid), first_half(inner, contact), second_half(inner, contact),
          summation(inner, contact), regularization(fluid), indicator(inner, contact),
          kinetic_energy(fluid), kinetic_energies(environments, fluid),
          energies(environments, fluid, environments), average_positions(environments, fluid, "Position"),
          motion(environments, wall, 0.5 * tank), state(environments)
    {
        findLatticeOrder();
        gravity.exec();
        updateConfiguration();
        state.save();
    }

    void updateConfiguration()
    {
        wall_cells.exec();
        fluid_cells.exec();
        update_relation.exec();
    }

    /** Fixed time steps are used, as otherwise the environments have an influence on each other. */
    void run(int advection_steps)
    {
        const Real dt = 0.002;
        for (int n = 0; n != advection_steps; ++n)
        {
            summation.exec();
            regularization.exec();
            setup.exec();
            indicator.exec();
            for (int k = 0; k != 4; ++k)
            {
                first_half.exec(dt);
                motion.exec(dt);
                second_half.exec(dt);
                system.svPhysicalTime().incrementValue(dt);
            }
            update_position.exec();
            if (++steps % 10 == 0)
                sort.exec();
            updateConfiguration();
        }
    }

    /** Positions of the fluid in the frame of the environment, always in the same order. */
    StdVec<Vecd> positions(UnsignedInt environment)
    {
        BaseParticles &particles = fluid.getBaseParticles();
        DiscreteVariable<UnsignedInt> *dv_id = particles.getVariableByName<UnsignedInt>("OriginalID");
        DiscreteVariable<UnsignedInt> *dv_environment = environments.dvEnvironmentID(particles);
        dv_id->prepareForOutput(Policy{});
        dv_environment->prepareForOutput(Policy{});
        particles.dvParticlePosition()->prepareForOutput(Policy{});
        UnsignedInt total = particles.TotalRealParticles(), number = total / tiling.NumberOfEnvironments();
        StdVec<Vecd> result(number, MaxReal * Vecd::Ones());
        for (UnsignedInt i = 0; i != total; ++i)
            if (dv_environment->Data()[i] == environment)
                result[lattice_order[dv_id->Data()[i]]] =
                    particles.dvParticlePosition()->Data()[i] - tiling.Offset(environment);
        return result;
    }

  private:
    void findLatticeOrder()
    {
        BaseParticles &particles = fluid.getBaseParticles();
        StdVec<UnsignedInt> numbers(tiling.NumberOfEnvironments(), 0);
        for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
            lattice_order.push_back(numbers[environments.dvEnvironmentID(particles)->Data()[i]]++);
        for (UnsignedInt number : numbers)
            EXPECT_EQ(number, 216u);
    }
};

inline Real difference(const StdVec<Vecd> &a, const StdVec<Vecd> &b)
{
    EXPECT_EQ(a.size(), b.size());
    Real result = 0.0;
    for (size_t i = 0; i != SMIN(a.size(), b.size()); ++i)
        result = SMAX(result, (a[i] - b[i]).norm());
    return result;
}

/** Only round-off errors are allowed, which depend on the place and on the order of parallel computing. */
#if SPHINXSYS_USE_SYCL
const Real tolerance = 2.0e-5;
#else
const Real tolerance = 1.0e-12;
#endif
#endif // ENVIRONMENTS_CASE_H
