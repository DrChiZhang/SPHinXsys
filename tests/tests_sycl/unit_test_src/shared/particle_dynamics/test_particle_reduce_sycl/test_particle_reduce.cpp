#include "device_copyable_variable.h"
#include "loop_range.h"
#include "particle_iterators.h"
#include "particle_iterators_sycl.h"
#include "reduce_functors.h"
#include "sphinxsys_variable_sycl.hpp"

#include <gtest/gtest.h>

using namespace SPH;
using TorqueAndForce = std::pair<Vec3d, Vec3d>;

TEST(particle_reduce, test_sycl)
{
    StdVec<Vec3d> torques(10000);
    StdVec<Vec3d> forces(10000);
    for (UnsignedInt i = 0; i != torques.size(); ++i)
    {
        torques[i] = Vec3d(rand_uniform(-1.0, 1.0),
                               rand_uniform(-1.0, 1.0),
                               rand_uniform(-1.0, 1.0));
        forces[i] = Vec3d(rand_uniform(-1.0, 1.0),
                              rand_uniform(-1.0, 1.0),
                              rand_uniform(-1.0, 1.0));
    }

    TorqueAndForce sum = particle_reduce(
        SequencedPolicy{}, IndexRange(0, torques.size()),
        ZeroData<TorqueAndForce>::value, ReduceSum<TorqueAndForce>(),
        [&](size_t i)
        {
            Vec3d a = torques[i].cross(forces[i]);
            return TorqueAndForce(a, forces[i]);
        });

    DiscreteVariable<Vec3d> dv_torque("Torque", torques.size());
    DiscreteVariable<Vec3d> dv_force("Force", forces.size());

    Vec3d *torque = dv_torque.Data();
    Vec3d *force = dv_force.Data();
    for (UnsignedInt i = 0; i != dv_torque.getSize(); ++i)
    {
        torque[i] = torques[i];
        force[i] = forces[i];
    }
    SingleVariable<UnsignedInt> sv_total_particles("TotalParticles", dv_torque.getSize());

    Vec3d *torque_ck = dv_torque.DelegatedData(ParallelPolicy{});
    Vec3d *force_ck = dv_force.DelegatedData(ParallelPolicy{});
    TorqueAndForce sum_ck = particle_reduce<ReduceSum<TorqueAndForce>>(
        LoopRangeCK<ParallelPolicy, SPHBody>(&sv_total_particles),
        ReduceReference<ReduceSum<TorqueAndForce>>::value,
        [=](size_t i)
        {
            Vec3d a = torque_ck[i].cross(force_ck[i]);
            return TorqueAndForce(a, force_ck[i]);
        });

    Vec3d *torque_sycl = dv_torque.DelegatedData(ParallelDevicePolicy{});
    Vec3d *force_sycl = dv_force.DelegatedData(ParallelDevicePolicy{});
    TorqueAndForce sum_sycl = particle_reduce<ReduceSum<TorqueAndForce>>(
        LoopRangeCK<ParallelDevicePolicy, SPHBody>(&sv_total_particles),
        ReduceReference<ReduceSum<TorqueAndForce>>::value,
        [=](size_t i)
        {
            Vec3d a = torque_sycl[i].cross(force_sycl[i]);
            return TorqueAndForce(a, force_sycl[i]);
        });
    EXPECT_EQ(sum, sum_ck);
    EXPECT_EQ(sum, sum_sycl);
}

int main(int argc, char *argv[])
{
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
