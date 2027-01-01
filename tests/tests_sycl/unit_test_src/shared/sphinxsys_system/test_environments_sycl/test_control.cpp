#include "environments_case.h"

TEST(environment_control, gravity)
{
    StdVec<Vecd> gravities{default_gravity, Vecd(0.5, -1.0, 0.0), Vecd(0.0, -2.0, 0.3)};
    Tanks tanks(3);
    tanks.environments.setValues(MainExecutionPolicy{}, tanks.gravity.dvGravity(), gravities);
    tanks.gravity.exec();
    tanks.run(40);
    for (UnsignedInt k = 0; k != 3; ++k)
    {
        Tanks single(1);
        single.environments.setValue(MainExecutionPolicy{}, single.gravity.dvGravity(), 0, gravities[k]);
        single.gravity.exec();
        single.run(40);
        EXPECT_LE(difference(tanks.positions(k), single.positions(0)), tolerance);
        EXPECT_NEAR(tanks.energies.exec()[k], single.energies.exec()[0], tolerance);
    }
    EXPECT_GT(difference(tanks.positions(0), tanks.positions(1)), 0.02);
}

TEST(environment_control, motion)
{
    StdVec<Vec3d> velocities{Vec3d::Zero(), Vec3d(0.3, 0.1, 0.0), Vec3d(0.0, 0.0, 0.2)};
    StdVec<Vec3d> angular_velocities{Vec3d::Zero(), Vec3d::Zero(), Vec3d(0.0, 0.0, 1.0)};
    Tanks tanks(3);
    tanks.motion.setVelocities(velocities, angular_velocities);
    tanks.run(40);
    for (UnsignedInt k = 0; k != 3; ++k)
    {
        Tanks single(1);
        single.motion.setVelocity(0, velocities[k], angular_velocities[k]);
        single.run(40);
        EXPECT_LE(difference(tanks.positions(k), single.positions(0)), tolerance);
    }
    EXPECT_GT(difference(tanks.positions(0), tanks.positions(1)), 0.02);
}

TEST(environment_control, pose_of_solid_body)
{
    Tanks tanks(2);
    BaseParticles &particles = tanks.wall.getBaseParticles();
    auto get = [&](const std::string &name)
    {
        DiscreteVariable<Vecd> *variable = particles.getVariableByName<Vecd>(name);
        variable->prepareForOutput(MainExecutionPolicy{});
        return StdVec<Vecd>(variable->Data(), variable->Data() + particles.TotalRealParticles());
    };
    StdVec<Vecd> pos0 = get("Position"), n0 = get("NormalDirection");
    Vec3d velocity(0.1, 0.2, 0.3), angular_velocity(0.5, -1.0, 2.0);
    tanks.motion.setVelocity(1, velocity, angular_velocity);
    for (int i = 0; i != 100; ++i)
        tanks.motion.exec(0.01);
    StdVec<Vecd> pos = get("Position"), vel = get("Velocity"), n = get("NormalDirection");
    Mat3d rotation = Eigen::AngleAxis<Real>(angular_velocity.norm(), angular_velocity.normalized()).toRotationMatrix();
    UnsignedInt *id = tanks.environments.dvEnvironmentID(particles)->Data();
    Vecd center = tanks.tiling.Offset(1) + 0.5 * tank;
    for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
    {
        Vecd arm = rotation * (pos0[i] - center);
        ASSERT_LT((pos[i] - (id[i] == 1 ? Vecd(center + velocity + arm) : pos0[i])).norm(), 2.0e-5);
        ASSERT_LT((vel[i] - (id[i] == 1 ? Vecd(velocity + angular_velocity.cross(arm)) : Vecd(Vecd::Zero()))).norm(), 2.0e-5);
        ASSERT_LT((n[i] - (id[i] == 1 ? Vecd(rotation * n0[i]) : n0[i])).norm(), 2.0e-5);
    }
    tanks.motion.setPose(1, Vec3d::Zero(), Mat3d::Identity());
    tanks.motion.exec(0.0);
    EXPECT_LT(difference(get("Position"), pos0), 1.0e-6);
}
