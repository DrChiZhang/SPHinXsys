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

TEST(environment_control, free_motion_without_forces)
{
    Tanks tanks(2);
    RigidBodyMassProperties properties = tanks.motion.computeMassProperties(0, 2.0);
    EXPECT_LT((properties.mass_center_ - 0.5 * tank).norm(), 1.0e-4);
    properties.inertia_ = Vec3d(1.0, 2.0, 3.0).asDiagonal();
    tanks.motion.setFree(0, properties);
    // near the unstable axis, so that the body tumbles
    const Vec3d velocity(0.1, 0.5, 0.0), angular_velocity(0.01, 3.0, 0.02);
    tanks.motion.setVelocity(1, velocity, angular_velocity);
    const Real dt = 0.002, time = 6.0;
    Real minimum = 1.0;
    auto rotation = [&]() -> Mat3d
    { return tanks.environments.getValue(MainExecutionPolicy{}, tanks.motion.dvRotation(), 1); };
    for (int i = 0; i != int(time / dt + 0.5); ++i)
    {
        tanks.motion.exec(dt);
        minimum = SMIN(minimum, rotation()(1, 1));
    }
    EXPECT_LT(minimum, -0.9); // the intermediate axis has turned over
    Vec3d omega = tanks.environments.getValue(MainExecutionPolicy{}, tanks.motion.dvAngularVelocity(), 1);
    Mat3d inertia = rotation() * properties.inertia_ * rotation().transpose();
    EXPECT_LT((inertia * omega - properties.inertia_ * angular_velocity).norm(), 2.0e-3);
    EXPECT_NEAR(omega.dot(inertia * omega), angular_velocity.dot(properties.inertia_ * angular_velocity), 5.0e-3);
    Vec3d translation = tanks.environments.getValue(MainExecutionPolicy{}, tanks.motion.dvTranslation(), 1);
    EXPECT_LT((translation - (velocity * time + 0.5 * default_gravity * time * (time + dt))).norm(), 1.0e-3);
}

TEST(environment_control, pendulum)
{
    Tanks tanks(2);
    const Real mass = 2.0, length = 0.3, time = 3.0, dt = 0.001;
    RigidBodyMassProperties properties{mass, 0.5 * tank, Vec3d(0.02, 0.02, 0.02).asDiagonal()};
    tanks.motion.setFree(0, properties);
    EnvironmentJoint joint;
    joint.type_ = EnvironmentJointType::Hinge;
    joint.position_ = 0.5 * tank + length * Vec3d(std::sin(0.1), std::cos(0.1), 0.0);
    tanks.motion.setJoints({joint});
    tanks.environments.setValue(MainExecutionPolicy{}, tanks.gravity.dvGravity(), 1, Vecd(0.0, -2.0, 0.0));
    tanks.motion.startAverage();
    for (int i = 0; i != 1000; ++i)
        tanks.motion.exec(dt * 1.0e-3);
    tanks.motion.finishAverage();
    // the force in the direction of the gravity when released
    const Real reduced = mass * length * length / (mass * length * length + 0.02);
    Vec3d force = tanks.environments.getValue(
        MainExecutionPolicy{}, tanks.environments.getVariableByName<Vec3d>("TankJointAverageForce"), 0);
    EXPECT_NEAR(force[1], mass * (1.0 - reduced * std::sin(0.1) * std::sin(0.1)), 1.0e-3);
    for (int i = 0; i != int(time / dt + 0.5); ++i)
        tanks.motion.exec(dt);
    for (UnsignedInt k = 0; k != 2; ++k)
    {
        const Real omega = std::sqrt(Real(k + 1) * mass * length / (mass * length * length + 0.02)) *
                           (1.0 - 0.1 * 0.1 / 16.0);
        Mat3d rotation = tanks.environments.getValue(MainExecutionPolicy{}, tanks.motion.dvRotation(), k);
        // the angle from the vertical direction is initially 0.1
        EXPECT_NEAR(0.1 + std::asin(rotation(0, 1)), 0.1 * std::cos(omega * (time + dt)), 1.5e-3);
        Vec3d position = 0.5 * tank + tanks.environments.getValue(MainExecutionPolicy{}, tanks.motion.dvTranslation(), k) +
                         rotation * (joint.position_ - 0.5 * tank);
        EXPECT_LT((position - joint.position_).norm(), 1.0e-5);
        EXPECT_NEAR(rotation(2, 2), 1.0, 1.0e-6);
    }
}
