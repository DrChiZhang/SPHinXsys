/** The own dynamics of single rigid bodies gives the same motion as Simbody. */
#include "all_simbody.h"
#include "rigid_body_system.h"
#include "sphinxsys.h"
#include <gtest/gtest.h>
using namespace SPH;

const RigidBodyMassProperties properties{
    2.0, Vec3d(0.3, -0.2, 0.5),
    Mat3d{{0.8, 0.1, -0.05}, {0.1, 1.1, 0.07}, {-0.05, 0.07, 1.6}}};
const Vec3d gravity(0.5, -1.0, -9.81), torque(0.6, -0.4, 0.9), force(1.0, 2.0, -3.0);
const Vec3d joint_location(0.1, 0.4, -0.3);
const Mat3d joint_axes = (Rotation3d(0.7, Vec3d(1.0, 2.0, -0.5).normalized())).toRotationMatrix();
const Vec3d cable_end(0.6, -0.2, 0.9), anchor(1.0, -0.5, 1.6);
const Real stiffness = 200.0, slack_length = 0.5, dissipation = 0.3, damping = 1.7;

template <class MobilizedBodyType>
void compare(JointType joint_type, const StdVec<Real> &initial_velocity, bool with_cable, bool with_damping)
{
    SimTK::Rotation axes(EigenToSimTK(joint_axes)); // orthonormalized by Simbody
    SimTK::MultibodySystem simbody;
    SimTK::SimbodyMatterSubsystem matter(simbody);
    SimTK::GeneralForceSubsystem forces(simbody);
    SimTK::CableTrackerSubsystem cables(simbody);
    const Mat3d &I = properties.inertia_;
    SimTK::Body::Rigid rigid(SimTK::MassProperties(
        properties.mass_, SimTK::Vec3(0), SimTK::Inertia(I(0, 0), I(1, 1), I(2, 2), I(0, 1), I(0, 2), I(1, 2))));
    MobilizedBodyType mobod(matter.Ground(), SimTK::Transform(axes, EigenToSimTK(joint_location)), rigid,
                            SimTK::Transform(axes, EigenToSimTK(Vec3d(joint_location - properties.mass_center_))));
    SimTK::Force::UniformGravity uniform_gravity(forces, matter, EigenToSimTK(gravity));
    SimTK::Force::DiscreteForces discrete_forces(forces, matter);
    if (with_cable)
    {
        SimTK::CablePath path(cables, matter.Ground(), EigenToSimTK(anchor),
                              mobod, EigenToSimTK(Vec3d(cable_end - properties.mass_center_)));
        SimTK::CableSpring(forces, path, stiffness, slack_length, dissipation);
    }
    if (with_damping)
        SimTK::Force::MobilityLinearDamper(forces, mobod, SimTK::MobilizerUIndex(0), damping);
    SimTK::State state = simbody.realizeTopology();
    simbody.realizeModel(state);
    ASSERT_EQ(size_t(mobod.getNumU(state)), initial_velocity.size());
    for (size_t k = 0; k != initial_velocity.size(); ++k)
        mobod.setOneU(state, SimTK::UIndex(k), initial_velocity[k]);
    discrete_forces.setOneBodyForce(state, mobod, SimTK::SpatialVec(EigenToSimTK(torque), EigenToSimTK(force)));
    SimTK::RungeKuttaMersonIntegrator integrator(simbody);
    integrator.setAccuracy(1.0e-10);
    integrator.initialize(state);

    RigidBodySystem system;
    UnsignedInt body = system.addBody("body", properties, joint_type, joint_location, joint_axes);
    system.setGravity(gravity);
    system.updateForceOnBody(body, TorqueAndForce(torque, force));
    if (with_cable)
        system.addSpringCable(body, cable_end, anchor, stiffness, slack_length, dissipation);
    if (with_damping)
        system.addJointDamping(body, 0, damping);
    // The coordinates have the same order as those of Simbody.
    Vec3d angular_velocity = Vec3d::Zero(), velocity = Vec3d::Zero();
    if (joint_type == JointType::Pin || joint_type == JointType::Planar)
        angular_velocity[2] = initial_velocity[0];
    if (joint_type == JointType::Planar)
        velocity = Vec3d(initial_velocity[1], initial_velocity[2], 0.0);
    if (joint_type == JointType::Slider)
        velocity[0] = initial_velocity[0];
    if (joint_type == JointType::Free)
    {
        angular_velocity = Vec3d(initial_velocity[0], initial_velocity[1], initial_velocity[2]);
        velocity = Vec3d(initial_velocity[3], initial_velocity[4], initial_velocity[5]);
    }
    system.setVelocity(body, joint_axes * angular_velocity, joint_axes * velocity);

    for (Real time : {0.0, 0.25, 0.5, 1.0, 2.0})
    {
        while (integrator.getTime() < time)
            integrator.stepTo(time);
        while (system.getSystemTime() < time)
            system.stepBy(SMIN(Real(5.0e-5), time - system.getSystemTime()));
        const SimTK::State &current = integrator.getState();
        simbody.realize(current, SimTK::Stage::Acceleration);
        RigidBodyState own = system.getRigidBodyState(body);
        const Real tolerance = 1.0e-6;
        EXPECT_LT((own.origin_location_ - SimTKToEigen(mobod.getBodyOriginLocation(current))).norm(), tolerance) << time;
        EXPECT_LT((own.rotation_ - SimTKToEigen(SimTK::Mat33(mobod.getBodyRotation(current)))).norm(), tolerance) << time;
        EXPECT_LT((own.origin_velocity_ - SimTKToEigen(mobod.getBodyOriginVelocity(current))).norm(), tolerance) << time;
        EXPECT_LT((own.angular_velocity_ - SimTKToEigen(mobod.getBodyAngularVelocity(current))).norm(), tolerance) << time;
        EXPECT_LT((own.origin_acceleration_ - SimTKToEigen(mobod.getBodyOriginAcceleration(current))).norm(), 100 * tolerance) << time;
        EXPECT_LT((own.angular_acceleration_ - SimTKToEigen(mobod.getBodyAngularAcceleration(current))).norm(), 100 * tolerance) << time;
    }
    // the comparison would be meaningless if nothing moved
    const Real motion = (system.getOriginLocation(body) - properties.mass_center_).norm();
    EXPECT_EQ(motion > 1.0e-2, joint_type != JointType::Weld);
}

TEST(comparison_with_simbody, weld) { compare<SimTK::MobilizedBody::Weld>(JointType::Weld, {}, true, false); }
TEST(comparison_with_simbody, pin) { compare<SimTK::MobilizedBody::Pin>(JointType::Pin, {2.0}, false, true); }
TEST(comparison_with_simbody, pin_cable) { compare<SimTK::MobilizedBody::Pin>(JointType::Pin, {-1.0}, true, false); }
TEST(comparison_with_simbody, slider) { compare<SimTK::MobilizedBody::Slider>(JointType::Slider, {1.0}, true, true); }
TEST(comparison_with_simbody, planar) { compare<SimTK::MobilizedBody::Planar>(JointType::Planar, {3.0, 0.5, -0.7}, false, true); }
TEST(comparison_with_simbody, planar_cable) { compare<SimTK::MobilizedBody::Planar>(JointType::Planar, {3.0, 0.5, -0.7}, true, false); }
TEST(comparison_with_simbody, free) { compare<SimTK::MobilizedBody::Free>(JointType::Free, {1.0, 3.0, -2.0, 0.4, 0.5, 0.6}, false, true); }
TEST(comparison_with_simbody, free_cable) { compare<SimTK::MobilizedBody::Free>(JointType::Free, {1.0, 3.0, -2.0, 0.4, 0.5, 0.6}, true, true); }

int main(int argc, char *argv[])
{
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
