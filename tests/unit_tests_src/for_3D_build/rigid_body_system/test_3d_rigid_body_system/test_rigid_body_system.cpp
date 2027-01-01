#include "rigid_body_system.h"
#include "sphinxsys.h"
#include <gtest/gtest.h>
using namespace SPH;

const Real tolerance = std::is_same_v<Real, double> ? 1.0e-9 : 1.0e-4;

RigidBodyMassProperties getMassProperties()
{
    Mat3d inertia;
    inertia << 0.8, 0.1, -0.05,
        0.1, 1.1, 0.07,
        -0.05, 0.07, 1.6;
    return {2.0, Vec3d(0.3, -0.2, 0.5), inertia};
}

void run(RigidBodySystem &system, Real end_time, int number_of_steps)
{
    for (int i = 0; i != number_of_steps; ++i)
        system.stepBy(end_time / number_of_steps);
}

TEST(rigid_body_system, free_rotation_conserves_momentum_and_energy)
{
    RigidBodyMassProperties properties = getMassProperties();
    RigidBodySystem system;
    UnsignedInt body = system.addBody("body", properties, JointType::Free);
    system.setVelocity(body, Vec3d(1.0, 4.0, -2.0), Vec3d(0.5, 0.0, -1.0));

    auto momentum = [&](const RigidBodyState &state) -> Vec3d
    { return state.rotation_ * properties.inertia_ * state.rotation_.transpose() * state.angular_velocity_; };
    RigidBodyState initial = system.getRigidBodyState(body);
    run(system, 5.0, 5000);
    RigidBodyState state = system.getRigidBodyState(body);

    EXPECT_GT((state.angular_velocity_ - initial.angular_velocity_).norm(), 0.1); // not a trivial rotation
    EXPECT_LT((momentum(state) - momentum(initial)).norm(), tolerance);
    EXPECT_NEAR(momentum(state).dot(state.angular_velocity_), momentum(initial).dot(initial.angular_velocity_), 10.0 * tolerance);
    EXPECT_LT((state.origin_location_ - properties.mass_center_ - 5.0 * Vec3d(0.5, 0.0, -1.0)).norm(), 10.0 * tolerance);
    EXPECT_LT((state.rotation_ * state.rotation_.transpose() - Mat3d::Identity()).norm(), tolerance);
}

TEST(rigid_body_system, joints_restrict_motion)
{
    RigidBodyMassProperties properties = getMassProperties();
    const Vec3d force(1.0, 2.0, 3.0), torque(-0.5, 0.7, 0.9);
    for (JointType type : {JointType::Weld, JointType::Slider, JointType::Planar})
    {
        RigidBodySystem system;
        UnsignedInt body = system.addBody("body", properties, type);
        system.setGravity(Vec3d(0.0, 0.0, -9.81));
        system.updateForceOnBody(body, TorqueAndForce(torque, force));
        run(system, 0.5, 50);
        RigidBodyState state = system.getRigidBodyState(body);
        Vec3d displacement = state.origin_location_ - properties.mass_center_;
        const bool move_x = type != JointType::Weld;
        const bool planar = type == JointType::Planar;
        EXPECT_NEAR(displacement[0], move_x ? 0.125 * force[0] / 2.0 : 0.0, tolerance);
        EXPECT_NEAR(displacement[1], planar ? 0.125 * force[1] / 2.0 : 0.0, tolerance);
        EXPECT_NEAR(displacement[2], 0.0, tolerance);
        EXPECT_LT((state.angular_velocity_ - Vec3d(0, 0, planar ? 0.5 * torque[2] / 1.6 : 0.0)).norm(), tolerance);
    }
}

TEST(rigid_body_system, pendulum)
{
    // pin about the y axis of the ground, 1.5 above the mass center
    RigidBodyMassProperties properties{2.0, Vec3d(0.0, 0.0, -1.5), Vec3d(0.3, 0.4, 0.5).asDiagonal()};
    Mat3d axes;
    axes << 0, 1, 0,
        0, 0, 1,
        1, 0, 0;
    RigidBodySystem system;
    UnsignedInt body = system.addBody("pendulum", properties, JointType::Pin, Vec3d::Zero(), axes);
    system.setGravity(Vec3d(0.0, 0.0, -9.81));
    const Real rate = 1.0e-3;
    system.setVelocity(body, Vec3d(0.0, rate, 0.0), Vec3d::Zero());

    const Real frequency = std::sqrt(2.0 * 9.81 * 1.5 / (0.4 + 2.0 * 1.5 * 1.5));
    const Real time = 0.5 * Pi / frequency; // largest angle after a quarter of the period
    run(system, time, 1000);
    RigidBodyState state = system.getRigidBodyState(body);
    EXPECT_NEAR(state.angular_velocity_[1] / rate, 0.0, 1.0e-3);
    EXPECT_NEAR(std::asin(state.rotation_(0, 2)) / (rate / frequency), 1.0, 1.0e-3);
    EXPECT_NEAR(state.origin_location_.norm(), 1.5, tolerance);
}

TEST(rigid_body_system, spring_cable)
{
    RigidBodyMassProperties properties{2.0, Vec3d::Zero(), Vec3d(0.1, 0.1, 0.1).asDiagonal()};
    RigidBodySystem system;
    UnsignedInt body = system.addBody("body", properties, JointType::Free);
    system.addSpringCable(body, Vec3d(0.0, 0.0, 0.2), Vec3d(0.0, 0.0, 1.0), 500.0, 1.0, 2.0);

    run(system, 1.0, 10); // shorter than the slack length
    EXPECT_EQ(system.getOriginLocation(body), Vec3d(Vec3d::Zero()));

    system.setGravity(Vec3d(0.0, 0.0, -9.81));
    run(system, 60.0, 60000);
    // the cable carries the weight after the oscillation is damped
    EXPECT_NEAR(system.getOriginLocation(body)[2], -0.2 - 2.0 * 9.81 / 500.0, 1.0e-4);
}

TEST(rigid_body_system, joint_damping)
{
    RigidBodySystem system;
    UnsignedInt body = system.addBody("body", getMassProperties(), JointType::Slider);
    system.addJointDamping(body, 0, 3.0);
    system.setVelocity(body, Vec3d::Zero(), Vec3d(1.0, 5.0, 5.0));
    run(system, 1.0, 1000);
    RigidBodyState state = system.getRigidBodyState(body);
    EXPECT_NEAR(state.origin_velocity_[0], std::exp(-1.5), tolerance);
    EXPECT_NEAR(state.origin_acceleration_[0], -1.5 * std::exp(-1.5), tolerance);
    EXPECT_THROW(system.addJointDamping(body, 1, 1.0), std::out_of_range);
}

TEST(rigid_body_system, fourth_order_and_step_division)
{
    if (!std::is_same_v<Real, double>)
        GTEST_SKIP() << "the errors are below single precision";
    auto solve = [](int number_of_steps, Real maximum_step)
    {
        RigidBodySystem system;
        UnsignedInt body = system.addBody("body", getMassProperties(), JointType::Free);
        system.setVelocity(body, Vec3d(1.0, 4.0, -2.0), Vec3d::Zero());
        system.setMaximumTimeStep(maximum_step);
        run(system, 1.0, number_of_steps);
        return system.getRigidBodyState(body).rotation_;
    };
    const Mat3d reference = solve(4000, 1.0);
    const Real ratio = (solve(20, 1.0) - reference).norm() / (solve(40, 1.0) - reference).norm();
    EXPECT_GT(ratio, 12.0);
    EXPECT_LT(ratio, 20.0);
    EXPECT_LT((solve(1, 0.025) - solve(40, 1.0)).norm(), 1.0e-12);
}

/** A solid box away from the origin and with volume other than unity. */
class RigidBodyPartTest : public ::testing::Test
{
  protected:
    Real spacing_ = 0.1;
    Vec3d center_ = Vec3d(3.0, 2.0, 1.5);
    Vec3d halfsize_ = Vec3d(1.0, 0.5, 0.3);
    Real rho0_ = 2.0;
    SPHSystem sph_system_{BoundingBoxd(Vec3d::Zero(), Vec3d(6.0, 4.0, 3.0)), spacing_};
    GeometricShapeBox shape_{Transform(center_), halfsize_, "Structure"};
    SolidBody body_{sph_system_, shape_};

    void SetUp() override
    {
        body_.defineMatterMaterial<Solid>(rho0_);
        body_.generateParticles<BaseParticles, Lattice>();
    }
};

TEST_F(RigidBodyPartTest, force_and_torque_at_mass_center)
{
    RigidBodyPart part(body_, shape_);
    Vec3d size = 2.0 * halfsize_;
    EXPECT_NEAR(part.getTotalMass(), rho0_ * size.prod(), 1.0e-5);
    RigidBodySystem system;
    UnsignedInt index = system.addBody(part, JointType::Free);
    EXPECT_EQ(system.getBodyIndexByName(part.Name()), index);
    system.setGravity(Vec3d(1.0, -10.0, 0.0));
    const Vec3d torque(0.0, 0.0, 3.0);
    system.updateForceOnBody(index, TorqueAndForce(torque, Vec3d::Zero()));
    const Real time = 0.5;
    run(system, time, 50);

    RigidBodyState state = system.getRigidBodyState(index);
    EXPECT_LT((state.origin_location_ - center_ - 0.5 * time * time * Vec3d(1.0, -10.0, 0.0)).norm(), 1.0e-5);
    const Real angular_acceleration = torque[2] / (part.getTotalMass() * part.getInertiaMoments()[2]);
    EXPECT_LT((state.angular_velocity_ - Vec3d(0.0, 0.0, angular_acceleration * time)).norm(), 1.0e-4);
}

TEST_F(RigidBodyPartTest, restart)
{
    auto createSystem = [&](RigidBodySystem &system)
    {
        system.addBody("first", getMassProperties(), JointType::Free);
        system.addBody("second", getMassProperties(), JointType::Pin, Vec3d(1.0, 0.0, 0.0));
        system.setGravity(Vec3d(1.0, -2.0, 3.0));
    };
    RigidBodySystem system, restarted;
    createSystem(system);
    createSystem(restarted);
    system.setVelocity(0, Vec3d(1.0, 4.0, -2.0), Vec3d(0.1, 0.2, 0.3));
    run(system, 1.0, 100);
    system.writeStateToXml(7);
    restarted.readStateFromXml(7);
    EXPECT_EQ(system.getSystemTime(), restarted.getSystemTime());
    run(system, 1.0, 100);
    run(restarted, 1.0, 100);
    for (UnsignedInt i : {0, 1})
    {
        EXPECT_LT((system.getOriginLocation(i) - restarted.getOriginLocation(i)).norm(), 1.0e-2 * tolerance);
        EXPECT_LT((system.getRigidBodyState(i).rotation_ - restarted.getRigidBodyState(i).rotation_).norm(), 1.0e-2 * tolerance);
    }

    RigidBodySystem other;
    other.addBody("other", getMassProperties(), JointType::Free);
    EXPECT_THROW(other.readStateFromXml(7), std::runtime_error);
    EXPECT_THROW(system.readStateFromXml(8), std::runtime_error);
}

TEST(rigid_body_system, invalid_input)
{
    RigidBodySystem system;
    RigidBodyMassProperties properties = getMassProperties();
    system.addBody("body", properties, JointType::Free);
    EXPECT_THROW(system.addBody("body", properties, JointType::Free), std::invalid_argument);
    EXPECT_THROW(system.addBody("axes", properties, JointType::Pin, Vec3d::Zero(), Mat3d::Zero()), std::invalid_argument);
    properties.mass_ = 0.0;
    EXPECT_THROW(system.addBody("massless", properties, JointType::Free), std::invalid_argument);
    EXPECT_THROW(system.getOriginLocation(1), std::out_of_range);
    EXPECT_THROW(system.getBodyIndexByName("unknown"), std::invalid_argument);
    EXPECT_THROW(system.stepBy(-0.1), std::invalid_argument);
}

int main(int argc, char *argv[])
{
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
