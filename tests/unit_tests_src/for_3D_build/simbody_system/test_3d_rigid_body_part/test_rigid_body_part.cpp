#include "simbody_system.h"
#include "sphinxsys.h"
#include <gtest/gtest.h>
using namespace SPH;

/** A solid box away from the origin and with volume other than unity,
 *  so that errors in the reference point of the inertia are not hidden. */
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

/** The first call of the Simbody integrator only reports the start of the interval. */
void advanceTo(SimbodySystem &simbody_system, Real time)
{
    for (int k = 0; k != 10 && simbody_system.getSimbodySystemTime() < time; ++k)
        simbody_system.stepSimbodySystemTo(time);
    ASSERT_NEAR(simbody_system.getSimbodySystemTime(), time, 1.0e-10);
}

TEST_F(RigidBodyPartTest, MassProperties)
{
    SolidBodyPartForSimbodyCK part(body_, shape_);
    Vec3d size = 2.0 * halfsize_;
    EXPECT_NEAR(part.getTotalMass(), rho0_ * size.prod(), 1.0e-5);
    // Lattice points underestimate the second moments by spacing^2 / 12 in each direction.
    Vec3d moment = (size.cwiseProduct(size) - spacing_ * spacing_ * Vec3d::Ones()) / 12.0;
    for (int k = 0; k != 3; ++k)
    {
        EXPECT_NEAR(part.getInitialMassCenter()[k], center_[k], 1.0e-5);
        EXPECT_NEAR(part.getInertiaMoments()[k], moment.sum() - moment[k], 1.0e-5);
        EXPECT_NEAR(part.getInertiaProducts()[k], 0.0, 1.0e-5);
    }
}

TEST_F(RigidBodyPartTest, ForceThroughMassCenterDoesNotRotate)
{
    SolidBodyPartForSimbodyCK part(body_, shape_);
    SimbodySystem simbody_system;
    std::string name = simbody_system.createRigidBody(part);
    simbody_system.createMobilizedBody(name, "Ground", "Planar"); // moves in the x-y plane
    simbody_system.addUniformGravity(Vec3d(1.0, -10.0, 0.0));
    simbody_system.initializeStateForIntegrator(1.0e-6);
    UnsignedInt index = simbody_system.getBodyIndexByName(name);
    Real time = 0.5;
    advanceTo(simbody_system, time);

    SimbodyState state = simbody_system.getSimbodyState(part.getInitialMassCenter(), index);
    EXPECT_NEAR(state.origin_location_[0], center_[0] + 0.5 * time * time, 1.0e-4);
    EXPECT_NEAR(state.origin_location_[1], center_[1] - 5.0 * time * time, 1.0e-4);
    EXPECT_NEAR((state.rotation_ - Mat3d::Identity()).norm(), 0.0, 1.0e-4);
}

TEST_F(RigidBodyPartTest, TorqueAboutMassCenterDoesNotTranslate)
{
    SolidBodyPartForSimbodyCK part(body_, shape_);
    SimbodySystem simbody_system;
    std::string name = simbody_system.createRigidBody(part);
    simbody_system.createMobilizedBody(name, "Ground", "Planar");
    simbody_system.addUniformGravity(Vec3d::Zero());
    simbody_system.initializeStateForIntegrator(1.0e-6);
    UnsignedInt index = simbody_system.getBodyIndexByName(name);
    Real torque = 3.0;
    simbody_system.updateForceOnBody(index, TorqueAndForce(Vec3d(0.0, 0.0, torque), Vec3d::Zero()));
    Real time = 0.2;
    advanceTo(simbody_system, time);

    SimbodyState state = simbody_system.getSimbodyState(part.getInitialMassCenter(), index);
    Real angular_acceleration = torque / (part.getTotalMass() * part.getInertiaMoments()[2]);
    EXPECT_NEAR(state.angular_velocity_[2], angular_acceleration * time, 1.0e-4);
    EXPECT_NEAR(state.origin_location_[0], center_[0], 1.0e-4);
    EXPECT_NEAR(state.origin_location_[1], center_[1], 1.0e-4);
}

int main(int argc, char *argv[])
{
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
