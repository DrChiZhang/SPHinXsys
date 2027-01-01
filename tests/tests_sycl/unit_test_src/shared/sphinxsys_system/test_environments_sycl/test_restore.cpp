#include "environments_case.h"

TEST(environment_state, restore_selected)
{
    Tanks undisturbed(7), tanks(7);
    undisturbed.run(30);
    StdVec<Vecd> after_30_steps = undisturbed.positions(0);
    undisturbed.run(30);

    tanks.run(30);
    tanks.state.restore({1, 4});
    EXPECT_EQ(tanks.environments.EnvironmentTime(1), 0.0);
    EXPECT_GT(tanks.environments.EnvironmentTime(0), 0.2);
    EXPECT_EQ(difference(tanks.positions(4), Tanks(7).positions(4)), 0.0);
    tanks.updateConfiguration();
    tanks.run(30);
    for (UnsignedInt k = 0; k != 7; ++k)
    {
        bool is_restored = k == 1 || k == 4;
        EXPECT_LE(difference(tanks.positions(k), is_restored ? after_30_steps : undisturbed.positions(k)), tolerance);
    }

    tanks.state.restoreAll();
    tanks.updateConfiguration();
    tanks.run(30);
    for (UnsignedInt k = 0; k != 7; ++k)
        EXPECT_LE(difference(tanks.positions(k), after_30_steps), tolerance);
}

TEST(environment_state, later_state_with_controls)
{
    Tanks tanks(3);
    tanks.environments.setValue(MainExecutionPolicy{}, tanks.gravity.dvGravity(), 1, Vecd(1.0, -1.0, 0.0));
    tanks.gravity.exec();
    tanks.motion.setVelocity(2, Vec3d(0.2, 0.0, 0.0), Vec3d(0.0, 0.0, 0.5));
    tanks.run(15); // the particles have been sorted
    EnvironmentState<MainExecutionPolicy> later(tanks.environments);
    later.save();
    tanks.run(20);
    StdVec<StdVec<Vecd>> reference{tanks.positions(0), tanks.positions(1), tanks.positions(2)};
    tanks.motion.setVelocity(2, Vec3d::Zero());
    tanks.environments.setValue(MainExecutionPolicy{}, tanks.gravity.dvGravity(), 1, default_gravity);
    tanks.gravity.exec();
    tanks.run(10);
    later.restore({0, 1, 2});
    EXPECT_NEAR(tanks.environments.EnvironmentTime(2), 0.12, 1.0e-5);
    tanks.updateConfiguration();
    tanks.run(20);
    for (UnsignedInt k = 0; k != 3; ++k)
        EXPECT_LE(difference(tanks.positions(k), reference[k]), tolerance);
}

TEST(environment_state, errors)
{
    Tanks tanks(2);
    EXPECT_THROW(EnvironmentState<MainExecutionPolicy>(tanks.environments).restoreAll(), SPHError);
    EXPECT_THROW(tanks.state.restore({2}), SPHError);
}
