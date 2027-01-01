#include "environments_case.h"
#include <set>

TEST(environment_tiling, places)
{
    EXPECT_EQ(tilingOfTanks(1).Offset(0), Vecd(Vecd::Zero()));
    for (UnsignedInt number : {1, 2, 7, 64, 100})
    {
        EnvironmentTiling tiling = tilingOfTanks(number);
        BoundingBoxd bounds = tiling.SystemBounds();
        for (UnsignedInt k = 0; k != number; ++k)
        {
            EXPECT_EQ(tiling.EnvironmentFromPosition(tiling.Offset(k) + 0.5 * tank), k);
            EXPECT_EQ(tiling.EnvironmentFromPosition(tiling.Offset(k) - 0.9 * BW * Vecd::Ones()), k);
            EXPECT_TRUE(bounds.checkContain(tiling.Offset(k) + tank));
            Vecd intervals = tiling.Offset(k) / dp;
            EXPECT_LT((intervals - Vecd(intervals.array().round())).norm(), 1.0e-3);
        }
        EXPECT_EQ(tiling.EnvironmentFromPosition(bounds.upper_ + dp * Vecd::Ones()), number);
        EXPECT_GE(UnsignedInt(tiling.Tiles().prod()), number);
    }
    // close to a cube and close to the origin
    BoundingBoxd bounds = tilingOfTanks(64).SystemBounds();
    EXPECT_LT(bounds.BoundSize().maxCoeff(), 1.5 * bounds.BoundSize().minCoeff());
    EXPECT_LT((bounds.lower_ + bounds.upper_ - tank).norm(), 2.1 * dp);

    EnvironmentTiling with_gap(BoundingBoxd(Vecd::Zero(), Vecd::Ones()), 8, 0.1, 0.25);
    EXPECT_NEAR((with_gap.Offset(7) - with_gap.Offset(0)).maxCoeff(), 1.3, 1.0e-5);
    EXPECT_EQ(with_gap.repeat({Vecd::Zero(), Vecd::Ones()}).size(), 16u);
    EXPECT_THROW(EnvironmentTiling(BoundingBoxd(Vecd::Zero(), Vecd::Ones()), 0, 0.1), SPHError);
}

TEST(environment_tiling, shape)
{
    EnvironmentTiling tiling = tilingOfTanks(7); // not all tiles are used
    TankShape tank_shape;
    EnvironmentShape shape(tiling, tank_shape);
    EXPECT_EQ(shape.Name(), "Tank");
    for (UnsignedInt k = 0; k != 7; ++k)
    {
        Vecd inside = tiling.Offset(k) - 0.5 * dp * Vecd::Ones(), outside = tiling.Offset(k) + 0.5 * tank;
        EXPECT_TRUE(shape.checkContain(inside));
        EXPECT_FALSE(shape.checkContain(outside));
        Vecd probe(0.1, 0.5, 0.3);
        EXPECT_LT((shape.findClosestPoint(probe + tiling.Offset(k)) -
                   tank_shape.findClosestPoint(probe) - tiling.Offset(k)).norm(), 1.0e-5);
    }
    EXPECT_LT((shape.getBounds().lower_ - tiling.SystemBounds().lower_).norm(), 1.0e-5);
}

TEST(environment_tiling, surface_at_lattice_points)
{
    const Real spacing = 0.004;
    EnvironmentTiling tiling(BoundingBoxd(-0.076 * Vecd::Ones(), 0.076 * Vecd::Ones()), 64, spacing);
    GeometricShapeBall ball(Vecd::Zero(), spacing * std::sqrt(Real(110.75)), "Ball"); // 10.5^2 + 0.5^2 + 0.5^2
    EnvironmentShape shape(tiling, ball);
    StdVec<int> numbers(64, 0);
    for (UnsignedInt k = 0; k != 64; ++k)
        for (int n = 0; n != 38 * 38 * 38; ++n)
        {
            Arrayi index(n % 38, n / 38 % 38, n / 38 / 38);
            Vecd position = tiling.Offset(k) - 0.076 * Vecd::Ones() + spacing * (index.cast<Real>().matrix() + 0.5 * Vecd::Ones());
            numbers[k] += shape.checkContain(position);
        }
    EXPECT_EQ(StdVec<int>(64, numbers[0]), numbers);
}

TEST(environments, same_as_single_simulation)
{
    Tanks single(1), many(7);
    EXPECT_GT(many.tiling.Offset(6).norm(), 1.0);
    single.run(50);
    many.run(50);
    StdVec<Vecd> reference = single.positions(0);
    Real energy = single.energies.exec()[0];
    Vecd average = single.average_positions.exec()[0];
    StdVec<Real> energies = many.energies.exec();
    StdVec<Vecd> averages = many.average_positions.exec();
    ASSERT_EQ(energies.size(), 7u);
    EXPECT_GT(difference(reference, Tanks(1).positions(0)), 0.1); // it has moved
    for (UnsignedInt k = 0; k != 7; ++k)
    {
        EXPECT_LE(difference(many.positions(k), reference), tolerance);
        EXPECT_NEAR(energies[k], energy, tolerance);
        EXPECT_LE((averages[k] - many.tiling.Offset(k) - average).norm(), tolerance);
        EXPECT_NEAR(many.environments.EnvironmentTime(k), 0.4, 1.0e-5);
    }
    StdVec<Real> kinetic_energies = many.kinetic_energies.exec();
    Real total = std::accumulate(kinetic_energies.begin(), kinetic_energies.end(), Real(0));
    EXPECT_GT(total, 0.0);
    EXPECT_NEAR(total, many.kinetic_energy.exec(), 1.0e-5 * total);
}

TEST(environments, errors)
{
    Tanks tanks(2);
    EXPECT_THROW(tanks.environments.addBody(tanks.fluid), SPHError);
    EXPECT_THROW(tanks.environments.checkEnvironment(2), SPHError);
    EXPECT_THROW(tanks.environments.getVariableByName<Real>("Unknown"), SPHError);
    EXPECT_THROW(tanks.environments.setValues(MainExecutionPolicy{}, tanks.gravity.dvGravity(), {Vecd::Zero()}), SPHError);
}
