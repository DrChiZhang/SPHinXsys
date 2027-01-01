#include "scalar_functions.h"
#include "sphinxsys.h"
#include <gtest/gtest.h>
#include <numeric>
using namespace SPH;

TEST(test_scalar_functions, test_WENO)
{
    Real v1 = 1.0;
    Real v2 = 2.0;
    Real v3 = 3.0;
    Real v4 = 4.0;

    Real Left_state = getLeftStateInWeno(v1, v2, v3, v4);
    Real Right_state = getRightStateInWeno(v4, v3, v2, v1);
    EXPECT_EQ(2.5, Left_state);
    EXPECT_EQ(2.5, Right_state);
}

Real correlation(const StdVec<Real> &x, const StdVec<Real> &y)
{
    Real n = x.size(), sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
    for (size_t i = 0; i != x.size(); ++i)
    {
        sx += x[i], sy += y[i];
        sxx += x[i] * x[i], syy += y[i] * y[i], sxy += x[i] * y[i];
    }
    return (n * sxy - sx * sy) / std::sqrt((n * sxx - sx * sx) * (n * syy - sy * sy));
}

TEST(test_scalar_functions, test_rand_uniform)
{
    StdVec<Real> x, y;
    for (size_t i = 0; i != 20000; ++i)
    {
        x.push_back(rand_uniform(-1.0, 1.0));
        y.push_back(rand_uniform(-1.0, 1.0));
        ASSERT_TRUE(x.back() >= -1.0 && x.back() <= 1.0);
    }
    EXPECT_NEAR(std::accumulate(x.begin(), x.end(), Real(0)) / x.size(), 0.0, 0.03);
    EXPECT_NEAR(correlation(x, y), 0.0, 0.03);
}

TEST(test_scalar_functions, test_hashed_rand_uniform)
{
    StdVec<Real> x, y, x_next;
    for (size_t i = 0; i != 20000; ++i)
    {
        Vecd position = 0.1 * Real(i % 100) * Vecd::Ones(); // lattice-like positions
        x.push_back(hashed_rand_uniform(-1.0, 1.0, position, i, 0));
        y.push_back(hashed_rand_uniform(-1.0, 1.0, position, i, 1));
        x_next.push_back(hashed_rand_uniform(-1.0, 1.0, position, i + 1, 0));
        ASSERT_TRUE(x.back() >= -1.0 && x.back() <= 1.0);
        ASSERT_EQ(x.back(), hashed_rand_uniform(-1.0, 1.0, position, i, 0)); // reproducible
    }
    EXPECT_NEAR(std::accumulate(x.begin(), x.end(), Real(0)) / x.size(), 0.0, 0.03);
    EXPECT_NEAR(correlation(x, y), 0.0, 0.03);
    EXPECT_NEAR(correlation(x, x_next), 0.0, 0.03);
}

int main(int argc, char *argv[])
{
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
