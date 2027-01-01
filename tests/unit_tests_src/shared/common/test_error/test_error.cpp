/**
 * @brief The library reports errors by exceptions, so that the process continues
 * and the simulation can be set up again.
 */
#include "sphinxsys.h"
#include <gtest/gtest.h>

using namespace SPH;

TEST(sph_error, message_and_location)
{
    try
    {
        throw SPHError("file.cpp", 12) << "value " << 3 << " of '" << std::string("name") << "'";
    }
    catch (const std::exception &e)
    {
        EXPECT_STREQ(e.what(), "value 3 of 'name'\nfile.cpp:12");
    }
}

TEST(sph_error, library_errors_are_catchable)
{
    EXPECT_THROW(GeometricBox(Vecd(1.0, -1.0, 1.0)), SPHError);
    EXPECT_THROW(GeometricBall(-1.0), SPHError);
    int *null_pointer = nullptr;
    EXPECT_THROW(checkPointer(null_pointer, "pointer", "test"), SPHError);
    XmlParser parser("parser");
    EXPECT_THROW(parser.loadXmlFile("./input/not_existing.xml"), SPHError);
}

TEST(sph_error, invalid_command_line)
{
    SPHSystem system(BoundingBoxd(Vecd::Zero(), Vecd::Ones()), 0.1);
    char program[] = "test", unknown[] = "--unknown=1", level[] = "--log_level=9";
    char *unknown_option[] = {program, unknown};
    char *invalid_level[] = {program, level};
#ifdef BOOST_AVAILABLE
    EXPECT_THROW(system.handleCommandlineOptions(2, unknown_option), SPHError);
    EXPECT_THROW(system.handleCommandlineOptions(2, invalid_level), SPHError);
#endif
    EXPECT_THROW(system.setLogLevel(7), SPHError);
}

TEST(sph_error, simulation_after_error)
{
    for (int run = 0; run != 3; ++run)
    {
        auto shape = makeShared<GeometricShapeBox>(Transform(), 0.5 * Vecd::Ones(), "Shape");
        SPHSystem system(shape->getBounds(), 0.1);
        SolidBody body(system, shape);
        body.defineMatterMaterial<Solid>();
        body.generateParticles<BaseParticles, Lattice>();
        BaseParticles &particles = body.getBaseParticles();
        EXPECT_EQ(particles.TotalRealParticles(), 1000u);

        InnerRelation inner(body);
        body.updateCellLinkedList();
        inner.updateConfiguration();
        EXPECT_GT(inner.inner_configuration_[500].current_size_, 0u);
        // no buffer particles are reserved, the error leaves all objects to be destroyed as usual
        EXPECT_THROW(particles.checkEnoughReserve(), SPHError);
    }
}
