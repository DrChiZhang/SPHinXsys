#include "environments.h"

#include "base_body.h"
#include "base_particles.hpp"
#include "sph_system.h"
#include "sphinxsys_error.h"

namespace SPH
{
//=================================================================================================//
EnvironmentTiling::EnvironmentTiling(const BoundingBoxd &environment_bounds, UnsignedInt number_of_environments,
                                     Real spacing, Real gap)
    : number_of_environments_(number_of_environments), environment_bounds_(environment_bounds),
      spacing_(spacing), pitch_(Vecd::Zero()), first_offset_(Vecd::Zero()), tiles_(Arrayi::Ones())
{
    if (number_of_environments == 0 || spacing <= 0.0 || gap < 0.0 ||
        environment_bounds_.BoundSize().minCoeff() <= 0.0)
    {
        throw SPHError(__FILE__, __LINE__) << "the number of environments, the spacing and the size of the bounds"
                                           << " have to be positive and the gap must not be negative";
    }

    for (int d = 0; d != Dimensions; ++d)
    {
        // the tolerance is for the round-off error of bounds which are multiples of the spacing
        Real intervals = (environment_bounds_.BoundSize()[d] + gap) / spacing;
        pitch_[d] = spacing * std::ceil(intervals - Real(1.0e-3));
    }

    // the smallest domain in terms of its diagonal and then of its volume
    Real diagonal = MaxReal;
    int volume = MaxInt;
    int number = int(number_of_environments);
    auto divideUp = [](int a, int b)
    { return (a + b - 1) / b; };
    Arrayi tiles = Arrayi::Ones();
    for (int i = 1; i <= number; ++i)
    {
        tiles[0] = i;
        int remaining = divideUp(number, i);
        for (int j = 1; j <= (Dimensions == 2 ? 1 : remaining); ++j)
        {
            tiles[1] = Dimensions == 2 ? remaining : j;
            tiles[Dimensions - 1] = Dimensions == 2 ? remaining : divideUp(remaining, j);
            Real new_diagonal = (tiles.template cast<Real>() * pitch_.array()).matrix().norm();
            int new_volume = tiles.prod();
            Real tolerance = Real(1.0e-4) * pitch_.norm();
            if (new_diagonal < diagonal - tolerance ||
                (new_diagonal < diagonal + tolerance && new_volume < volume))
            {
                diagonal = new_diagonal;
                volume = new_volume;
                tiles_ = tiles;
            }
        }
    }

    for (int d = 0; d != Dimensions; ++d)
    {
        first_offset_[d] = -spacing * std::round(Real(0.5) * Real(tiles_[d] - 1) * pitch_[d] / spacing);
    }
}
//=================================================================================================//
Vecd EnvironmentTiling::Offset(UnsignedInt environment) const
{
    Vecd offset = first_offset_;
    int index = int(environment);
    for (int d = 0; d != Dimensions; ++d)
    {
        offset[d] += Real(index % tiles_[d]) * pitch_[d];
        index /= tiles_[d];
    }
    return offset;
}
//=================================================================================================//
Vecd EnvironmentTiling::LocalPosition(const Vecd &position, UnsignedInt environment) const
{
    const Real unit = Real(1.0e-3) * spacing_;
    Vecd result = position - Offset(environment) - environment_bounds_.lower_;
    for (int d = 0; d != Dimensions; ++d)
        result[d] = std::round(result[d] / unit) * unit;
    return result + environment_bounds_.lower_;
}
//=================================================================================================//
BoundingBoxd EnvironmentTiling::SystemBounds() const
{
    Vecd lower = environment_bounds_.lower_ + first_offset_;
    return BoundingBoxd(lower, lower + (tiles_.template cast<Real>() * pitch_.array()).matrix());
}
//=================================================================================================//
UnsignedInt EnvironmentTiling::EnvironmentFromPosition(const Vecd &position) const
{
    Vecd distance = position - first_offset_ - environment_bounds_.lower_;
    UnsignedInt environment = 0;
    for (int d = Dimensions - 1; d >= 0; --d)
    {
        int index = int(std::floor(distance[d] / pitch_[d]));
        if (index < 0 || index >= tiles_[d])
        {
            return number_of_environments_;
        }
        environment = environment * UnsignedInt(tiles_[d]) + UnsignedInt(index);
    }
    return SMIN(environment, number_of_environments_);
}
//=================================================================================================//
StdVec<Vecd> EnvironmentTiling::repeat(const StdVec<Vecd> &positions) const
{
    StdVec<Vecd> all_positions;
    for (UnsignedInt k = 0; k != number_of_environments_; ++k)
    {
        for (const Vecd &position : positions)
        {
            all_positions.push_back(position + Offset(k));
        }
    }
    return all_positions;
}
//=================================================================================================//
EnvironmentShape::EnvironmentShape(const EnvironmentTiling &tiling, Shape &shape)
    : Shape(shape.Name()), tiling_(tiling), shape_(&shape) {}
//=================================================================================================//
EnvironmentShape::EnvironmentShape(const EnvironmentTiling &tiling, UniquePtr<Shape> shape)
    : Shape(shape->Name()), tiling_(tiling), shape_(shape.get())
{
    shape_keeper_.movePtr(std::move(shape));
}
//=================================================================================================//
bool EnvironmentShape::checkContain(const Vecd &probe_point, bool BOUNDARY_INCLUDED)
{
    UnsignedInt environment = tiling_.EnvironmentFromPosition(probe_point);
    return environment != tiling_.NumberOfEnvironments() &&
           shape_->checkContain(tiling_.LocalPosition(probe_point, environment), BOUNDARY_INCLUDED);
}
//=================================================================================================//
Vecd EnvironmentShape::findNormalDirection(const Vecd &probe_point)
{
    UnsignedInt environment = tiling_.EnvironmentFromPosition(probe_point);
    return environment == tiling_.NumberOfEnvironments()
               ? Shape::findNormalDirection(probe_point)
               : shape_->findNormalDirection(tiling_.LocalPosition(probe_point, environment));
}
//=================================================================================================//
Vecd EnvironmentShape::findClosestPoint(const Vecd &probe_point)
{
    UnsignedInt environment = tiling_.EnvironmentFromPosition(probe_point);
    if (environment != tiling_.NumberOfEnvironments())
    {
        Vecd offset = tiling_.Offset(environment);
        return shape_->findClosestPoint(probe_point - offset) + offset;
    }

    Real distance = MaxReal;
    Vecd closest_point = Vecd::Zero();
    for (UnsignedInt k = 0; k != tiling_.NumberOfEnvironments(); ++k)
    {
        Vecd offset = tiling_.Offset(k);
        Vecd point = shape_->findClosestPoint(probe_point - offset) + offset;
        Real new_distance = (probe_point - point).norm();
        if (new_distance < distance)
        {
            distance = new_distance;
            closest_point = point;
        }
    }
    return closest_point;
}
//=================================================================================================//
BoundingBoxd EnvironmentShape::findBounds()
{
    BoundingBoxd bounds = shape_->getBounds();
    Vecd lower = MaxReal * Vecd::Ones();
    Vecd upper = -MaxReal * Vecd::Ones();
    for (UnsignedInt k = 0; k != tiling_.NumberOfEnvironments(); ++k)
    {
        lower = lower.cwiseMin(bounds.lower_ + tiling_.Offset(k));
        upper = upper.cwiseMax(bounds.upper_ + tiling_.Offset(k));
    }
    return BoundingBoxd(lower, upper);
}
//=================================================================================================//
Environments::Environments(SPHSystem &sph_system, const EnvironmentTiling &tiling)
    : sph_system_(sph_system), tiling_(tiling),
      dv_origin_(origin_keeper_.createPtr<DiscreteVariable<Vecd>>(
          "EnvironmentOrigin", tiling.NumberOfEnvironments(),
          [&](UnsignedInt k) -> Vecd
          { return tiling.Offset(k); })),
      start_times_(tiling.NumberOfEnvironments(), sph_system.svPhysicalTime().getValue()) {}
//=================================================================================================//
void Environments::addBody(SPHBody &sph_body)
{
    if (std::find(bodies_.begin(), bodies_.end(), &sph_body) != bodies_.end())
    {
        throw SPHError(__FILE__, __LINE__) << "body '" << sph_body.Name() << "' has already been added";
    }

    BaseParticles &particles = sph_body.getBaseParticles();
    Vecd *pos = particles.dvParticlePosition()->Data();
    for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
    {
        if (tiling_.EnvironmentFromPosition(pos[i]) == NumberOfEnvironments())
        {
            throw SPHError(__FILE__, __LINE__) << "body '" << sph_body.Name() << "' has a particle at ("
                                               << pos[i].transpose() << ") outside of all environments";
        }
    }
    UnsignedInt total_real_particles = particles.TotalRealParticles();
    particles.registerDiscreteVariable<UnsignedInt>(
        "EnvironmentID", particles.ParticlesBound(),
        [&](UnsignedInt i) -> UnsignedInt
        { return i < total_real_particles ? tiling_.EnvironmentFromPosition(pos[i]) : 0; });
    particles.addEvolvingVariable<UnsignedInt>("EnvironmentID");
    bodies_.push_back(&sph_body);
}
//=================================================================================================//
DiscreteVariable<UnsignedInt> *Environments::dvEnvironmentID(BaseParticles &particles)
{
    if (std::find(bodies_.begin(), bodies_.end(), &particles.getSPHBody()) == bodies_.end())
    {
        throw SPHError(__FILE__, __LINE__) << "body '" << particles.getBodyName()
                                           << "' has not been added to the environments";
    }
    return particles.getVariableByName<UnsignedInt>("EnvironmentID");
}
//=================================================================================================//
Real Environments::EnvironmentTime(UnsignedInt environment) const
{
    checkEnvironment(environment);
    return sph_system_.svPhysicalTime().getValue() - start_times_[environment];
}
//=================================================================================================//
void Environments::setEnvironmentTime(UnsignedInt environment, Real time)
{
    checkEnvironment(environment);
    start_times_[environment] = sph_system_.svPhysicalTime().getValue() - time;
}
//=================================================================================================//
void Environments::checkEnvironment(UnsignedInt environment) const
{
    if (environment >= NumberOfEnvironments())
    {
        throw SPHError(__FILE__, __LINE__) << "there is no environment " << environment
                                           << ", the number of environments is " << NumberOfEnvironments();
    }
}
//=================================================================================================//
void Environments::checkEntry(UnsignedInt environment, UnsignedInt entry, UnsignedInt width) const
{
    checkEnvironment(environment);
    if (entry >= width)
    {
        throw SPHError(__FILE__, __LINE__) << "there is no entry " << entry << ", the variable has "
                                           << width << " for each environment";
    }
}
//=================================================================================================//
void Environments::checkNumber(size_t number_of_values, UnsignedInt width) const
{
    if (number_of_values != size_t(NumberOfEnvironments()) * width)
    {
        throw SPHError(__FILE__, __LINE__) << number_of_values << " values are given for " << NumberOfEnvironments()
                                           << " environments with " << width << " for each of them";
    }
}
//=================================================================================================//
} // namespace SPH
