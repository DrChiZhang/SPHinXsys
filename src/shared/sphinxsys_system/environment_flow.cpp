#include "environment_flow.h"

namespace SPH
{
//=================================================================================================//
EnvironmentInlets::EnvironmentInlets(const StdVec<EnvironmentInlet> &inlets, Real spacing)
    : inlets_(inlets), spacing_(spacing)
{
    for (UnsignedInt n = 0; n != inlets_.size(); ++n)
    {
        EnvironmentInlet &inlet = inlets_[n];
        if (!(inlet.direction_.norm() > 0.0 && inlet.radius_ > 0.0 && inlet.volume_ > 0.0 && inlet.speed_ >= 0.0))
        {
            throw SPHError(__FILE__, __LINE__) << "the direction, the radius and the volume of an inlet have to be positive, "
                                               << "and its speed must not be negative";
        }
        inlet.direction_.normalize();

        // the axes of the lattice are those of the frame if possible
        StdVec<Vecd> axes;
        for (int axis = 0; axis != Dimensions - 1; ++axis)
        {
            Vecd longest = Vecd::Zero();
            for (int d = 0; d != Dimensions; ++d)
            {
                Vecd candidate = Vecd::Unit(d);
                candidate -= candidate.dot(inlet.direction_) * inlet.direction_;
                for (const Vecd &other : axes)
                    candidate -= candidate.dot(other) * other;
                if (candidate.norm() > longest.norm() + 1.0e-3)
                    longest = candidate;
            }
            axes.push_back(longest.normalized());
        }

        // the lattice whose area is closest to that of the circle
        const Real face = math::pow(spacing_, Dimensions - 1);
        const Real area = Dimensions == 3 ? Pi * inlet.radius_ * inlet.radius_ : 2.0 * inlet.radius_;
        const int size = int(inlet.radius_ / spacing_) + 2;
        StdVec<Vecd> sites;
        for (int lattice = 0; lattice != (1 << (Dimensions - 1)); ++lattice)
        {
            StdVec<Vecd> candidates{Vecd::Zero()};
            for (int axis = 0; axis != Dimensions - 1; ++axis)
            {
                StdVec<Vecd> lines;
                for (const Vecd &candidate : candidates)
                    for (int i = -size; i <= size; ++i)
                        lines.push_back(candidate + (Real(i) + ((lattice >> axis) % 2 == 0 ? 0.0 : 0.5)) * spacing_ * axes[axis]);
                candidates = lines;
            }
            StdVec<Vecd> inside;
            for (const Vecd &candidate : candidates)
                if (candidate.norm() < inlet.radius_)
                    inside.push_back(candidate);
            if (!inside.empty() && (sites.empty() || ABS(Real(inside.size()) * face - area) <
                                                         ABS(Real(sites.size()) * face - area) - 1.0e-3 * face))
                sites = inside;
        }
        areas_.push_back(Real(sites.size()) * face);

        const int layers = int(inlet.volume_ / (areas_.back() * spacing_) + 0.5);
        if (layers < guided_layers_)
        {
            throw SPHError(__FILE__, __LINE__) << "the volume of an inlet has to be at least " << Real(guided_layers_) * spacing_ * areas_.back()
                                               << ", which is that in the nozzle";
        }
        for (int layer = 0; layer != layers; ++layer)
            for (const Vecd &site : sites)
                sources_.push_back({n, -(Real(layer) + Real(0.5)) * spacing_, inlet.position_ + site, inlet.direction_});
    }
}
//=================================================================================================//
bool EnvironmentInlets::isInNozzle(const Vecd &position) const
{
    for (const Source &source : sources_)
    {
        if (source.distance_ > -GuidedLength() &&
            (source.site_ + source.distance_ * source.direction_ - position).norm() < Real(0.9) * spacing_)
            return true;
    }
    return false;
}
//=================================================================================================//
ParticleGenerator<BaseParticles, Lattice, EnvironmentInlets>::ParticleGenerator(
    SPHBody &sph_body, BaseParticles &base_particles, const EnvironmentTiling &tiling, const EnvironmentInlets &inlets)
    : ParticleGenerator<BaseParticles, Lattice>(sph_body, base_particles), tiling_(tiling), inlets_(inlets) {}
//=================================================================================================//
void ParticleGenerator<BaseParticles, Lattice, EnvironmentInlets>::prepareGeometricData()
{
    ParticleGenerator<BaseParticles, Lattice>::prepareGeometricData();
    const Real volume = math::pow(lattice_spacing_, Dimensions);
    for (UnsignedInt k = 0; k != tiling_.NumberOfEnvironments(); ++k)
    {
        for (const EnvironmentInlets::Source &source : inlets_.Sources())
        {
            // those which are not yet in the nozzle wait at its start
            Real distance = SMAX(source.distance_, -inlets_.GuidedLength());
            ParticleGenerator<BaseParticles>::addPositionAndVolumetricMeasure(
                tiling_.Offset(k) + source.site_ + distance * source.direction_, volume);
        }
    }
}
//=================================================================================================//
} // namespace SPH
