#include "particle_reserve.h"
#include "sphinxsys_error.h"

namespace SPH
{
//=================================================================================================//
size_t ReserveSizeFactor::operator()(BaseParticles &base_particles, Real particle_spacing)
{
    return std::ceil(Real(base_particles.TotalRealParticles()) * size_factor_);
}
//=================================================================================================//
void ParticleReserve::checkParticlesReserved()
{
    if (!is_particles_reserved_)
    {
        throw SPHError(__FILE__, __LINE__) << "The reserved particles are not set yet."
            << " The reserve particles should be reserved before using";
    };
}
//=================================================================================================//
void ParticleBuffer<Base>::checkEnoughBuffer(BaseParticles &base_particles)
{
    if (base_particles.TotalRealParticles() >= base_particles.ParticlesBound())
    {
        throw SPHError(__FILE__, __LINE__) << "Not enough buffer particles have been reserved."
            << " You may need to increase the particle reserve.";
    }
}
//=================================================================================================//
void ParticleBuffer<Base>::allocateBufferParticles(BaseParticles &base_particles, size_t buffer_size)
{
    base_particles.increaseParticlesBounds(buffer_size);
}
//=================================================================================================//
void Ghost<Base>::checkWithinGhostSize(const ParticlesBound &ghost_bound)
{
    if (ghost_bound.second - ghost_bound.first > ghost_size_)
    {
        throw SPHError(__FILE__, __LINE__) << "Not enough ghost particles have been reserved";
    };
}
//=================================================================================================//
IndexRange Ghost<Base>::getGhostParticleRange(const ParticlesBound &ghost_bound)
{
    return IndexRange(ghost_bound.first, ghost_bound.second);
}
//=================================================================================================//
} // namespace SPH
