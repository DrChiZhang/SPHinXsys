#include "base_rigid_body_system.h"

#include "adaptation.h"
#include "base_body.h"
#include "base_geometry.h"
#include "base_material.h"
#include "base_particles.hpp"
#include "vector_functions.h"

namespace SPH
{
//=================================================================================================//
RigidBodyPart::RigidBodyPart(SPHBody &body, Shape &body_part_shape)
    : BodyRegionByParticle(body, body_part_shape),
      min_spacing_sqr_(pow(body.getSPHAdaptation().MinimumSpacing(), 2)),
      total_mass_(0), initial_mass_center_(ZeroData<Vec3d>::value),
      inertia_moments_(ZeroData<Vec3d>::value), inertia_products_(ZeroData<Vec3d>::value),
      rho0_(DynamicCast<Solid>(this, body.getMatterMaterial()).ReferenceDensity()),
      Vol_(base_particles_.getVariableDataByName<Real>("VolumetricMeasure")),
      pos_(base_particles_.getVariableDataByName<Vecd>("Position"))
{
    Real body_part_volume(0);
    Vec3d mass_moment = Vec3d::Zero();
    for (size_t i = 0; i < body_part_particles_.size(); ++i)
    {
        size_t index_i = body_part_particles_[i];
        Vec3d particle_position = upgradeToVec3d(pos_[index_i]);
        Real particle_volume = Vol_[index_i];

        mass_moment += particle_volume * particle_position;
        body_part_volume += particle_volume;
    }
    initial_mass_center_ = mass_moment / body_part_volume;
    total_mass_ = rho0_ * body_part_volume;

    // computing unit inertia
    Vec3d total_inertia_moments = Vec3d::Zero();
    Vec3d total_inertia_products = Vec3d::Zero();
    for (size_t i = 0; i < body_part_particles_.size(); ++i)
    {
        size_t index_i = body_part_particles_[i];
        Vec3d particle_position = upgradeToVec3d(pos_[index_i]);
        Real particle_volume = Vol_[index_i];

        Vec3d displacement = particle_position - initial_mass_center_;

        total_inertia_moments[0] +=
            particle_volume * (displacement[1] * displacement[1] + displacement[2] * displacement[2]);
        total_inertia_moments[1] +=
            particle_volume * (displacement[0] * displacement[0] + displacement[2] * displacement[2]);
        total_inertia_moments[2] +=
            particle_volume * (displacement[0] * displacement[0] + displacement[1] * displacement[1]);
        total_inertia_products[0] -= particle_volume * displacement[0] * displacement[1];
        total_inertia_products[1] -= particle_volume * displacement[0] * displacement[2];
        total_inertia_products[2] -= particle_volume * displacement[1] * displacement[2];
    }
    inertia_moments_ = total_inertia_moments / body_part_volume;
    inertia_products_ = total_inertia_products / body_part_volume;
    if constexpr (Dimensions == 2)
    {
        inertia_moments_[2] -= min_spacing_sqr_ / 6.0; // assume a small thickness
    }
}
//=================================================================================================//
} // namespace SPH
