/* ------------------------------------------------------------------------- *
 *                                SPHinXsys                                  *
 * ------------------------------------------------------------------------- *
 * SPHinXsys (pronunciation: s'finksis) is an acronym from Smoothed Particle *
 * Hydrodynamics for industrial compleX systems. It provides C++ APIs for    *
 * physical accurate simulation and aims to model coupled industrial dynamic *
 * systems including fluid, solid, multi-body dynamics and beyond with SPH   *
 * (smoothed particle hydrodynamics), a meshless computational method using  *
 * particle discretization.                                                  *
 *                                                                           *
 * SPHinXsys is partially funded by German Research Foundation               *
 * (Deutsche Forschungsgemeinschaft) DFG HU1527/6-1, HU1527/10-1,            *
 *  HU1527/12-1 and HU1527/12-4.                                             *
 *                                                                           *
 * Portions copyright (c) 2017-2025 Technical University of Munich and       *
 * the authors' affiliations.                                                *
 *                                                                           *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may   *
 * not use this file except in compliance with the License. You may obtain a *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.        *
 *                                                                           *
 * ------------------------------------------------------------------------- */
/**
 * @file 	environment_flow.h
 * @brief 	Inflow and outflow with a different number of particles in each environment.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef ENVIRONMENT_FLOW_H
#define ENVIRONMENT_FLOW_H

#include "algorithm_primitive.h"
#include "base_body.h"
#include "base_configuration_dynamics.h"
#include "base_particles.hpp"
#include "environments.h"
#include "particle_generator_lattice.h"
#include "sphinxsys_error.h"

namespace SPH
{
/** A nozzle with a round opening. Everything is given in the frame of the environment. */
struct EnvironmentInlet
{
    Vecd position_ = Vecd::Zero();   /**< center of the opening */
    Vecd direction_ = Vecd::UnitX(); /**< of the flow, a unit vector */
    Real radius_ = 0.0;
    Real volume_ = 0.0; /**< available in each environment, including the liquid in the nozzle at the start */
    Real speed_ = 0.0;  /**< initial value */
};

/**
 * @class EnvironmentInlets
 * @brief The particles of all inlets of one environment.
 * @details The particles are on a lattice in the nozzle and move in layers, whose number is given by the volume.
 * They are guided, i.e. have the given velocity, until they leave the opening.
 * The length of the guided part is larger than the cutoff radius, so that the liquid at the opening has full support.
 */
class EnvironmentInlets
{
  public:
    struct Source /**< of one particle */
    {
        UnsignedInt inlet_;
        Real distance_; /**< from the opening at the start, negative in the nozzle */
        Vecd site_;     /**< at the opening */
        Vecd direction_;
    };
    static constexpr int guided_layers_ = 4;

    EnvironmentInlets(const StdVec<EnvironmentInlet> &inlets, Real spacing);

    const StdVec<EnvironmentInlet> &Inlets() const { return inlets_; };
    const StdVec<Source> &Sources() const { return sources_; };
    Real GuidedLength() const { return Real(guided_layers_) * spacing_; };
    /** That of the lattice, which is different from that of the circle. */
    Real Area(UnsignedInt inlet) const { return areas_[inlet]; };
    /** Whether the position is in a nozzle, including half a spacing around the particles in it. */
    bool isInNozzle(const Vecd &position) const;

  protected:
    StdVec<EnvironmentInlet> inlets_;
    Real spacing_;
    StdVec<Source> sources_;
    StdVec<Real> areas_;
};

/** Particles on a lattice in the shape of the body, and those of the inlets after them, one environment after another. */
template <>
class ParticleGenerator<BaseParticles, Lattice, EnvironmentInlets> : public ParticleGenerator<BaseParticles, Lattice>
{
    const EnvironmentTiling &tiling_;
    const EnvironmentInlets &inlets_;

  public:
    ParticleGenerator(SPHBody &sph_body, BaseParticles &base_particles,
                      const EnvironmentTiling &tiling, const EnvironmentInlets &inlets);
    virtual ~ParticleGenerator() {};
    virtual void prepareGeometricData() override;
};

/**
 * @class EnvironmentFlowCK
 * @brief Activate the particles of the inlets and deactivate those in the outlets or outside of their environment.
 * @details The body is generated with EnvironmentInlets and has a fixed number of particles in each environment,
 * so that a state can be saved and restored, and the original IDs always denote the same particles.
 * The evolving variable "Active" is 1 for those taking part in the simulation. These are stored first
 * and are the real particles of the body. A deactivated particle is not used again until a state is restored.
 * The variables of the environments "InletSpeed" and "InletDistance" have one entry for each inlet.
 */
template <class ExecutionPolicy>
class EnvironmentFlowCK
{
    using Source = EnvironmentInlets::Source;

    Environments &environments_;
    SPHBody &sph_body_;
    BaseParticles &particles_;
    UnsignedInt inlets_, outlets_, particles_bound_;
    Real guided_length_, maximum_speed_;
    DiscreteVariable<UnsignedInt> *dv_environment_id_, *dv_original_id_, *dv_active_;
    DiscreteVariable<Vecd> *dv_pos_, *dv_vel_;
    DiscreteVariable<Real> *dv_speed_ = nullptr, *dv_distance_ = nullptr, *dv_previous_distance_ = nullptr;
    UniquePtr<DiscreteVariable<Source>> dv_sources_; /**< of one environment */
    DiscreteVariable<Vecd> dv_outlet_lower_, dv_outlet_upper_;
    DiscreteVariable<UnsignedInt> dv_flag_, dv_offset_, dv_permutation_;
    OperationOnDataAssemble<DiscreteVariables, UpdateSortableVariables<DiscreteVariable>> update_variables_;

    UnsignedInt scanFlags()
    {
        return exclusive_scan(ExecutionPolicy{}, dv_flag_.DelegatedData(ExecutionPolicy{}),
                              dv_offset_.DelegatedData(ExecutionPolicy{}), particles_bound_ + 1,
                              typename PlusUnsignedInt<ExecutionPolicy>::type());
    };

  public:
    /** To be defined after the velocity is registered. The outlets are boxes in the frame of the environment.
     *  Particles faster than the maximum are not removed, so that a failed simulation can be detected. */
    EnvironmentFlowCK(Environments &environments, SPHBody &sph_body, const EnvironmentInlets &inlets,
                      const StdVec<BoundingBoxd> &outlets, const BoundingBoxd &environment_bounds, Real maximum_speed)
        : environments_(environments), sph_body_(sph_body), particles_(sph_body.getBaseParticles()),
          inlets_(inlets.Inlets().size()), outlets_(outlets.size()), particles_bound_(particles_.ParticlesBound()),
          guided_length_(inlets.GuidedLength()), maximum_speed_(maximum_speed),
          dv_environment_id_(environments.dvEnvironmentID(particles_)),
          dv_original_id_(particles_.getVariableByName<UnsignedInt>("OriginalID")),
          dv_active_(particles_.registerDiscreteVariable<UnsignedInt>("Active", particles_bound_, [](UnsignedInt)
                                                                      { return UnsignedInt(1); })),
          dv_pos_(particles_.getVariableByName<Vecd>("Position")),
          dv_vel_(particles_.getVariableByName<Vecd>("Velocity")),
          dv_outlet_lower_("OutletLower", outlets_ + 1, [&](UnsignedInt n) -> Vecd
                           { return n == outlets_ ? environment_bounds.lower_ : outlets[n].lower_; }),
          dv_outlet_upper_("OutletUpper", outlets_ + 1, [&](UnsignedInt n) -> Vecd
                           { return n == outlets_ ? environment_bounds.upper_ : outlets[n].upper_; }),
          dv_flag_("FlowFlag", particles_bound_ + 1), dv_offset_("FlowOffset", particles_bound_ + 1),
          dv_permutation_("FlowPermutation", particles_bound_)
    {
        particles_.addEvolvingVariable<UnsignedInt>("Active");
        const UnsignedInt sources = inlets.Sources().size();
        const UnsignedInt environment_number = environments.NumberOfEnvironments();
        if (particles_.TotalRealParticles() != particles_bound_ || particles_bound_ < sources * environment_number)
        {
            throw SPHError(__FILE__, __LINE__) << "the particles of body '" << sph_body.Name()
                                               << "' have not been generated with the inlets";
        }
        if (inlets_ != 0)
        {
            dv_speed_ = environments.registerVariable<Real>("InletSpeed", Real(0), inlets_);
            dv_distance_ = environments.registerVariable<Real>("InletDistance", Real(0), inlets_);
            dv_previous_distance_ = environments.registerVariable<Real>("InletPreviousDistance", Real(0), inlets_);
            for (UnsignedInt n = 0; n != environment_number * inlets_; ++n)
                dv_speed_->Data()[n] = inlets.Inlets()[n % inlets_].speed_;
            dv_sources_ = makeUnique<DiscreteVariable<Source>>("InletSources", sources, [&](UnsignedInt n)
                                                               { return inlets.Sources()[n]; });
            const UnsignedInt initial = particles_bound_ - sources * environment_number;
            for (UnsignedInt n = 0; n != sources * environment_number; ++n)
            {
                if (inlets.Sources()[n % sources].distance_ < -guided_length_)
                    dv_active_->Data()[initial + n] = 0;
            }
        }
    };

    DiscreteVariable<UnsignedInt> *dvActive() { return dv_active_; };
    DiscreteVariable<Real> *dvInletSpeed() { return dv_speed_; };

    /** Store the active particles first, in the same order as before. Required before the first step and after restoring
     *  a state. Afterwards, the cell linked list and the relations have to be updated. Returns whether anything changed. */
    bool partition()
    {
        const UnsignedInt total = particles_.TotalRealParticles();
        const UnsignedInt bound = particles_bound_;
        UnsignedInt *active = dv_active_->DelegatedData(ExecutionPolicy{});
        UnsignedInt *flag = dv_flag_.DelegatedData(ExecutionPolicy{});
        UnsignedInt *offset = dv_offset_.DelegatedData(ExecutionPolicy{});
        UnsignedInt *permutation = dv_permutation_.DelegatedData(ExecutionPolicy{});
        generic_for(ExecutionPolicy{}, IndexRange(0, bound + 1),
                    [=](size_t i)
                    { flag[i] = i != bound && (active[i] != 0) != (i < total) ? 1 : 0; });
        if (scanFlags() == 0)
            return false;

        generic_for(ExecutionPolicy{}, IndexRange(0, bound + 1),
                    [=](size_t i)
                    { flag[i] = i != bound && active[i] != 0 ? 1 : 0; });
        const UnsignedInt number_of_active = scanFlags();
        generic_for(ExecutionPolicy{}, IndexRange(0, bound),
                    [=](size_t i)
                    {
                        UnsignedInt index = flag[i] != 0 ? offset[i] : number_of_active + UnsignedInt(i) - offset[i];
                        permutation[index] = UnsignedInt(i);
                    });
        ExecutionPolicy ex_policy;
        update_variables_(particles_.EvolvingVariables(), ex_policy, 0, bound, &dv_permutation_);
        particles_.svTotalRealParticles()->setValue(number_of_active);
        sph_body_.setNewlyUpdated();
        return true;
    };

    /** The particles in the nozzles have the given speed. To be executed after the forces changed the velocities. */
    void guideVelocity()
    {
        if (inlets_ == 0)
            return;
        const GuideKernel guide = getGuideKernel();
        UnsignedInt *environment_id = dv_environment_id_->DelegatedData(ExecutionPolicy{});
        UnsignedInt *original_id = dv_original_id_->DelegatedData(ExecutionPolicy{});
        Real *distance = dv_distance_->DelegatedData(ExecutionPolicy{});
        Vecd *vel = dv_vel_->DelegatedData(ExecutionPolicy{});
        generic_for(ExecutionPolicy{}, IndexRange(0, particles_.TotalRealParticles()),
                    [=](size_t i)
                    {
                        if (original_id[i] < guide.initial_)
                            return;
                        const Source &source = guide.getSource(original_id[i]);
                        UnsignedInt entry = environment_id[i] * guide.inlets_ + source.inlet_;
                        if (source.distance_ + distance[entry] < Real(0))
                            vel[i] = guide.Speed(entry) * source.direction_;
                    });
    };

    /** To be executed after the positions are updated for the time step, and before the configuration is updated.
     *  Returns whether the number or the order of the particles changed. */
    bool exec(Real dt)
    {
        const GuideKernel guide = getGuideKernel();
        Real *distance = nullptr, *previous_distance = nullptr;
        if (inlets_ != 0)
        {
            distance = dv_distance_->DelegatedData(ExecutionPolicy{});
            previous_distance = dv_previous_distance_->DelegatedData(ExecutionPolicy{});
            generic_for(ExecutionPolicy{}, IndexRange(0, environments_.NumberOfEnvironments() * inlets_),
                        [=](size_t entry)
                        {
                            previous_distance[entry] = distance[entry];
                            distance[entry] += guide.Speed(entry) * dt;
                        });
        }

        const Real guided_length = guided_length_;
        const Real squared_maximum_speed = maximum_speed_ * maximum_speed_;
        const UnsignedInt outlets = outlets_;
        UnsignedInt *environment_id = dv_environment_id_->DelegatedData(ExecutionPolicy{});
        UnsignedInt *original_id = dv_original_id_->DelegatedData(ExecutionPolicy{});
        UnsignedInt *active = dv_active_->DelegatedData(ExecutionPolicy{});
        Vecd *origin = environments_.dvOrigin()->DelegatedData(ExecutionPolicy{});
        Vecd *outlet_lower = dv_outlet_lower_.DelegatedData(ExecutionPolicy{});
        Vecd *outlet_upper = dv_outlet_upper_.DelegatedData(ExecutionPolicy{});
        Vecd *pos = dv_pos_->DelegatedData(ExecutionPolicy{});
        Vecd *vel = dv_vel_->DelegatedData(ExecutionPolicy{});
        generic_for(
            ExecutionPolicy{}, IndexRange(0, particles_bound_),
            [=](size_t i)
            {
                const UnsignedInt k = environment_id[i];
                if (original_id[i] >= guide.initial_)
                {
                    const Source &source = guide.getSource(original_id[i]);
                    const UnsignedInt entry = k * guide.inlets_ + source.inlet_;
                    const Real position = source.distance_ + distance[entry];
                    const Real previous_position = source.distance_ + previous_distance[entry];
                    if (previous_position < -guided_length && position >= -guided_length)
                        active[i] = 1;
                    if (active[i] != 0 && previous_position < Real(0)) // also in the step in which it leaves the nozzle
                    {
                        pos[i] = origin[k] + (source.site_ + position * source.direction_);
                        vel[i] = guide.Speed(entry) * source.direction_;
                        return;
                    }
                }
                if (active[i] == 0 || !(vel[i].squaredNorm() <= squared_maximum_speed))
                    return;
                const Vecd local = pos[i] - origin[k];
                bool is_removed = (local - outlet_lower[outlets]).minCoeff() < Real(0) ||
                                  (outlet_upper[outlets] - local).minCoeff() < Real(0);
                for (UnsignedInt n = 0; n != outlets; ++n)
                {
                    is_removed = is_removed || ((local - outlet_lower[n]).minCoeff() >= Real(0) &&
                                                (outlet_upper[n] - local).minCoeff() >= Real(0));
                }
                if (is_removed)
                    active[i] = 0;
            });
        return partition();
    };

  protected:
    struct GuideKernel
    {
        UnsignedInt initial_; /**< number of particles without inlet, which have the first original IDs */
        UnsignedInt inlets_, number_of_sources_;
        Source *sources_;
        Real *speed_;

        const Source &getSource(UnsignedInt original_id) const
        {
            return sources_[(original_id - initial_) % number_of_sources_];
        };
        Real Speed(size_t entry) const { return SMAX(speed_[entry], Real(0)); };
    };

    GuideKernel getGuideKernel()
    {
        if (inlets_ == 0)
            return GuideKernel{particles_bound_, 0, 1, nullptr, nullptr};
        const UnsignedInt sources = dv_sources_->getSize();
        return GuideKernel{particles_bound_ - sources * environments_.NumberOfEnvironments(), inlets_, sources,
                           dv_sources_->DelegatedData(ExecutionPolicy{}), dv_speed_->DelegatedData(ExecutionPolicy{})};
    };
};
} // namespace SPH
#endif // ENVIRONMENT_FLOW_H
