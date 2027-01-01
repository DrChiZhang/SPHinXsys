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
 * @file 	environment_state.h
 * @brief 	Save the state of all environments and restore that of selected ones.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef ENVIRONMENT_STATE_H
#define ENVIRONMENT_STATE_H

#include "algorithm_primitive.h"
#include "base_body.h"
#include "base_particles.hpp"
#include "environments.h"
#include "sph_system.h"
#include "sphinxsys_error.h"

namespace SPH
{
/**
 * @class EnvironmentState
 * @brief The state includes the variables of the particles of all bodies added to the environments,
 * the variables of the environments and their time.
 * @details To be saved when all numerical methods are defined, as these may register variables.
 * The data is kept in the memory of the device. Several objects can be used for several states.
 * The particles are identified by their original IDs, because they are sorted during the simulation.
 * With EnvironmentFlowCK, the particles which are not active are included, and it has to be partitioned after restoring.
 * After restoring, the cell linked lists and the body relations have to be updated, as before the first step.
 * Shared by all environments and not changed are the physical time and other single variables of bodies and system.
 */
template <class ExecutionPolicy>
class EnvironmentState
{
    template <typename DataType>
    struct VariableCopy
    {
        DiscreteVariable<DataType> *variable_;
        UniquePtr<DiscreteVariable<DataType>> copy_;
    };
    using VariableCopies = DataContainerAssemble<VariableCopy>;

    struct BodyState
    {
        BaseParticles *particles_;
        UnsignedInt number_of_particles_;
        DiscreteVariable<UnsignedInt> *dv_original_id_, *dv_environment_id_;
        UniquePtr<DiscreteVariable<UnsignedInt>> dv_saved_index_; // from the original ID
        VariableCopies copies_;
    };

    struct Save
    {
        /** Without size, all variables are saved. */
        template <typename DataType>
        void operator()(DataContainerAddressKeeper<DiscreteVariable<DataType>> &variables, VariableCopies &copies,
                        DiscreteVariables *evolving_variables, UnsignedInt size)
        {
            auto &typed_copies = std::get<DataTypeIndex<DataType>::value>(copies);
            for (DiscreteVariable<DataType> *variable : variables)
            {
                // Other variables with indexes, such as neighbor lists, are updated after restoring.
                bool is_index = evolving_variables != nullptr && std::is_same_v<DataType, UnsignedInt> &&
                                findVariableByName<DataType>(*evolving_variables, variable->Name()) == nullptr;
                if (variable->getSize() != size || is_index)
                    continue;

                auto copy = makeUnique<DiscreteVariable<DataType>>(
                    "Saved" + variable->Name(), size, MultiEntryTag{}, variable->getWidth());
                DataType *source = variable->DelegatedData(ExecutionPolicy{});
                DataType *target = copy->DelegatedData(ExecutionPolicy{});
                generic_for(ExecutionPolicy{}, IndexRange(0, variable->getTotalSize()),
                            [=](size_t i)
                            { target[i] = source[i]; });
                typed_copies.push_back({variable, std::move(copy)});
            }
        };
    };

    struct RestoreParticles
    {
        template <typename DataType>
        void operator()(DataContainerKeeper<VariableCopy<DataType>> &copies, BodyState &state, UnsignedInt *is_selected)
        {
            UnsignedInt *original_id = state.dv_original_id_->DelegatedData(ExecutionPolicy{});
            UnsignedInt *environment_id = state.dv_environment_id_->DelegatedData(ExecutionPolicy{});
            UnsignedInt *saved_index = state.dv_saved_index_->DelegatedData(ExecutionPolicy{});
            for (auto &copy : copies)
            {
                if (copy.variable_ == static_cast<Quantity *>(state.dv_original_id_) ||
                    copy.variable_ == static_cast<Quantity *>(state.dv_environment_id_))
                    continue; // not changed
                auto source = copy.copy_->DelegatedMultiEntryView(ExecutionPolicy{});
                auto target = copy.variable_->DelegatedMultiEntryView(ExecutionPolicy{});
                generic_for(ExecutionPolicy{}, IndexRange(0, state.number_of_particles_),
                            [=](size_t i)
                            {
                                if (is_selected[environment_id[i]] != 0)
                                {
                                    UnsignedInt j = saved_index[original_id[i]];
                                    for (UnsignedInt entry = 0; entry != target.Width(); ++entry)
                                        target[i][entry] = source[j][entry];
                                }
                            });
            }
        };
    };

    struct RestoreVariables
    {
        template <typename DataType>
        void operator()(DataContainerKeeper<VariableCopy<DataType>> &copies, UnsignedInt environments, UnsignedInt *is_selected)
        {
            for (auto &copy : copies)
            {
                auto source = copy.copy_->DelegatedMultiEntryView(ExecutionPolicy{});
                auto target = copy.variable_->DelegatedMultiEntryView(ExecutionPolicy{});
                generic_for(ExecutionPolicy{}, IndexRange(0, environments),
                            [=](size_t k)
                            {
                                if (is_selected[k] != 0)
                                {
                                    for (UnsignedInt entry = 0; entry != target.Width(); ++entry)
                                        target[k][entry] = source[k][entry];
                                }
                            });
            }
        };
    };

    /** All particles, if only some of them are active. */
    static UnsignedInt getNumberOfParticles(BaseParticles &particles)
    {
        bool is_any_inactive = findVariableByName<UnsignedInt>(particles.EvolvingVariables(), "Active") != nullptr;
        return is_any_inactive ? particles.ParticlesBound() : particles.TotalRealParticles();
    };

    Environments &environments_;
    DiscreteVariable<UnsignedInt> dv_is_selected_;
    bool is_saved_ = false;
    StdVec<BodyState> body_states_;
    VariableCopies environment_variables_;
    StdVec<Real> environment_times_;

  public:
    explicit EnvironmentState(Environments &environments)
        : environments_(environments),
          dv_is_selected_("SelectedEnvironments", environments.NumberOfEnvironments()) {};

    /** Replaces the state saved before. */
    void save()
    {
        if (environments_.getSPHSystem().findRigidBodySystem() != nullptr)
        {
            throw SPHError(__FILE__, __LINE__) << "a rigid body system can not be saved for each environment";
        }

        is_saved_ = false;
        body_states_.clear();
        OperationOnDataAssemble<DiscreteVariables, Save> save_variables;
        for (SPHBody *body : environments_.Bodies())
        {
            BaseParticles &particles = body->getBaseParticles();
            UnsignedInt number_of_particles = getNumberOfParticles(particles);
            UnsignedInt particles_bound = particles.ParticlesBound();
            body_states_.push_back(
                BodyState{&particles, number_of_particles,
                          particles.getVariableByName<UnsignedInt>("OriginalID"), environments_.dvEnvironmentID(particles),
                          makeUnique<DiscreteVariable<UnsignedInt>>("SavedIndex", particles_bound), VariableCopies{}});
            BodyState &state = body_states_.back();
            save_variables(particles.AllDiscreteVariables(), state.copies_, &particles.EvolvingVariables(), particles_bound);

            UnsignedInt *original_id = state.dv_original_id_->DelegatedData(ExecutionPolicy{});
            UnsignedInt *saved_index = state.dv_saved_index_->DelegatedData(ExecutionPolicy{});
            generic_for(ExecutionPolicy{}, IndexRange(0, number_of_particles),
                        [=](size_t i)
                        { saved_index[original_id[i]] = UnsignedInt(i); });
        }

        environment_variables_ = VariableCopies{};
        DiscreteVariables *no_evolving_variables = nullptr;
        save_variables(environments_.AllVariables(), environment_variables_,
                       no_evolving_variables, environments_.NumberOfEnvironments());
        environment_times_.clear();
        for (UnsignedInt k = 0; k != environments_.NumberOfEnvironments(); ++k)
        {
            environment_times_.push_back(environments_.EnvironmentTime(k));
        }
        is_saved_ = true;
    };

    /** The other environments are not changed. Can be repeated. */
    void restore(const StdVec<UnsignedInt> &environments)
    {
        if (!is_saved_)
        {
            throw SPHError(__FILE__, __LINE__) << "no state has been saved";
        }
        if (environments_.Bodies().size() != body_states_.size())
        {
            throw SPHError(__FILE__, __LINE__) << "a body was added after the state was saved";
        }
        for (UnsignedInt environment : environments)
        {
            environments_.checkEnvironment(environment);
        }
        for (BodyState &state : body_states_)
        {
            if (getNumberOfParticles(*state.particles_) != state.number_of_particles_)
            {
                throw SPHError(__FILE__, __LINE__) << "the number of particles of body '" << state.particles_->getBodyName()
                                                   << "' has been changed after the state was saved";
            }
        }
        if (environments.empty())
            return;

        UnsignedInt number_of_environments = environments_.NumberOfEnvironments();
        std::fill(dv_is_selected_.Data(), dv_is_selected_.Data() + number_of_environments, UnsignedInt(0));
        for (UnsignedInt environment : environments)
        {
            dv_is_selected_.Data()[environment] = 1;
            environments_.setEnvironmentTime(environment, environment_times_[environment]);
        }
        dv_is_selected_.finalizeLoadIn(ExecutionPolicy{});
        UnsignedInt *is_selected = dv_is_selected_.DelegatedData(ExecutionPolicy{});

        OperationOnDataAssemble<VariableCopies, RestoreParticles> restore_particles;
        OperationOnDataAssemble<VariableCopies, RestoreVariables> restore_variables;
        for (BodyState &state : body_states_)
        {
            restore_particles(state.copies_, state, is_selected);
            state.particles_->getSPHBody().setNewlyUpdated();
        }
        restore_variables(environment_variables_, number_of_environments, is_selected);
    };

    void restoreAll()
    {
        StdVec<UnsignedInt> environments(environments_.NumberOfEnvironments());
        std::iota(environments.begin(), environments.end(), UnsignedInt(0));
        restore(environments);
    };
};
} // namespace SPH
#endif // ENVIRONMENT_STATE_H
