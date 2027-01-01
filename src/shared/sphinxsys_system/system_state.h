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
 * @file 	system_state.h
 * @brief 	Save the state of a system in the memory and restore it afterwards,
 * so that a simulation is repeated without building up the system again.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef SYSTEM_STATE_H
#define SYSTEM_STATE_H

#include "base_body.h"
#include "base_particles.h"
#include "rigid_body_system.h"
#include "sph_system.h"
#include "sphinxsys_error.h"

namespace SPH
{
/**
 * @class SystemState
 * @brief The state includes all registered variables of the particles of all bodies and of the system,
 * e.g. the physical time, and the motion of the rigid bodies of RigidBodySystem.
 * @details To be saved when all numerical methods are defined, as these may register variables.
 * After restoring, the cell linked lists and the body relations have to be updated, as before the first step.
 * Not included are the data hold by other objects, such as counters and time steps of the main program,
 * triggers of TimeStepper, recorded observations and the state of Simbody.
 */
template <class ExecutionPolicy>
class SystemState
{
    template <typename DataType>
    struct DiscreteCopy
    {
        DiscreteVariable<DataType> *variable_;
        StdVec<DataType> data_;
    };

    template <typename DataType>
    struct SingleCopy
    {
        SingleVariable<DataType> *variable_;
        DataType value_;
    };

    using DiscreteCopies = DataContainerAssemble<DiscreteCopy>;
    using SingleCopies = DataContainerAssemble<SingleCopy>;

    struct BodyState
    {
        SPHBody *body_;
        DiscreteCopies discrete_copies_;
        SingleCopies single_copies_;
    };

    struct Save
    {
        template <typename DataType>
        void operator()(DataContainerAddressKeeper<DiscreteVariable<DataType>> &variables, DiscreteCopies &copies)
        {
            auto &typed_copies = std::get<DataTypeIndex<DataType>::value>(copies);
            typed_copies.resize(variables.size());
            for (size_t i = 0; i != variables.size(); ++i)
            {
                variables[i]->prepareForOutput(ExecutionPolicy{});
                DataType *data = variables[i]->Data();
                typed_copies[i].variable_ = variables[i];
                typed_copies[i].data_.assign(data, data + variables[i]->getTotalSize());
            }
        };

        template <typename DataType>
        void operator()(DataContainerAddressKeeper<SingleVariable<DataType>> &variables, SingleCopies &copies)
        {
            auto &typed_copies = std::get<DataTypeIndex<DataType>::value>(copies);
            typed_copies.clear();
            for (SingleVariable<DataType> *variable : variables)
            {
                typed_copies.push_back({variable, variable->getValue()});
            }
        };
    };

    /** Done before the first variable is changed, so that the system is unchanged if an error is found. */
    struct Check
    {
        template <typename DataType>
        void operator()(DataContainerAddressKeeper<DiscreteVariable<DataType>> &variables, DiscreteCopies &copies)
        {
            auto &typed_copies = std::get<DataTypeIndex<DataType>::value>(copies);
            checkNumber(variables, typed_copies);
            for (auto &copy : typed_copies)
            {
                if (copy.data_.size() != copy.variable_->getTotalSize())
                {
                    throw SPHError(__FILE__, __LINE__) << "the size of variable '" << copy.variable_->Name()
                        << "' has been changed after the state was saved";
                }
            }
        };

        template <typename DataType>
        void operator()(DataContainerAddressKeeper<SingleVariable<DataType>> &variables, SingleCopies &copies)
        {
            checkNumber(variables, std::get<DataTypeIndex<DataType>::value>(copies));
        };

        template <class VariablesType, class CopiesType>
        void checkNumber(VariablesType &variables, CopiesType &copies)
        {
            if (variables.size() != copies.size())
            {
                throw SPHError(__FILE__, __LINE__) << "the variable '" << variables.back()->Name()
                    << "' was registered after the state was saved";
            }
        };
    };

    struct Restore
    {
        template <typename DataType>
        void operator()(DataContainerKeeper<DiscreteCopy<DataType>> &copies)
        {
            for (auto &copy : copies)
            {
                std::copy(copy.data_.begin(), copy.data_.end(), copy.variable_->Data());
                copy.variable_->finalizeLoadIn(ExecutionPolicy{});
            }
        };

        template <typename DataType>
        void operator()(DataContainerKeeper<SingleCopy<DataType>> &copies)
        {
            for (auto &copy : copies)
            {
                copy.variable_->setValue(copy.value_);
            }
        };
    };

    SPHSystem &sph_system_;
    bool is_saved_ = false;
    StdVec<BodyState> body_states_;
    SingleCopies system_variables_;
    RigidBodySystem::State rigid_body_state_;

    template <class OperationType>
    void compareWithVariables()
    {
        OperationOnDataAssemble<DiscreteVariables, OperationType> discrete_operation;
        OperationOnDataAssemble<SingleVariables, OperationType> single_operation;
        for (BodyState &state : body_states_)
        {
            BaseParticles &particles = state.body_->getBaseParticles();
            discrete_operation(particles.AllDiscreteVariables(), state.discrete_copies_);
            single_operation(particles.AllSingleVariables(), state.single_copies_);
        }
        single_operation(sph_system_.SystemVariables(), system_variables_);
    };

  public:
    explicit SystemState(SPHSystem &sph_system) : sph_system_(sph_system) {};

    /** Replaces the state saved before. */
    void save()
    {
        is_saved_ = false;
        body_states_.clear();
        for (SPHBody *body : sph_system_.getSPHBodies())
        {
            body_states_.push_back(BodyState{body, {}, {}});
        }
        compareWithVariables<Save>();
        if (RigidBodySystem *rigid_body_system = sph_system_.findRigidBodySystem())
        {
            rigid_body_state_ = rigid_body_system->getState();
        }
        is_saved_ = true;
    };

    /** Can be repeated. */
    void restore()
    {
        if (!is_saved_)
        {
            throw SPHError(__FILE__, __LINE__) << "no state has been saved";
        }
        if (sph_system_.getSPHBodies().size() != body_states_.size())
        {
            throw SPHError(__FILE__, __LINE__) << "a body was added after the state was saved";
        }
        compareWithVariables<Check>();
        if (RigidBodySystem *rigid_body_system = sph_system_.findRigidBodySystem())
        {
            rigid_body_system->setState(rigid_body_state_); // with check
        }

        OperationOnDataAssemble<DiscreteCopies, Restore> restore_discrete;
        OperationOnDataAssemble<SingleCopies, Restore> restore_single;
        for (BodyState &state : body_states_)
        {
            restore_discrete(state.discrete_copies_);
            restore_single(state.single_copies_);
            state.body_->setNewlyUpdated();
        }
        restore_single(system_variables_);
    };
};
} // namespace SPH
#endif // SYSTEM_STATE_H
