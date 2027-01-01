#ifndef UPDATE_BODY_RELATION_HPP
#define UPDATE_BODY_RELATION_HPP

#include "update_body_relation.h"

#include "cell_linked_list.hpp"
#include "particle_iterators_ck.h"
#include "sphinxsys_atom_ref.h"

namespace SPH
{
//=================================================================================================//
template <typename TargetCriterion>
TargetParticleMask<TargetCriterion, BodyPartByParticle>::TargetParticleMask(
    BodyPartByParticle &body_by_particle)
    : particle_group_manager_(body_by_particle.getParticleGroupManager()),
      body_part_bit_(particle_group_manager_.getGroupMask(body_by_particle.PartIDName())) {}
//=================================================================================================//
template <typename TargetCriterion>
template <class ExecutionPolicy, typename EnclosureType, typename... Args>
TargetParticleMask<TargetCriterion, BodyPartByParticle>::ComputingKernel::
    ComputingKernel(ExecutionPolicy &ex_policy, EnclosureType &encloser, Args &&...args)
    : TargetCriterion(std::forward<Args>(args)...),
      body_part_mask_(ex_policy, encloser.particle_group_manager_, encloser.body_part_bit_) {}
//=================================================================================================//
template <class ExecutionPolicy, class RelationType, class BuildFunction>
UnsignedInt buildWithEnoughCapacity(
    const ExecutionPolicy &ex_policy, RelationType &relation, UnsignedInt total_real_particles,
    SingleVariable<UnsignedInt> &sv_is_capacity_exceeded, const BuildFunction &build_function)
{
    UnsignedInt increased = 0;
    sv_is_capacity_exceeded.setValue(0);
    build_function();
    while (sv_is_capacity_exceeded.getValue() != 0)
    {
        // the number of neighbors is correct even if not all of them are stored
        auto *dv_number_of_neighbors = relation.dvParticleOffset();
        dv_number_of_neighbors->prepareForOutput(ex_policy);
        UnsignedInt *number_of_neighbors = dv_number_of_neighbors->Data();
        UnsignedInt required_capacity =
            *std::max_element(number_of_neighbors, number_of_neighbors + total_real_particles);
        relation.increaseNeighborCapacity(ex_policy, required_capacity);
        increased = relation.NeighborCapacity();
        sv_is_capacity_exceeded.setValue(0);
        build_function();
    }
    return increased;
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::
    UpdateRelation(Inner<Parameters...> &inner_relation)
    : BaseLocalDynamicsType(inner_relation.getDynamicsIdentifier()),
      BaseDynamics<void>(), ex_policy_(ExecutionPolicy{}),
      inner_relation_(inner_relation),
      target_particle_mask_method_(inner_relation_.getDynamicsIdentifier()),
      cell_linked_list_(DynamicCast<CellLinkedList<CellLinkedListIdentifier>>(
          this, inner_relation_.getDynamicsIdentifier().getCellLinkedList())),
      kernel_implementation_(*this) {}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
template <class EncloserType>
UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::InteractKernel::InteractKernel(
    const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : NeighborList(ex_policy, encloser.inner_relation_),
      is_capacity_exceeded_(encloser.sv_is_capacity_exceeded_.DelegatedData(ex_policy)),
      src_pos_(encloser.inner_relation_.dvSourcePosition()->DelegatedData(ex_policy)),
      neighbor_size_(encloser.inner_relation_.dvNeighborSize()->DelegatedData(ex_policy)),
      masked_src_(ex_policy, encloser.inner_relation_.getDynamicsIdentifier()),
      is_one_sided_(ex_policy, encloser.inner_relation_.getNeighborhood()),
      masked_criterion_(
          ex_policy, encloser.target_particle_mask_method_,
          ex_policy, encloser.inner_relation_.getNeighborhood()),
      neighbor_search_(ex_policy, encloser.cell_linked_list_),
      src_cut_off_(ex_policy, encloser.inner_relation_.getNeighborhood()) {}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::
    InteractKernel::clearNeighborSize(UnsignedInt src_index)
{
    this->neighbor_index_.Data()[src_index] = 0;
    neighbor_size_[src_index] = 0;
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::
    InteractKernel::incrementNeighborSize(UnsignedInt src_index)
{
    // Here, neighbor_index_ takes role of temporary storage for neighbor size list.
    UnsignedInt neighbor_count = 0;
    if (masked_src_(src_index))
    {
        neighbor_search_.forInnerSearch(
            src_pos_[src_index],
            [&](size_t tar_index)
            {
                if (is_one_sided_(src_index, tar_index) && masked_criterion_(tar_index, src_index))
                {
                    ++neighbor_count;
                    AtomicRef<UnsignedInt> atomic_tar_size(this->neighbor_index_.Data()[tar_index]);
                    ++atomic_tar_size;
                }
            },
            src_cut_off_(src_index));
    }
    AtomicRef<UnsignedInt> atomic_src_size(this->neighbor_index_.Data()[src_index]);
    atomic_src_size.fetch_add(neighbor_count);
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::
    InteractKernel::updateNeighborList(UnsignedInt src_index)
{
    if (masked_src_(src_index))
    {
        neighbor_search_.forInnerSearch(
            src_pos_[src_index],
            [&](size_t tar_index)
            {
                if (is_one_sided_(src_index, tar_index) && masked_criterion_(tar_index, src_index))
                {
                    AtomicRef<UnsignedInt> atomic_src_size(this->neighbor_size_[src_index]);
                    this->neighbor_index_.Data()[this->particle_offset_[src_index] + atomic_src_size++] = tar_index;
                    AtomicRef<UnsignedInt> atomic_tar_size(this->neighbor_size_[tar_index]);
                    this->neighbor_index_.Data()[this->particle_offset_[tar_index] + atomic_tar_size++] = src_index;
                }
            },
            src_cut_off_(src_index));
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::
    InteractKernel::sortNeighborList(UnsignedInt src_index)
{
    if constexpr (is_neighbor_interleaved)
    {
        sortShortIndexList(this->neighbor_index_.Data() + *this->FirstNeighbor(src_index),
                           this->NumberOfNeighbors(src_index), interleaved_neighbor_lists);
    }
    else
    {
        sortShortIndexList(this->neighbor_index_.Data() + this->particle_offset_[src_index],
                           neighbor_size_[src_index]);
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::
    InteractKernel::buildSymmetricNeighborList(UnsignedInt src_index)
{
    // Each particle finds all its neighbors, so that no atomic operation is needed.
    UnsignedInt neighbor_count = 0;
    if (masked_src_(src_index))
    {
        neighbor_search_.forInnerSearch(
            src_pos_[src_index],
            [&](size_t tar_index)
            {
                if (tar_index != src_index && masked_criterion_(tar_index, src_index))
                {
                    if (neighbor_count < this->neighbor_capacity_)
                        this->neighbor_index_[this->NeighborAt(src_index, neighbor_count)] = tar_index;
                    neighbor_count++;
                }
            },
            src_cut_off_(src_index));
    }
    this->particle_offset_[src_index] = neighbor_count;
    if (neighbor_count > this->neighbor_capacity_)
    {
        AtomicRef<UnsignedInt>(*is_capacity_exceeded_).store(1);
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::
    InteractKernel::addNeighborAtomic(UnsignedInt index_i, UnsignedInt index_j)
{
    AtomicRef<UnsignedInt> atomic_size(this->particle_offset_[index_i]);
    UnsignedInt neighbor_count = atomic_size++;
    if (neighbor_count < this->neighbor_capacity_)
    {
        this->neighbor_index_[this->NeighborAt(index_i, neighbor_count)] = index_j;
    }
    else
    {
        AtomicRef<UnsignedInt>(*is_capacity_exceeded_).store(1);
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::
    InteractKernel::buildOneSidedNeighborList(UnsignedInt src_index)
{
    if (masked_src_(src_index))
    {
        neighbor_search_.forInnerSearch(
            src_pos_[src_index],
            [&](size_t tar_index)
            {
                if (is_one_sided_(src_index, tar_index) && masked_criterion_(tar_index, src_index))
                {
                    addNeighborAtomic(src_index, tar_index);
                    addNeighborAtomic(tar_index, src_index);
                }
            },
            src_cut_off_(src_index));
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::buildInterleavedNeighborLists()
{
    UnsignedInt total_real_particles = this->particles_->TotalRealParticles();
    UnsignedInt increased = buildWithEnoughCapacity(
        ex_policy_, inner_relation_, total_real_particles, sv_is_capacity_exceeded_,
        [&]()
        {
            if (built_capacity_ != inner_relation_.NeighborCapacity())
            {
                kernel_implementation_.resetUpdated();
                built_capacity_ = inner_relation_.NeighborCapacity();
            }
            InteractKernel *computing_kernel = kernel_implementation_.getComputingKernel();
            const IndexRange particles_range(0, total_real_particles);
            if constexpr (NeighborMethodType::is_symmetric)
            {
                particle_for(ex_policy_, particles_range,
                             [=](size_t i)
                             {
                                 auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                                 kernel.buildSymmetricNeighborList(i);
                             });
            }
            else
            {
                UnsignedInt *number_of_neighbors =
                    inner_relation_.dvParticleOffset()->DelegatedData(ex_policy_);
                particle_for(ex_policy_, particles_range,
                             [=](size_t i)
                             { number_of_neighbors[i] = 0; });
                particle_for(ex_policy_, particles_range,
                             [=](size_t i)
                             {
                                 auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                                 kernel.buildOneSidedNeighborList(i);
                             });
            }
        });

    if (increased != 0)
    {
        this->logger_->info("UpdateRelation: increase neighbor capacity to {} at {} .",
                            increased, this->sph_body_->Name());
    }

    if constexpr (is_deterministic && !NeighborMethodType::is_symmetric)
    {
        InteractKernel *computing_kernel = kernel_implementation_.getComputingKernel();
        particle_for(ex_policy_, IndexRange(0, total_real_particles),
                     [=](size_t i)
                     { computing_kernel->sortNeighborList(i); });
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Inner<Parameters...>>::exec(Real dt)
{
    if constexpr (is_neighbor_interleaved)
    {
        buildInterleavedNeighborLists();
        return;
    }

    UnsignedInt total_real_particles = this->particles_->TotalRealParticles();
    InteractKernel *computing_kernel = kernel_implementation_.getComputingKernel();

    particle_for(ex_policy_,
                 IndexRange(0, total_real_particles),
                 [=](size_t i)
                 {
                     auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                     kernel.clearNeighborSize(i);
                 });

    particle_for(ex_policy_,
                 IndexRange(0, total_real_particles),
                 [=](size_t i)
                 {
                     auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                     kernel.incrementNeighborSize(i);
                 });

    this->logger_->debug("UpdateCellLinkedList: incrementNeighborSize done at {} for Relation {}.",
                         this->sph_body_->Name(), type_name<Inner<Parameters...>>());

    auto *dv_neighbor_index = this->inner_relation_.dvNeighborIndex();
    auto *dv_particle_offset = this->inner_relation_.dvParticleOffset();
    UnsignedInt *neighbor_index = dv_neighbor_index->DelegatedData(ex_policy_);
    UnsignedInt *particle_offset = dv_particle_offset->DelegatedData(ex_policy_);
    UnsignedInt current_offset_list_size = total_real_particles + 1;
    UnsignedInt current_neighbor_index_size =
        exclusive_scan(ex_policy_, neighbor_index, particle_offset, current_offset_list_size,
                       typename PlusUnsignedInt<ExecutionPolicy>::type());

    if (current_neighbor_index_size > dv_neighbor_index->getSize())
    {
        UnsignedInt old_size = dv_neighbor_index->getSize();
        dv_neighbor_index->reallocateData(ex_policy_, current_neighbor_index_size);
        this->inner_relation_.resetComputingKernelUpdated();
        kernel_implementation_.overwriteComputingKernel();

        this->logger_->info(
            "UpdateRelation: increase neighbor index size from {} to {} at {} .",
            old_size, dv_neighbor_index->getSize(), this->sph_body_->Name());
    }

    particle_for(ex_policy_,
                 IndexRange(0, total_real_particles),
                 [=](size_t i)
                 {
                     auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                     kernel.updateNeighborList(i);
                 });

    if constexpr (is_deterministic)
    {
        particle_for(ex_policy_,
                     IndexRange(0, total_real_particles),
                     [=](size_t i)
                     {
                         auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                         kernel.sortNeighborList(i);
                     });
    }

    this->logger_->debug("UpdateCellLinkedList: updateNeighborList done at {} for Relation {}.",
                         this->sph_body_->Name(), type_name<Inner<Parameters...>>());
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
UpdateRelation<ExecutionPolicy, Contact<Parameters...>>::
    UpdateRelation(ContactRelationType &contact_relation)
    : BaseLocalDynamicsType(contact_relation.getSourceIdentifier()),
      BaseDynamics<void>(), ex_policy_(ExecutionPolicy{}),
      contact_relation_(contact_relation),
      contact_target_particle_mask_method_(contact_relation.getTargetIdentifier()),
      contact_cell_linked_list_(
          DynamicCast<CellLinkedList<CellLinkedListIdentifier>>(
              this, &contact_relation.getTargetIdentifier().getCellLinkedList())),
      contact_kernel_implementation_(
          contact_kernel_implementation_ptr_.template createPtr<KernelImplementation>(*this)) {}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
template <class EncloserType>
UpdateRelation<ExecutionPolicy, Contact<Parameters...>>::
    InteractKernel::InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : NeighborList(ex_policy, encloser.contact_relation_),
      is_capacity_exceeded_(encloser.sv_is_capacity_exceeded_.DelegatedData(ex_policy)),
      src_pos_(encloser.contact_relation_.dvSourcePosition()->DelegatedData(ex_policy)),
      masked_src_(ex_policy, encloser.contact_relation_.getSourceIdentifier()),
      masked_criterion_(
          ex_policy, encloser.contact_target_particle_mask_method_,
          ex_policy, encloser.contact_relation_.getNeighborhood()),
      neighbor_search_(ex_policy, *encloser.contact_cell_linked_list_),
      src_cut_off_(ex_policy, encloser.contact_relation_.getNeighborhood()) {}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Contact<Parameters...>>::
    InteractKernel::incrementNeighborSize(UnsignedInt src_index)
{
    // Here, neighbor_index_ takes role of temporary storage for neighbor size list.
    UnsignedInt neighbor_count = 0;
    if (masked_src_(src_index))
    {
        neighbor_search_.forContactSearch(
            src_pos_[src_index],
            [&](size_t tar_index)
            {
                if (masked_criterion_(tar_index, src_index))
                    neighbor_count++;
            },
            src_cut_off_(src_index));
    }
    this->neighbor_index_.Data()[src_index] = neighbor_count;
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Contact<Parameters...>>::
    InteractKernel::updateNeighborList(UnsignedInt src_index)
{
    UnsignedInt neighbor_count = 0;
    if (masked_src_(src_index))
    {
        neighbor_search_.forContactSearch(
            src_pos_[src_index],
            [&](size_t tar_index)
            {
                if (masked_criterion_(tar_index, src_index))
                {
                    this->neighbor_index_.Data()[this->particle_offset_[src_index] + neighbor_count] = tar_index;
                    neighbor_count++;
                }
            },
            src_cut_off_(src_index));
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Contact<Parameters...>>::
    InteractKernel::buildNeighborList(UnsignedInt src_index)
{
    UnsignedInt neighbor_count = 0;
    if (masked_src_(src_index))
    {
        neighbor_search_.forContactSearch(
            src_pos_[src_index],
            [&](size_t tar_index)
            {
                if (masked_criterion_(tar_index, src_index))
                {
                    if (neighbor_count < this->neighbor_capacity_)
                        this->neighbor_index_[this->NeighborAt(src_index, neighbor_count)] = tar_index;
                    neighbor_count++;
                }
            },
            src_cut_off_(src_index));
    }
    this->particle_offset_[src_index] = neighbor_count;
    if (neighbor_count > this->neighbor_capacity_)
    {
        AtomicRef<UnsignedInt>(*is_capacity_exceeded_).store(1);
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Contact<Parameters...>>::buildInterleavedNeighborLists()
{
    UnsignedInt total_real_particles = this->particles_->TotalRealParticles();
    UnsignedInt increased = buildWithEnoughCapacity(
        ex_policy_, contact_relation_, total_real_particles, sv_is_capacity_exceeded_,
        [&]()
        {
            if (built_capacity_ != contact_relation_.NeighborCapacity())
            {
                contact_kernel_implementation_->resetUpdated();
                built_capacity_ = contact_relation_.NeighborCapacity();
            }
            InteractKernel *computing_kernel = contact_kernel_implementation_->getComputingKernel();
            particle_for(ex_policy_, IndexRange(0, total_real_particles),
                         [=](size_t i)
                         {
                             auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                             kernel.buildNeighborList(i);
                         });
        });

    if (increased != 0)
    {
        this->logger_->info("UpdateRelation: increase neighbor capacity to {} at {} .",
                            increased, this->sph_body_->Name());
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename... Parameters>
void UpdateRelation<ExecutionPolicy, Contact<Parameters...>>::exec(Real dt)
{
    if constexpr (is_neighbor_interleaved)
    {
        buildInterleavedNeighborLists();
        return;
    }

    UnsignedInt total_real_particles = this->particles_->TotalRealParticles();

    InteractKernel *computing_kernel = contact_kernel_implementation_->getComputingKernel();
    particle_for(ex_policy_,
                 IndexRange(0, total_real_particles),
                 [=](size_t i)
                 {
                     auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                     kernel.incrementNeighborSize(i);
                 });

    this->logger_->debug("UpdateRelation: incrementNeighborSize done at {} for Relation {} to {}.",
                         this->sph_body_->Name(), type_name<Contact<Parameters...>>(),
                         contact_relation_.getTargetIdentifier().Name());

    auto *dv_neighbor_index = this->contact_relation_.dvNeighborIndex();
    auto *dv_particle_offset = this->contact_relation_.dvParticleOffset();
    UnsignedInt *neighbor_index = dv_neighbor_index->DelegatedData(ex_policy_);
    UnsignedInt *particle_offset = dv_particle_offset->DelegatedData(ex_policy_);
    UnsignedInt current_offset_list_size = total_real_particles + 1;
    UnsignedInt current_neighbor_index_size =
        exclusive_scan(ex_policy_, neighbor_index, particle_offset, current_offset_list_size,
                       typename PlusUnsignedInt<ExecutionPolicy>::type());

    if (current_neighbor_index_size > dv_neighbor_index->getSize())
    {
        UnsignedInt old_size = dv_neighbor_index->getSize();
        dv_neighbor_index->reallocateData(ex_policy_, current_neighbor_index_size);
        this->contact_relation_.resetComputingKernelUpdated();
        contact_kernel_implementation_->overwriteComputingKernel();

        this->logger_->info(
            "UpdateRelation: increase neighbor index size from {} to {} at .",
            old_size, dv_neighbor_index->getSize(), this->sph_body_->Name());
    }

    particle_for(ex_policy_,
                 IndexRange(0, total_real_particles),
                 [=](size_t i)
                 {
                     auto &&kernel = localKernel(ExecutionPolicy{}, computing_kernel);
                     kernel.updateNeighborList(i);
                 });

    this->logger_->debug(
        "UpdateRelation: updateNeighborList done at {} for Relation {} to {}.",
        this->sph_body_->Name(), type_name<Contact<Parameters...>>(),
        contact_relation_.getTargetIdentifier().Name());
}
//=================================================================================================//
template <class ExecutionPolicy, class FirstRelation, class... OtherRelations>
UpdateRelation<ExecutionPolicy, FirstRelation, OtherRelations...>::UpdateRelation(
    FirstRelation &first_relation, OtherRelations &...other_relations)
    : UpdateRelation<ExecutionPolicy, FirstRelation>(first_relation),
      other_interactions_(other_relations...) {}
//=================================================================================================//
template <class ExecutionPolicy, class FirstRelation, class... OtherRelations>
void UpdateRelation<ExecutionPolicy, FirstRelation, OtherRelations...>::exec(Real dt)
{
    UpdateRelation<ExecutionPolicy, FirstRelation>::exec(dt);
    other_interactions_.exec(dt);
}
//=================================================================================================//
} // namespace SPH
#endif // UPDATE_BODY_RELATION_HPP
