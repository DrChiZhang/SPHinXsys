#ifndef CONSTRAINT_DYNAMICS_HPP
#define CONSTRAINT_DYNAMICS_HPP

#include "constraint_dynamics.h"

namespace SPH
{
namespace solid_dynamics
{
//=================================================================================================//
template <class DynamicsIdentifier>
PositionTranslate<DynamicsIdentifier>::
    PositionTranslate(DynamicsIdentifier &identifier, Real start_time, Real end_time, Vecd translation)
    : MotionConstraint<DynamicsIdentifier>(identifier),
      start_time_(start_time), end_time_(end_time),
      physical_time_(this->sph_system_->template getSystemVariableDataByName<Real>("PhysicalTime")),
      translation_(translation) {}
//=================================================================================================//
template <class DynamicsIdentifier>
void PositionTranslate<DynamicsIdentifier>::update(size_t index_i, Real dt)
{
    // only apply in the defined time period
    if (*physical_time_ >= start_time_ && *physical_time_ <= end_time_)
    {
        // displacement from the initial position, 0.5x because it's executed twice
        this->pos_[index_i] += 0.5 * getDisplacement(index_i, dt);
        this->vel_[index_i] = Vecd::Zero();
    }
}
//=================================================================================================//
template <class DynamicsIdentifier>
Vecd PositionTranslate<DynamicsIdentifier>::getDisplacement(size_t index_i, Real dt)
{
    return (this->pos0_[index_i] + translation_ - this->pos_[index_i]) * dt /
           (end_time_ - *physical_time_);
}
//=================================================================================================//
} // namespace solid_dynamics
} // namespace SPH
#endif // CONSTRAINT_DYNAMICS_HPP
