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
 * @file 	environment_control.h
 * @brief 	Gravity and motion of solid bodies with different values for each environment.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef ENVIRONMENT_CONTROL_H
#define ENVIRONMENT_CONTROL_H

#include "algorithm_primitive.h"
#include "base_dynamics.h"
#include "environments.h"
#include "force_prior_ck.hpp"
#include "general_reduce_ck.hpp"
#include "rigid_body_system.h"
#include "vector_functions.h"

namespace SPH
{
/**
 * @class EnvironmentGravityForceCK
 * @brief Gravity given by the variable "Gravity" of the environments.
 * @details To be executed again after the variable has been changed.
 * If the gravity is not changed, this is not necessary, also not after restoring a state.
 */
class EnvironmentGravityForceCK : public LocalDynamics, public ForcePriorCK
{
  public:
    EnvironmentGravityForceCK(SPHBody &sph_body, Environments &environments, const Vecd &initial_gravity);
    virtual ~EnvironmentGravityForceCK() {};
    DiscreteVariable<Vecd> *dvGravity() { return dv_gravity_; };

    class UpdateKernel : public ForcePriorCK::UpdateKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : ForcePriorCK::UpdateKernel(ex_policy, encloser),
              environment_id_(encloser.dv_environment_id_->DelegatedData(ex_policy)),
              gravity_(encloser.dv_gravity_->DelegatedData(ex_policy)),
              mass_(encloser.dv_mass_->DelegatedData(ex_policy)) {}

        void update(size_t index_i, Real dt = 0.0)
        {
            current_force_[index_i] = mass_[index_i] * gravity_[environment_id_[index_i]];
            ForcePriorCK::UpdateKernel::update(index_i, dt);
        };

      protected:
        UnsignedInt *environment_id_;
        Vecd *gravity_;
        Real *mass_;
    };

  protected:
    DiscreteVariable<UnsignedInt> *dv_environment_id_;
    DiscreteVariable<Vecd> *dv_gravity_;
    DiscreteVariable<Real> *dv_mass_;
};

/**
 * @class EnvironmentMechanicalEnergyCK
 * @brief Kinetic energy and potential energy in the gravity of the environment.
 * The potential is zero at the origin of the environment.
 * To be used with EnvironmentReduceCK and defined after EnvironmentGravityForceCK.
 */
class EnvironmentMechanicalEnergyCK : public TotalKineticEnergyCK
{
  public:
    EnvironmentMechanicalEnergyCK(SPHBody &sph_body, Environments &environments);
    virtual ~EnvironmentMechanicalEnergyCK() {};

    class ReduceKernel : public TotalKineticEnergyCK::ReduceKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ReduceKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : TotalKineticEnergyCK::ReduceKernel(ex_policy, encloser),
              environment_id_(encloser.dv_environment_id_->DelegatedData(ex_policy)),
              gravity_(encloser.dv_gravity_->DelegatedData(ex_policy)),
              origin_(encloser.dv_origin_->DelegatedData(ex_policy)),
              pos_(encloser.dv_pos_->DelegatedData(ex_policy)) {}

        Real reduce(UnsignedInt index_i, Real dt = 0.0)
        {
            UnsignedInt k = environment_id_[index_i];
            return TotalKineticEnergyCK::ReduceKernel::reduce(index_i, dt) -
                   mass_[index_i] * gravity_[k].dot(pos_[index_i] - origin_[k]);
        };

      protected:
        UnsignedInt *environment_id_;
        Vecd *gravity_, *origin_, *pos_;
    };

  protected:
    DiscreteVariable<UnsignedInt> *dv_environment_id_;
    DiscreteVariable<Vecd> *dv_gravity_, *dv_origin_, *dv_pos_;
};

/**
 * @class EnvironmentMotionVariables
 * @brief The motion of the rigid components of a body in each environment, all in the frame of the environment.
 */
class EnvironmentMotionVariables
{
  public:
    EnvironmentMotionVariables(Environments &environments, const std::string &body_name, UnsignedInt components);
    DiscreteVariable<Vec3d> *dvTranslation() { return dv_translation_; };
    DiscreteVariable<Mat3d> *dvRotation() { return dv_rotation_; };
    DiscreteVariable<Vec3d> *dvVelocity() { return dv_velocity_; };
    DiscreteVariable<Vec3d> *dvAngularVelocity() { return dv_angular_velocity_; };
    /** Zero without EnvironmentForceCK. The torque is that about the moved center. */
    DiscreteVariable<Vec3d> *dvForce() { return dv_force_; };
    DiscreteVariable<Vec3d> *dvTorque() { return dv_torque_; };
    /** Zero for components with given velocities. */
    DiscreteVariable<Real> *dvMass() { return dv_mass_; };
    /** About the center, with the initial orientation. */
    DiscreteVariable<Mat3d> *dvInertia() { return dv_inertia_; };

  protected:
    DiscreteVariable<Vec3d> *dv_translation_, *dv_velocity_, *dv_angular_velocity_;
    DiscreteVariable<Mat3d> *dv_rotation_;
    DiscreteVariable<Vec3d> *dv_force_, *dv_torque_, *dv_acceleration_, *dv_angular_acceleration_;
    DiscreteVariable<Real> *dv_mass_;
    DiscreteVariable<Mat3d> *dv_inertia_;
};

/**
 * @class EnvironmentMotionCK
 * @brief Move a solid body, e.g. a container, as a rigid body with the velocities given for each environment.
 * @details The velocities, which are kept until they are set again, are those of the center and the angular velocities.
 * The body rotates about the center, whose initial position is given in the frame of the environment.
 * The body can have several components, each with its own center and motion.
 * Components with a mass are free: they are moved by the gravity and by the forces from EnvironmentForceCK,
 * which are constant during a step. Without a torque, the angular momentum does not change.
 * For the other ones, the acceleration of the particles only includes that of the rotation with constant angular velocity.
 * To be defined after the normal direction is computed.
 * After the motion, the cell linked list of the body and the relations to it have to be updated.
 */
template <class ExecutionPolicy>
class EnvironmentMotionCK : public EnvironmentMotionVariables, public BaseDynamics<void>
{
    Environments &environments_;
    SPHBody &sph_body_;
    BaseParticles &particles_;
    UnsignedInt components_;
    DiscreteVariable<Vec3d> dv_center_;
    DiscreteVariable<Vecd> *dv_gravity_ = nullptr;
    DiscreteVariable<UnsignedInt> *dv_environment_id_, *dv_component_id_;
    DiscreteVariable<Vecd> *dv_pos_, *dv_pos0_, *dv_vel_, *dv_acc_, *dv_n_, *dv_n0_;

  public:
    EnvironmentMotionCK(Environments &environments, SPHBody &solid_body, const Vecd &center)
        : EnvironmentMotionCK(environments, solid_body, StdVec<Vecd>{center}, [](const Vecd &)
                              { return UnsignedInt(0); }){};

    /** The function gives the component at the initial position in the frame of the environment. */
    template <class ComponentFunction>
    EnvironmentMotionCK(Environments &environments, SPHBody &solid_body, const StdVec<Vecd> &centers,
                        const ComponentFunction &component_from_position)
        : EnvironmentMotionVariables(environments, solid_body.Name(), centers.size()), BaseDynamics<void>(),
          environments_(environments), sph_body_(solid_body), particles_(solid_body.getBaseParticles()),
          components_(centers.size()),
          dv_center_("Center", components_, [&](UnsignedInt c) -> Vec3d
                     { return upgradeToVec3d(centers[c]); }),
          dv_environment_id_(environments.dvEnvironmentID(particles_)),
          dv_component_id_(particles_.registerDiscreteVariable<UnsignedInt>("ComponentID", particles_.ParticlesBound())),
          dv_pos_(particles_.getVariableByName<Vecd>("Position")),
          dv_pos0_(particles_.registerStateVariableFrom<Vecd>("InitialPosition", "Position")),
          dv_vel_(particles_.registerStateVariable<Vecd>("Velocity")),
          dv_acc_(particles_.registerStateVariable<Vecd>("Acceleration")),
          dv_n_(particles_.getVariableByName<Vecd>("NormalDirection")),
          dv_n0_(particles_.registerStateVariableFrom<Vecd>("InitialNormalDirection", "NormalDirection"))
    {
        for (UnsignedInt i = 0; i != particles_.TotalRealParticles(); ++i)
        {
            UnsignedInt environment = dv_environment_id_->Data()[i];
            Vecd position = environments.Tiling().LocalPosition(dv_pos_->Data()[i], environment);
            dv_component_id_->Data()[i] = component_from_position(position);
            if (dv_component_id_->Data()[i] >= components_)
            {
                throw SPHError(__FILE__, __LINE__) << "the particle at (" << position.transpose() << ") of body '"
                                                   << solid_body.Name() << "' does not belong to any component";
            }
        }
        particles_.addEvolvingVariable<UnsignedInt>("ComponentID");
        particles_.addEvolvingVariable<Vecd>("Velocity");
        particles_.addEvolvingVariable<Vecd>("Acceleration");
        particles_.addEvolvingVariable<Vecd>("NormalDirection");
    };
    virtual ~EnvironmentMotionCK() {};

    UnsignedInt NumberOfComponents() const { return components_; };
    Environments &getEnvironments() { return environments_; };
    SPHBody &getSPHBody() { return sph_body_; };
    DiscreteVariable<UnsignedInt> *dvComponentID() { return dv_component_id_; };
    /** The initial positions of the centers in the frame of the environment. */
    DiscreteVariable<Vec3d> *dvCenter() { return &dv_center_; };

    void setVelocity(UnsignedInt environment, const Vec3d &velocity,
                     const Vec3d &angular_velocity = Vec3d::Zero(), UnsignedInt component = 0)
    {
        environments_.setValue(ExecutionPolicy{}, dv_velocity_, environment, velocity, component);
        environments_.setValue(ExecutionPolicy{}, dv_angular_velocity_, environment, angular_velocity, component);
    };

    /** For all components of the first environment, then for those of the second one and so on. */
    void setVelocities(const StdVec<Vec3d> &velocities, const StdVec<Vec3d> &angular_velocities)
    {
        environments_.setValues(ExecutionPolicy{}, dv_velocity_, velocities);
        environments_.setValues(ExecutionPolicy{}, dv_angular_velocity_, angular_velocities);
    };

    /** With respect to the initial pose. */
    void setPose(UnsignedInt environment, const Vec3d &translation, const Mat3d &rotation, UnsignedInt component = 0)
    {
        environments_.setValue(ExecutionPolicy{}, dv_translation_, environment, translation, component);
        environments_.setValue(ExecutionPolicy{}, dv_rotation_, environment, rotation, component);
    };

    /** The component moves freely in all environments. The center has to be its mass center.
     *  To be used before the first motion and after the gravity is defined. */
    void setFree(UnsignedInt component, const RigidBodyMassProperties &properties)
    {
        if (!(properties.mass_ > 0.0))
        {
            throw SPHError(__FILE__, __LINE__) << "the mass has to be positive, but is " << properties.mass_;
        }
        dv_gravity_ = environments_.template getVariableByName<Vecd>("Gravity");
        dv_center_.Data()[component] = properties.mass_center_;
        dv_center_.finalizeLoadIn(ExecutionPolicy{});
        for (UnsignedInt k = 0; k != environments_.NumberOfEnvironments(); ++k)
        {
            environments_.setValue(ExecutionPolicy{}, dv_mass_, k, properties.mass_, component);
            environments_.setValue(ExecutionPolicy{}, dv_inertia_, k, properties.inertia_, component);
        }
    };

    /** Of a homogeneous component at the initial pose, from its particles. */
    RigidBodyMassProperties computeMassProperties(UnsignedInt component, Real density)
    {
        Real *volume = particles_.template getVariableByName<Real>("VolumetricMeasure")->Data();
        auto for_all_particles = [&](const auto &function)
        {
            for (UnsignedInt i = 0; i != particles_.TotalRealParticles(); ++i)
            {
                if (dv_environment_id_->Data()[i] == 0 && dv_component_id_->Data()[i] == component)
                    function(upgradeToVec3d(Vecd(dv_pos0_->Data()[i] - environments_.Tiling().Offset(0))), density * volume[i]);
            }
        };
        RigidBodyMassProperties properties{0.0, Vec3d::Zero(), Mat3d::Zero()};
        for_all_particles([&](const Vec3d &position, Real mass)
                          {
                              properties.mass_ += mass;
                              properties.mass_center_ += mass * position; });
        properties.mass_center_ /= properties.mass_ + TinyReal;
        for_all_particles([&](const Vec3d &position, Real mass)
                          {
                              Vec3d arm = position - properties.mass_center_;
                              Real size = pow(mass / density, Real(1) / Real(Dimensions)); // each particle is a cube
                              properties.inertia_ += mass * ((arm.squaredNorm() + size * size / Real(6)) * Mat3d::Identity() -
                                                             arm * arm.transpose()); });
        return properties;
    };

    virtual void exec(Real dt = 0.0) override
    {
        ExecutionPolicy ex_policy;
        setUpdated(sph_body_);
        Vec3d *translation = dv_translation_->DelegatedData(ex_policy);
        Mat3d *rotation = dv_rotation_->DelegatedData(ex_policy);
        Vec3d *velocity = dv_velocity_->DelegatedData(ex_policy);
        Vec3d *angular_velocity = dv_angular_velocity_->DelegatedData(ex_policy);
        Vec3d *acceleration = dv_acceleration_->DelegatedData(ex_policy);
        Vec3d *angular_acceleration = dv_angular_acceleration_->DelegatedData(ex_policy);
        Vec3d *force = dv_force_->DelegatedData(ex_policy), *torque = dv_torque_->DelegatedData(ex_policy);
        Real *mass = dv_mass_->DelegatedData(ex_policy);
        Mat3d *inertia = dv_inertia_->DelegatedData(ex_policy);
        Vecd *gravity = dv_gravity_ == nullptr ? nullptr : dv_gravity_->DelegatedData(ex_policy);
        const UnsignedInt components = components_;
        generic_for(ex_policy, IndexRange(0, environments_.NumberOfEnvironments() * components_),
                    [=](size_t m)
                    {
                        if (mass[m] > Real(0) && dt > Real(0))
                        {
                            acceleration[m] = force[m] / mass[m] + upgradeToVec3d(gravity[m / components]);
                            velocity[m] += acceleration[m] * dt; // first, which is stable for elastic forces
                            translation[m] += velocity[m] * dt;

                            const Vec3d initial = angular_velocity[m];
                            const Vec3d angular_momentum =
                                rotation[m] * (inertia[m] * (rotation[m].transpose() * initial)) + torque[m] * dt;
                            const Mat3d inverse_inertia = inverseOfSymmetric(inertia[m]);
                            auto angular_velocity_at = [&](const Mat3d &rotation_m) -> Vec3d
                            { return rotation_m * (inverse_inertia * (rotation_m.transpose() * angular_momentum)); };
                            const Mat3d middle = rotate(rotation[m], angular_velocity_at(rotation[m]) * (Real(0.5) * dt));
                            rotation[m] = rotate(rotation[m], angular_velocity_at(middle) * dt);
                            angular_velocity[m] = angular_velocity_at(rotation[m]);
                            angular_acceleration[m] = (angular_velocity[m] - initial) / dt;
                            return;
                        }
                        acceleration[m] = Vec3d::Zero();
                        angular_acceleration[m] = Vec3d::Zero();
                        translation[m] += velocity[m] * dt;
                        rotation[m] = rotate(rotation[m], angular_velocity[m] * dt);
                    });

        UnsignedInt *environment_id = dv_environment_id_->DelegatedData(ex_policy);
        UnsignedInt *component_id = dv_component_id_->DelegatedData(ex_policy);
        Vecd *origin = environments_.dvOrigin()->DelegatedData(ex_policy);
        Vecd *pos = dv_pos_->DelegatedData(ex_policy), *pos0 = dv_pos0_->DelegatedData(ex_policy);
        Vecd *vel = dv_vel_->DelegatedData(ex_policy), *acc = dv_acc_->DelegatedData(ex_policy);
        Vecd *n = dv_n_->DelegatedData(ex_policy), *n0 = dv_n0_->DelegatedData(ex_policy);
        Vec3d *center = dv_center_.DelegatedData(ex_policy);
        generic_for(ex_policy, IndexRange(0, particles_.TotalRealParticles()),
                    [=](size_t i)
                    {
                        const UnsignedInt k = environment_id[i];
                        const UnsignedInt c = component_id[i];
                        const UnsignedInt m = k * components + c;
                        const Mat3d rotation_m = rotation[m];
                        const Vec3d omega = angular_velocity[m];
                        const Vec3d arm = rotation_m * (upgradeToVec3d(Vecd(pos0[i] - origin[k])) - center[c]);
                        const Vec3d rotational_velocity = omega.cross(arm);
                        pos[i] = origin[k] + degradeToVecd(Vec3d(center[c] + translation[m] + arm));
                        vel[i] = degradeToVecd(Vec3d(velocity[m] + rotational_velocity));
                        acc[i] = degradeToVecd(Vec3d(acceleration[m] + angular_acceleration[m].cross(arm) +
                                                     omega.cross(rotational_velocity)));
                        n[i] = degradeToVecd(Vec3d(rotation_m * upgradeToVec3d(n0[i])));
                    });
    };

    static Mat3d inverseOfSymmetric(const Mat3d &matrix)
    {
        const Real scale = matrix.trace();
        const Mat3d scaled = matrix / scale; // small inertias have a determinant out of range
        const Vec3d a = scaled.col(0), b = scaled.col(1), c = scaled.col(2);
        Mat3d result;
        result.col(0) = b.cross(c);
        result.col(1) = c.cross(a);
        result.col(2) = a.cross(b);
        return result / (a.dot(b.cross(c)) * scale);
    };

    /** Rotate further by a vector with the angle as its norm. */
    static Mat3d rotate(const Mat3d &rotation, const Vec3d &angle_vector)
    {
        const Real angle = angle_vector.norm();
        if (angle == Real(0))
            return rotation;
        const Vec3d axis = angle_vector / angle;
        const Real sine = math::sin(angle);
        const Real half_sine = math::sin(Real(0.5) * angle);
        Mat3d result;
        for (int j = 0; j != 3; ++j)
        {
            const Vec3d column = rotation.col(j);
            const Vec3d normal = axis.cross(column);
            result.col(j) = column + sine * normal + Real(2) * half_sine * half_sine * axis.cross(normal);
        }
        // remove the accumulated round-off error
        const Vec3d x = result.col(0) / result.col(0).norm();
        Vec3d y = result.col(1) - x.dot(result.col(1)) * x;
        y /= y.norm();
        result.col(0) = x;
        result.col(1) = y;
        result.col(2) = x.cross(y);
        return result;
    };
};
} // namespace SPH
#endif // ENVIRONMENT_CONTROL_H
