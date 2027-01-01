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
    /** Of the driven components. */
    DiscreteVariable<Vec3d> *dvTargetVelocity() { return dv_target_velocity_; };
    DiscreteVariable<Vec3d> *dvTargetAngularVelocity() { return dv_target_angular_velocity_; };

  protected:
    DiscreteVariable<Vec3d> *dv_translation_, *dv_velocity_, *dv_angular_velocity_;
    DiscreteVariable<Mat3d> *dv_rotation_;
    DiscreteVariable<Vec3d> *dv_force_, *dv_torque_, *dv_acceleration_, *dv_angular_acceleration_;
    DiscreteVariable<Real> *dv_mass_;
    DiscreteVariable<Mat3d> *dv_inertia_;
    DiscreteVariable<Vec3d> *dv_target_velocity_, *dv_target_angular_velocity_;
    DiscreteVariable<Real> *dv_maximum_force_, *dv_maximum_torque_;
    DiscreteVariable<Vec3d> *dv_drive_impulse_, *dv_drive_angular_impulse_; /**< of the last step */
    DiscreteVariable<Vec3d> *dv_drive_average_force_, *dv_drive_average_torque_;
};

enum class EnvironmentJointType
{
    Fixed,
    Hinge,  /**< rotation about the axis */
    Slider, /**< translation along the axis */
    Ball    /**< all rotations */
};

/** Connects a component with a mass to another component or to the frame of the environment. */
struct EnvironmentJoint
{
    EnvironmentJointType type_ = EnvironmentJointType::Fixed;
    UnsignedInt child_ = 0;
    UnsignedInt parent_ = MaxUnsignedInt;  /**< the frame of the environment without a parent */
    Vec3d position_ = Vec3d::Zero();       /**< at the initial pose, in the frame of the environment */
    Vec3d axis_ = Vec3d::UnitZ();          /**< a unit vector which moves with the parent */
    Real damping_ = 0.0;                   /**< torque or force for a unit relative velocity in the free direction */
};

/**
 * @class EnvironmentMotionCK
 * @brief Move a solid body, e.g. a container, as a rigid body with the velocities given for each environment.
 * @details The velocities, which are kept until they are set again, are those of the center and the angular velocities.
 * The body rotates about the center, whose initial position is given in the frame of the environment.
 * The body can have several components, each with its own center and motion.
 * Components with a mass are free: they are moved by the gravity and by the forces from EnvironmentForceCK,
 * which are constant during a step. Without a torque, the angular momentum does not change.
 * Driven components have a mass, too, and are accelerated to the target velocities, but the force and the torque of
 * the drive are limited, so that they are stopped by obstacles. Joints connect components.
 * Drives and joints are solved for the velocities by iteration, starting with the impulses of the last step.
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
    DiscreteVariable<Vec3d> dv_drive_arm_;              /**< from the mass center to the point with the target velocity */
    DiscreteVariable<UnsignedInt> dv_is_contact_excluded_; /**< for pairs of components */
    DiscreteVariable<Mat3d> dv_inverse_inertia_;        /**< of all bodies with the current orientation */

    /** Constant during the iteration. */
    struct JointSystem
    {
        Vec3d child_arm_, parent_arm_, bias_, angular_bias_;
        Mat3d solution_, angular_solution_; /**< the impulse from the relative velocity */
        Mat3d damping_solution_;            /**< the same for the free directions with damping */
    };
    UnsignedInt joints_ = 0;
    bool is_any_driven_ = false;
    UniquePtr<DiscreteVariable<EnvironmentJoint>> dv_joints_;
    UniquePtr<DiscreteVariable<JointSystem>> dv_joint_systems_;
    DiscreteVariable<Vec3d> *dv_joint_impulse_ = nullptr, *dv_joint_angular_impulse_ = nullptr;
    DiscreteVariable<Vec3d> *dv_joint_damping_impulse_ = nullptr;
    DiscreteVariable<Vec3d> *dv_joint_average_force_ = nullptr, *dv_joint_average_torque_ = nullptr;
    static constexpr UnsignedInt joint_iterations_ = 20;
    Real averaged_time_ = 0.0;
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
          dv_drive_arm_("DriveArm", components_, [](UnsignedInt) -> Vec3d
                        { return Vec3d::Zero(); }),
          dv_is_contact_excluded_("ContactExcluded", components_ * components_, [](UnsignedInt)
                                  { return UnsignedInt(0); }),
          dv_inverse_inertia_("InverseInertia", environments.NumberOfEnvironments() * components_),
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

    /** A component which has been set free before is driven. The target velocity is that of the given point of the component,
     *  which is in the frame of the environment at the initial pose. */
    void setDriven(UnsignedInt component, const Vec3d &point, Real maximum_force, Real maximum_torque)
    {
        if (!(maximum_force >= 0.0) || !(maximum_torque >= 0.0))
        {
            throw SPHError(__FILE__, __LINE__) << "the maximum force and torque must not be negative";
        }
        if (!(environments_.getValue(ExecutionPolicy{}, dv_mass_, 0, component) > 0.0))
        {
            throw SPHError(__FILE__, __LINE__) << "a driven component needs a mass";
        }
        is_any_driven_ = true;
        dv_drive_arm_.Data()[component] = point - dv_center_.Data()[component];
        dv_drive_arm_.finalizeLoadIn(ExecutionPolicy{});
        for (UnsignedInt k = 0; k != environments_.NumberOfEnvironments(); ++k)
        {
            environments_.setValue(ExecutionPolicy{}, dv_maximum_force_, k, maximum_force, component);
            environments_.setValue(ExecutionPolicy{}, dv_maximum_torque_, k, maximum_torque, component);
        }
    };

    /** Once, after the masses are given. There is no contact between the connected components. */
    void setJoints(const StdVec<EnvironmentJoint> &joints)
    {
        if (dv_joints_ || joints.empty())
        {
            throw SPHError(__FILE__, __LINE__) << "the joints have to be given all at once";
        }
        for (const EnvironmentJoint &joint : joints)
        {
            bool has_parent = joint.parent_ != MaxUnsignedInt;
            if (joint.child_ >= components_ || (has_parent && joint.parent_ >= components_) || joint.child_ == joint.parent_)
            {
                throw SPHError(__FILE__, __LINE__) << "a joint connects components which do not exist";
            }
            if (!(environments_.getValue(ExecutionPolicy{}, dv_mass_, 0, joint.child_) > 0.0))
            {
                throw SPHError(__FILE__, __LINE__) << "the child of a joint needs a mass";
            }
            if (!(std::abs(joint.axis_.norm() - Real(1)) < Real(1.0e-4)) || !(joint.damping_ >= 0.0))
            {
                throw SPHError(__FILE__, __LINE__) << "the axis of a joint has to be a unit vector and the damping not negative";
            }
            if (has_parent)
            {
                dv_is_contact_excluded_.Data()[joint.child_ * components_ + joint.parent_] = 1;
                dv_is_contact_excluded_.Data()[joint.parent_ * components_ + joint.child_] = 1;
            }
        }
        dv_is_contact_excluded_.finalizeLoadIn(ExecutionPolicy{});
        joints_ = joints.size();
        dv_joints_ = makeUnique<DiscreteVariable<EnvironmentJoint>>("Joints", joints_, [&](UnsignedInt n)
                                                                    { return joints[n]; });
        dv_joint_systems_ = makeUnique<DiscreteVariable<JointSystem>>(
            "JointSystems", environments_.NumberOfEnvironments() * joints_);
        auto register_variable = [&](const std::string &name)
        { return environments_.template registerVariable<Vec3d>(sph_body_.Name() + name, Vec3d::Zero(), joints_); };
        dv_joint_impulse_ = register_variable("JointImpulse");
        dv_joint_angular_impulse_ = register_variable("JointAngularImpulse");
        dv_joint_damping_impulse_ = register_variable("JointDampingImpulse");
        dv_joint_average_force_ = register_variable("JointAverageForce");
        dv_joint_average_torque_ = register_variable("JointAverageTorque");
    };
    UnsignedInt NumberOfJoints() const { return joints_; };
    DiscreteVariable<UnsignedInt> *dvIsContactExcluded() { return &dv_is_contact_excluded_; };

    /** Start a new period for averaging the forces of drives and joints. */
    void startAverage()
    {
        averaged_time_ = 0.0;
        scaleAverages(0.0);
    };
    /** The averages are only valid after the end of the period. */
    void finishAverage()
    {
        if (averaged_time_ > 0.0)
            scaleAverages(Real(1) / averaged_time_);
        averaged_time_ = 0.0;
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
        Mat3d *inverse_inertia = dv_inverse_inertia_.DelegatedData(ex_policy);
        Vec3d *center = dv_center_.DelegatedData(ex_policy);
        const UnsignedInt components = components_;
        // the accelerations are the previous velocities until the motion is finished
        generic_for(ex_policy, IndexRange(0, environments_.NumberOfEnvironments() * components_),
                    [=](size_t m)
                    {
                        acceleration[m] = velocity[m];
                        angular_acceleration[m] = angular_velocity[m];
                        inverse_inertia[m] = Mat3d::Zero();
                        if (mass[m] > Real(0) && dt > Real(0))
                        {
                            const Mat3d rotation_m = rotation[m];
                            inverse_inertia[m] = rotation_m * inverseOfSymmetric(inertia[m]) * rotation_m.transpose();
                            velocity[m] += (force[m] / mass[m] + upgradeToVec3d(gravity[m / components])) * dt;
                            angular_velocity[m] += inverse_inertia[m] * (torque[m] * dt);
                        }
                    });

        if (dt > Real(0) && (is_any_driven_ || joints_ != 0))
            solveConstraints(dt);

        generic_for(ex_policy, IndexRange(0, environments_.NumberOfEnvironments() * components_),
                    [=](size_t m)
                    {
                        translation[m] += velocity[m] * dt; // after the velocity, which is stable for elastic forces
                        if (mass[m] > Real(0) && dt > Real(0))
                        {
                            const Vec3d angular_momentum =
                                rotation[m] * (inertia[m] * (rotation[m].transpose() * angular_velocity[m]));
                            const Mat3d inverse_initial_inertia = inverseOfSymmetric(inertia[m]);
                            auto angular_velocity_at = [&](const Mat3d &rotation_m) -> Vec3d
                            { return rotation_m * (inverse_initial_inertia * (rotation_m.transpose() * angular_momentum)); };
                            const Mat3d middle = rotate(rotation[m], angular_velocity[m] * (Real(0.5) * dt));
                            rotation[m] = rotate(rotation[m], angular_velocity_at(middle) * dt);
                            angular_velocity[m] = angular_velocity_at(rotation[m]);
                            acceleration[m] = (velocity[m] - acceleration[m]) / dt;
                            angular_acceleration[m] = (angular_velocity[m] - angular_acceleration[m]) / dt;
                            return;
                        }
                        acceleration[m] = Vec3d::Zero();
                        angular_acceleration[m] = Vec3d::Zero();
                        rotation[m] = rotate(rotation[m], angular_velocity[m] * dt);
                    });

        UnsignedInt *environment_id = dv_environment_id_->DelegatedData(ex_policy);
        UnsignedInt *component_id = dv_component_id_->DelegatedData(ex_policy);
        Vecd *origin = environments_.dvOrigin()->DelegatedData(ex_policy);
        Vecd *pos = dv_pos_->DelegatedData(ex_policy), *pos0 = dv_pos0_->DelegatedData(ex_policy);
        Vecd *vel = dv_vel_->DelegatedData(ex_policy), *acc = dv_acc_->DelegatedData(ex_policy);
        Vecd *n = dv_n_->DelegatedData(ex_policy), *n0 = dv_n0_->DelegatedData(ex_policy);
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

  private:
    void scaleAverages(Real factor)
    {
        auto scale = [&](DiscreteVariable<Vec3d> *variable)
        {
            Vec3d *values = variable->DelegatedData(ExecutionPolicy{});
            generic_for(ExecutionPolicy{}, IndexRange(0, variable->getTotalSize()),
                        [=](size_t m)
                        { values[m] = factor == Real(0) ? Vec3d(Vec3d::Zero()) : Vec3d(values[m] * factor); });
        };
        if (is_any_driven_)
        {
            scale(dv_drive_average_force_);
            scale(dv_drive_average_torque_);
        }
        if (joints_ != 0)
        {
            scale(dv_joint_average_force_);
            scale(dv_joint_average_torque_);
        }
    };

    static Vec3d limitNorm(const Vec3d &vector, Real maximum)
    {
        const Real norm = vector.norm();
        return norm > maximum ? Vec3d(vector * (maximum / norm)) : vector;
    };

    static Mat3d crossProductMatrix(const Vec3d &a)
    {
        Mat3d result;
        result.col(0) = Vec3d(0.0, a[2], -a[1]);
        result.col(1) = Vec3d(-a[2], 0.0, a[0]);
        result.col(2) = Vec3d(a[1], -a[0], 0.0);
        return result;
    };

    /** Change the velocities so that the constraints are fulfilled. */
    void solveConstraints(Real dt)
    {
        ExecutionPolicy ex_policy;
        averaged_time_ += dt;
        Vec3d *translation = dv_translation_->DelegatedData(ex_policy);
        Mat3d *rotation = dv_rotation_->DelegatedData(ex_policy);
        Vec3d *velocity = dv_velocity_->DelegatedData(ex_policy);
        Vec3d *angular_velocity = dv_angular_velocity_->DelegatedData(ex_policy);
        Real *mass = dv_mass_->DelegatedData(ex_policy);
        Mat3d *inertia = dv_inertia_->DelegatedData(ex_policy);
        Mat3d *inverse_inertia = dv_inverse_inertia_.DelegatedData(ex_policy);
        Vec3d *center = dv_center_.DelegatedData(ex_policy);
        Vec3d *drive_arm = dv_drive_arm_.DelegatedData(ex_policy);
        Vec3d *target_velocity = dv_target_velocity_->DelegatedData(ex_policy);
        Vec3d *target_angular_velocity = dv_target_angular_velocity_->DelegatedData(ex_policy);
        Real *maximum_force = dv_maximum_force_->DelegatedData(ex_policy);
        Real *maximum_torque = dv_maximum_torque_->DelegatedData(ex_policy);
        Vec3d *drive_impulse = dv_drive_impulse_->DelegatedData(ex_policy);
        Vec3d *drive_angular_impulse = dv_drive_angular_impulse_->DelegatedData(ex_policy);
        Vec3d *drive_force = dv_drive_average_force_->DelegatedData(ex_policy);
        Vec3d *drive_torque = dv_drive_average_torque_->DelegatedData(ex_policy);
        const bool has_joints = joints_ != 0;
        EnvironmentJoint *joint_data = has_joints ? dv_joints_->DelegatedData(ex_policy) : nullptr;
        JointSystem *joint_systems = has_joints ? dv_joint_systems_->DelegatedData(ex_policy) : nullptr;
        Vec3d *joint_impulse = has_joints ? dv_joint_impulse_->DelegatedData(ex_policy) : nullptr;
        Vec3d *joint_angular_impulse = has_joints ? dv_joint_angular_impulse_->DelegatedData(ex_policy) : nullptr;
        Vec3d *damping_impulse = has_joints ? dv_joint_damping_impulse_->DelegatedData(ex_policy) : nullptr;
        Vec3d *joint_force = has_joints ? dv_joint_average_force_->DelegatedData(ex_policy) : nullptr;
        Vec3d *joint_torque = has_joints ? dv_joint_average_torque_->DelegatedData(ex_policy) : nullptr;
        const UnsignedInt components = components_, joints = joints_;
        const UnsignedInt iterations = has_joints ? joint_iterations_ : 1;

        generic_for(
            ex_policy, IndexRange(0, environments_.NumberOfEnvironments()),
            [=](size_t k)
            {
                const UnsignedInt first_body = UnsignedInt(k) * components;
                const UnsignedInt first_joint = UnsignedInt(k) * joints;
                auto is_driven = [&](UnsignedInt m)
                { return mass[m] > Real(0) && (maximum_force[m] > Real(0) || maximum_torque[m] > Real(0)); };
                auto apply = [&](UnsignedInt m, const Vec3d &impulse, const Vec3d &angular_impulse)
                {
                    if (mass[m] > Real(0))
                    {
                        velocity[m] += impulse / mass[m];
                        angular_velocity[m] += inverse_inertia[m] * angular_impulse;
                    }
                };
                // the impulse acts on the child and its opposite on the parent
                auto apply_joint = [&](const EnvironmentJoint &joint, const JointSystem &system,
                                       const Vec3d &impulse, const Vec3d &angular_impulse)
                {
                    apply(first_body + joint.child_, impulse, system.child_arm_.cross(impulse) + angular_impulse);
                    if (joint.parent_ != MaxUnsignedInt)
                        apply(first_body + joint.parent_, -impulse, -system.parent_arm_.cross(impulse) - angular_impulse);
                };
                auto apply_damping = [&](const EnvironmentJoint &joint, const JointSystem &system, const Vec3d &impulse)
                {
                    const bool is_slider = joint.type_ == EnvironmentJointType::Slider;
                    apply_joint(joint, system, is_slider ? impulse : Vec3d(Vec3d::Zero()),
                                is_slider ? Vec3d(Vec3d::Zero()) : impulse);
                };
                auto relative_velocity = [&](const EnvironmentJoint &joint, const JointSystem &system) -> Vec3d
                {
                    const UnsignedInt child = first_body + joint.child_, parent = first_body + joint.parent_;
                    Vec3d result = velocity[child] + angular_velocity[child].cross(system.child_arm_);
                    if (joint.parent_ != MaxUnsignedInt)
                        result -= velocity[parent] + angular_velocity[parent].cross(system.parent_arm_);
                    return result;
                };
                auto relative_angular_velocity = [&](const EnvironmentJoint &joint) -> Vec3d
                {
                    Vec3d result = angular_velocity[first_body + joint.child_];
                    if (joint.parent_ != MaxUnsignedInt)
                        result -= angular_velocity[first_body + joint.parent_];
                    return result;
                };

                for (UnsignedInt j = 0; j != joints; ++j)
                {
                    const EnvironmentJoint joint = joint_data[j];
                    JointSystem &system = joint_systems[first_joint + j];
                    const UnsignedInt child = first_body + joint.child_, parent = first_body + joint.parent_;
                    const bool has_parent = joint.parent_ != MaxUnsignedInt;
                    const Mat3d identity = Mat3d::Identity();
                    const Mat3d parent_rotation = has_parent ? rotation[parent] : identity;
                    const Vec3d axis = parent_rotation * joint.axis_;
                    const Vec3d child_center = center[joint.child_] + translation[child];
                    system.child_arm_ = rotation[child] * (joint.position_ - center[joint.child_]);
                    Vec3d parent_center = Vec3d::Zero();
                    Vec3d position_on_parent = joint.position_;
                    if (has_parent)
                    {
                        parent_center = center[joint.parent_] + translation[parent];
                        position_on_parent = parent_center + parent_rotation * (joint.position_ - center[joint.parent_]);
                    }
                    const Vec3d position = child_center + system.child_arm_;
                    system.parent_arm_ = position - parent_center;

                    // projections on the constrained directions
                    const Mat3d along_axis = axis * axis.transpose();
                    Mat3d linear = identity, angular = identity;
                    if (joint.type_ == EnvironmentJointType::Slider)
                        linear -= along_axis;
                    if (joint.type_ == EnvironmentJointType::Hinge)
                        angular -= along_axis;
                    if (joint.type_ == EnvironmentJointType::Ball)
                        angular = Mat3d::Zero();

                    const Mat3d child_cross = crossProductMatrix(system.child_arm_);
                    Mat3d response = identity / mass[child] - child_cross * inverse_inertia[child] * child_cross;
                    Mat3d angular_response = inverse_inertia[child];
                    if (has_parent && mass[parent] > Real(0))
                    {
                        const Mat3d parent_cross = crossProductMatrix(system.parent_arm_);
                        response += identity / mass[parent] - parent_cross * inverse_inertia[parent] * parent_cross;
                        angular_response += inverse_inertia[parent];
                    }
                    auto solution = [&](const Mat3d &projection, const Mat3d &matrix) -> Mat3d
                    {
                        const Real scale = matrix.trace() / Real(3);
                        return projection * inverseOfSymmetric(projection * matrix * projection +
                                                               scale * (identity - projection)) * projection;
                    };
                    system.solution_ = solution(linear, response);
                    system.angular_solution_ = solution(angular, angular_response);

                    // remove a part of the position errors in each step
                    const Real correction = Real(0.2) / dt;
                    system.bias_ = correction * (position - position_on_parent);
                    Vec3d angle = Vec3d::Zero();
                    for (int d = 0; d != 3; ++d)
                        angle += Real(0.5) * Vec3d(parent_rotation.col(d)).cross(Vec3d(rotation[child].col(d)));
                    system.angular_bias_ = correction * angle;

                    joint_impulse[first_joint + j] = linear * joint_impulse[first_joint + j];
                    joint_angular_impulse[first_joint + j] = angular * joint_angular_impulse[first_joint + j];
                    apply_joint(joint, system, joint_impulse[first_joint + j], joint_angular_impulse[first_joint + j]);

                    if (joint.damping_ > Real(0))
                    {
                        // solved with the constraints, so that the impulse is the one for the final velocity
                        const bool is_slider = joint.type_ == EnvironmentJointType::Slider;
                        system.damping_solution_ = solution(
                            identity - (is_slider ? linear : angular),
                            (is_slider ? response : angular_response) + identity / (joint.damping_ * dt));
                        damping_impulse[first_joint + j] = (identity - (is_slider ? linear : angular)) * damping_impulse[first_joint + j];
                        apply_damping(joint, system, damping_impulse[first_joint + j]);
                    }
                }
                for (UnsignedInt c = 0; c != components; ++c)
                {
                    const UnsignedInt m = first_body + c;
                    if (is_driven(m))
                    {
                        // the limits or the time step may have been changed
                        drive_impulse[m] = limitNorm(drive_impulse[m], maximum_force[m] * dt);
                        drive_angular_impulse[m] = limitNorm(drive_angular_impulse[m], maximum_torque[m] * dt);
                        apply(m, drive_impulse[m], drive_angular_impulse[m]);
                    }
                }

                for (UnsignedInt iteration = 0; iteration != iterations; ++iteration)
                {
                    for (UnsignedInt c = 0; c != components; ++c)
                    {
                        const UnsignedInt m = first_body + c;
                        if (!is_driven(m))
                            continue;
                        const Vec3d angular_target = target_angular_velocity[m];
                        const Mat3d rotation_m = rotation[m];
                        const Vec3d angular_change = angular_target - angular_velocity[m];
                        const Vec3d angular_impulse = limitNorm(
                            drive_angular_impulse[m] +
                                rotation_m * (inertia[m] * (rotation_m.transpose() * angular_change)),
                            maximum_torque[m] * dt);
                        // exact for the rotation about a point
                        const Vec3d arm = rotation_m * drive_arm[c];
                        const Vec3d target = target_velocity[m] -
                                             (rotate(rotation_m, angular_target * dt) * drive_arm[c] - arm) / dt;
                        const Vec3d impulse = limitNorm(
                            drive_impulse[m] + mass[m] * (target - velocity[m]), maximum_force[m] * dt);
                        apply(m, impulse - drive_impulse[m], angular_impulse - drive_angular_impulse[m]);
                        drive_impulse[m] = impulse;
                        drive_angular_impulse[m] = angular_impulse;
                    }
                    for (UnsignedInt j = 0; j != joints; ++j)
                    {
                        const EnvironmentJoint joint = joint_data[j];
                        const JointSystem &system = joint_systems[first_joint + j];
                        if (joint.damping_ > Real(0))
                        {
                            const Vec3d free_velocity = joint.type_ == EnvironmentJointType::Slider
                                                            ? relative_velocity(joint, system)
                                                            : relative_angular_velocity(joint);
                            const Vec3d change = -(system.damping_solution_ *
                                                   (free_velocity + damping_impulse[first_joint + j] / (joint.damping_ * dt)));
                            apply_damping(joint, system, change);
                            damping_impulse[first_joint + j] += change;
                        }
                        const Vec3d angular_impulse =
                            -(system.angular_solution_ * (relative_angular_velocity(joint) + system.angular_bias_));
                        apply_joint(joint, system, Vec3d::Zero(), angular_impulse);
                        const Vec3d impulse = -(system.solution_ * (relative_velocity(joint, system) + system.bias_));
                        apply_joint(joint, system, impulse, Vec3d::Zero());
                        joint_angular_impulse[first_joint + j] += angular_impulse;
                        joint_impulse[first_joint + j] += impulse;
                    }
                }

                for (UnsignedInt m = first_body; m != first_body + components; ++m)
                {
                    drive_force[m] += drive_impulse[m];
                    drive_torque[m] += drive_angular_impulse[m];
                }
                for (UnsignedInt j = 0; j != joints; ++j)
                {
                    const bool is_slider = joint_data[j].type_ == EnvironmentJointType::Slider;
                    joint_force[first_joint + j] += joint_impulse[first_joint + j];
                    joint_torque[first_joint + j] += joint_angular_impulse[first_joint + j];
                    if (joint_data[j].damping_ > Real(0))
                        (is_slider ? joint_force : joint_torque)[first_joint + j] += damping_impulse[first_joint + j];
                }
            });
    };

  public:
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
