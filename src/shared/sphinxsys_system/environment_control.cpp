#include "environment_control.h"

#include "base_body.h"
#include "base_particles.hpp"

namespace SPH
{
//=================================================================================================//
EnvironmentGravityForceCK::EnvironmentGravityForceCK(
    SPHBody &sph_body, Environments &environments, const Vecd &initial_gravity)
    : LocalDynamics(sph_body), ForcePriorCK(this->particles_, "GravityForceCK"),
      dv_environment_id_(environments.dvEnvironmentID(*particles_)),
      dv_gravity_(environments.registerVariable<Vecd>("Gravity", initial_gravity)),
      dv_mass_(particles_->getVariableByName<Real>("Mass")) {}
//=================================================================================================//
EnvironmentMechanicalEnergyCK::EnvironmentMechanicalEnergyCK(SPHBody &sph_body, Environments &environments)
    : TotalKineticEnergyCK(sph_body),
      dv_environment_id_(environments.dvEnvironmentID(*particles_)),
      dv_gravity_(environments.getVariableByName<Vecd>("Gravity")),
      dv_origin_(environments.dvOrigin()),
      dv_pos_(particles_->getVariableByName<Vecd>("Position"))
{
    quantity_name_ = "TotalMechanicalEnergy";
}
//=================================================================================================//
EnvironmentMotionVariables::EnvironmentMotionVariables(
    Environments &environments, const std::string &body_name, UnsignedInt components)
    : dv_translation_(environments.registerVariable<Vec3d>(
          body_name + "Translation", Vec3d::Zero(), components)),
      dv_velocity_(environments.registerVariable<Vec3d>(
          body_name + "Velocity", Vec3d::Zero(), components)),
      dv_angular_velocity_(environments.registerVariable<Vec3d>(
          body_name + "AngularVelocity", Vec3d::Zero(), components)),
      dv_rotation_(environments.registerVariable<Mat3d>(
          body_name + "Rotation", Mat3d::Identity(), components)),
      dv_force_(environments.registerVariable<Vec3d>(
          body_name + "Force", Vec3d::Zero(), components)),
      dv_torque_(environments.registerVariable<Vec3d>(
          body_name + "Torque", Vec3d::Zero(), components)),
      dv_acceleration_(environments.registerVariable<Vec3d>(
          body_name + "Acceleration", Vec3d::Zero(), components)),
      dv_angular_acceleration_(environments.registerVariable<Vec3d>(
          body_name + "AngularAcceleration", Vec3d::Zero(), components)),
      dv_mass_(environments.registerVariable<Real>(
          body_name + "Mass", Real(0), components)),
      dv_inertia_(environments.registerVariable<Mat3d>(
          body_name + "Inertia", Mat3d::Zero(), components)),
      dv_target_velocity_(environments.registerVariable<Vec3d>(
          body_name + "TargetVelocity", Vec3d::Zero(), components)),
      dv_target_angular_velocity_(environments.registerVariable<Vec3d>(
          body_name + "TargetAngularVelocity", Vec3d::Zero(), components)),
      dv_maximum_force_(environments.registerVariable<Real>(
          body_name + "MaximumForce", Real(0), components)),
      dv_maximum_torque_(environments.registerVariable<Real>(
          body_name + "MaximumTorque", Real(0), components)),
      dv_drive_impulse_(environments.registerVariable<Vec3d>(
          body_name + "DriveImpulse", Vec3d::Zero(), components)),
      dv_drive_angular_impulse_(environments.registerVariable<Vec3d>(
          body_name + "DriveAngularImpulse", Vec3d::Zero(), components)),
      dv_drive_average_force_(environments.registerVariable<Vec3d>(
          body_name + "DriveAverageForce", Vec3d::Zero(), components)),
      dv_drive_average_torque_(environments.registerVariable<Vec3d>(
          body_name + "DriveAverageTorque", Vec3d::Zero(), components)) {}
//=================================================================================================//
} // namespace SPH
