#include "rigid_body_system.h"

#include "io_environment.h"
#include "xml_parser.h"

#include <Eigen/Eigenvalues>
#include <cmath>
#include <stdexcept>

namespace SPH
{
//=================================================================================================//
UnsignedInt RigidBodySystem::addBody(
    const std::string &body_name, const RigidBodyMassProperties &mass_properties,
    JointType joint_type, const Vec3d &joint_location, const Mat3d &joint_axes)
{
    for (const Body &body : bodies_)
        if (body.name_ == body_name)
            throw std::invalid_argument("RigidBodySystem::addBody: " + body_name + " already exists.");

    Body body;
    body.name_ = body_name;
    body.mass_ = mass_properties.mass_;
    body.inertia_ = mass_properties.inertia_.cast<double>();
    if (!(body.mass_ > 0.0) || !(Eigen::SelfAdjointEigenSolver<Mat3>(body.inertia_).eigenvalues().minCoeff() > 0.0))
        throw std::invalid_argument("RigidBodySystem::addBody: mass and inertia of " + body_name + " must be positive.");

    const Mat3 axes = joint_axes.cast<double>();
    if (!(axes.transpose() * axes).isApprox(Mat3::Identity(), 1.0e-5))
        throw std::invalid_argument("RigidBodySystem::addBody: joint axes of " + body_name + " are not orthonormal.");

    StdVec<int> rotations, translations;
    switch (joint_type)
    {
    case JointType::Weld:
        break;
    case JointType::Pin:
        rotations = {2};
        break;
    case JointType::Slider:
        translations = {0};
        break;
    case JointType::Planar:
        rotations = {2};
        translations = {0, 1};
        break;
    case JointType::Free:
        rotations = {0, 1, 2};
        translations = {0, 1, 2};
        break;
    }
    const int number_of_rotations = int(rotations.size());
    const int number_of_coordinates = number_of_rotations + int(translations.size());
    body.angular_axes_ = JointAxes::Zero(3, number_of_coordinates);
    body.linear_axes_ = JointAxes::Zero(3, number_of_coordinates);
    for (int k = 0; k != number_of_coordinates; ++k)
    {
        if (k < number_of_rotations)
            body.angular_axes_.col(k) = axes.col(rotations[k]);
        else
            body.linear_axes_.col(k) = axes.col(translations[k - number_of_rotations]);
    }

    body.damping_ = Coordinates::Zero(number_of_coordinates);
    body.initial_mass_center_ = mass_properties.mass_center_.cast<double>();
    body.state_.joint_location_ = joint_location.cast<double>();
    body.state_.velocity_ = Coordinates::Zero(number_of_coordinates);
    body.joint_to_center_ = body.initial_mass_center_ - body.state_.joint_location_;
    bodies_.push_back(body);
    return bodies_.size() - 1;
}
//=================================================================================================//
UnsignedInt RigidBodySystem::addBody(
    const std::string &body_name, const RigidBodyMassProperties &mass_properties, JointType joint_type)
{
    return addBody(body_name, mass_properties, joint_type, mass_properties.mass_center_);
}
//=================================================================================================//
UnsignedInt RigidBodySystem::addBody(
    RigidBodyPart &body_part, JointType joint_type, const Vec3d &joint_location, const Mat3d &joint_axes)
{
    const Vec3d products = body_part.getInertiaProducts();
    Mat3d inertia = body_part.getInertiaMoments().asDiagonal();
    inertia(0, 1) = inertia(1, 0) = products[0];
    inertia(0, 2) = inertia(2, 0) = products[1];
    inertia(1, 2) = inertia(2, 1) = products[2];
    const Real mass = body_part.getTotalMass();
    return addBody(body_part.Name(), {mass, body_part.getInitialMassCenter(), mass * inertia},
                   joint_type, joint_location, joint_axes);
}
//=================================================================================================//
UnsignedInt RigidBodySystem::addBody(RigidBodyPart &body_part, JointType joint_type)
{
    return addBody(body_part, joint_type, body_part.getInitialMassCenter());
}
//=================================================================================================//
void RigidBodySystem::addJointDamping(UnsignedInt body_index, int coordinate, Real damping)
{
    Body &body = getBody(body_index);
    if (coordinate < 0 || coordinate >= body.damping_.size())
        throw std::out_of_range("RigidBodySystem::addJointDamping: " + body.name_ + " has no such joint coordinate.");
    body.damping_[coordinate] += damping;
}
//=================================================================================================//
void RigidBodySystem::addSpringCable(
    UnsignedInt body_index, const Vec3d &initial_location_on_body, const Vec3d &anchor,
    Real stiffness, Real slack_length, Real dissipation)
{
    Body &body = getBody(body_index);
    body.cables_.push_back({initial_location_on_body.cast<double>() - body.initial_mass_center_,
                            anchor.cast<double>(), stiffness, slack_length, dissipation});
}
//=================================================================================================//
void RigidBodySystem::setVelocity(
    UnsignedInt body_index, const Vec3d &angular_velocity, const Vec3d &velocity)
{
    Body &body = getBody(body_index);
    body.state_.velocity_ = body.angular_axes_.transpose() * angular_velocity.cast<double>() +
                            body.linear_axes_.transpose() * velocity.cast<double>();
}
//=================================================================================================//
void RigidBodySystem::setMaximumTimeStep(Real maximum_time_step)
{
    if (!(maximum_time_step > 0.0))
        throw std::invalid_argument("RigidBodySystem::setMaximumTimeStep: the time step must be positive.");
    maximum_time_step_ = maximum_time_step;
}
//=================================================================================================//
RigidBodySystem::Body &RigidBodySystem::getBody(UnsignedInt body_index)
{
    if (body_index >= bodies_.size())
        throw std::out_of_range("RigidBodySystem: there is no body with index " + std::to_string(body_index) + ".");
    return bodies_[body_index];
}
//=================================================================================================//
UnsignedInt RigidBodySystem::getBodyIndexByName(const std::string &body_name)
{
    for (size_t i = 0; i != bodies_.size(); ++i)
        if (bodies_[i].name_ == body_name)
            return i;
    throw std::invalid_argument("RigidBodySystem: there is no body with name " + body_name + ".");
}
//=================================================================================================//
Vec3d RigidBodySystem::getInitialOriginLocation(UnsignedInt body_index)
{
    return getBody(body_index).initial_mass_center_.cast<Real>();
}
//=================================================================================================//
Vec3d RigidBodySystem::getOriginLocation(UnsignedInt body_index)
{
    const Body &body = getBody(body_index);
    return computeKinematics(body, body.state_).mass_center_.cast<Real>();
}
//=================================================================================================//
RigidBodyState RigidBodySystem::getRigidBodyState(
    const Vec3d &initial_origin_location, UnsignedInt body_index)
{
    const Body &body = getBody(body_index);
    const Kinematics kinematics = computeKinematics(body, body.state_);
    const Coordinates acceleration = computeJointAcceleration(body, body.state_);
    const Vec3 &omega = kinematics.angular_velocity_;
    const Vec3 &arm = kinematics.joint_to_center_;
    const Vec3 alpha = body.angular_axes_ * acceleration;

    RigidBodyState state;
    state.initial_origin_location_ = initial_origin_location;
    state.origin_location_ = kinematics.mass_center_.cast<Real>();
    state.origin_velocity_ = kinematics.velocity_.cast<Real>();
    state.origin_acceleration_ =
        (body.linear_axes_ * acceleration + alpha.cross(arm) + omega.cross(omega.cross(arm))).cast<Real>();
    state.angular_velocity_ = omega.cast<Real>();
    state.angular_acceleration_ = alpha.cast<Real>();
    state.rotation_ = kinematics.rotation_.cast<Real>();
    return state;
}
//=================================================================================================//
RigidBodyState RigidBodySystem::getRigidBodyState(UnsignedInt body_index)
{
    return getRigidBodyState(getInitialOriginLocation(body_index), body_index);
}
//=================================================================================================//
void RigidBodySystem::updateForceOnBody(UnsignedInt body_index, const TorqueAndForce &torque_and_force)
{
    Body &body = getBody(body_index);
    body.torque_ = torque_and_force.first.cast<double>();
    body.force_ = torque_and_force.second.cast<double>();
}
//=================================================================================================//
RigidBodySystem::Kinematics RigidBodySystem::computeKinematics(const Body &body, const MotionState &state) const
{
    Kinematics kinematics;
    kinematics.rotation_ = state.rotation_.toRotationMatrix();
    kinematics.joint_to_center_ = kinematics.rotation_ * body.joint_to_center_;
    kinematics.mass_center_ = state.joint_location_ + kinematics.joint_to_center_;
    kinematics.angular_velocity_ = body.angular_axes_ * state.velocity_;
    kinematics.velocity_ = body.linear_axes_ * state.velocity_ +
                           kinematics.angular_velocity_.cross(kinematics.joint_to_center_);
    return kinematics;
}
//=================================================================================================//
RigidBodySystem::Coordinates RigidBodySystem::
    computeJointAcceleration(const Body &body, const MotionState &state) const
{
    const int number_of_coordinates = int(state.velocity_.size());
    if (number_of_coordinates == 0)
        return Coordinates::Zero(0);

    const Kinematics kinematics = computeKinematics(body, state);
    const Mat3 &rotation = kinematics.rotation_;
    const Vec3 &omega = kinematics.angular_velocity_;
    const Vec3 &arm = kinematics.joint_to_center_;

    Vec3 torque = body.torque_;
    Vec3 force = body.force_ + body.mass_ * gravity_;
    for (const SpringCable &cable : body.cables_)
    {
        const Vec3 center_to_end = rotation * cable.location_on_body_;
        const Vec3 cable_vector = cable.anchor_ - kinematics.mass_center_ - center_to_end;
        const double length = cable_vector.norm();
        if (length > cable.slack_length_ && length > 0.0)
        {
            const Vec3 direction = cable_vector / length;
            const double stretch_rate = -direction.dot(kinematics.velocity_ + omega.cross(center_to_end));
            const double tension = cable.stiffness_ * (length - cable.slack_length_) *
                                   std::max(0.0, 1.0 + cable.dissipation_ * stretch_rate);
            force += tension * direction;
            torque += center_to_end.cross(tension * direction);
        }
    }

    // velocity of the mass center for unit velocity of each joint coordinate
    JointAxes center_axes = body.linear_axes_;
    for (int k = 0; k != number_of_coordinates; ++k)
        center_axes.col(k) += Vec3(body.angular_axes_.col(k)).cross(arm);

    const Mat3 inertia = rotation * body.inertia_ * rotation.transpose();
    using MassMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 6, 6>;
    const MassMatrix mass_matrix = body.angular_axes_.transpose() * inertia * body.angular_axes_ +
                                   body.mass_ * center_axes.transpose() * center_axes;
    const Vec3 net_torque = torque - omega.cross(inertia * omega);
    const Vec3 net_force = force - body.mass_ * omega.cross(omega.cross(arm));
    const Coordinates joint_force = body.angular_axes_.transpose() * net_torque +
                                    center_axes.transpose() * net_force -
                                    body.damping_.cwiseProduct(state.velocity_);
    return mass_matrix.llt().solve(joint_force);
}
//=================================================================================================//
RigidBodySystem::MotionState RigidBodySystem::advance(
    const Body &body, const MotionState &initial, const MotionState &rate_state,
    const Coordinates &acceleration, double dt) const
{
    const Vec3 omega = body.angular_axes_ * rate_state.velocity_;
    const Eigen::Quaterniond rotation_rate = Eigen::Quaterniond(0.0, omega[0], omega[1], omega[2]) * rate_state.rotation_;

    MotionState state;
    state.rotation_.coeffs() = initial.rotation_.coeffs() + 0.5 * dt * rotation_rate.coeffs();
    state.joint_location_ = initial.joint_location_ + dt * (body.linear_axes_ * rate_state.velocity_);
    state.velocity_ = initial.velocity_ + dt * acceleration;
    return state;
}
//=================================================================================================//
void RigidBodySystem::integrate(Body &body, double dt) const
{
    // The stage values of the rotation are normalized only for evaluating the rates.
    auto normalized = [](MotionState state)
    {
        state.rotation_.normalize();
        return state;
    };
    const MotionState &s1 = body.state_;
    const Coordinates a1 = computeJointAcceleration(body, s1);
    const MotionState s2 = normalized(advance(body, body.state_, s1, a1, 0.5 * dt));
    const Coordinates a2 = computeJointAcceleration(body, s2);
    const MotionState s3 = normalized(advance(body, body.state_, s2, a2, 0.5 * dt));
    const Coordinates a3 = computeJointAcceleration(body, s3);
    const MotionState s4 = normalized(advance(body, body.state_, s3, a3, dt));
    const Coordinates a4 = computeJointAcceleration(body, s4);

    MotionState result = advance(body, body.state_, s1, a1, dt / 6.0);
    result = advance(body, result, s2, a2, dt / 3.0);
    result = advance(body, result, s3, a3, dt / 3.0);
    result = advance(body, result, s4, a4, dt / 6.0);
    body.state_ = normalized(result);
}
//=================================================================================================//
void RigidBodySystem::advanceAllBodies(double dt)
{
    if (!(dt >= 0.0))
        throw std::invalid_argument("RigidBodySystem: cannot step backwards in time.");
    if (dt == 0.0)
        return;

    const int number_of_steps = int(std::ceil(dt / maximum_time_step_ * (1.0 - 1.0e-12)));
    const int steps = std::max(number_of_steps, 1);
    for (Body &body : bodies_)
        for (int i = 0; i != steps; ++i)
            integrate(body, dt / steps);
}
//=================================================================================================//
void RigidBodySystem::stepBy(Real dt)
{
    advanceAllBodies(dt);
    time_ += dt;
}
//=================================================================================================//
void RigidBodySystem::stepTo(Real time)
{
    advanceAllBodies(double(time) - time_);
    time_ = time;
}
//=================================================================================================//
RigidBodySystem::State RigidBodySystem::getState() const
{
    State state;
    state.time_ = time_;
    for (const Body &body : bodies_)
    {
        state.motions_.push_back(body.state_);
        state.torques_.push_back(body.torque_);
        state.forces_.push_back(body.force_);
    }
    return state;
}
//=================================================================================================//
void RigidBodySystem::setState(const State &state)
{
    if (state.motions_.size() != bodies_.size())
        throw std::invalid_argument("RigidBodySystem::setState: the number of bodies is different.");

    time_ = state.time_;
    for (size_t i = 0; i != bodies_.size(); ++i)
    {
        bodies_[i].state_ = state.motions_[i];
        bodies_[i].torque_ = state.torques_[i];
        bodies_[i].force_ = state.forces_[i];
    }
}
//=================================================================================================//
std::string RigidBodySystem::getRestartFilePath(UnsignedInt iteration_step)
{
    IOEnvironment &io_environment = io_environment_ != nullptr ? *io_environment_ : IO::getEnvironment();
    return io_environment.RestartFolder() + "/rigid_bodies_rst_" + std::to_string(iteration_step) + ".xml";
}
//=================================================================================================//
void RigidBodySystem::writeStateToXml(UnsignedInt iteration_step)
{
    XmlParser xml_parser("rigid_bodies_restart", "rigid_bodies");
    xml_parser.setAttributeToElement(xml_parser.first_element_, "time", Real(time_));
    for (const Body &body : bodies_)
    {
        const MotionState &state = body.state_;
        TinyXMLElement *element = xml_parser.first_element_->InsertNewChildElement("body");
        element->SetAttribute("name", body.name_.c_str());
        xml_parser.setAttributeToElement(
            element, "rotation", Eigen::Matrix<Real, 4, 1>(state.rotation_.coeffs().cast<Real>()));
        xml_parser.setAttributeToElement(element, "location", Vec3d(state.joint_location_.cast<Real>()));
        for (int k = 0; k != state.velocity_.size(); ++k)
            xml_parser.setAttributeToElement(element, "velocity_" + std::to_string(k), Real(state.velocity_[k]));
    }
    const std::string file_path = getRestartFilePath(iteration_step);
    IOEnvironment::createFolderOfFile(file_path);
    xml_parser.writeToXmlFile(file_path);
}
//=================================================================================================//
void RigidBodySystem::readStateFromXml(UnsignedInt iteration_step)
{
    const std::string file_path = getRestartFilePath(iteration_step);
    if (!fs::exists(file_path))
        throw std::runtime_error("RigidBodySystem::readStateFromXml: " + file_path + " does not exist.");

    XmlParser xml_parser("rigid_bodies_restart");
    xml_parser.loadXmlFile(file_path);
    Real time = 0.0;
    xml_parser.queryAttributeValue(xml_parser.first_element_, "time", time);
    TinyXMLElement *element = xml_parser.first_element_->FirstChildElement("body");
    for (Body &body : bodies_)
    {
        if (element == nullptr || !element->Attribute("name", body.name_.c_str()))
            throw std::runtime_error("RigidBodySystem::readStateFromXml: the bodies in " + file_path + " do not match.");
        Eigen::Matrix<Real, 4, 1> rotation;
        Vec3d location;
        xml_parser.queryAttributeValue(element, "rotation", rotation);
        xml_parser.queryAttributeValue(element, "location", location);
        body.state_.rotation_.coeffs() = rotation.cast<double>();
        body.state_.joint_location_ = location.cast<double>();
        for (int k = 0; k != body.state_.velocity_.size(); ++k)
        {
            Real velocity = 0.0;
            xml_parser.queryAttributeValue(element, "velocity_" + std::to_string(k), velocity);
            body.state_.velocity_[k] = velocity;
        }
        element = element->NextSiblingElement("body");
    }
    if (element != nullptr)
        throw std::runtime_error("RigidBodySystem::readStateFromXml: the bodies in " + file_path + " do not match.");
    time_ = time;
}
//=================================================================================================//
} // namespace SPH
