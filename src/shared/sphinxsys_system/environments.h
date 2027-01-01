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
 * @file 	environments.h
 * @brief 	Many independent copies of a scene, the environments, computed together in one system.
 * @details On a GPU, a scene with several thousand particles takes nearly the same time as many of them,
 * if they are computed by the same kernels. Therefore, the environments are placed side by side in one system.
 * All environments have the same geometry, but may have different states and controls.
 * They share the physical time and the time steps, which are limited by the environment with the fastest motion.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef ENVIRONMENTS_H
#define ENVIRONMENTS_H

#include "base_data_type_package.h"
#include "base_geometry.h"
#include "sphinxsys_variable.h"
#include "variable_functions.h"

namespace SPH
{
class SPHBody;
class SPHSystem;
class BaseParticles;

/**
 * @class EnvironmentTiling
 * @brief The places of the environments in the system.
 * @details Each environment has its own frame, which is the one used for defining the scene.
 * The places are as close as possible to the origin of the system,
 * because the round-off errors of the positions increase with the distance from it.
 * All offsets are multiples of the spacing, so that all environments have the same particles on a lattice.
 */
class EnvironmentTiling
{
  public:
    /** The bounds are those of everything in the scene, including the walls.
     *  The gap is required if particles of neighboring environments may otherwise be closer to each other than
     *  the cutoff radius. It is not necessary if the scene is enclosed by walls as thick as the cutoff radius. */
    EnvironmentTiling(const BoundingBoxd &environment_bounds, UnsignedInt number_of_environments,
                      Real spacing, Real gap = 0.0);

    UnsignedInt NumberOfEnvironments() const { return number_of_environments_; };
    Arrayi Tiles() const { return tiles_; };
    /** From the frame of the environment to that of the system. */
    Vecd Offset(UnsignedInt environment) const;
    /** In the frame of the environment, rounded to 1/1000 of the spacing relative to the bounds. Positions on the lattice
     *  are the same for all environments, so that shapes contain the same particles also if a surface is just there. */
    Vecd LocalPosition(const Vecd &position, UnsignedInt environment) const;
    /** Bounds for creating the system. */
    BoundingBoxd SystemBounds() const;
    /** The environment in which a position is located. NumberOfEnvironments() if there is none. */
    UnsignedInt EnvironmentFromPosition(const Vecd &position) const;
    /** Positions in the frame of the environment are repeated for all environments, one environment after another. */
    StdVec<Vecd> repeat(const StdVec<Vecd> &positions) const;

  protected:
    UnsignedInt number_of_environments_;
    BoundingBoxd environment_bounds_;
    Real spacing_;
    Vecd pitch_, first_offset_;
    Arrayi tiles_;
};

/**
 * @class EnvironmentShape
 * @brief A shape defined in the frame of the environment, which is repeated for all environments.
 */
class EnvironmentShape : public Shape
{
    UniquePtrKeeper<Shape> shape_keeper_;
    EnvironmentTiling tiling_;
    Shape *shape_;

  public:
    /** The shape has to exist as long as this one. */
    EnvironmentShape(const EnvironmentTiling &tiling, Shape &shape);

    template <class ShapeType, typename... Args>
    static SharedPtr<EnvironmentShape> create(const EnvironmentTiling &tiling, Args &&...args)
    {
        return SharedPtr<EnvironmentShape>(
            new EnvironmentShape(tiling, makeUnique<ShapeType>(std::forward<Args>(args)...)));
    };
    virtual ~EnvironmentShape() {};

    virtual bool isValid() override { return shape_->isValid(); };
    virtual bool checkContain(const Vecd &probe_point, bool BOUNDARY_INCLUDED = true) override;
    virtual Vecd findClosestPoint(const Vecd &probe_point) override;
    /** From the local position, so that it is the same for all environments also if two surfaces have the same distance. */
    virtual Vecd findNormalDirection(const Vecd &probe_point) override;
    virtual BoundingBoxd findBounds() override;

  protected:
    EnvironmentShape(const EnvironmentTiling &tiling, UniquePtr<Shape> shape);
};

/**
 * @class Environments
 * @brief The bodies and variables of all environments.
 * @details The particles of the added bodies have the variable "EnvironmentID".
 * A variable registered here has one value for each environment, e.g. for its control.
 */
class Environments
{
    DataContainerUniquePtrAssemble<DiscreteVariable> all_variable_ptrs_;
    UniquePtrKeeper<DiscreteVariable<Vecd>> origin_keeper_;

  public:
    Environments(SPHSystem &sph_system, const EnvironmentTiling &tiling);
    ~Environments() {};

    const EnvironmentTiling &Tiling() const { return tiling_; };
    UnsignedInt NumberOfEnvironments() const { return tiling_.NumberOfEnvironments(); };
    SPHSystem &getSPHSystem() { return sph_system_; };

    /** After the particles are generated. Their number is only to be changed by EnvironmentFlowCK. */
    void addBody(SPHBody &sph_body);
    const StdVec<SPHBody *> &Bodies() const { return bodies_; };
    DiscreteVariable<UnsignedInt> *dvEnvironmentID(BaseParticles &particles);
    /** The origins of the environments in the frame of the system. */
    DiscreteVariable<Vecd> *dvOrigin() { return dv_origin_; };

    /** The width is the number of values, called entries, for each environment. */
    template <typename DataType>
    DiscreteVariable<DataType> *registerVariable(
        const std::string &name, const DataType &initial_value = ZeroData<DataType>::value, UnsignedInt width = 1)
    {
        DiscreteVariable<DataType> *variable = findVariableByName<DataType>(all_variables_, name);
        if (variable == nullptr)
        {
            variable = addVariableToAssemble<DataType, DiscreteVariable>(
                all_variables_, all_variable_ptrs_, name, NumberOfEnvironments(), MultiEntryTag{}, width);
            std::fill(variable->Data(), variable->Data() + variable->getTotalSize(), initial_value);
        }
        checkNumber(variable->getTotalSize(), width);
        return variable;
    };
    template <typename DataType>
    DiscreteVariable<DataType> *getVariableByName(const std::string &name)
    {
        DiscreteVariable<DataType> *variable = findVariableByName<DataType>(all_variables_, name);
        checkPointer(variable, name, "Environments");
        return variable;
    };
    DiscreteVariables &AllVariables() { return all_variables_; };

    /** Values of all environments, with the entries of an environment one after another. */
    template <class ExecutionPolicy, typename DataType>
    void setValues(const ExecutionPolicy &ex_policy, DiscreteVariable<DataType> *variable, const StdVec<DataType> &values)
    {
        checkNumber(values.size(), variable->getWidth());
        std::copy(values.begin(), values.end(), variable->Data());
        variable->finalizeLoadIn(ex_policy);
    };

    template <class ExecutionPolicy, typename DataType>
    void setValue(const ExecutionPolicy &ex_policy, DiscreteVariable<DataType> *variable,
                  UnsignedInt environment, const DataType &value, UnsignedInt entry = 0)
    {
        checkEntry(environment, entry, variable->getWidth());
        variable->prepareForOutput(ex_policy);
        variable->Data()[environment * variable->getWidth() + entry] = value;
        variable->finalizeLoadIn(ex_policy);
    };

    template <class ExecutionPolicy, typename DataType>
    DataType getValue(const ExecutionPolicy &ex_policy, DiscreteVariable<DataType> *variable,
                      UnsignedInt environment, UnsignedInt entry = 0)
    {
        checkEntry(environment, entry, variable->getWidth());
        variable->prepareForOutput(ex_policy);
        return variable->Data()[environment * variable->getWidth() + entry];
    };

    /** The time since the environment was started or reset. */
    Real EnvironmentTime(UnsignedInt environment) const;
    void setEnvironmentTime(UnsignedInt environment, Real time);

    void checkEnvironment(UnsignedInt environment) const;
    void checkEntry(UnsignedInt environment, UnsignedInt entry, UnsignedInt width) const;
    void checkNumber(size_t number_of_values, UnsignedInt width) const;

  protected:
    SPHSystem &sph_system_;
    EnvironmentTiling tiling_;
    StdVec<SPHBody *> bodies_;
    DiscreteVariables all_variables_;
    DiscreteVariable<Vecd> *dv_origin_; // not in the list, as it is a constant
    StdVec<Real> start_times_;
};
} // namespace SPH
#endif // ENVIRONMENTS_H
