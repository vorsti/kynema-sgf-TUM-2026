#ifndef TURBINE_TYPES_H
#define TURBINE_TYPES_H

#include "src/wind_energy/actuator/actuator_types.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::actuator {

struct FLLCData;

struct TurbineInfo : public ActInfo
{
    //! Base location of this turbine
    vs::Vector base_pos;

    //! Rotor diameter for this turbine
    amrex::Real rotor_diameter{0.0_rt};

    //! Hub height of this turbine
    amrex::Real hub_height{0.0_rt};

    TurbineInfo(const std::string& label_in, const int id_in)
        : ActInfo(label_in, id_in)
    {}
};

struct TurbineBaseData
{
    //! Identifier string for turbine solver type
    std::string solver_name{"Internal"};

    //! Number of blades
    int num_blades{3};

    //! Number of actuator nodes per blade
    int num_pts_blade;

    //! Number of velocity nodes per blade
    int num_vel_pts_blade;

    //! Number of actuator nodes for tower
    int num_pts_tower;

    RealList chord;
    VecList vel_rel;

    //! Center of rotation for the rotor
    vs::Vector rot_center;

    /** Reference frame for the rotor plane
     *
     *  x - Pointing downwind along shaft/rotation axis
     *  y - lateral direction
     *  z - normal direction (pointing mostly along z-direction)
     */
    vs::Tensor rotor_frame;

    //! General epsilon provided
    vs::Vector eps_inp;

    //! Gaussian smearing factor for the blade
    vs::Vector eps_chord;

    //! Minimum epsilon when using chord based epsilon
    vs::Vector eps_min;

    //! Gaussian smearing factor for tower
    vs::Vector eps_tower;

    //! Drag coefficient for nacelle
    amrex::Real nacelle_cd{0.0_rt};

    //! Wetted surface area for nacelle
    amrex::Real nacelle_area{0.0_rt};

    /** Re-point the tangential force component during disk projection
     *
     *  The ActSrcDisk projection deposits each actuator node's force as a
     *  Cartesian vector scaled by a scalar kernel weight. Because the
     *  azimuthal basis has a half-width of 2*pi/num_blades, a cell at
     *  azimuth theta_c receives the tangential force of a node at theta_n
     *  still expressed along e_theta(theta_n). Only the component
     *  cos(theta_c - theta_n) of it is tangential at the cell, so the
     *  projected torque is only 2*(1 - cos T)/T^2 (T = 2*pi/num_blades)
     *  times the actuator torque, i.e. 27/(4*pi^2) = 0.6839 times for a
     *  three-bladed rotor.
     *
     *  When true, the tangential component of the node force is rotated to
     *  e_theta of the receiving cell before deposition. The axial and radial
     *  components are untouched. False reproduces the original behaviour
     *  bit for bit.
     *
     *  The member default is false. utils::read_inputs sets it to true for
     *  turbines using the ActSrcDisk source (and false for line turbines,
     *  which ignore it) before reading ``tangential_correction`` from the
     *  input file.
     */
    bool tangential_correction{false};

    /** Re-point the radial force component during disk projection
     *
     *  Same mechanism as tangential_correction, for the in-plane radial
     *  part of the node force. A cell at azimuth theta_c receives the radial
     *  force of a node at theta_n still expressed along e_r(theta_n), so
     *  only cos(theta_c - theta_n) of it points along the cell's e_r and
     *  sin(theta_c - theta_n) of it acts along -/+e_theta of the cell. With
     *  the 2*pi/num_blades hat in azimuth the deposited radial force is only
     *  2*(1 - cos T)/T^2 (T = 2*pi/num_blades) times the node radial force,
     *  i.e. 27/(4*pi^2) = 0.6839 times for three blades, and the spurious
     *  azimuthal parts of the two sides cancel only in the integral, not
     *  locally.
     *
     *  When true, the radial component of the node force is rotated to e_r
     *  of the receiving cell before deposition. With both corrections on,
     *  the in-plane force is rigidly rotated about the rotor axis by the
     *  azimuth offset between cell and node; the axial component is never
     *  changed. Cells or nodes on the rotor axis are left uncorrected.
     *  The azimuth-mean (0P) in-plane loads (torque, radial force) are then
     *  deposited without azimuthal attenuation; the 1P part of the in-plane loads (net rotor side
     *  and vertical force) is deposited with the factor 2*(1 - cos T)/T^2,
     *  like the yaw and tilt moments of the axial force.
     *
     *  The member default is false; utils::read_inputs sets the default to
     *  true for ActSrcDisk turbines, see tangential_correction.
     */
    bool radial_correction{false};

    std::vector<ComponentView> blades;
    std::vector<FLLCData> fllc;
    ComponentView tower;
    ComponentView hub;
};

struct TurbineType : public ActuatorType
{};

} // namespace kynema_sgf::actuator

#endif /* TURBINE_TYPES_H */
