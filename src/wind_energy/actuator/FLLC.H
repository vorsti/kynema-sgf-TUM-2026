#ifndef FLLC_H
#define FLLC_H

#include <cstdint>
#include <iosfwd>
#include "src/wind_energy/actuator/actuator_types.H"
#include "src/wind_energy/actuator/ActParser.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf::actuator {

enum class FLLCType : std::uint8_t { ConstantChord, VariableChord };

static std::map<std::string, FLLCType> FLLCTypeMap{
    {"constant_chord", FLLCType::ConstantChord},
    {"variable_chord", FLLCType::VariableChord}};

struct FLLCData
{
    // constants
    FLLCType correction_type{FLLCType::VariableChord};
    amrex::Real epsilon;
    amrex::Real relaxation_factor{0.1_rt};
    amrex::Real fllc_start_time{0.0_rt};
    RealList r;
    RealList dr;
    RealList optimal_epsilon;

    // computed values
    VecList force_point_velocity;
    VecList les_velocity;
    VecList optimal_velocity;
    VecList correction_velocity;
    VecList lift;
    VecList grad_lift;
    bool initialized{false};
    //! Set on restart: the post-initialization velocity update must not
    //! advance the restored relaxed correction a second time
    bool skip_next_update{false};
    //! Set on restart: blade forces at the checkpoint. The first update after
    //! a restart computes the lift from these instead of the forces the
    //! external solver recomputes at restart, which differ from the forces
    //! an uninterrupted run would use. Cleared after that update.
    VecList restart_force;
    bool different_sizes;
    RealList span_distance_vel;
    RealList span_distance_force;

    // non-uniform variables
    bool nonuniform{true};      // non-uniform flag
    amrex::Real eps_dr{1.};     // the ratio of epsilon to actuator width
    RealList nonuniform_r;      // non-uniform radius
    RealList nonuniform_dr;     // non-uniform spacing
    VecList vel_rel;            // uniform relative velocity
    VecList nonuniform_vel_rel; // non-uniform relative velocity
    RealList nonuniform_optimal_epsilon; // non-uniform radius
    VecList nonuniform_lift;             // non-uniform lift
};

/**
 * \brief Function to capture common parsing requirements for the filtered
 * lifting line correction
 *
 * \param pp Parser
 * \param data Data to be populated from parser
 */
void fllc_parse(const utils::ActParser& pp, FLLCData& data);

/**
 * \brief Initialize FLLC data structure. This should be called at the end of
 * the first ComputeForceOp to ensure the data is fully populated
 *
 * \param data FLLC specific data and scratch fields
 * \param view Component view that has references to the grid data
 * \param eps_chord epsilon chord
 */
void fllc_init(
    FLLCData& data, const ComponentView& view, amrex::Real eps_chord);

/**
 * \brief Write the FLLC state of one blade to a checkpoint stream
 *
 * The relaxed correction velocity carries memory across time steps, and the
 * span geometry is built from the node positions at initialization, so both
 * are written to reproduce an uninterrupted run on restart.
 *
 * \param os Output stream (values are written exactly as hexfloats)
 * \param data FLLC data of the blade
 * \param view Component view of the blade; its current forces are stored for
 *        the first update after a restart (none stored if null)
 */
void fllc_write_checkpoint(
    std::ostream& os,
    const FLLCData& data,
    const ComponentView* view = nullptr);

/**
 * \brief Restore the FLLC state of one blade from a checkpoint stream
 *
 * If the checkpointed state was initialized, the blade is marked initialized
 * so that fllc_init does not reset it.
 *
 * \param is Input stream written by fllc_write_checkpoint
 * \param data FLLC data of the blade
 * \param view Component view of the blade (used to size work arrays)
 */
void fllc_read_checkpoint(
    std::istream& is, FLLCData& data, const ComponentView& view);

} // namespace kynema_sgf::actuator

#endif /* FLLC */
