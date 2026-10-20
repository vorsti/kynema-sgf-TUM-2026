#include "src/wind_energy/actuator/FLLC.H"
#include "src/utilities/linear_interpolation.H"
#include "AMReX_REAL.H"

#include <cstdlib>
#include <istream>
#include <ostream>
#include <string>

using namespace amrex::literals;

namespace kynema_sgf::actuator {

void fllc_init(
    FLLCData& data, const ComponentView& view, const amrex::Real eps_chord)
{

    namespace interp = ::kynema_sgf::interp;
    const int npts = static_cast<int>(view.pos.size());
    data.different_sizes = view.pos.size() != view.vel_pos.size();
    if (data.different_sizes) {
        data.span_distance_force.resize(view.pos.size());
        data.span_distance_vel.resize(view.vel_pos.size());
        for (size_t i = 0; i < view.pos.size(); ++i) {
            data.span_distance_force[i] = vs::mag(view.pos[i]);
        }
        for (size_t i = 0; i < view.vel_pos.size(); ++i) {
            data.span_distance_vel[i] = vs::mag(view.vel_pos[i]);
        }
    }
    data.r.resize(npts);
    data.dr.resize(npts);
    data.vel_rel.resize(npts);
    data.optimal_epsilon.resize(npts);
    data.les_velocity.assign(npts, vs::Vector::zero());
    data.optimal_velocity.assign(npts, vs::Vector::zero());
    data.correction_velocity.assign(npts, vs::Vector::zero());
    data.lift.assign(npts, vs::Vector::zero());
    data.grad_lift.assign(npts, vs::Vector::zero());
    data.force_point_velocity.assign(npts, vs::Vector::zero());

    for (int i = 0; i < npts; ++i) {
        data.r[i] = vs::mag(view.pos[i] - view.pos[0]);
        data.optimal_epsilon[i] = view.chord[i] * eps_chord;
    }

    // Central difference
    for (int i = 1; i < npts - 1; ++i) {
        data.dr[i] = vs::mag(view.pos[i + 1] - view.pos[i - 1]) / 2.0_rt;
    }
    data.dr[0] = vs::mag(view.pos[1] - view.pos[0]) / 2.0_rt;
    data.dr[npts - 1] =
        vs::mag(view.pos[npts - 1] - view.pos[npts - 2]) / 2.0_rt;

    //
    //  The following code is used to create a non-uniform distribution of
    //  points. This should follow a spacing given by epsilon/dr and values
    //  above 1 are recommended for converged solutions.
    //
    if (data.nonuniform) {
        // Non-uniform radial distribution variables
        amrex::Real dr;
        amrex::Real dr1;
        amrex::Real eps1;
        amrex::Real dr2;
        amrex::Real eps2;

        // Initialize the first location
        data.nonuniform_r.push_back(data.r[0]);
        while (data.nonuniform_r.back() < data.r.back()) {

            amrex::Real r_ =
                data.nonuniform_r.back(); // The latest radial position

            // Interpolate the value of epsilon to the current radial location
            eps1 = interp::linear(data.r, data.optimal_epsilon, r_);
            dr1 = eps1 / data.eps_dr; // spacing needed to match condition

            // Interpolate the value of epsilon to the next radial location
            eps2 = interp::linear(data.r, data.optimal_epsilon, r_ + dr1);
            dr2 = eps2 / data.eps_dr;

            // This will ensure that the spacing will always meet the
            // requirement eps/dr
            dr = amrex::min<amrex::Real>(dr1, dr2);
            AMREX_ALWAYS_ASSERT(
                dr > std::numeric_limits<amrex::Real>::epsilon());

            // Append value to the array
            // Ensure that the value is smaller than the tip
            data.nonuniform_r.push_back(
                amrex::min<amrex::Real>(r_ + dr, data.r.back()));
        }

        int npts_n = static_cast<int>(data.nonuniform_r.size());
        data.nonuniform_dr.resize(npts_n);
        data.nonuniform_vel_rel.resize(npts_n);
        data.nonuniform_optimal_epsilon.resize(npts_n);
        data.nonuniform_lift.resize(npts_n);

        // Central difference for non-uniform points
        for (int i = 1; i < npts_n - 1; ++i) {
            data.nonuniform_dr[i] =
                std::abs(data.nonuniform_r[i + 1] - data.nonuniform_r[i - 1]) /
                2.0_rt;
        }
        data.nonuniform_dr[0] =
            std::abs(data.nonuniform_r[1] - data.nonuniform_r[0]) / 2.0_rt;
        data.nonuniform_dr[npts_n - 1] =
            std::abs(
                data.nonuniform_r[npts_n - 1] - data.nonuniform_r[npts_n - 2]) /
            2.0_rt;
    }

    data.initialized = true;
}

namespace {

void write_list(std::ostream& os, const RealList& list)
{
    os << list.size() << '\n';
    for (const auto& v : list) {
        os << v << '\n';
    }
}

void write_list(std::ostream& os, const VecList& list)
{
    os << list.size() << '\n';
    for (const auto& v : list) {
        os << v.x() << ' ' << v.y() << ' ' << v.z() << '\n';
    }
}

// std::hexfloat output cannot be read back with operator>> by all standard
// libraries, so parse reals explicitly
amrex::Real read_real(std::istream& is)
{
    std::string tok;
    is >> tok;
    return static_cast<amrex::Real>(std::strtod(tok.c_str(), nullptr));
}

void read_list(std::istream& is, RealList& list)
{
    std::size_t n = 0;
    is >> n;
    list.resize(n);
    for (auto& v : list) {
        v = read_real(is);
    }
}

void read_list(std::istream& is, VecList& list)
{
    std::size_t n = 0;
    is >> n;
    list.resize(n);
    for (auto& v : list) {
        v.x() = read_real(is);
        v.y() = read_real(is);
        v.z() = read_real(is);
    }
}

} // namespace

void fllc_write_checkpoint(
    std::ostream& os, const FLLCData& data, const ComponentView* view)
{
    os << std::hexfloat;
    os << "FLLC_CHECKPOINT_V2\n";
    os << static_cast<int>(data.initialized) << ' '
       << static_cast<int>(data.different_sizes) << '\n';
    if (!data.initialized) {
        return;
    }
    write_list(os, data.r);
    write_list(os, data.dr);
    write_list(os, data.optimal_epsilon);
    write_list(os, data.correction_velocity);
    write_list(os, data.span_distance_force);
    write_list(os, data.span_distance_vel);
    write_list(os, data.nonuniform_r);
    write_list(os, data.nonuniform_dr);
    // V2: blade forces at the checkpoint (see FLLCData::restart_force)
    VecList force;
    if (view != nullptr) {
        force.assign(view->force.begin(), view->force.end());
    }
    write_list(os, force);
}

void fllc_read_checkpoint(
    std::istream& is, FLLCData& data, const ComponentView& view)
{
    std::string tag;
    is >> tag;
    const bool has_force = (tag == "FLLC_CHECKPOINT_V2");
    if (!has_force && (tag != "FLLC_CHECKPOINT_V1")) {
        amrex::Abort("fllc_read_checkpoint: invalid FLLC checkpoint data");
    }
    int initialized = 0;
    int different_sizes = 0;
    is >> initialized >> different_sizes;
    if (initialized == 0) {
        return;
    }
    data.different_sizes = (different_sizes != 0);
    read_list(is, data.r);
    read_list(is, data.dr);
    read_list(is, data.optimal_epsilon);
    read_list(is, data.correction_velocity);
    read_list(is, data.span_distance_force);
    read_list(is, data.span_distance_vel);
    read_list(is, data.nonuniform_r);
    read_list(is, data.nonuniform_dr);
    data.restart_force.clear();
    if (has_force) {
        read_list(is, data.restart_force);
    }
    if (!is) {
        amrex::Abort("fllc_read_checkpoint: truncated FLLC checkpoint data");
    }

    const int npts = static_cast<int>(view.pos.size());
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        static_cast<int>(data.r.size()) == npts &&
            static_cast<int>(data.correction_velocity.size()) == npts,
        "fllc_read_checkpoint: number of blade points differs from the "
        "checkpoint");
    if (static_cast<int>(data.restart_force.size()) != npts) {
        data.restart_force.clear();
    }

    // Work arrays that are fully recomputed every step
    data.vel_rel.resize(npts);
    data.les_velocity.assign(npts, vs::Vector::zero());
    data.optimal_velocity.assign(npts, vs::Vector::zero());
    data.lift.assign(npts, vs::Vector::zero());
    data.grad_lift.assign(npts, vs::Vector::zero());
    data.force_point_velocity.assign(npts, vs::Vector::zero());
    const auto npts_n = data.nonuniform_r.size();
    data.nonuniform_vel_rel.resize(npts_n);
    data.nonuniform_optimal_epsilon.resize(npts_n);
    data.nonuniform_lift.resize(npts_n);

    data.initialized = true;
    data.skip_next_update = true;
}

void fllc_parse(const utils::ActParser& pp, FLLCData& data)
{
    pp.query("epsilon", data.epsilon);
    pp.query("fllc_relaxation_factor", data.relaxation_factor);
    pp.query("fllc_start_time", data.fllc_start_time);
    std::string typeString = "variable_chord";
    pp.query("fllc_type", typeString);
    const auto match = FLLCTypeMap.count(typeString);
    if (match == 0) {
        amrex::Abort(
            "fllc_parse: Invalid fllc_type provided. Available options are "
            "constant_chord and variable_chord.");
    }
    data.correction_type = FLLCTypeMap.at(typeString);
    pp.query("fllc_nonuniform", data.nonuniform);
    pp.query("fllc_epsilon_dr_ratio", data.eps_dr);

    if (!pp.contains("epsilon") || !pp.contains("epsilon_chord")) {
        amrex::Abort(
            "Actuators using the filtered lifting line correction (FLLC) "
            "require specification 'epsilon' and 'epsilon_chord'");
    }
}

} // namespace kynema_sgf::actuator
