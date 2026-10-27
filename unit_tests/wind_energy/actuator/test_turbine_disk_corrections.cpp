// Unit tests of the ADM disk projection force corrections
// (TurbineBaseData::tangential_correction / radial_correction) in
// ActSrcOp<TurbineType, ActSrcDisk>.
//
// Geometry used throughout (see corr_init_turbine): a three-bladed rotor
// centred in a 64^3 m box resolved with 64^3 cells (dx = 1 m), eight points
// per blade at r = 3, 6, ..., 24 m, epsilon = 3 m. Mostly one blade node is
// loaded, the node at r = R = 12 m on blade 0 (azimuth 0). For that node the
// disk kernel is
//
//   w = (1/dR) hat(|r - R|/dR) * (1/(T R)) hat(|dtheta|/T) * g(dn)
//
// with dR = 3 m, T = 2 pi/3, g the normalised 1-D Gaussian of width epsilon
// along the rotor axis, dtheta the (unsigned) azimuth between cell and node
// and dn the axial distance. Cell centres sit at half-integer coordinates, so
// no cell lies on the rotor axis and the r -> 0 guard never triggers here.
//
// Without corrections the cell receives w * F (F the fixed Cartesian node
// force). With the corrections the in-plane parts of F are re-expressed in
// the cell's (e_r, e_theta) frame; the axial part is never changed.
//
// Continuous reference values for this kernel (node at R, spacing dR):
//   sum w vol           = 1                    (azimuthal hat gives r/R)
//   sum w r vol / R     = 1 + dR^2/(6 R^2)     = 1.010417
//   <cos dtheta>_w      = 2 (1 - cos T)/T^2    = 27/(4 pi^2) = 0.683918
//   <|sin dtheta|>_w    = (2/T)(1 - sin T/T)   = 0.560069
// On this grid the discrete values are 1.00070, 1.0109, 0.683893 and
// 0.560485 for the unyawed rotor (an independent Python evaluation of the
// kernel on the same cells agrees), so the tolerances below are 2e-3 for the
// weight-normalised ratios and 5e-3 for absolute integrals.

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include "ks_test_utils/MeshTest.H"

#include "src/wind_energy/actuator/FLLC.H"
#include "src/wind_energy/actuator/turbine/ActSrcDiskOp_Turbine.H"
#include "src/wind_energy/actuator/turbine/turbine_types.H"
#include "src/wind_energy/actuator/turbine/turbine_utils.H"
#include "src/core/Slice.H"
#include "AMReX_REAL.H"

using namespace amrex::literals;

namespace kynema_sgf_tests {

// Round-off tolerances that follow amrex::Real: per-cell direction and
// bitwise-style checks (2.2e-12 in double, 1.2e-3 in single precision) and
// domain sums over all cells (1e-10 in double, 1.2e-2 in single precision)
constexpr amrex::Real corr_round_tol =
    std::numeric_limits<amrex::Real>::epsilon() * 1.0e4_rt;
const amrex::Real corr_sum_tol = std::max(
    1.0e-10_rt, std::numeric_limits<amrex::Real>::epsilon() * 1.0e5_rt);

// Named (not anonymous) namespace with a file-specific name: the device
// kernels of the source op are instantiated with these types (nvcc requires
// external linkage there), and every helper carries a "corr_" prefix so no
// kernel or symbol name collides with the other disk source test file.
namespace turbine_disk_corr {

namespace act = kynema_sgf::actuator;
namespace vs = kynema_sgf::vs;
namespace utils = kynema_sgf::utils;

//! Turbine actuator without an external solver, to drive the disk source op
struct CorrDiskTurbine : public act::TurbineType
{
    using InfoType = act::TurbineInfo;
    using GridType = act::ActGrid;
    using MetaType = act::TurbineBaseData;
    using DataType = act::ActDataHolder<CorrDiskTurbine>;

    static std::string identifier() { return "TestCorrDiskTurbine"; }
};

using CorrDiskSrcOp = act::ops::ActSrcOp<CorrDiskTurbine, act::ActSrcDisk>;

constexpr int corr_num_blades = 3;
constexpr int corr_num_pts_blade = 8;
constexpr int corr_num_pts_tower = 2;
constexpr amrex::Real corr_blade_dr = 3.0_rt;
//! Loaded point index along each blade, r = 12 m
constexpr int corr_loaded_pt = 3;
//! Loaded node: blade 0, fourth point
constexpr int corr_loaded_node = 1 + corr_loaded_pt;
constexpr amrex::Real corr_loaded_radius = 4.0_rt * corr_blade_dr;
constexpr amrex::Real corr_pi = std::numbers::pi_v<amrex::Real>;
const vs::Vector corr_rotor_center{32.0_rt, 32.0_rt, 32.0_rt};

//! Grid index of the loaded point on blade ib
int corr_node_index(const int ib)
{
    return 1 + (ib * corr_num_pts_blade) + corr_loaded_pt;
}

//! Rotor axis and in-plane basis; nhat = e2 x e3, azimuth measured from e2
struct CorrRotorAxes
{
    vs::Vector nhat;
    vs::Vector e2;
    vs::Vector e3;
};

//! Rotate v about +z by the angle a
vs::Vector corr_rot_z(const vs::Vector& v, const amrex::Real a)
{
    return vs::Vector(
        (std::cos(a) * v.x()) - (std::sin(a) * v.y()),
        (std::sin(a) * v.x()) + (std::cos(a) * v.y()), v.z());
}

/** Rotor frame: shaft tilted by tilt_deg (axis tipped upwards, rotation
 *  about y), then yawed by yaw_deg about +z. tilt = yaw = 0: axis along +x.
 */
CorrRotorAxes corr_axes(const amrex::Real yaw_deg, const amrex::Real tilt_deg)
{
    const amrex::Real a = yaw_deg * corr_pi / 180.0_rt;
    const amrex::Real t = tilt_deg * corr_pi / 180.0_rt;
    const vs::Vector n0(std::cos(t), 0.0_rt, std::sin(t));
    const vs::Vector e20(0.0_rt, 1.0_rt, 0.0_rt);
    const vs::Vector e30(-std::sin(t), 0.0_rt, std::cos(t));
    return CorrRotorAxes{
        corr_rot_z(n0, a), corr_rot_z(e20, a), corr_rot_z(e30, a)};
}

//! Azimuth of the in-plane projection of pt about the rotor centre
amrex::Real corr_azimuth(const CorrRotorAxes& ax, const vs::Vector& pt)
{
    const auto d = pt - corr_rotor_center;
    return std::atan2(d & ax.e3, d & ax.e2);
}

//! Distance of pt from the rotor axis
amrex::Real corr_inplane_radius(const CorrRotorAxes& ax, const vs::Vector& pt)
{
    const auto d = pt - corr_rotor_center;
    return std::hypot(d & ax.e2, d & ax.e3);
}

vs::Vector corr_er(const CorrRotorAxes& ax, const amrex::Real theta)
{
    return (ax.e2 * std::cos(theta)) + (ax.e3 * std::sin(theta));
}

vs::Vector corr_et(const CorrRotorAxes& ax, const amrex::Real theta)
{
    return (ax.e3 * std::cos(theta)) - (ax.e2 * std::sin(theta));
}

//! Node force from its local axial, radial and tangential components
vs::Vector corr_local_force(
    const CorrRotorAxes& ax,
    const amrex::Real theta,
    const amrex::Real fn,
    const amrex::Real fr,
    const amrex::Real ft)
{
    return (ax.nhat * fn) + (corr_er(ax, theta) * fr) +
           (corr_et(ax, theta) * ft);
}

//! Rodrigues rotation of v about the unit axis k by the angle alpha
vs::Vector corr_rotate(
    const vs::Vector& v, const vs::Vector& k, const amrex::Real alpha)
{
    return (v * std::cos(alpha)) + ((k ^ v) * std::sin(alpha)) +
           (k * ((k & v) * (1.0_rt - std::cos(alpha))));
}

// Populate the actuator grid with the layout of the external turbine models
// (hub, blades, tower) and set up the component views. All forces are zero.
// All blade points are shifted by axial_offset along the rotor axis (a
// constant prebend/cone offset; the radial spacing dR is unchanged).
void corr_init_turbine(
    CorrDiskTurbine::DataType& data,
    const CorrRotorAxes& ax,
    const amrex::Real axial_offset = 0.0_rt)
{
    auto& info = data.info();
    auto& grid = data.grid();
    auto& meta = data.meta();

    info.bound_box =
        amrex::RealBox({0.0_rt, 0.0_rt, 0.0_rt}, {64.0_rt, 64.0_rt, 64.0_rt});

    meta.num_blades = corr_num_blades;
    meta.num_pts_blade = corr_num_pts_blade;
    meta.num_vel_pts_blade = corr_num_pts_blade;
    meta.num_pts_tower = corr_num_pts_tower;
    meta.rot_center = corr_rotor_center;
    meta.rotor_frame = vs::Tensor(ax.nhat, ax.e2, ax.e3);

    const int npts =
        1 + (corr_num_blades * corr_num_pts_blade) + corr_num_pts_tower;
    grid.resize(npts);
    for (int ip = 0; ip < npts; ++ip) {
        grid.epsilon[ip] = vs::Vector(3.0_rt, 3.0_rt, 3.0_rt);
        grid.orientation[ip] = vs::Tensor::identity();
        grid.force[ip] = vs::Vector::zero();
    }

    grid.pos[0] = corr_rotor_center;
    meta.hub.pos = utils::slice(grid.pos, 0, 1);
    meta.hub.force = utils::slice(grid.force, 0, 1);
    meta.hub.epsilon = utils::slice(grid.epsilon, 0, 1);
    meta.hub.orientation = utils::slice(grid.orientation, 0, 1);

    const auto shift = ax.nhat * axial_offset;
    for (int ib = 0; ib < corr_num_blades; ++ib) {
        const amrex::Real phi = 2.0_rt * corr_pi * ib / corr_num_blades;
        const int start = 1 + (ib * corr_num_pts_blade);
        for (int ip = 0; ip < corr_num_pts_blade; ++ip) {
            const amrex::Real r = corr_blade_dr * (ip + 1);
            // Blade 0 (phi = 0) points exactly along e2
            grid.pos[start + ip] =
                ((ib == 0) ? corr_rotor_center + (ax.e2 * r)
                           : corr_rotor_center + (corr_er(ax, phi) * r)) +
                shift;
        }

        act::ComponentView cv;
        cv.pos = utils::slice(grid.pos, start, corr_num_pts_blade);
        cv.force = utils::slice(grid.force, start, corr_num_pts_blade);
        cv.epsilon = utils::slice(grid.epsilon, start, corr_num_pts_blade);
        cv.orientation =
            utils::slice(grid.orientation, start, corr_num_pts_blade);
        meta.blades.emplace_back(cv);
    }

    const int tstart = 1 + (corr_num_blades * corr_num_pts_blade);
    for (int ip = 0; ip < corr_num_pts_tower; ++ip) {
        grid.pos[tstart + ip] =
            vs::Vector(36.0_rt, 32.0_rt, 4.0_rt + (3.0_rt * ip));
    }
    meta.tower.pos = utils::slice(grid.pos, tstart, corr_num_pts_tower);
    meta.tower.force = utils::slice(grid.force, tstart, corr_num_pts_tower);
    meta.tower.epsilon = utils::slice(grid.epsilon, tstart, corr_num_pts_tower);
    meta.tower.orientation =
        utils::slice(grid.orientation, tstart, corr_num_pts_tower);
}

//! Cell centre and deposited force of one cell
struct CorrCellSample
{
    vs::Vector cc;
    vs::Vector f;
};

// Spread the forces with the given correction flags and return every cell
// (on this rank) with its deposited force. The cell order is the same for
// every call on the same mesh.
std::vector<CorrCellSample> corr_spread_and_gather(
    CorrDiskTurbine::DataType& data,
    kynema_sgf::Field& src,
    const bool tcorr,
    const bool rcorr)
{
    data.meta().tangential_correction = tcorr;
    data.meta().radial_correction = rcorr;

    const auto& geom = data.sim().mesh().Geom(0);
    CorrDiskSrcOp op(data);
    op.initialize();
    op.setup_op();
    src.setVal(0.0_rt);
    for (amrex::MFIter mfi(src(0)); mfi.isValid(); ++mfi) {
        op(0, mfi, geom);
    }
    amrex::Gpu::streamSynchronize();

    amrex::MultiFab hsrc(
        src(0).boxArray(), src(0).DistributionMap(), 3, 0,
        amrex::MFInfo().SetArena(amrex::The_Pinned_Arena()));
    amrex::dtoh_memcpy(hsrc, src(0));

    const auto& problo = geom.ProbLoArray();
    const auto& dx = geom.CellSizeArray();
    std::vector<CorrCellSample> cells;
    for (amrex::MFIter mfi(hsrc); mfi.isValid(); ++mfi) {
        const auto& sarr = hsrc.const_array(mfi);
        amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
            cells.push_back(CorrCellSample{
                vs::Vector(
                    problo[0] + ((i + 0.5_rt) * dx[0]),
                    problo[1] + ((j + 0.5_rt) * dx[1]),
                    problo[2] + ((k + 0.5_rt) * dx[2])),
                vs::Vector(
                    sarr(i, j, k, 0), sarr(i, j, k, 1), sarr(i, j, k, 2))});
        });
    }
    return cells;
}

/** Total kernel weight w of every cell for the currently loaded nodes,
 *  obtained by spreading a unit axial force on each node with a nonzero
 *  force (the axial component is never changed by the corrections). The
 *  node forces are restored afterwards.
 */
std::vector<amrex::Real> corr_weights(
    CorrDiskTurbine::DataType& data,
    kynema_sgf::Field& src,
    const CorrRotorAxes& ax)
{
    auto& force = data.grid().force;
    // Element-wise copies: the component views point into this storage
    const std::vector<vs::Vector> saved(force.begin(), force.end());
    for (int ip = 0; ip < static_cast<int>(saved.size()); ++ip) {
        force[ip] = (vs::mag_sqr(saved[ip]) > 0.0_rt) ? ax.nhat
                                                      : vs::Vector::zero();
    }
    const auto cells = corr_spread_and_gather(data, src, false, false);
    for (int ip = 0; ip < static_cast<int>(saved.size()); ++ip) {
        force[ip] = saved[ip];
    }
    std::vector<amrex::Real> w(cells.size());
    for (std::size_t n = 0; n < cells.size(); ++n) {
        w[n] = cells[n].f & ax.nhat;
    }
    return w;
}

//! Index of the cell containing pt, or -1 if it is not on this rank
int corr_find_cell(
    const std::vector<CorrCellSample>& cells, const vs::Vector& pt)
{
    for (int n = 0; n < static_cast<int>(cells.size()); ++n) {
        const auto d = cells[n].cc - pt;
        if ((std::abs(d.x()) <= 0.5_rt) && (std::abs(d.y()) <= 0.5_rt) &&
            (std::abs(d.z()) <= 0.5_rt)) {
            return n;
        }
    }
    return -1;
}

amrex::Real corr_max_force(const std::vector<CorrCellSample>& cells)
{
    amrex::Real fmax = 0.0_rt;
    for (const auto& c : cells) {
        fmax = amrex::max(fmax, vs::mag(c.f));
    }
    amrex::ParallelDescriptor::ReduceRealMax(fmax);
    return fmax;
}

/** Expected deposited force direction for a node force F at azimuth theta_n
 *  received by a cell at azimuth theta_c, for the four flag combinations
 *  (to be multiplied by the scalar kernel weight w of the cell):
 *
 *   none        F
 *   tangential  F_n nhat + F_r e_r(theta_n) + F_t e_theta(theta_c)
 *   radial      F_n nhat + F_r e_r(theta_c) + F_t e_theta(theta_n)
 *   both        F rotated about nhat by theta_c - theta_n
 *
 *  with F_n = F.nhat, F_r = F.e_r(theta_n), F_t = F.e_theta(theta_n). The
 *  "both" case is evaluated with the Rodrigues formula, independently of the
 *  (e_r, e_theta) decomposition used for the other cases and in the kernel.
 */
vs::Vector corr_expected_direction(
    const CorrRotorAxes& ax,
    const vs::Vector& fnode,
    const amrex::Real theta_n,
    const amrex::Real theta_c,
    const bool tcorr,
    const bool rcorr)
{
    if (tcorr && rcorr) {
        return corr_rotate(fnode, ax.nhat, theta_c - theta_n);
    }
    const amrex::Real fn = fnode & ax.nhat;
    const amrex::Real fr = fnode & corr_er(ax, theta_n);
    const amrex::Real ft = fnode & corr_et(ax, theta_n);
    const auto er = corr_er(ax, rcorr ? theta_c : theta_n);
    const auto et = corr_et(ax, tcorr ? theta_c : theta_n);
    return (ax.nhat * fn) + (er * fr) + (et * ft);
}

/** Check every cell against corr_expected_direction for a single loaded
 *  node: the cell vector must equal w times the expected direction, with w
 *  the cell's kernel weight. Returns the largest mismatch relative to max|f|.
 */
amrex::Real corr_max_direction_error(
    const std::vector<CorrCellSample>& cells,
    const std::vector<amrex::Real>& w,
    const CorrRotorAxes& ax,
    const vs::Vector& fnode,
    const amrex::Real theta_n,
    const bool tcorr,
    const bool rcorr)
{
    const amrex::Real fmax = corr_max_force(cells);
    amrex::Real err = 0.0_rt;
    for (std::size_t n = 0; n < cells.size(); ++n) {
        const auto expected =
            corr_expected_direction(
                ax, fnode, theta_n, corr_azimuth(ax, cells[n].cc), tcorr,
                rcorr) *
            w[n];
        err = amrex::max(err, vs::mag(cells[n].f - expected) / fmax);
    }
    amrex::ParallelDescriptor::ReduceRealMax(err);
    return err;
}

/** Integrals over the cells (vol = cell volume, r = distance of the cell
 *  centre from the rotor axis, e_r/e_theta those of the cell):
 *   wsum   = sum w vol             (total kernel weight)
 *   wrsum  = sum w r vol
 *   rsum   = sum (f . e_r) vol
 *   tsum   = sum |f . e_theta| vol
 *   nsum   = sum (f . nhat) vol    (thrust)
 *   torque = sum ((cc - c) x f) . nhat vol
 *   fin    = sum (f - nhat (f . nhat)) vol (net in-plane force)
 */
struct CorrIntegrals
{
    amrex::Real wsum{0.0_rt};
    amrex::Real wrsum{0.0_rt};
    amrex::Real rsum{0.0_rt};
    amrex::Real tsum{0.0_rt};
    amrex::Real nsum{0.0_rt};
    amrex::Real torque{0.0_rt};
    vs::Vector fin{0.0_rt, 0.0_rt, 0.0_rt};
};

CorrIntegrals corr_integrate(
    const std::vector<CorrCellSample>& cells,
    const std::vector<amrex::Real>& w,
    const CorrRotorAxes& ax,
    const amrex::Real vol)
{
    CorrIntegrals out;
    for (std::size_t n = 0; n < cells.size(); ++n) {
        const auto& c = cells[n];
        const amrex::Real th = corr_azimuth(ax, c.cc);
        const amrex::Real fn = c.f & ax.nhat;
        out.wsum += w[n] * vol;
        out.wrsum += w[n] * corr_inplane_radius(ax, c.cc) * vol;
        out.rsum += (c.f & corr_er(ax, th)) * vol;
        out.tsum += std::abs(c.f & corr_et(ax, th)) * vol;
        out.nsum += fn * vol;
        out.torque += (((c.cc - corr_rotor_center) ^ c.f) & ax.nhat) * vol;
        out.fin = out.fin + ((c.f - (ax.nhat * fn)) * vol);
    }
    amrex::ParallelDescriptor::ReduceRealSum(out.wsum);
    amrex::ParallelDescriptor::ReduceRealSum(out.wrsum);
    amrex::ParallelDescriptor::ReduceRealSum(out.rsum);
    amrex::ParallelDescriptor::ReduceRealSum(out.tsum);
    amrex::ParallelDescriptor::ReduceRealSum(out.nsum);
    amrex::ParallelDescriptor::ReduceRealSum(out.torque);
    amrex::ParallelDescriptor::ReduceRealSum(out.fin.x());
    amrex::ParallelDescriptor::ReduceRealSum(out.fin.y());
    amrex::ParallelDescriptor::ReduceRealSum(out.fin.z());
    return out;
}

//! 2 (1 - cos T)/T^2, the hat-weighted mean of cos(dtheta)
amrex::Real corr_cos_avg()
{
    const amrex::Real T = 2.0_rt * corr_pi / corr_num_blades;
    return 2.0_rt * (1.0_rt - std::cos(T)) / (T * T);
}

/** Checks shared by the rotated-axis and offset-node tests, with only the
 *  node of blade 0 at r = 12 m loaded:
 *   - pure radial node force, radial correction only: every cell vector lies
 *     along +e_r of the cell (no e_theta, no axial part);
 *   - general node force, all four flag combinations: every cell vector
 *     equals w times corr_expected_direction (rigid rotation about nhat for
 *     both on), and the axial component equals that without corrections.
 */
void corr_check_frame(
    CorrDiskTurbine::DataType& data,
    kynema_sgf::Field& src,
    const CorrRotorAxes& ax,
    const std::string& tag)
{
    auto& force = data.grid().force;

    // Pure radial force, radial correction only
    force[corr_loaded_node] = corr_er(ax, 0.0_rt) * 2.0_rt;
    {
        const auto cells = corr_spread_and_gather(data, src, false, true);
        const amrex::Real fmax = corr_max_force(cells);
        EXPECT_GT(fmax, 0.0_rt) << tag;
        amrex::Real err_t = 0.0_rt;
        amrex::Real err_n = 0.0_rt;
        int nneg = 0;
        for (const auto& c : cells) {
            const amrex::Real th = corr_azimuth(ax, c.cc);
            err_t = amrex::max(err_t, std::abs(c.f & corr_et(ax, th)));
            err_n = amrex::max(err_n, std::abs(c.f & ax.nhat));
            if ((c.f & corr_er(ax, th)) < -corr_round_tol * fmax) {
                ++nneg;
            }
        }
        amrex::ParallelDescriptor::ReduceRealMax(err_t);
        amrex::ParallelDescriptor::ReduceRealMax(err_n);
        amrex::ParallelDescriptor::ReduceIntSum(nneg);
        EXPECT_LT(err_t, corr_round_tol * fmax) << tag;
        EXPECT_LT(err_n, corr_round_tol * fmax) << tag;
        EXPECT_EQ(nneg, 0) << tag;
    }

    // General force, all four combinations against the analytic directions
    const vs::Vector fnode =
        corr_local_force(ax, 0.0_rt, -0.9_rt, 1.1_rt, 0.75_rt);
    force[corr_loaded_node] = fnode;
    const auto w = corr_weights(data, src, ax);
    const auto none = corr_spread_and_gather(data, src, false, false);
    const amrex::Real fmax = corr_max_force(none);
    for (const bool tcorr : {false, true}) {
        for (const bool rcorr : {false, true}) {
            const auto cells = corr_spread_and_gather(data, src, tcorr, rcorr);
            EXPECT_LT(
                corr_max_direction_error(
                    cells, w, ax, fnode, 0.0_rt, tcorr, rcorr),
                corr_round_tol)
                << tag << ": tangential " << tcorr << " radial " << rcorr;
            // Axial component unchanged up to rounding (nhat is not exactly
            // representable, so not bitwise here)
            amrex::Real err_ax = 0.0_rt;
            for (std::size_t n = 0; n < cells.size(); ++n) {
                err_ax = amrex::max(
                    err_ax,
                    std::abs((cells[n].f & ax.nhat) - (none[n].f & ax.nhat)));
            }
            amrex::ParallelDescriptor::ReduceRealMax(err_ax);
            EXPECT_LT(err_ax, corr_round_tol * fmax)
                << tag << ": tangential " << tcorr << " radial " << rcorr;
        }
    }
    force[corr_loaded_node] = vs::Vector::zero();
}

} // namespace turbine_disk_corr

class TurbineDiskCorrectionTest : public MeshTest
{
protected:
    void populate_parameters() override
    {
        MeshTest::populate_parameters();

        {
            amrex::ParmParse pp("amr");
            amrex::Vector<int> ncell{{64, 64, 64}};
            pp.add("max_level", 0);
            pp.add("max_grid_size", 32);
            pp.addarr("n_cell", ncell);
        }
        {
            amrex::ParmParse pp("geometry");
            amrex::Vector<amrex::Real> problo{{0.0_rt, 0.0_rt, 0.0_rt}};
            amrex::Vector<amrex::Real> probhi{{64.0_rt, 64.0_rt, 64.0_rt}};

            pp.addarr("prob_lo", problo);
            pp.addarr("prob_hi", probhi);
        }
    }
};

// (a) Pure radial node force with the radial correction: every cell receives
// its force along its own e_r, and the integrated radial projection equals
// the node force.
//
// Analytic expectation. For a node force F_r e_r(theta_n) without
// correction, a cell at azimuth offset dtheta receives w F_r e_r(theta_n),
// whose projection onto the cell's e_r is w F_r cos(dtheta) and onto its
// e_theta is -w F_r sin(dtheta). The weighted averages over the cells are
// those over the normalised hat p(t) = (1 - |t|/T)/T on [-T, T]:
//   <cos>   = 2 (1 - cos T)/T^2      = 27/(4 pi^2) = 0.683918  (T = 2 pi/3)
//   <|sin|> = (2/T)(1 - sin T / T)   = 0.560069
// With the radial correction the cell receives w F_r e_r(theta_c), so the
// two averages become exactly 1 and 0.
//
// Tolerances. The ratios rsum/(F_r wsum) are normalised by the discrete
// total weight wsum. On this grid the uncorrected ratios are 0.683893 and
// 0.560485 (errors 2.5e-5 and 4e-4 against the continuous values), so 2e-3
// is used. The corrected ratios are exact up to rounding (each cell's vector
// is w F_r e_r,cell), hence corr_sum_tol. The discrete total weight is
// 1.0007, so the absolute checks rsum/F_r use 5e-3.
TEST_F(TurbineDiskCorrectionTest, radial_force_follows_cell_radius)
{
    namespace tc = turbine_disk_corr;
    initialize_mesh();
    auto& src = sim().repo().declare_field("actuator_src_term", 3, 0);
    const auto& dx = sim().mesh().Geom(0).CellSizeArray();
    const amrex::Real vol = dx[0] * dx[1] * dx[2];

    const auto ax = tc::corr_axes(0.0_rt, 0.0_rt);
    tc::CorrDiskTurbine::DataType data(sim(), "disk_corr_a", 0);
    tc::corr_init_turbine(data, ax);
    const amrex::Real fr = 2.5_rt;
    const amrex::Real theta_n = 0.0_rt;
    data.grid().force[tc::corr_loaded_node] = tc::corr_er(ax, theta_n) * fr;

    const auto w = tc::corr_weights(data, src, ax);
    const auto on = tc::corr_spread_and_gather(data, src, false, true);
    const auto off = tc::corr_spread_and_gather(data, src, false, false);

    // Pointwise at +-30 and +-90 degrees from the node, at the node radius.
    // Rank-local: no ASSERT here, so that every rank reaches the reductions
    // below.
    const amrex::Real deg = tc::corr_pi / 180.0_rt;
    for (const amrex::Real dth_deg : {30.0_rt, -30.0_rt, 90.0_rt, -90.0_rt}) {
        const auto target =
            tc::corr_rotor_center +
            (tc::corr_er(ax, theta_n + (dth_deg * deg)) *
             tc::corr_loaded_radius);
        const int n = tc::corr_find_cell(on, target);
        if (n < 0) {
            continue;
        }
        const auto& c_on = on[n];
        const auto& c_off = off[n];
        const amrex::Real th_c = tc::corr_azimuth(ax, c_on.cc);
        const auto er_c = tc::corr_er(ax, th_c);
        const auto et_c = tc::corr_et(ax, th_c);
        const amrex::Real fmag = tc::vs::mag(c_on.f);
        EXPECT_GT(fmag, 0.0_rt) << "offset " << dth_deg;
        if (!(fmag > 0.0_rt)) {
            continue;
        }

        // Corrected: along +e_r of the cell, nothing along e_theta or nhat
        EXPECT_NEAR(c_on.f & er_c, fmag, corr_round_tol * fmag)
            << "offset " << dth_deg;
        EXPECT_NEAR(c_on.f & et_c, 0.0_rt, corr_round_tol * fmag)
            << "offset " << dth_deg;
        EXPECT_NEAR(c_on.f & ax.nhat, 0.0_rt, corr_round_tol * fmag)
            << "offset " << dth_deg;

        // Uncorrected: same magnitude (same weight), but still along the
        // node's e_r: e_r(theta_n).e_r(theta_c) = cos(dtheta),
        // e_r(theta_n).e_theta(theta_c) = -sin(dtheta)
        const amrex::Real dth = th_c - theta_n;
        EXPECT_NEAR(tc::vs::mag(c_off.f), fmag, corr_round_tol * fmag);
        EXPECT_NEAR(c_off.f & er_c, fmag * std::cos(dth), corr_round_tol * fmag)
            << "offset " << dth_deg;
        EXPECT_NEAR(
            c_off.f & et_c, -fmag * std::sin(dth), corr_round_tol * fmag)
            << "offset " << dth_deg;
    }

    // Integrated
    const amrex::Real T = 2.0_rt * tc::corr_pi / tc::corr_num_blades;
    const amrex::Real cos_avg = tc::corr_cos_avg();
    const amrex::Real abs_sin_avg =
        (2.0_rt / T) * (1.0_rt - (std::sin(T) / T));
    EXPECT_NEAR(
        cos_avg, 27.0_rt / (4.0_rt * tc::corr_pi * tc::corr_pi), 1.0e-14_rt);

    const auto int_on = tc::corr_integrate(on, w, ax, vol);
    const auto int_off = tc::corr_integrate(off, w, ax, vol);

    EXPECT_NEAR(int_on.rsum / (fr * int_on.wsum), 1.0_rt, corr_sum_tol);
    EXPECT_NEAR(int_on.tsum / (fr * int_on.wsum), 0.0_rt, corr_sum_tol);
    EXPECT_NEAR(int_off.rsum / (fr * int_off.wsum), cos_avg, 2.0e-3_rt);
    EXPECT_NEAR(int_off.tsum / (fr * int_off.wsum), abs_sin_avg, 2.0e-3_rt);

    // Absolute: total kernel weight and integrated radial force over the
    // node radial force
    EXPECT_NEAR(int_on.wsum, 1.0_rt, 5.0e-3_rt);
    EXPECT_NEAR(int_on.rsum / fr, 1.0_rt, 5.0e-3_rt);
    EXPECT_NEAR(int_off.rsum / fr, cos_avg, 5.0e-3_rt);
    amrex::Print() << "  radial correction: wsum = " << int_on.wsum
                   << "; rsum/(F_r wsum) = " << int_on.rsum / (fr * int_on.wsum)
                   << " (on), " << int_off.rsum / (fr * int_off.wsum)
                   << " (off, analytic " << cos_avg
                   << "); tsum/(F_r wsum) = "
                   << int_on.tsum / (fr * int_on.wsum)
                   << " (on), " << int_off.tsum / (fr * int_off.wsum)
                   << " (off, analytic " << abs_sin_avg << ")" << std::endl;
}

// (b) With the radial correction off, a pure radial node force is deposited
// as the fixed Cartesian vector w F: the cell vectors have no component
// across F, and the field is bitwise identical whether or not the tangential
// correction is on (F.e_theta,node = 0 exactly for a node on e2 with an
// identity rotor frame, so the tangential term adds exact zeros).
TEST_F(TurbineDiskCorrectionTest, radial_off_reproduces_fixed_vector)
{
    namespace tc = turbine_disk_corr;
    initialize_mesh();
    auto& src = sim().repo().declare_field("actuator_src_term", 3, 0);

    const auto ax = tc::corr_axes(0.0_rt, 0.0_rt);
    tc::CorrDiskTurbine::DataType data(sim(), "disk_corr_b", 0);
    tc::corr_init_turbine(data, ax);
    data.grid().force[tc::corr_loaded_node] =
        tc::vs::Vector(0.0_rt, 1.0_rt, 0.0_rt);

    const auto off = tc::corr_spread_and_gather(data, src, false, false);
    const auto toff = tc::corr_spread_and_gather(data, src, true, false);
    ASSERT_EQ(off.size(), toff.size());
    int nonzero = 0;
    int nbad = 0;
    for (std::size_t n = 0; n < off.size(); ++n) {
        const bool ok =
            (off[n].f.x() == 0.0_rt) && (off[n].f.z() == 0.0_rt) &&
            (off[n].f.y() >= 0.0_rt) && (off[n].f.x() == toff[n].f.x()) &&
            (off[n].f.y() == toff[n].f.y()) && (off[n].f.z() == toff[n].f.z());
        if (!ok) {
            ++nbad;
        }
        if (off[n].f.y() > 0.0_rt) {
            ++nonzero;
        }
    }
    amrex::ParallelDescriptor::ReduceIntSum(nonzero);
    amrex::ParallelDescriptor::ReduceIntSum(nbad);
    EXPECT_GT(nonzero, 0);
    EXPECT_EQ(nbad, 0);

    // General node force (axial + radial + tangential), both corrections
    // off: every cell vector is w F
    const tc::vs::Vector fnode(0.7_rt, -1.3_rt, 0.4_rt);
    data.grid().force[tc::corr_loaded_node] = fnode;
    const auto w = tc::corr_weights(data, src, ax);
    const auto gen = tc::corr_spread_and_gather(data, src, false, false);
    EXPECT_LT(
        tc::corr_max_direction_error(gen, w, ax, fnode, 0.0_rt, false, false),
        corr_round_tol);
}

// (c) + (d) General node force, all four flag combinations on an unyawed
// rotor: each cell vector equals w times the analytic direction of
// corr_expected_direction (both on: Rodrigues rotation of F about nhat by
// the cell-node azimuth offset), and the axial component is identical for
// all four combinations. For nhat = +x exactly, the e_r and e_theta vectors
// built in the kernel have an exactly zero x component, so the axial field
// must be bitwise unchanged.
TEST_F(TurbineDiskCorrectionTest, both_corrections_rotate_inplane_force)
{
    namespace tc = turbine_disk_corr;
    initialize_mesh();
    auto& src = sim().repo().declare_field("actuator_src_term", 3, 0);

    const auto ax = tc::corr_axes(0.0_rt, 0.0_rt);
    tc::CorrDiskTurbine::DataType data(sim(), "disk_corr_c", 0);
    tc::corr_init_turbine(data, ax);
    // F_n = 0.8, F_r = 1.5, F_t = -0.6 at the node (e_r = +y, e_theta = +z)
    const tc::vs::Vector fnode =
        tc::corr_local_force(ax, 0.0_rt, 0.8_rt, 1.5_rt, -0.6_rt);
    data.grid().force[tc::corr_loaded_node] = fnode;

    const auto w = tc::corr_weights(data, src, ax);
    const auto none = tc::corr_spread_and_gather(data, src, false, false);
    for (const bool tcorr : {false, true}) {
        for (const bool rcorr : {false, true}) {
            const auto cells =
                tc::corr_spread_and_gather(data, src, tcorr, rcorr);
            EXPECT_LT(
                tc::corr_max_direction_error(
                    cells, w, ax, fnode, 0.0_rt, tcorr, rcorr),
                corr_round_tol)
                << "tangential " << tcorr << " radial " << rcorr;
            ASSERT_EQ(cells.size(), none.size());
            int naxial_diff = 0;
            for (std::size_t n = 0; n < cells.size(); ++n) {
                if (cells[n].f.x() != none[n].f.x()) {
                    ++naxial_diff;
                }
            }
            amrex::ParallelDescriptor::ReduceIntSum(naxial_diff);
            EXPECT_EQ(naxial_diff, 0)
                << "tangential " << tcorr << " radial " << rcorr;
        }
    }

    // Both on: the magnitude per cell is preserved (rigid rotation)
    const auto both = tc::corr_spread_and_gather(data, src, true, true);
    const amrex::Real fmax = tc::corr_max_force(both);
    int nmag = 0;
    for (std::size_t n = 0; n < both.size(); ++n) {
        if (std::abs(tc::vs::mag(both[n].f) - tc::vs::mag(none[n].f)) >
            corr_round_tol * fmax) {
            ++nmag;
        }
    }
    amrex::ParallelDescriptor::ReduceIntSum(nmag);
    EXPECT_EQ(nmag, 0);
}

// Integral loads of one node force (F_n, F_r, F_t) = (0.8, 1.5, -0.6) at
// r = R = 12 m, all four flag combinations:
//  - thrust sum(f.nhat) vol is the same for all combinations;
//  - torque sum(((cc - c) x f).nhat) vol: with the tangential correction
//    every cell gets F_t e_theta,cell, so the torque is F_t sum(w r) vol
//    exactly (with the radial correction off, the leaked radial term
//    -w r F_r sin(dtheta) cancels by the mirror symmetry of the grid about
//    the node), with sum(w r) vol / R = 1 + dR^2/(6 R^2) = 1.0104
//    (continuous, 1.0109 on this grid). Without it the torque is only
//    <cos> = 0.684 times that;
//  - net in-plane force: without corrections every cell gets the fixed
//    vector w F, so the net in-plane force is exactly wsum F_inplane. With
//    both corrections the in-plane force is rotated per cell, and the net
//    in-plane force is <cos> wsum F_inplane: the azimuth-mean (0P, torque
//    and radial) loads are deposited without azimuthal attenuation, the
//    net 1P in-plane force is attenuated by 2(1 - cos T)/T^2, like the
//    yaw/tilt moments of the axial force (which no correction changes).
TEST_F(TurbineDiskCorrectionTest, integral_loads)
{
    namespace tc = turbine_disk_corr;
    initialize_mesh();
    auto& src = sim().repo().declare_field("actuator_src_term", 3, 0);
    const auto& dx = sim().mesh().Geom(0).CellSizeArray();
    const amrex::Real vol = dx[0] * dx[1] * dx[2];

    const auto ax = tc::corr_axes(0.0_rt, 0.0_rt);
    tc::CorrDiskTurbine::DataType data(sim(), "disk_corr_int", 0);
    tc::corr_init_turbine(data, ax);
    const amrex::Real fn = 0.8_rt;
    const amrex::Real fr = 1.5_rt;
    const amrex::Real ft = -0.6_rt;
    const tc::vs::Vector fnode = tc::corr_local_force(ax, 0.0_rt, fn, fr, ft);
    const tc::vs::Vector fin_node = fnode - (ax.nhat * fn);
    data.grid().force[tc::corr_loaded_node] = fnode;

    const amrex::Real R = tc::corr_loaded_radius;
    const amrex::Real dR = tc::corr_blade_dr;
    const amrex::Real cos_avg = tc::corr_cos_avg();
    const auto w = tc::corr_weights(data, src, ax);

    tc::CorrIntegrals ref;
    for (const bool tcorr : {false, true}) {
        for (const bool rcorr : {false, true}) {
            const auto cells =
                tc::corr_spread_and_gather(data, src, tcorr, rcorr);
            const auto in = tc::corr_integrate(cells, w, ax, vol);
            const std::string tag = std::string("tangential ") +
                                    (tcorr ? "on" : "off") + ", radial " +
                                    (rcorr ? "on" : "off");
            if (!tcorr && !rcorr) {
                ref = in;
                EXPECT_NEAR(in.wsum, 1.0_rt, 5.0e-3_rt);
                EXPECT_NEAR(
                    in.wrsum / R, 1.0_rt + (dR * dR / (6.0_rt * R * R)),
                    2.0e-3_rt);
                // Fixed vector: net in-plane force exactly wsum F_inplane
                EXPECT_LT(
                    tc::vs::mag(in.fin - (fin_node * in.wsum)),
                    corr_round_tol * tc::vs::mag(fin_node));
            }
            // Thrust independent of the flags, and equal to F_n wsum
            EXPECT_NEAR(in.nsum, ref.nsum, corr_round_tol * std::abs(ref.nsum))
                << tag;
            EXPECT_NEAR(in.nsum, fn * in.wsum, corr_round_tol * std::abs(fn))
                << tag;

            const amrex::Real torque_exact = ft * in.wrsum;
            if (tcorr) {
                EXPECT_NEAR(
                    in.torque, torque_exact, corr_sum_tol * std::abs(ft * R))
                    << tag;
            } else {
                EXPECT_NEAR(in.torque / torque_exact, cos_avg, 2.0e-3_rt)
                    << tag;
            }
            if (tcorr && rcorr) {
                EXPECT_LT(
                    tc::vs::mag(in.fin - (fin_node * (cos_avg * in.wsum))),
                    2.0e-3_rt * tc::vs::mag(fin_node) * in.wsum)
                    << tag;
            }
            amrex::Print() << "  integral loads (" << tag
                           << "): thrust/F_n = " << in.nsum / fn
                           << ", torque/(F_t R) = " << in.torque / (ft * R)
                           << ", |F_inplane,net|/|F_inplane| = "
                           << tc::vs::mag(in.fin) / tc::vs::mag(fin_node)
                           << ", wsum = " << in.wsum
                           << ", sum(w r)/R = " << in.wrsum / R << std::endl;
        }
    }
}

// All three blades loaded at r = 12 m with the same local (F_n, F_r, F_t),
// both corrections on: the net in-plane force cancels and the torque is
// 3 F_t sum(w r) vol, i.e. 3 R F_t (1 + dR^2/(6 R^2)) up to the grid error.
// Blades 1 and 2 are not aligned with the grid, so their kernel sums differ
// from blade 0 at the 1e-3 level; tolerance 5e-3.
TEST_F(TurbineDiskCorrectionTest, three_blades_balanced)
{
    namespace tc = turbine_disk_corr;
    initialize_mesh();
    auto& src = sim().repo().declare_field("actuator_src_term", 3, 0);
    const auto& dx = sim().mesh().Geom(0).CellSizeArray();
    const amrex::Real vol = dx[0] * dx[1] * dx[2];

    const auto ax = tc::corr_axes(0.0_rt, 0.0_rt);
    tc::CorrDiskTurbine::DataType data(sim(), "disk_corr_3b", 0);
    tc::corr_init_turbine(data, ax);
    const amrex::Real fn = 0.8_rt;
    const amrex::Real fr = 1.5_rt;
    const amrex::Real ft = -0.6_rt;
    for (int ib = 0; ib < tc::corr_num_blades; ++ib) {
        const amrex::Real phi = 2.0_rt * tc::corr_pi * ib / tc::corr_num_blades;
        data.grid().force[tc::corr_node_index(ib)] =
            tc::corr_local_force(ax, phi, fn, fr, ft);
    }

    const amrex::Real R = tc::corr_loaded_radius;
    const amrex::Real dR = tc::corr_blade_dr;
    const amrex::Real fin_mag = std::hypot(fr, ft);
    const auto w = tc::corr_weights(data, src, ax);
    const auto cells = tc::corr_spread_and_gather(data, src, true, true);
    const auto in = tc::corr_integrate(cells, w, ax, vol);

    EXPECT_LT(tc::vs::mag(in.fin), 5.0e-3_rt * fin_mag);
    EXPECT_NEAR(
        in.torque, ft * in.wrsum, corr_sum_tol * std::abs(3.0_rt * ft * R));
    EXPECT_NEAR(
        in.torque / (3.0_rt * ft * R), 1.0_rt + (dR * dR / (6.0_rt * R * R)),
        5.0e-3_rt);
    EXPECT_NEAR(in.nsum / (3.0_rt * fn), 1.0_rt, 5.0e-3_rt);
    amrex::Print() << "  three blades (both on): |F_inplane,net|/|F_inplane| = "
                   << tc::vs::mag(in.fin) / fin_mag
                   << ", torque/(3 F_t R) = " << in.torque / (3.0_rt * ft * R)
                   << ", thrust/(3 F_n) = " << in.nsum / (3.0_rt * fn)
                   << std::endl;
}

// (f) Yawed rotor (rotor frame rotated 30 degrees about z): the corrections
// use the yawed axis nhat = (cos 30, sin 30, 0). If the kernel used a fixed
// x axis instead, e_r,cell would carry a component along nhat and the checks
// of corr_check_frame would fail at O(sin 30) level.
TEST_F(TurbineDiskCorrectionTest, corrections_follow_yawed_rotor_axis)
{
    namespace tc = turbine_disk_corr;
    initialize_mesh();
    auto& src = sim().repo().declare_field("actuator_src_term", 3, 0);

    const auto ax = tc::corr_axes(30.0_rt, 0.0_rt);
    tc::CorrDiskTurbine::DataType data(sim(), "disk_corr_f", 0);
    tc::corr_init_turbine(data, ax);
    tc::corr_check_frame(data, src, ax, "yaw 30");
}

// Tilted and yawed rotor (6 degree shaft tilt, then 20 degree yaw): nhat has
// x, y and z components, and the in-plane basis is not aligned with any grid
// direction.
TEST_F(TurbineDiskCorrectionTest, corrections_follow_tilted_rotor_axis)
{
    namespace tc = turbine_disk_corr;
    initialize_mesh();
    auto& src = sim().repo().declare_field("actuator_src_term", 3, 0);

    const auto ax = tc::corr_axes(20.0_rt, 6.0_rt);
    EXPECT_GT(std::abs(ax.nhat.z()), 0.1_rt);
    tc::CorrDiskTurbine::DataType data(sim(), "disk_corr_tilt", 0);
    tc::corr_init_turbine(data, ax);
    tc::corr_check_frame(data, src, ax, "yaw 20, tilt 6");
}

// Blade points offset 1.5 m along the rotor axis from the rotor centre (as
// with prebend or cone): the kernel builds e_r from the in-plane projection
// of the node position, so the axial offset must not change the rotation,
// and the axial field must be unchanged.
TEST_F(TurbineDiskCorrectionTest, corrections_with_axial_node_offset)
{
    namespace tc = turbine_disk_corr;
    initialize_mesh();
    auto& src = sim().repo().declare_field("actuator_src_term", 3, 0);

    const auto ax = tc::corr_axes(0.0_rt, 0.0_rt);
    tc::CorrDiskTurbine::DataType data(sim(), "disk_corr_off", 0);
    tc::corr_init_turbine(data, ax, 1.5_rt);
    tc::corr_check_frame(data, src, ax, "axial offset 1.5 m");
}

// (e) Defaults: both corrections on for disk turbines and off for line
// turbines, each overridable from the input file through either the turbine
// label or the actuator type prefix. read_disk_projection_corrections is the
// function utils::read_inputs uses; ReadInputsOp<TurbineFast/KynemaFMB,
// SrcTrait> passes disk_source = std::is_same_v<SrcTrait, ActSrcDisk>
// (checked through the real ReadInputsOp in test_turbine_fast.cpp when
// OpenFAST is enabled).
TEST_F(TurbineDiskCorrectionTest, defaults_and_input_overrides)
{
    namespace act = kynema_sgf::actuator;

    {
        amrex::ParmParse pp("Actuator.T1");
        pp.add("tangential_correction", false);
    }
    {
        amrex::ParmParse pp("Actuator.T2");
        pp.add("radial_correction", false);
    }
    {
        amrex::ParmParse pp("Actuator.TurbineFastDisk");
        pp.add("radial_correction", false);
    }
    {
        amrex::ParmParse pp("Actuator.T3");
        pp.add("radial_correction", true);
    }
    {
        amrex::ParmParse pp("Actuator.T4");
        pp.add("tangential_correction", true);
        pp.add("radial_correction", true);
    }

    const auto check = [](const std::string& type, const std::string& label,
                          const bool disk, const bool exp_t, const bool exp_r) {
        act::TurbineBaseData tdata;
        // Start from the opposite of the expected values so that the
        // function must set every flag itself
        tdata.tangential_correction = !exp_t;
        tdata.radial_correction = !exp_r;
        act::utils::ActParser pp("Actuator." + type, "Actuator." + label);
        act::utils::read_disk_projection_corrections(tdata, pp, disk);
        EXPECT_EQ(tdata.tangential_correction, exp_t) << type << " " << label;
        EXPECT_EQ(tdata.radial_correction, exp_r) << type << " " << label;
    };

    // No inputs: disk on, line off
    check("TurbineKynemaFMBDisk", "T0", true, true, true);
    check("TurbineFastLine", "T0", false, false, false);
    check("TurbineKynemaFMBLine", "T0", false, false, false);
    // Per-turbine override of one flag, the other keeps the disk default
    check("TurbineKynemaFMBDisk", "T1", true, false, true);
    check("TurbineKynemaFMBDisk", "T2", true, true, false);
    // Type-wide override
    check("TurbineFastDisk", "T0", true, true, false);
    // Turbine label wins over the type prefix
    check("TurbineFastDisk", "T3", true, true, true);
    // Line turbines can switch them on explicitly (no effect on the line
    // source, but the flag is honoured)
    check("TurbineFastLine", "T4", false, true, true);

    // The struct defaults stay off (hand-built turbines and other code paths
    // keep the original projection unless they opt in). Not const:
    // TurbineBaseData has no user-provided default constructor.
    act::TurbineBaseData plain;
    EXPECT_FALSE(plain.tangential_correction);
    EXPECT_FALSE(plain.radial_correction);
}

} // namespace kynema_sgf_tests
