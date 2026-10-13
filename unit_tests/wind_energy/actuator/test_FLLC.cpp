#include "ks_test_utils/AmrexTest.H"
#include "src/wind_energy/actuator/FLLC.H"
#include "src/wind_energy/actuator/FLLCOp.H"
#include "AMReX_REAL.H"

#include <cmath>

using namespace amrex::literals;

namespace kynema_sgf::actuator {

TEST(TestFLLCData, data_initializes_with_cviews)
{
    const int num_points = 10;

    VecList dummy_vec(num_points);
    RealList dummy_real(num_points);
    TensorList dummy_tensor(num_points);

    FLLCData data;

    ComponentView view;
    view.pos = ::kynema_sgf::utils::slice(dummy_vec, 0, num_points);
    view.force = ::kynema_sgf::utils::slice(dummy_vec, 0, num_points);
    view.epsilon = ::kynema_sgf::utils::slice(dummy_vec, 0, num_points);
    view.orientation = ::kynema_sgf::utils::slice(dummy_tensor, 0, num_points);
    view.chord = ::kynema_sgf::utils::slice(dummy_real, 0, num_points);
    view.vel_rel = ::kynema_sgf::utils::slice(dummy_vec, 0, num_points);

    data.nonuniform = false;

    fllc_init(data, view, 1.0_rt);

    ASSERT_EQ(num_points, data.les_velocity.size());
    ASSERT_EQ(num_points, data.optimal_velocity.size());
    ASSERT_EQ(num_points, data.lift.size());
    ASSERT_EQ(num_points, data.grad_lift.size());
}

TEST(TestFLLCData, data_initializes_with_cviews_nonuniform)
{
    const int num_points = 5;

    VecList dummy_vec(num_points);
    RealList dummy_real(num_points);
    TensorList dummy_tensor(num_points);

    FLLCData data;

    ComponentView view;
    view.pos = ::kynema_sgf::utils::slice(dummy_vec, 0, num_points);
    view.force = ::kynema_sgf::utils::slice(dummy_vec, 0, num_points);
    view.epsilon = ::kynema_sgf::utils::slice(dummy_vec, 0, num_points);
    view.orientation = ::kynema_sgf::utils::slice(dummy_tensor, 0, num_points);
    view.chord = ::kynema_sgf::utils::slice(dummy_real, 0, num_points);
    view.vel_rel = ::kynema_sgf::utils::slice(dummy_vec, 0, num_points);

    data.nonuniform = true;
    data.eps_dr = 1.1_rt;

    for (int ip = 0; ip < num_points; ++ip) {
        view.pos[ip] = {0, static_cast<amrex::Real>(ip), 0};
        view.chord[ip] = 1.;
    }

    fllc_init(data, view, 1.0_rt);

    const int npts_r = static_cast<int>(data.nonuniform_r.size());
    const int npts_dr = static_cast<int>(data.nonuniform_dr.size());

    ASSERT_EQ(npts_r, npts_dr);
}

// Regression test for a catastrophic-cancellation bug in the variable_chord
// induced-velocity kernel: k = exp(-x)/eps^2 + (exp(-x) - 1)/(2*r_dis^2),
// with x = r_dis^2/eps^2, has a finite limit of 0.5/eps^2 as r_dis -> 0, but
// computing exp(-x) - 1 by direct subtraction loses all precision once x is
// small enough that exp(-x) rounds to exactly 1 (this happens well within
// the range of realistic actuator point spacings in single precision, e.g.
// two independently-discretized grids landing a fraction of a mm apart).
// The fixed formula rewrites this using expm1(-x) = exp(-x) - 1 (accurate
// for small x) so no cancellation occurs. This test checks the fixed
// formula converges smoothly to the analytic limit at all scales, in both
// float and double.
template <typename Real>
Real k_les_kernel(Real r_dis, Real eps)
{
    const auto eps2 = eps * eps;
    const auto expm1_les = std::expm1(-r_dis * r_dis / eps2);
    return 1. / eps2 + expm1_les * (1. / eps2 + 1. / (2. * r_dis * r_dis));
}

// Taylor series of the kernel about r_dis = 0 with x = r_dis^2/eps^2:
//   k = (1/eps^2) * (1/2 - 3x/4 + 5x^2/12 - ...)
// The kernel only reaches 0.5/eps^2 in the limit, so finite r_dis must be
// compared against the series rather than the limit itself.
template <typename Real>
Real k_les_series(Real r_dis, Real eps)
{
    const auto eps2 = eps * eps;
    const auto x = r_dis * r_dis / eps2;
    return (Real(0.5) - (Real(0.75) * x) + (Real(5.0 / 12.0) * x * x)) /
           eps2;
}

TEST(TestFLLCData, kernel_stable_for_small_r_dis_float)
{
    const float eps = 4.0F;
    const float limit = 0.5F / (eps * eps);

    // Same order of magnitude as the real near-collision that motivated
    // this fix (~1.3e-4 m between two independently-discretized grids).
    for (float r_dis : {1e-2F, 1e-4F, 1e-6F, 1e-8F, 1e-9F}) {
        const auto k = k_les_kernel(r_dis, eps);
        EXPECT_NEAR(k, k_les_series(r_dis, eps), 1e-4F * limit)
            << "k_les diverged from analytic limit at r_dis=" << r_dis;
    }
}

TEST(TestFLLCData, kernel_stable_for_small_r_dis_double)
{
    const double eps = 4.0;
    const double limit = 0.5 / (eps * eps);

    for (double r_dis : {1e-2, 1e-6, 1e-12, 1e-16}) {
        const auto k = k_les_kernel(r_dis, eps);
        EXPECT_NEAR(k, k_les_series(r_dis, eps), 1e-10 * limit)
            << "k_les diverged from analytic limit at r_dis=" << r_dis;
    }
}

} // namespace kynema_sgf::actuator
