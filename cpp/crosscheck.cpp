// Zero-dependency ISO C++17 independent cross-check for PC-841
// plus deterministic multi-start 44-axis SAT search over 2- and 4-particle
// periodic octahedron motifs with independent SO(3) rotations.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

struct Vec3 {
    double x, y, z;
};

struct Mat3 {
    double m[3][3];
};

Vec3 add(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
Vec3 sub(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
double norm2(const Vec3& a) { return dot(a, a); }
double norm(const Vec3& a) { return std::sqrt(norm2(a)); }

Vec3 mul(const Mat3& A, const Vec3& v) {
    return {
        A.m[0][0] * v.x + A.m[0][1] * v.y + A.m[0][2] * v.z,
        A.m[1][0] * v.x + A.m[1][1] * v.y + A.m[1][2] * v.z,
        A.m[2][0] * v.x + A.m[2][1] * v.y + A.m[2][2] * v.z,
    };
}

double det3(const Mat3& A) {
    return A.m[0][0] * (A.m[1][1] * A.m[2][2] - A.m[1][2] * A.m[2][1]) -
           A.m[0][1] * (A.m[1][0] * A.m[2][2] - A.m[1][2] * A.m[2][0]) +
           A.m[0][2] * (A.m[1][0] * A.m[2][1] - A.m[1][1] * A.m[2][0]);
}

Mat3 inv3(const Mat3& A) {
    double d = det3(A);
    Mat3 R{};
    R.m[0][0] = (A.m[1][1] * A.m[2][2] - A.m[1][2] * A.m[2][1]) / d;
    R.m[0][1] = -(A.m[0][1] * A.m[2][2] - A.m[0][2] * A.m[2][1]) / d;
    R.m[0][2] = (A.m[0][1] * A.m[1][2] - A.m[0][2] * A.m[1][1]) / d;
    R.m[1][0] = -(A.m[1][0] * A.m[2][2] - A.m[1][2] * A.m[2][0]) / d;
    R.m[1][1] = (A.m[0][0] * A.m[2][2] - A.m[0][2] * A.m[2][0]) / d;
    R.m[1][2] = -(A.m[0][0] * A.m[1][2] - A.m[0][2] * A.m[1][0]) / d;
    R.m[2][0] = (A.m[1][0] * A.m[2][1] - A.m[1][1] * A.m[2][0]) / d;
    R.m[2][1] = -(A.m[0][0] * A.m[2][1] - A.m[0][1] * A.m[2][0]) / d;
    R.m[2][2] = (A.m[0][0] * A.m[1][1] - A.m[0][1] * A.m[1][0]) / d;
    return R;
}

// 16-node Gauss-Legendre rule on [-1, 1] (4 panels = 64 points total)
constexpr std::array<double, 16> kGLX = {
    -0.9894009349916499, -0.9445750230732326, -0.8656312023878318, -0.7554044083550030,
    -0.6178762444026438, -0.4580167776572274, -0.2816035507792589, -0.0950125098376374,
     0.0950125098376374,  0.2816035507792589,  0.4580167776572274,  0.6178762444026438,
     0.7554044083550030,  0.8656312023878318,  0.9445750230732326,  0.9894009349916499,
};
constexpr std::array<double, 16> kGLW = {
    0.0271524594117541, 0.0622535239386479, 0.0951585116824928, 0.1246289712555339,
    0.1495959888165767, 0.1691565193950025, 0.1826034150449236, 0.1894506104550685,
    0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
    0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541,
};

template <typename Fn>
double gl64(double a, double b, Fn f) {
    constexpr int kPanels = 4;
    double step = (b - a) / kPanels;
    double acc = 0.0;
    for (int p = 0; p < kPanels; ++p) {
        double lo = a + p * step;
        double hi = lo + step;
        double mid = 0.5 * (lo + hi);
        double half = 0.5 * (hi - lo);
        double s = 0.0;
        for (int i = 0; i < 16; ++i) {
            s += kGLW[i] * f(mid + half * kGLX[i]);
        }
        acc += half * s;
    }
    return acc;
}

// Deterministic SplitMix64 PRNG (zero platform variance)
struct Rng {
    uint64_t state;
    explicit Rng(uint64_t s) : state(s) {}
    uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform01() { return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    double normal() {
        double u1 = std::max(1e-15, uniform01());
        double u2 = uniform01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * kPi * u2);
    }
};

Mat3 quat_to_mat(double w, double x, double y, double z) {
    double n = std::sqrt(w * w + x * x + y * y + z * z);
    w /= n; x /= n; y /= n; z /= n;
    return {{
        {1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z),       2.0 * (x * z + w * y)},
        {2.0 * (x * y + w * z),       1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)},
        {2.0 * (x * z - w * y),       2.0 * (y * z + w * x),       1.0 - 2.0 * (x * x + y * y)},
    }};
}

// Complete 44-axis separating-axis test for two congruent unit-l1 octahedra:
// returns min_t >= 0 such that (d_vec + R1 O) and (R2 O) are separated at scale t,
// i.e. largest uniform scale factor s = max_ax |ax.d| / (h_O(R1^T ax) + h_O(R2^T ax))!
// Note: for unit l1 ball O = {|x|+|y|+|z| <= 1}, support function h_O(u) = ||u||_inf = max(|ux|,|uy|,|uz|)!
double max_sep_ratio(const Vec3& d, const Mat3& R1, const Mat3& R2) {
    static const std::array<Vec3, 4> kFaceN = {{
        {1.0, 1.0, 1.0}, {1.0, 1.0, -1.0}, {1.0, -1.0, 1.0}, {-1.0, 1.0, 1.0}
    }};
    static const std::array<Vec3, 6> kEdgeD = {{
        {1.0, -1.0, 0.0}, {1.0, 1.0, 0.0}, {1.0, 0.0, -1.0},
        {1.0, 0.0, 1.0},  {0.0, 1.0, -1.0}, {0.0, 1.0, 1.0}
    }};
    auto sup_o = [](const Mat3& R, const Vec3& ax) -> double {
        double c0 = std::abs(R.m[0][0] * ax.x + R.m[1][0] * ax.y + R.m[2][0] * ax.z);
        double c1 = std::abs(R.m[0][1] * ax.x + R.m[1][1] * ax.y + R.m[2][1] * ax.z);
        double c2 = std::abs(R.m[0][2] * ax.x + R.m[1][2] * ax.y + R.m[2][2] * ax.z);
        return std::max({c0, c1, c2});
    };
    double best = 0.0;
    auto test_ax = [&](const Vec3& ax) {
        double n2 = norm2(ax);
        if (n2 < 1e-24) return;
        double den = sup_o(R1, ax) + sup_o(R2, ax);
        if (den > 0.0) {
            double r = std::abs(dot(ax, d)) / den;
            if (r > best) best = r;
        }
    };
    std::array<Vec3, 6> e1{}, e2{};
    for (int i = 0; i < 4; ++i) {
        test_ax(mul(R1, kFaceN[i]));
        test_ax(mul(R2, kFaceN[i]));
    }
    for (int i = 0; i < 6; ++i) {
        e1[i] = mul(R1, kEdgeD[i]);
        e2[i] = mul(R2, kEdgeD[i]);
    }
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            test_ax(cross(e1[i], e2[j]));
        }
    }
    return best;
}

// Compute exact largest uniform scale s such that motif (A, positions, R_list) is a valid packing
double motif_max_scale(const Mat3& A, const std::vector<Vec3>& pos, const std::vector<Mat3>& rots) {
    Mat3 Ainv = inv3(A);
    // Max possible Euclidean radius for distance <= 2 (wait: scale can be < 1 or > 1; find upper bound from self-image!)
    double best_s = std::numeric_limits<double>::infinity();
    int n = static_cast<int>(pos.size());
    // First bound scale using nearest basis vector
    for (int k = 0; k < 3; ++k) {
        Vec3 col{A.m[0][k], A.m[1][k], A.m[2][k]};
        double s0 = max_sep_ratio(col, rots[0], rots[0]);
        if (s0 < best_s) best_s = s0;
    }
    // Check all pairs within distance 2.0 * best_s
    double max_dist = 2.0 * best_s + 1e-9;
    std::array<int, 3> bounds{};
    for (int r = 0; r < 3; ++r) {
        double rn = std::sqrt(Ainv.m[r][0] * Ainv.m[r][0] + Ainv.m[r][1] * Ainv.m[r][1] + Ainv.m[r][2] * Ainv.m[r][2]);
        bounds[r] = std::min(6, static_cast<int>(std::ceil(rn * max_dist)) + 1);
    }
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            Vec3 base = sub(pos[j], pos[i]);
            for (int a = -bounds[0]; a <= bounds[0]; ++a) {
                for (int b = -bounds[1]; b <= bounds[1]; ++b) {
                    for (int c = -bounds[2]; c <= bounds[2]; ++c) {
                        if (i == j && a == 0 && b == 0 && c == 0) continue;
                        Vec3 sh{
                            A.m[0][0] * a + A.m[0][1] * b + A.m[0][2] * c,
                            A.m[1][0] * a + A.m[1][1] * b + A.m[1][2] * c,
                            A.m[2][0] * a + A.m[2][1] * b + A.m[2][2] * c,
                        };
                        Vec3 d = add(base, sh);
                        if (norm(d) > 2.0 * best_s + 1e-9) continue;
                        double s = max_sep_ratio(d, rots[i], rots[j]);
                        if (s < best_s) best_s = s;
                    }
                }
            }
        }
    }
    return best_s;
}

double motif_density(const Mat3& A, const std::vector<Vec3>& pos, const std::vector<Mat3>& rots) {
    double d = std::abs(det3(A));
    if (d < 1e-9) return 0.0;
    double s = motif_max_scale(A, pos, rots);
    return (static_cast<double>(pos.size()) * (4.0 / 3.0) * s * s * s) / d;
}

// Reference Minkowski lattice B
Mat3 minkowski_B() {
    return {{
        { 2.0 / 3.0, -1.0 / 3.0, -1.0},
        { 1.0,       -2.0 / 3.0,  1.0 / 3.0},
        { 1.0 / 3.0,  1.0,       -2.0 / 3.0},
    }};
}

}  // namespace

int main(int argc, char** argv) {
    bool quick = (argc > 1 && std::string(argv[1]) == "--quick");
    std::cout << std::setprecision(16);

    // ------------------------------------------------------------------
    // Cross-check Theorem 1: exact alpha_o, Table 2, GEK delta_o,
    // 64-pt GL quadrature of Lemma 3.1 & Lemma 3.3, and Fubini ridge-tube!
    // ------------------------------------------------------------------
    const double s2 = std::sqrt(2.0);
    const double s3 = std::sqrt(3.0);
    const double alpha_o = std::atan(s2) / kPi;
    const double d11 = 0.5 - alpha_o;
    auto kappa = [&](double c, double w) {
        return 2.0 * (0.5 * c + w * alpha_o - 1.0) / (c + (w - 1.0) * std::sin(kPi * alpha_o));
    };
    double d21_gek = std::pow(kappa(2, 1), 3) * d11;
    double d12_gek = std::pow(kappa(1, 2), 3) * d11;
    auto psi_gek = [&](double r) {
        return 1.0 - 3.0 * alpha_o - 2.0 * (0.375 * r * std::sin(2.0 * kPi * alpha_o) +
                                             3.0 * r * r / (8.0 * kPi) * std::sin(4.0 * kPi * alpha_o));
    };
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (mid * mid * mid * d12_gek < psi_gek(mid)) lo = mid;
        else hi = mid;
    }
    double t03 = lo;
    double d03_gek = t03 * t03 * t03 * d12_gek;
    double zeta_o = 0.5 * s3;
    double v_o = s2 / 3.0;
    double v_s = 4.0 * kPi / 3.0;
    double r7 = 1.0 / ((4.0 / zeta_o) * (1.0 / 0.339 + 1.0) + 12.0);
    double bf_gek = std::pow(0.182 / 2.0, 3) * (60.0 / 7.0) * std::pow(r7, 3) * (v_s / v_o);
    double delta_gek = (bf_gek * d03_gek) / (1.0 + bf_gek * d03_gek);

    // 64-pt GL cross-check of Lemma 3.1 exact volume at r = 0.12
    const double r_l31 = 0.12;
    const double sin_th = 2.0 * s2 / 3.0;
    const double c_cot = 1.0 / (2.0 * s2);
    double dv_012 = (3.0 / (4.0 * kPi)) * gl64(0.0, r_l31 * sin_th, [&](double x) {
        double R2 = 1.0 - x * x;
        double R = std::sqrt(R2);
        double y0 = c_cot * x;
        return R2 * std::acos(y0 / R) - y0 * std::sqrt(R2 - y0 * y0);
    });
    double v_l31_exact = alpha_o + dv_012;
    double v_l31_bound = alpha_o + 0.375 * r_l31 * std::sin(2.0 * kPi * alpha_o) +
                         3.0 * r_l31 * r_l31 / (8.0 * kPi) * std::sin(4.0 * kPi * alpha_o);
    if (!(v_l31_exact < v_l31_bound)) {
        std::cerr << "FAIL: Lemma 3.1 check\n";
        return 1;
    }

    // 64-pt GL cross-check of Lemma 3.3 exact min surface area at r = 0.182
    const double r_l33 = 0.182;
    const double d_abs = r_l33 * std::sqrt(2.0 / 3.0);
    const double th_half = std::atan(1.0 / s2);
    double sig_0182 = gl64(0.0, std::sqrt(1.0 - r_l33 * r_l33), [&](double z) {
        double rho = std::sqrt(1.0 - z * z);
        if (rho <= r_l33) return 0.0;
        return (std::acos(d_abs / rho) - th_half) / kPi;
    });
    double sig_0182_lb = alpha_o - 0.5 * r_l33 * std::sin(kPi * alpha_o) +
                         r_l33 * r_l33 / (4.0 * kPi) * std::sin(2.0 * kPi * alpha_o);
    if (!(sig_0182 > sig_0182_lb)) {
        std::cerr << "FAIL: Lemma 3.3 check\n";
        return 1;
    }

    // Independent Fubini ridge-tube check (d_end = 0.16, rho_exc = 0.055, g3 = 0.1827, g4 = 0.3399)
    const double omega_frac = std::asin(1.0 / 3.0) / kPi;
    auto eval_fubini = [&](double d_end, double rho_exc, double g3, double g4) {
        double r_w = zeta_o * d_end;
        double R = rho_exc + r_w;
        double r_fac = std::min(g3, 0.5 * g4);
        double r_p = std::min(r_w, rho_exc / (2.0 * (1.0 + r_fac)));
        double r_pp = r_fac * r_p;
        double rat = ((1.0 - omega_frac) / alpha_o) * std::pow(R / r_w, 3);
        int M = static_cast<int>(std::floor(rat));
        double L_rem = 12.0 * (1.0 - 2.0 * d_end) - 12.0 * M * rho_exc;
        double bf = L_rem * (kPi / 6.0) * r_pp * r_pp / v_o * d03_gek;
        return bf / (1.0 + bf);
    };
    double delta_fub_cert = eval_fubini(0.16, 0.055, 0.1827, 0.3399);

    // ------------------------------------------------------------------
    // Cross-check Theorem 2a: delta = 6/125 = 0.048, r = 49/1000
    // ------------------------------------------------------------------
    const double delta_2a = 6.0 / 125.0;
    const double r_2a = 49.0 / 1000.0;
    const double pdiff = std::sqrt(6.0) * delta_2a;
    const double Dd = (2.0 + s2) * delta_2a;
    const double t_star = (pdiff * (s2 + Dd)) / (4.0 * (6.0 - 0.5 * pdiff * pdiff));
    const double sin_max = std::sqrt(1.0 - std::pow((2.0 - pdiff) / (2.0 * s3), 2));
    const double err_mid_2a = 0.5 * delta_2a + 0.5 * Dd + sin_max * r_2a + t_star * (2.0 + pdiff);
    if (!(err_mid_2a < 1.0 / 6.0)) {
        std::cerr << "FAIL: Theorem 2a err_mid\n";
        return 1;
    }

    // ------------------------------------------------------------------
    // Cross-check Theorem 3: Minkowski lattice 44-axis SAT + control tests
    // ------------------------------------------------------------------
    Mat3 B = minkowski_B();
    Mat3 I3 = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    double phi_mink = motif_density(B, {{0, 0, 0}}, {I3});
    double phi_18_19 = 18.0 / 19.0;
    double err_mink = std::abs(phi_mink - phi_18_19);
    if (err_mink > 1e-13) {
        std::cerr << "FAIL: Minkowski SAT density " << phi_mink << "\n";
        return 1;
    }
    // Control 2: doubled Minkowski 2-particle motif
    Mat3 B2 = {{{B.m[0][0] * 2, B.m[0][1], B.m[0][2]},
                {B.m[1][0] * 2, B.m[1][1], B.m[1][2]},
                {B.m[2][0] * 2, B.m[2][1], B.m[2][2]}}};
    Vec3 shift1{B.m[0][0], B.m[1][0], B.m[2][0]};
    double phi_mink2 = motif_density(B2, {{0, 0, 0}, shift1}, {I3, I3});
    if (std::abs(phi_mink2 - phi_18_19) > 1e-13) {
        std::cerr << "FAIL: doubled Minkowski SAT density " << phi_mink2 << "\n";
        return 1;
    }

    // Check Theorem 2c finite-amplitude ray u = 1/2 => density = 144/161!
    double det_ray_half = 1.0 + (9.0 / 38.0) * 0.25;
    double phi_ray_half = phi_18_19 / det_ray_half;
    double err_t2c = std::abs(phi_ray_half - 144.0 / 161.0);

    // ------------------------------------------------------------------
    // Deterministic multi-start 44-axis SAT search over 2-particle motifs
    // (perturbed Minkowski supercells + random independent SO(3) rotations)
    // ------------------------------------------------------------------
    Rng rng(0x5043383431ULL);  // "PC841"
    int n_trials = quick ? 200 : 1200;
    double best_rand_phi = 0.0;
    Mat3 best_A = B2;
    std::vector<Vec3> best_pos = {{0, 0, 0}, shift1};
    std::vector<Mat3> best_rot = {I3, I3};
    int count_beats = 0;

    // 1) Perturbed doubled Minkowski 2-particle cells (annealed random steps)
    for (int t = 0; t < n_trials; ++t) {
        double amp = (t < n_trials / 2) ? 0.08 : 0.35;
        Mat3 A = B2;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                A.m[r][c] += amp * (2.0 * rng.uniform01() - 1.0);
        if (std::abs(det3(A)) < 0.5) continue;
        Vec3 p1{
            shift1.x + amp * (2.0 * rng.uniform01() - 1.0),
            shift1.y + amp * (2.0 * rng.uniform01() - 1.0),
            shift1.z + amp * (2.0 * rng.uniform01() - 1.0),
        };
        double a1 = amp * 1.5 * rng.normal();
        Mat3 R1 = quat_to_mat(1.0, 0.5 * a1 * rng.normal(), 0.5 * a1 * rng.normal(), 0.5 * a1 * rng.normal());
        double phi = motif_density(A, {{0, 0, 0}, p1}, {I3, R1});
        if (phi > phi_18_19 + 1e-12) ++count_beats;
        if (phi > best_rand_phi) {
            best_rand_phi = phi;
            best_A = A;
            best_pos = {{0, 0, 0}, p1};
            best_rot = {I3, R1};
        }
    }

    // 2) Random 2-particle motifs with fully independent SO(3) rotations (wide search)
    int n_wide = quick ? 200 : 1200;
    double best_wide_phi = 0.0;
    for (int t = 0; t < n_wide; ++t) {
        Mat3 A{};
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                A.m[r][c] = (r == c ? 2.0 : 0.0) + 0.9 * (2.0 * rng.uniform01() - 1.0);
            }
        }
        if (std::abs(det3(A)) < 2.5 || std::abs(det3(A)) > 12.0) continue;
        Vec3 p1{
            A.m[0][0] * rng.uniform01() + A.m[0][1] * rng.uniform01() + A.m[0][2] * rng.uniform01(),
            A.m[1][0] * rng.uniform01() + A.m[1][1] * rng.uniform01() + A.m[1][2] * rng.uniform01(),
            A.m[2][0] * rng.uniform01() + A.m[2][1] * rng.uniform01() + A.m[2][2] * rng.uniform01(),
        };
        Mat3 R0 = quat_to_mat(rng.normal(), rng.normal(), rng.normal(), rng.normal());
        Mat3 R1 = quat_to_mat(rng.normal(), rng.normal(), rng.normal(), rng.normal());
        double phi = motif_density(A, {{0, 0, 0}, p1}, {R0, R1});
        if (phi > phi_18_19 + 1e-12) ++count_beats;
        if (phi > best_wide_phi) best_wide_phi = phi;
    }

    // 3) Check a 4-particle perturbed Minkowski supercell (2x2x1)
    Mat3 B4 = {{{B.m[0][0] * 2, B.m[0][1] * 2, B.m[0][2]},
                {B.m[1][0] * 2, B.m[1][1] * 2, B.m[1][2]},
                {B.m[2][0] * 2, B.m[2][1] * 2, B.m[2][2]}}};
    std::vector<Vec3> p4 = {
        {0, 0, 0},
        {B.m[0][0], B.m[1][0], B.m[2][0]},
        {B.m[0][1], B.m[1][1], B.m[2][1]},
        {B.m[0][0] + B.m[0][1], B.m[1][0] + B.m[1][1], B.m[2][0] + B.m[2][1]},
    };
    double phi_mink4 = motif_density(B4, p4, {I3, I3, I3, I3});
    int n_4p = quick ? 50 : 200;
    double best_4p_phi = 0.0;
    for (int t = 0; t < n_4p; ++t) {
        double amp = 0.06;
        Mat3 A = B4;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                A.m[r][c] += amp * (2.0 * rng.uniform01() - 1.0);
        if (std::abs(det3(A)) < 1.0) continue;
        std::vector<Vec3> pp = p4;
        std::vector<Mat3> rr(4, I3);
        for (int i = 1; i < 4; ++i) {
            pp[i].x += amp * (2.0 * rng.uniform01() - 1.0);
            pp[i].y += amp * (2.0 * rng.uniform01() - 1.0);
            pp[i].z += amp * (2.0 * rng.uniform01() - 1.0);
            rr[i] = quat_to_mat(1.0, 0.04 * rng.normal(), 0.04 * rng.normal(), 0.04 * rng.normal());
        }
        double phi = motif_density(A, pp, rr);
        if (phi > phi_18_19 + 1e-12) ++count_beats;
        if (phi > best_4p_phi) best_4p_phi = phi;
    }

    // Write JSON summary
    std::string out_path = "data/cpp_crosscheck.json";
    std::ofstream out(out_path);
    if (!out) {
        std::cerr << "FAIL: cannot write " << out_path << "\n";
        return 1;
    }
    out << std::setprecision(15);
    out << "{\n";
    out << "  \"compiler\": \"g++ -std=c++17 -O2 -Wall -Wextra -Werror\",\n";
    out << "  \"mode\": \"" << (quick ? "quick" : "full") << "\",\n";
    out << "  \"t1_gek_d21\": " << d21_gek << ",\n";
    out << "  \"t1_gek_d12\": " << d12_gek << ",\n";
    out << "  \"t1_gek_d03\": " << d03_gek << ",\n";
    out << "  \"t1_gek_delta_o\": " << delta_gek << ",\n";
    out << "  \"t1_gl64_lemma31_r012_exact\": " << v_l31_exact << ",\n";
    out << "  \"t1_gl64_lemma31_r012_bound\": " << v_l31_bound << ",\n";
    out << "  \"t1_gl64_lemma33_r0182_exact\": " << sig_0182 << ",\n";
    out << "  \"t1_gl64_lemma33_r0182_lb\": " << sig_0182_lb << ",\n";
    out << "  \"t1_fubini_delta_new\": " << delta_fub_cert << ",\n";
    out << "  \"t2a_err_mid_6_125\": " << err_mid_2a << ",\n";
    out << "  \"t2c_ray_half_abs_err\": " << err_t2c << ",\n";
    out << "  \"t3_minkowski_sat_density\": " << phi_mink << ",\n";
    out << "  \"t3_minkowski_sat_abs_err\": " << err_mink << ",\n";
    out << "  \"t3_minkowski_2p_sat_abs_err\": " << std::abs(phi_mink2 - phi_18_19) << ",\n";
    out << "  \"t3_minkowski_4p_sat_abs_err\": " << std::abs(phi_mink4 - phi_18_19) << ",\n";
    out << "  \"sat_search_perturbed_2p_trials\": " << n_trials << ",\n";
    out << "  \"sat_search_perturbed_2p_best_phi\": " << best_rand_phi << ",\n";
    out << "  \"sat_search_wide_2p_trials\": " << n_wide << ",\n";
    out << "  \"sat_search_wide_2p_best_phi\": " << best_wide_phi << ",\n";
    out << "  \"sat_search_perturbed_4p_trials\": " << n_4p << ",\n";
    out << "  \"sat_search_perturbed_4p_best_phi\": " << best_4p_phi << ",\n";
    out << "  \"sat_search_count_beats_18_19\": " << count_beats << "\n";
    out << "}\n";

    std::cout << "CPP OK | delta_gek=" << delta_gek
              << " | delta_fub=" << delta_fub_cert
              << " | err_mid_2a=" << err_mid_2a
              << " | mink_err=" << err_mink
              << " | 2p_pert_best=" << best_rand_phi
              << " | 2p_wide_best=" << best_wide_phi
              << " | 4p_pert_best=" << best_4p_phi
              << " | beats=" << count_beats << "\n";
    return 0;
}
