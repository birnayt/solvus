#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace solvus {

constexpr double kNegInf = -std::numeric_limits<double>::infinity();
constexpr double kLog2Pi = 1.83787706640934548356;

inline int effective_threads(int requested) {
    int t = std::max(1, requested);
#ifdef _OPENMP
    int lim = omp_get_thread_limit();
    if (lim > 0 && t > lim) t = lim;
    int mx = omp_get_max_threads();
    if (mx > 0 && t > mx) t = mx;
    return t;
#else
    (void)t;
    return 1;
#endif
}

inline double clamp_prob(double p, double eps = 1e-12) {
    if (!std::isfinite(p)) return 0.5;
    if (p < eps) return eps;
    if (p > 1.0 - eps) return 1.0 - eps;
    return p;
}

inline double logsumexp2(double a, double b) {
    if (a == kNegInf) return b;
    if (b == kNegInf) return a;
    if (a < b) std::swap(a, b);
    return a + std::log1p(std::exp(b - a));
}

inline double logsumexp_arr(const double* xs, int n) {
    if (n <= 0) return kNegInf;
    double m = xs[0];
    for (int i = 1; i < n; ++i) {
        if (xs[i] > m) m = xs[i];
    }
    if (!std::isfinite(m)) return m;
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        s += std::exp(xs[i] - m);
    }
    return m + std::log(s);
}

inline double log_binom_coeff(int64_t n, int64_t k) {
    if (k < 0 || k > n) return kNegInf;
    if (k == 0 || k == n) return 0.0;
    return std::lgamma(static_cast<double>(n + 1))
         - std::lgamma(static_cast<double>(k + 1))
         - std::lgamma(static_cast<double>(n - k + 1));
}

inline double log_binom_pmf(int64_t k, int64_t n, double p) {
    if (n < 0 || k < 0 || k > n) return kNegInf;
    if (n == 0) return 0.0;
    double pc = clamp_prob(p, 1e-15);
    if (p <= 0.0) return (k == 0) ? 0.0 : -1e6;
    if (p >= 1.0) return (k == n) ? 0.0 : -1e6;
    double res = log_binom_coeff(n, k);
    if (k > 0) res += static_cast<double>(k) * std::log(pc);
    if (k < n) res += static_cast<double>(n - k) * std::log1p(-pc);
    return res;
}

// Numerically stable log Beta-Binomial PMF.
// Avoids inf - inf when alpha or beta is extremely small (e.g. 1e-300) and k=0 or k=n.
inline double log_betabinom(int64_t k, int64_t n, double alpha, double beta) {
    if (n <= 0) return 0.0;
    if (k < 0) k = 0;
    if (k > n) k = n;
    const double tiny = 1e-300;
    double a = (std::isfinite(alpha) && alpha > tiny) ? alpha : tiny;
    double b = (std::isfinite(beta) && beta > tiny) ? beta : tiny;
    double ab = a + b;
    if (ab > 1e12 && ab > 1e8 * static_cast<double>(n)) {
        return log_binom_pmf(k, n, a / ab);
    }
    double dn = static_cast<double>(n);
    double dk = static_cast<double>(k);
    double dnr = static_cast<double>(n - k);
    double comb = 0.0;
    if (k > 0 && k < n) {
        comb = std::lgamma(dn + 1.0) - std::lgamma(dk + 1.0) - std::lgamma(dnr + 1.0);
    }
    double t1 = (k > 0) ? (std::lgamma(dk + a) - std::lgamma(a)) : 0.0;
    double t2 = (k < n) ? (std::lgamma(dnr + b) - std::lgamma(b)) : 0.0;
    double t3 = std::lgamma(dn + ab) - std::lgamma(ab);
    double out = comb + t1 + t2 - t3;
    if (!std::isfinite(out)) {
        return log_binom_pmf(k, n, a / ab);
    }
    return out;
}

inline double log_dirmult3(int64_t c0, int64_t c1, int64_t c2,
                           double a0, double a1, double a2) {
    int64_t n = c0 + c1 + c2;
    if (n <= 0) return 0.0;
    const double tiny = 1e-12;
    a0 = std::max(a0, tiny);
    a1 = std::max(a1, tiny);
    a2 = std::max(a2, tiny);
    double as = a0 + a1 + a2;
    double res = std::lgamma(static_cast<double>(n + 1))
               - std::lgamma(static_cast<double>(c0 + 1))
               - std::lgamma(static_cast<double>(c1 + 1))
               - std::lgamma(static_cast<double>(c2 + 1))
               + std::lgamma(as) - std::lgamma(as + static_cast<double>(n));
    if (c0 > 0) res += std::lgamma(static_cast<double>(c0) + a0) - std::lgamma(a0);
    if (c1 > 0) res += std::lgamma(static_cast<double>(c1) + a1) - std::lgamma(a1);
    if (c2 > 0) res += std::lgamma(static_cast<double>(c2) + a2) - std::lgamma(a2);
    return res;
}

inline double log_norm_pdf(double x, double mu, double sigma) {
    double s = std::max(sigma, 1e-9);
    double z = (x - mu) / s;
    return -0.5 * (kLog2Pi + 2.0 * std::log(s) + z * z);
}

inline double phred_to_err(int q) {
    if (q <= 0) return 0.75;
    if (q > 60) q = 60;
    return std::pow(10.0, -0.1 * static_cast<double>(q));
}

inline int base_to_idx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char idx_to_base(int idx) {
    static constexpr char kBases[4] = {'A', 'C', 'G', 'T'};
    return (idx >= 0 && idx < 4) ? kBases[idx] : 'N';
}

inline int sub_idx(int r, int a) {
    if (r < 0 || r >= 4 || a < 0 || a >= 4 || r == a) return 0;
    return r * 3 + (a < r ? a : a - 1);
}

struct Hash128 {
    uint64_t h1 = 0;
    uint64_t h2 = 0;
    bool operator==(const Hash128& o) const noexcept { return h1 == o.h1 && h2 == o.h2; }
    bool operator!=(const Hash128& o) const noexcept { return !(*this == o); }
    bool operator<(const Hash128& o) const noexcept {
        return (h1 < o.h1) || (h1 == o.h1 && h2 < o.h2);
    }
};

inline uint64_t splitmix64(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline Hash128 hash_bytes_128(const char* data, std::size_t len) noexcept {
    uint64_t a = 14695981039346656037ULL ^ static_cast<uint64_t>(len);
    uint64_t b = 0xcbf29ce484222325ULL ^ (static_cast<uint64_t>(len) * 0x9e3779b97f4a7c15ULL);
    for (std::size_t i = 0; i < len; ++i) {
        uint8_t c = static_cast<uint8_t>(data[i]);
        a ^= c;
        a *= 1099511628211ULL;
        b ^= static_cast<uint64_t>(c) + 0x517cc1b727220a95ULL + (b << 6) + (b >> 2);
        b *= 0x100000001b3ULL;
    }
    return {splitmix64(a), splitmix64(b ^ 0x243f6a8885a308d3ULL)};
}

}  // namespace solvus
