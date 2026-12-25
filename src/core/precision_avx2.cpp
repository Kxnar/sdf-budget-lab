#include "sdf/field.hpp"
#include "sdf/precision.hpp"
#include <cstring>

#if defined(_MSC_VER)
#pragma fp_contract(off)
#elif defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#if (defined(__x86_64__) || defined(_M_X64)) && defined(__AVX2__)
#include <immintrin.h>
#define SDF_HAS_AVX2_TU 1
#else
#define SDF_HAS_AVX2_TU 0
#endif

#if defined(__GNUC__) || defined(__clang__)
#define SDF_LIKELY(x) __builtin_expect(!!(x), 1)
#define SDF_UNLIKELY(x) __builtin_expect(!!(x), 0)
#else
#define SDF_LIKELY(x) (x)
#define SDF_UNLIKELY(x) (x)
#endif

namespace sdf::detail {
#if SDF_HAS_AVX2_TU
namespace {
template <class T> inline T read_unaligned(const unsigned char* p) {
    T x;
    std::memcpy(&x, p, sizeof(x));
    return x;
}

constexpr std::uint32_t kCellMask[11] = {
    0x000u, 0x200u, 0x300u, 0x380u, 0x3C0u, 0x3E0u, 0x3F0u, 0x3F8u, 0x3FCu, 0x3FEu, 0x3FFu,
};

constexpr double kInvWidth[11] = {
    0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0,
};

inline std::uint32_t spread_bits_10(std::uint32_t x) {
    x = (x | (x << 16)) & 0x030000FFu;
    x = (x | (x << 8)) & 0x0300F00Fu;
    x = (x | (x << 4)) & 0x030C30C3u;
    x = (x | (x << 2)) & 0x09249249u;
    return x;
}

template <bool UseBmi2>
inline std::uint32_t encode_morton_10(std::uint32_t ix, std::uint32_t iy, std::uint32_t iz) {
    if constexpr (UseBmi2) {
        return _pdep_u32(ix, 0x09249249u) | _pdep_u32(iy, 0x12492492u) | _pdep_u32(iz, 0x24924924u);
    } else {
        return spread_bits_10(ix) | (spread_bits_10(iy) << 1) | (spread_bits_10(iz) << 2);
    }
}

inline __m256 decode_leaf_f32(const unsigned char* base, std::uint32_t descriptor) {
    const unsigned char* const leaf = base + (descriptor & ~3u);
    const unsigned tag = descriptor & 3u;
    if (SDF_LIKELY(tag == static_cast<unsigned>(Encoding::q8))) {
        const std::uint64_t meta64 = read_unaligned<std::uint64_t>(leaf);
        const std::uint32_t off_exp = static_cast<std::uint32_t>(meta64 >> 23) & 0xFFu;
        const std::uint32_t scl_exp = static_cast<std::uint32_t>(meta64 >> 55) & 0xFFu;
        const bool in_range =
            (((off_exp - 64u) | (scl_exp - 64u)) < 128u) && ((off_exp - scl_exp + 20u) <= 48u);
        if (SDF_LIKELY(in_range)) {
            const __m128i raw8 = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(leaf + 8));
            const __m256 q_f32 = _mm256_cvtepi32_ps(_mm256_cvtepu8_epi32(raw8));
            const __m256 voff_f = _mm256_set1_ps(read_unaligned<float>(leaf));
            const __m256 vscale_f = _mm256_set1_ps(read_unaligned<float>(leaf + 4));
            return _mm256_fmadd_ps(vscale_f, q_f32, voff_f);
        }
        const __m256d voff = _mm256_set1_pd(static_cast<double>(read_unaligned<float>(leaf)));
        const __m256d vscale = _mm256_set1_pd(static_cast<double>(read_unaligned<float>(leaf + 4)));
        const std::uint32_t q_lo = read_unaligned<std::uint32_t>(leaf + 8);
        const std::uint32_t q_hi = read_unaligned<std::uint32_t>(leaf + 12);
        const __m256d q03 =
            _mm256_cvtepi32_pd(_mm_cvtepu8_epi32(_mm_cvtsi32_si128(static_cast<int>(q_lo))));
        const __m256d q47 =
            _mm256_cvtepi32_pd(_mm_cvtepu8_epi32(_mm_cvtsi32_si128(static_cast<int>(q_hi))));
        const __m128 f03 = _mm256_cvtpd_ps(_mm256_fmadd_pd(vscale, q03, voff));
        const __m128 f47 = _mm256_cvtpd_ps(_mm256_fmadd_pd(vscale, q47, voff));
        return _mm256_insertf128_ps(_mm256_castps128_ps256(f03), f47, 1);
    }
    if (tag == static_cast<unsigned>(Encoding::f32)) {
        __m256 f;
        std::memcpy(&f, leaf, 32);
        return f;
    }
    const std::uint64_t meta64 = read_unaligned<std::uint64_t>(leaf);
    const std::uint32_t off_exp = static_cast<std::uint32_t>(meta64 >> 23) & 0xFFu;
    const std::uint32_t scl_exp = static_cast<std::uint32_t>(meta64 >> 55) & 0xFFu;
    const bool in_range =
        (((off_exp - 64u) | (scl_exp - 64u)) < 128u) && ((off_exp - scl_exp + 12u) <= 40u);
    if (SDF_LIKELY(in_range)) {
        __m128i w;
        std::memcpy(&w, leaf + 8, 16);
        const __m256 q_f32 = _mm256_cvtepi32_ps(_mm256_cvtepu16_epi32(w));
        const __m256 voff_f = _mm256_set1_ps(read_unaligned<float>(leaf));
        const __m256 vscale_f = _mm256_set1_ps(read_unaligned<float>(leaf + 4));
        return _mm256_fmadd_ps(vscale_f, q_f32, voff_f);
    }
    const __m256d voff = _mm256_set1_pd(static_cast<double>(read_unaligned<float>(leaf)));
    const __m256d vscale = _mm256_set1_pd(static_cast<double>(read_unaligned<float>(leaf + 4)));
    const std::uint64_t q_lo = read_unaligned<std::uint64_t>(leaf + 8);
    const std::uint64_t q_hi = read_unaligned<std::uint64_t>(leaf + 16);
    const __m256d q03 =
        _mm256_cvtepi32_pd(_mm_cvtepu16_epi32(_mm_cvtsi64_si128(static_cast<long long>(q_lo))));
    const __m256d q47 =
        _mm256_cvtepi32_pd(_mm_cvtepu16_epi32(_mm_cvtsi64_si128(static_cast<long long>(q_hi))));
    const __m128 f03 = _mm256_cvtpd_ps(_mm256_fmadd_pd(vscale, q03, voff));
    const __m128 f47 = _mm256_cvtpd_ps(_mm256_fmadd_pd(vscale, q47, voff));
    return _mm256_insertf128_ps(_mm256_castps128_ps256(f03), f47, 1);
}

inline double trilinear_single(__m256 corners_f32, __m256d uvw) {
    const __m256d d03 = _mm256_cvtps_pd(_mm256_castps256_ps128(corners_f32));
    const __m256d d47 = _mm256_cvtps_pd(_mm256_extractf128_ps(corners_f32, 1));
    const __m256d one_minus = _mm256_sub_pd(_mm256_set1_pd(1.0), uvw);
    const __m128d uv = _mm256_castpd256_pd128(uvw);
    const __m128d one_minus_uv = _mm256_castpd256_pd128(one_minus);
    const __m128d wx2 = _mm_unpacklo_pd(one_minus_uv, uv);
    const __m256d wx4 = _mm256_insertf128_pd(_mm256_castpd128_pd256(wx2), wx2, 1);
    const __m256d wy4 =
        _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_unpackhi_pd(one_minus_uv, one_minus_uv)),
                             _mm_unpackhi_pd(uv, uv), 1);
    const __m256d wz0 = _mm256_permute4x64_pd(one_minus, 0xAA);
    const __m256d wz1 = _mm256_permute4x64_pd(uvw, 0xAA);

    const __m256d t03 = _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(d03, wx4), wy4), wz0);
    const __m256d t47 = _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(d47, wx4), wy4), wz1);

    const __m128d t01 = _mm256_castpd256_pd128(t03);
    const __m128d t23 = _mm256_extractf128_pd(t03, 1);
    const __m128d t45 = _mm256_castpd256_pd128(t47);
    const __m128d t67 = _mm256_extractf128_pd(t47, 1);

    double value = 0.0;
    value += _mm_cvtsd_f64(t01);
    value += _mm_cvtsd_f64(_mm_unpackhi_pd(t01, t01));
    value += _mm_cvtsd_f64(t23);
    value += _mm_cvtsd_f64(_mm_unpackhi_pd(t23, t23));
    value += _mm_cvtsd_f64(t45);
    value += _mm_cvtsd_f64(_mm_unpackhi_pd(t45, t45));
    value += _mm_cvtsd_f64(t67);
    value += _mm_cvtsd_f64(_mm_unpackhi_pd(t67, t67));
    return value;
}

inline __m256d trilinear_4wide(__m256 f0, __m256 f1, __m256 f2, __m256 f3, __m256d u, __m256d v,
                               __m256d w) {
    const __m256 t0 = _mm256_unpacklo_ps(f0, f1);
    const __m256 t1 = _mm256_unpackhi_ps(f0, f1);
    const __m256 t2 = _mm256_unpacklo_ps(f2, f3);
    const __m256 t3 = _mm256_unpackhi_ps(f2, f3);

    const __m256 r04 = _mm256_shuffle_ps(t0, t2, 0x44);
    const __m256 r15 = _mm256_shuffle_ps(t0, t2, 0xEE);
    const __m256 r26 = _mm256_shuffle_ps(t1, t3, 0x44);
    const __m256 r37 = _mm256_shuffle_ps(t1, t3, 0xEE);

    const __m256d c0 = _mm256_cvtps_pd(_mm256_castps256_ps128(r04));
    const __m256d c1 = _mm256_cvtps_pd(_mm256_castps256_ps128(r15));
    const __m256d c2 = _mm256_cvtps_pd(_mm256_castps256_ps128(r26));
    const __m256d c3 = _mm256_cvtps_pd(_mm256_castps256_ps128(r37));
    const __m256d c4 = _mm256_cvtps_pd(_mm256_extractf128_ps(r04, 1));
    const __m256d c5 = _mm256_cvtps_pd(_mm256_extractf128_ps(r15, 1));
    const __m256d c6 = _mm256_cvtps_pd(_mm256_extractf128_ps(r26, 1));
    const __m256d c7 = _mm256_cvtps_pd(_mm256_extractf128_ps(r37, 1));

    const __m256d one = _mm256_set1_pd(1.0);
    const __m256d om_u = _mm256_sub_pd(one, u);
    const __m256d om_v = _mm256_sub_pd(one, v);
    const __m256d om_w = _mm256_sub_pd(one, w);

    __m256d acc = _mm256_setzero_pd();
    acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(c0, om_u), om_v), om_w));
    acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(c1, u), om_v), om_w));
    acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(c2, om_u), v), om_w));
    acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(c3, u), v), om_w));
    acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(c4, om_u), om_v), w));
    acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(c5, u), om_v), w));
    acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(c6, om_u), v), w));
    acc = _mm256_add_pd(acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(c7, u), v), w));
    return acc;
}

inline __m256d trilinear_4wide_shared(__m256 corners_f32, __m256d u, __m256d v, __m256d w) {
    alignas(32) float cf[8];
    _mm256_store_ps(cf, corners_f32);
    const __m256d one = _mm256_set1_pd(1.0);
    const __m256d om_u = _mm256_sub_pd(one, u);
    const __m256d om_v = _mm256_sub_pd(one, v);
    const __m256d om_w = _mm256_sub_pd(one, w);

    __m256d acc = _mm256_setzero_pd();
    acc = _mm256_add_pd(
        acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(cf[0]), om_u), om_v), om_w));
    acc = _mm256_add_pd(
        acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(cf[1]), u), om_v), om_w));
    acc = _mm256_add_pd(
        acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(cf[2]), om_u), v), om_w));
    acc = _mm256_add_pd(
        acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(cf[3]), u), v), om_w));
    acc = _mm256_add_pd(
        acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(cf[4]), om_u), om_v), w));
    acc = _mm256_add_pd(
        acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(cf[5]), u), om_v), w));
    acc = _mm256_add_pd(
        acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(cf[6]), om_u), v), w));
    acc = _mm256_add_pd(
        acc, _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(cf[7]), u), v), w));
    return acc;
}

inline bool is_unit_cube(const Box& domain) {
    return domain.lo.x == -1.0 && domain.lo.y == -1.0 && domain.lo.z == -1.0 &&
           domain.hi.x == 1.0 && domain.hi.y == 1.0 && domain.hi.z == 1.0;
}

template <bool UseBmi2>
double packed_query_impl(const Box& domain, const unsigned char* base, const Vec3& p) {
    const __m128d pxy = _mm_loadu_pd(&p.x);
    const __m128d pz0 = _mm_load_sd(&p.z);
    const __m256d pv = _mm256_insertf128_pd(_mm256_castpd128_pd256(pxy), pz0, 1);

    std::uint32_t desc = read_unaligned<std::uint32_t>(base);
    __m256d uvw;
    if (SDF_LIKELY(is_unit_cube(domain))) {
        const __m256d abs_mask = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7FFFFFFFFFFFFFFFLL));
        const __m256d in =
            _mm256_cmp_pd(_mm256_and_pd(pv, abs_mask), _mm256_set1_pd(1.0), _CMP_LE_OQ);
        if (SDF_UNLIKELY(_mm256_movemask_pd(in) != 15)) {
            throw_packed_out_of_range();
        }
        const __m256d scaled = _mm256_mul_pd(pv, _mm256_set1_pd(512.0));
        const __m256d floored = _mm256_floor_pd(scaled);
        const __m128i qi = _mm_min_epi32(
            _mm_add_epi32(_mm256_cvtpd_epi32(floored), _mm_set1_epi32(512)), _mm_set1_epi32(1023));
        const std::uint64_t ixy = static_cast<std::uint64_t>(_mm_cvtsi128_si64(qi));
        const std::uint32_t ix = static_cast<std::uint32_t>(ixy);
        const std::uint32_t iy = static_cast<std::uint32_t>(ixy >> 32);
        const std::uint32_t iz = static_cast<std::uint32_t>(_mm_extract_epi32(qi, 2));
        const std::uint32_t morton = encode_morton_10<UseBmi2>(ix, iy, iz);

        unsigned depth = 0;
        auto step_branchless = [&](unsigned shift) {
            const bool br = (desc & 3u) == 0u;
            const std::uint32_t off = br ? (desc + ((morton >> shift) & 28u)) : 0u;
            const std::uint32_t next_desc = read_unaligned<std::uint32_t>(base + off);
            desc = br ? next_desc : desc;
            depth += br ? 1u : 0u;
        };
        step_branchless(25);
        step_branchless(22);
        step_branchless(19);
        step_branchless(16);

        if (SDF_UNLIKELY((desc & 3u) == 0u)) {
            std::uint32_t m_rem = morton << 14;
            while ((desc & 3u) == 0u && depth < 10u) {
                const std::uint32_t off4 = (m_rem >> 27) & 28u;
                desc = read_unaligned<std::uint32_t>(base + desc + off4);
                m_rem <<= 3;
                ++depth;
            }
            if (SDF_UNLIKELY((desc & 3u) == 0u)) {
                __m256d lo = _mm256_fmadd_pd(_mm256_cvtepi32_pd(qi), _mm256_set1_pd(1.0 / 512.0),
                                             _mm256_set1_pd(-1.0));
                __m256d step = _mm256_set1_pd(1.0 / 1024.0);
                __m256d inv_w = _mm256_set1_pd(512.0);
                const __m256d half = _mm256_set1_pd(0.5);
                while ((desc & 3u) == 0u) {
                    const __m256d mid = _mm256_add_pd(lo, step);
                    const __m256d mask = _mm256_cmp_pd(mid, pv, _CMP_LE_OQ);
                    const unsigned oct = static_cast<unsigned>(_mm256_movemask_pd(mask)) & 7u;
                    lo = _mm256_blendv_pd(lo, mid, mask);
                    step = _mm256_mul_pd(step, half);
                    inv_w = _mm256_add_pd(inv_w, inv_w);
                    desc = read_unaligned<std::uint32_t>(base + desc + 4u * oct);
                }
                uvw = _mm256_mul_pd(_mm256_sub_pd(pv, lo), inv_w);
                return trilinear_single(decode_leaf_f32(base, desc), uvw);
            }
        }

        const __m128i masked_qi =
            _mm_and_si128(qi, _mm_set1_epi32(static_cast<int>(kCellMask[depth])));
        const __m256d lo = _mm256_fmadd_pd(_mm256_cvtepi32_pd(masked_qi),
                                           _mm256_set1_pd(1.0 / 512.0), _mm256_set1_pd(-1.0));
        uvw = _mm256_mul_pd(_mm256_sub_pd(pv, lo), _mm256_set1_pd(kInvWidth[depth]));
    } else {
        __m256d lo = _mm256_setr_pd(domain.lo.x, domain.lo.y, domain.lo.z, 0.0);
        __m256d hi = _mm256_setr_pd(domain.hi.x, domain.hi.y, domain.hi.z, 1.0);
        const __m256d in =
            _mm256_and_pd(_mm256_cmp_pd(lo, pv, _CMP_LE_OQ), _mm256_cmp_pd(pv, hi, _CMP_LE_OQ));
        if (SDF_UNLIKELY((_mm256_movemask_pd(in) & 7) != 7)) {
            throw_packed_out_of_range();
        }
        const __m256d half = _mm256_set1_pd(0.5);
        while ((desc & 3u) == 0u) {
            const __m256d mid = _mm256_mul_pd(_mm256_add_pd(lo, hi), half);
            const __m256d mask = _mm256_cmp_pd(mid, pv, _CMP_LE_OQ);
            const unsigned oct = static_cast<unsigned>(_mm256_movemask_pd(mask)) & 7u;
            lo = _mm256_blendv_pd(lo, mid, mask);
            hi = _mm256_blendv_pd(mid, hi, mask);
            desc = read_unaligned<std::uint32_t>(base + desc + 4u * oct);
        }
        uvw = _mm256_div_pd(_mm256_sub_pd(pv, lo), _mm256_sub_pd(hi, lo));
    }

    return trilinear_single(decode_leaf_f32(base, desc), uvw);
}

struct Vec3PtrAccessor {
    const Vec3* data;

    const Vec3& operator[](std::size_t i) const {
        return data[i];
    }
};

struct SamplePtrAccessor {
    const Sample* data;

    const Vec3& operator[](std::size_t i) const {
        return data[i].point;
    }
};

template <class Accessor>
inline void load_4_points(Accessor pts, std::size_t base_idx, __m256d& vx, __m256d& vy,
                          __m256d& vz) {
    const Vec3& p0 = pts[base_idx];
    const Vec3& p1 = pts[base_idx + 1];
    const Vec3& p2 = pts[base_idx + 2];
    const Vec3& p3 = pts[base_idx + 3];
    const __m128d p0xy = _mm_loadu_pd(&p0.x);
    const __m128d p1xy = _mm_loadu_pd(&p1.x);
    const __m128d p2xy = _mm_loadu_pd(&p2.x);
    const __m128d p3xy = _mm_loadu_pd(&p3.x);
    const __m128d x01 = _mm_unpacklo_pd(p0xy, p1xy);
    const __m128d y01 = _mm_unpackhi_pd(p0xy, p1xy);
    const __m128d x23 = _mm_unpacklo_pd(p2xy, p3xy);
    const __m128d y23 = _mm_unpackhi_pd(p2xy, p3xy);
    vx = _mm256_insertf128_pd(_mm256_castpd128_pd256(x01), x23, 1);
    vy = _mm256_insertf128_pd(_mm256_castpd128_pd256(y01), y23, 1);
    const __m128d z01 = _mm_loadh_pd(_mm_load_sd(&p0.z), &p1.z);
    const __m128d z23 = _mm_loadh_pd(_mm_load_sd(&p2.z), &p3.z);
    vz = _mm256_insertf128_pd(_mm256_castpd128_pd256(z01), z23, 1);
}

inline __m128i quantize_4_coords(__m256d v) {
    const __m256d floored = _mm256_floor_pd(_mm256_mul_pd(v, _mm256_set1_pd(512.0)));
    return _mm_min_epi32(_mm_add_epi32(_mm256_cvtpd_epi32(floored), _mm_set1_epi32(512)),
                         _mm_set1_epi32(1023));
}

inline void morton_4_from_q(__m128i ix, __m128i iy, __m128i iz, std::uint32_t out_m[4]) {
    const std::uint64_t x01 = static_cast<std::uint64_t>(_mm_cvtsi128_si64(ix));
    const std::uint64_t x23 = static_cast<std::uint64_t>(_mm_extract_epi64(ix, 1));
    const std::uint64_t y01 = static_cast<std::uint64_t>(_mm_cvtsi128_si64(iy));
    const std::uint64_t y23 = static_cast<std::uint64_t>(_mm_extract_epi64(iy, 1));
    const std::uint64_t z01 = static_cast<std::uint64_t>(_mm_cvtsi128_si64(iz));
    const std::uint64_t z23 = static_cast<std::uint64_t>(_mm_extract_epi64(iz, 1));
    out_m[0] =
        encode_morton_10<true>(static_cast<std::uint32_t>(x01), static_cast<std::uint32_t>(y01),
                               static_cast<std::uint32_t>(z01));
    out_m[1] = encode_morton_10<true>(static_cast<std::uint32_t>(x01 >> 32),
                                      static_cast<std::uint32_t>(y01 >> 32),
                                      static_cast<std::uint32_t>(z01 >> 32));
    out_m[2] =
        encode_morton_10<true>(static_cast<std::uint32_t>(x23), static_cast<std::uint32_t>(y23),
                               static_cast<std::uint32_t>(z23));
    out_m[3] = encode_morton_10<true>(static_cast<std::uint32_t>(x23 >> 32),
                                      static_cast<std::uint32_t>(y23 >> 32),
                                      static_cast<std::uint32_t>(z23 >> 32));
}

inline __m256d eval_4_group(const unsigned char* base, const std::uint32_t d[4],
                            const unsigned dep[4], __m256d px, __m256d py, __m256d pz, __m128i ix,
                            __m128i iy, __m128i iz) {
    const __m128i mask =
        _mm_setr_epi32(static_cast<int>(kCellMask[dep[0]]), static_cast<int>(kCellMask[dep[1]]),
                       static_cast<int>(kCellMask[dep[2]]), static_cast<int>(kCellMask[dep[3]]));
    const __m256d inv_w =
        _mm256_setr_pd(kInvWidth[dep[0]], kInvWidth[dep[1]], kInvWidth[dep[2]], kInvWidth[dep[3]]);
    const __m256d inv512 = _mm256_set1_pd(1.0 / 512.0);
    const __m256d neg1 = _mm256_set1_pd(-1.0);
    const __m256d lox = _mm256_fmadd_pd(_mm256_cvtepi32_pd(_mm_and_si128(ix, mask)), inv512, neg1);
    const __m256d loy = _mm256_fmadd_pd(_mm256_cvtepi32_pd(_mm_and_si128(iy, mask)), inv512, neg1);
    const __m256d loz = _mm256_fmadd_pd(_mm256_cvtepi32_pd(_mm_and_si128(iz, mask)), inv512, neg1);
    const __m256d u = _mm256_mul_pd(_mm256_sub_pd(px, lox), inv_w);
    const __m256d v = _mm256_mul_pd(_mm256_sub_pd(py, loy), inv_w);
    const __m256d w = _mm256_mul_pd(_mm256_sub_pd(pz, loz), inv_w);

    if (d[0] == d[1] && d[0] == d[2] && d[0] == d[3]) {
        return trilinear_4wide_shared(decode_leaf_f32(base, d[0]), u, v, w);
    }
    const __m256 f0 = decode_leaf_f32(base, d[0]);
    const __m256 f1 = decode_leaf_f32(base, d[1]);
    const __m256 f2 = decode_leaf_f32(base, d[2]);
    const __m256 f3 = decode_leaf_f32(base, d[3]);
    return trilinear_4wide(f0, f1, f2, f3, u, v, w);
}

template <class Accessor>
void packed_query_batch_impl(const Box& domain, const unsigned char* base, Accessor pts,
                             double* out, std::size_t count) {
    if (count == 0) {
        return;
    }
    if (SDF_UNLIKELY(!is_unit_cube(domain))) {
        for (std::size_t i = 0; i < count; ++i) {
            out[i] = packed_query_impl<true>(domain, base, pts[i]);
        }
        return;
    }

    const std::uint32_t root_desc = read_unaligned<std::uint32_t>(base);
    const __m256d abs_mask = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7FFFFFFFFFFFFFFFLL));
    const __m256d one = _mm256_set1_pd(1.0);

    std::size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        __m256d pxA, pyA, pzA, pxB, pyB, pzB;
        load_4_points(pts, i, pxA, pyA, pzA);
        load_4_points(pts, i + 4, pxB, pyB, pzB);

        const __m256d inA = _mm256_and_pd(
            _mm256_and_pd(_mm256_cmp_pd(_mm256_and_pd(pxA, abs_mask), one, _CMP_LE_OQ),
                          _mm256_cmp_pd(_mm256_and_pd(pyA, abs_mask), one, _CMP_LE_OQ)),
            _mm256_cmp_pd(_mm256_and_pd(pzA, abs_mask), one, _CMP_LE_OQ));
        const __m256d inB = _mm256_and_pd(
            _mm256_and_pd(_mm256_cmp_pd(_mm256_and_pd(pxB, abs_mask), one, _CMP_LE_OQ),
                          _mm256_cmp_pd(_mm256_and_pd(pyB, abs_mask), one, _CMP_LE_OQ)),
            _mm256_cmp_pd(_mm256_and_pd(pzB, abs_mask), one, _CMP_LE_OQ));
        if (SDF_UNLIKELY(_mm256_movemask_pd(_mm256_and_pd(inA, inB)) != 15)) {
            for (std::size_t k = 0; k < 8; ++k) {
                out[i + k] = packed_query_impl<true>(domain, base, pts[i + k]);
            }
            continue;
        }

        const __m128i ixA = quantize_4_coords(pxA);
        const __m128i iyA = quantize_4_coords(pyA);
        const __m128i izA = quantize_4_coords(pzA);
        const __m128i ixB = quantize_4_coords(pxB);
        const __m128i iyB = quantize_4_coords(pyB);
        const __m128i izB = quantize_4_coords(pzB);

        std::uint32_t m[8];
        morton_4_from_q(ixA, iyA, izA, m);
        morton_4_from_q(ixB, iyB, izB, m + 4);

        std::uint32_t d[8] = {root_desc, root_desc, root_desc, root_desc,
                              root_desc, root_desc, root_desc, root_desc};
        unsigned dep[8] = {0, 0, 0, 0, 0, 0, 0, 0};

        constexpr unsigned kShifts[4] = {25u, 22u, 19u, 16u};
        for (unsigned level = 0; level < 4; ++level) {
            const unsigned shift = kShifts[level];
            for (unsigned k = 0; k < 8; ++k) {
                const bool br = (d[k] & 3u) == 0u;
                const std::uint32_t off = br ? (d[k] + ((m[k] >> shift) & 28u)) : 0u;
                const std::uint32_t nd = read_unaligned<std::uint32_t>(base + off);
                d[k] = br ? nd : d[k];
                dep[k] += br ? 1u : 0u;
            }
        }

        const bool any_deep = ((d[0] & 3u) == 0u) | ((d[1] & 3u) == 0u) | ((d[2] & 3u) == 0u) |
                              ((d[3] & 3u) == 0u) | ((d[4] & 3u) == 0u) | ((d[5] & 3u) == 0u) |
                              ((d[6] & 3u) == 0u) | ((d[7] & 3u) == 0u);
        if (SDF_UNLIKELY(any_deep)) {
            bool exceeded_10 = false;
            for (unsigned k = 0; k < 8; ++k) {
                if ((d[k] & 3u) == 0u) {
                    std::uint32_t m_rem = m[k] << 14;
                    while ((d[k] & 3u) == 0u && dep[k] < 10u) {
                        const std::uint32_t off4 = (m_rem >> 27) & 28u;
                        d[k] = read_unaligned<std::uint32_t>(base + d[k] + off4);
                        m_rem <<= 3;
                        ++dep[k];
                    }
                    if ((d[k] & 3u) == 0u) {
                        exceeded_10 = true;
                    }
                }
            }
            if (SDF_UNLIKELY(exceeded_10)) {
                for (std::size_t k = 0; k < 8; ++k) {
                    out[i + k] = packed_query_impl<true>(domain, base, pts[i + k]);
                }
                continue;
            }
        }

        const __m256d resA = eval_4_group(base, d, dep, pxA, pyA, pzA, ixA, iyA, izA);
        const __m256d resB = eval_4_group(base, d + 4, dep + 4, pxB, pyB, pzB, ixB, iyB, izB);
        _mm256_storeu_pd(out + i, resA);
        _mm256_storeu_pd(out + i + 4, resB);
    }

    if (i + 4 <= count) {
        __m256d pxA, pyA, pzA;
        load_4_points(pts, i, pxA, pyA, pzA);
        const __m256d inA = _mm256_and_pd(
            _mm256_and_pd(_mm256_cmp_pd(_mm256_and_pd(pxA, abs_mask), one, _CMP_LE_OQ),
                          _mm256_cmp_pd(_mm256_and_pd(pyA, abs_mask), one, _CMP_LE_OQ)),
            _mm256_cmp_pd(_mm256_and_pd(pzA, abs_mask), one, _CMP_LE_OQ));
        if (SDF_UNLIKELY(_mm256_movemask_pd(inA) != 15)) {
            for (std::size_t k = 0; k < 4; ++k) {
                out[i + k] = packed_query_impl<true>(domain, base, pts[i + k]);
            }
        } else {
            const __m128i ixA = quantize_4_coords(pxA);
            const __m128i iyA = quantize_4_coords(pyA);
            const __m128i izA = quantize_4_coords(pzA);
            std::uint32_t m[4];
            morton_4_from_q(ixA, iyA, izA, m);
            std::uint32_t d[4] = {root_desc, root_desc, root_desc, root_desc};
            unsigned dep[4] = {0, 0, 0, 0};
            constexpr unsigned kShifts[4] = {25u, 22u, 19u, 16u};
            for (unsigned level = 0; level < 4; ++level) {
                const unsigned shift = kShifts[level];
                for (unsigned k = 0; k < 4; ++k) {
                    const bool br = (d[k] & 3u) == 0u;
                    const std::uint32_t off = br ? (d[k] + ((m[k] >> shift) & 28u)) : 0u;
                    const std::uint32_t nd = read_unaligned<std::uint32_t>(base + off);
                    d[k] = br ? nd : d[k];
                    dep[k] += br ? 1u : 0u;
                }
            }
            bool exceeded_10 = false;
            for (unsigned k = 0; k < 4; ++k) {
                if (SDF_UNLIKELY((d[k] & 3u) == 0u)) {
                    std::uint32_t m_rem = m[k] << 14;
                    while ((d[k] & 3u) == 0u && dep[k] < 10u) {
                        const std::uint32_t off4 = (m_rem >> 27) & 28u;
                        d[k] = read_unaligned<std::uint32_t>(base + d[k] + off4);
                        m_rem <<= 3;
                        ++dep[k];
                    }
                    if ((d[k] & 3u) == 0u) {
                        exceeded_10 = true;
                    }
                }
            }
            if (SDF_UNLIKELY(exceeded_10)) {
                for (std::size_t k = 0; k < 4; ++k) {
                    out[i + k] = packed_query_impl<true>(domain, base, pts[i + k]);
                }
            } else {
                _mm256_storeu_pd(out + i, eval_4_group(base, d, dep, pxA, pyA, pzA, ixA, iyA, izA));
            }
        }
        i += 4;
    }

    for (; i < count; ++i) {
        out[i] = packed_query_impl<true>(domain, base, pts[i]);
    }
}

inline __m256 load_grid_cell_f32(const float* values, std::size_t idx, std::size_t n,
                                 std::size_t nn) {
    double a0{}, a1{}, b0{}, b1{};
    std::memcpy(&a0, values + idx, 8);
    std::memcpy(&a1, values + idx + n, 8);
    std::memcpy(&b0, values + idx + nn, 8);
    std::memcpy(&b1, values + idx + nn + n, 8);
    const __m128 z0 = _mm_castpd_ps(_mm_set_pd(a1, a0));
    const __m128 z1 = _mm_castpd_ps(_mm_set_pd(b1, b0));
    return _mm256_insertf128_ps(_mm256_castps128_ps256(z0), z1, 1);
}

template <class Accessor>
void grid_query_batch_impl(const Box& domain, std::size_t n, const float* values, Accessor pts,
                           double* out, std::size_t count) {
    if (count == 0) {
        return;
    }
    const __m256d lo_x = _mm256_set1_pd(domain.lo.x);
    const __m256d lo_y = _mm256_set1_pd(domain.lo.y);
    const __m256d lo_z = _mm256_set1_pd(domain.lo.z);
    const __m256d hi_x = _mm256_set1_pd(domain.hi.x);
    const __m256d hi_y = _mm256_set1_pd(domain.hi.y);
    const __m256d hi_z = _mm256_set1_pd(domain.hi.z);
    const double span_x = domain.hi.x - domain.lo.x;
    const double span_y = domain.hi.y - domain.lo.y;
    const double span_z = domain.hi.z - domain.lo.z;
    const __m256d vspan_x = _mm256_set1_pd(span_x);
    const __m256d vspan_y = _mm256_set1_pd(span_y);
    const __m256d vspan_z = _mm256_set1_pd(span_z);
    const bool unit_span = (span_x == 2.0 && span_y == 2.0 && span_z == 2.0);
    const __m256d half = _mm256_set1_pd(0.5);
    const __m256d scale = _mm256_set1_pd(static_cast<double>(n - 1));
    const __m128i max_base = _mm_set1_epi32(static_cast<int>(n - 2));
    const std::size_t nn = n * n;

    std::size_t i = 0;
    for (; i + 4 <= count; i += 4) {
        __m256d px, py, pz;
        load_4_points(pts, i, px, py, pz);
        const __m256d in_x =
            _mm256_and_pd(_mm256_cmp_pd(lo_x, px, _CMP_LE_OQ), _mm256_cmp_pd(px, hi_x, _CMP_LE_OQ));
        const __m256d in_y =
            _mm256_and_pd(_mm256_cmp_pd(lo_y, py, _CMP_LE_OQ), _mm256_cmp_pd(py, hi_y, _CMP_LE_OQ));
        const __m256d in_z =
            _mm256_and_pd(_mm256_cmp_pd(lo_z, pz, _CMP_LE_OQ), _mm256_cmp_pd(pz, hi_z, _CMP_LE_OQ));
        if (SDF_UNLIKELY(_mm256_movemask_pd(_mm256_and_pd(_mm256_and_pd(in_x, in_y), in_z)) !=
                         15)) {
            Vec3 tmp[4] = {pts[i], pts[i + 1], pts[i + 2], pts[i + 3]};
            grid_query_batch_scalar(domain, n, values, tmp, out + i, 4);
            continue;
        }

        __m256d qx, qy, qz;
        if (SDF_LIKELY(unit_span)) {
            qx = _mm256_mul_pd(_mm256_mul_pd(_mm256_sub_pd(px, lo_x), half), scale);
            qy = _mm256_mul_pd(_mm256_mul_pd(_mm256_sub_pd(py, lo_y), half), scale);
            qz = _mm256_mul_pd(_mm256_mul_pd(_mm256_sub_pd(pz, lo_z), half), scale);
        } else {
            qx = _mm256_mul_pd(_mm256_div_pd(_mm256_sub_pd(px, lo_x), vspan_x), scale);
            qy = _mm256_mul_pd(_mm256_div_pd(_mm256_sub_pd(py, lo_y), vspan_y), scale);
            qz = _mm256_mul_pd(_mm256_div_pd(_mm256_sub_pd(pz, lo_z), vspan_z), scale);
        }

        const __m128i bx = _mm_min_epi32(_mm256_cvttpd_epi32(qx), max_base);
        const __m128i by = _mm_min_epi32(_mm256_cvttpd_epi32(qy), max_base);
        const __m128i bz = _mm_min_epi32(_mm256_cvttpd_epi32(qz), max_base);

        const __m256d u = _mm256_sub_pd(qx, _mm256_cvtepi32_pd(bx));
        const __m256d v = _mm256_sub_pd(qy, _mm256_cvtepi32_pd(by));
        const __m256d w = _mm256_sub_pd(qz, _mm256_cvtepi32_pd(bz));

        alignas(16) std::int32_t ax[4], ay[4], az[4];
        _mm_store_si128(reinterpret_cast<__m128i*>(ax), bx);
        _mm_store_si128(reinterpret_cast<__m128i*>(ay), by);
        _mm_store_si128(reinterpret_cast<__m128i*>(az), bz);

        const std::size_t idx0 =
            static_cast<std::size_t>(ax[0]) +
            n * (static_cast<std::size_t>(ay[0]) + n * static_cast<std::size_t>(az[0]));
        const std::size_t idx1 =
            static_cast<std::size_t>(ax[1]) +
            n * (static_cast<std::size_t>(ay[1]) + n * static_cast<std::size_t>(az[1]));
        const std::size_t idx2 =
            static_cast<std::size_t>(ax[2]) +
            n * (static_cast<std::size_t>(ay[2]) + n * static_cast<std::size_t>(az[2]));
        const std::size_t idx3 =
            static_cast<std::size_t>(ax[3]) +
            n * (static_cast<std::size_t>(ay[3]) + n * static_cast<std::size_t>(az[3]));

        const __m256 f0 = load_grid_cell_f32(values, idx0, n, nn);
        const __m256 f1 = load_grid_cell_f32(values, idx1, n, nn);
        const __m256 f2 = load_grid_cell_f32(values, idx2, n, nn);
        const __m256 f3 = load_grid_cell_f32(values, idx3, n, nn);

        _mm256_storeu_pd(out + i, trilinear_4wide(f0, f1, f2, f3, u, v, w));
    }

    for (; i < count; ++i) {
        const Vec3 p = pts[i];
        grid_query_batch_scalar(domain, n, values, &p, out + i, 1);
    }
}
} // namespace

double packed_query_avx2_fma(const Box& domain, const unsigned char* base, const Vec3& p) {
    return packed_query_impl<false>(domain, base, p);
}

double packed_query_avx2_fma_bmi2(const Box& domain, const unsigned char* base, const Vec3& p) {
    return packed_query_impl<true>(domain, base, p);
}

void packed_query_batch_avx2(const Box& domain, const unsigned char* base, const Vec3* points,
                             double* out, std::size_t count) {
    packed_query_batch_impl(domain, base, Vec3PtrAccessor{points}, out, count);
}

void packed_query_batch_samples_avx2(const Box& domain, const unsigned char* base,
                                     const Sample* samples, double* out, std::size_t count) {
    packed_query_batch_impl(domain, base, SamplePtrAccessor{samples}, out, count);
}

void grid_query_batch_avx2(const Box& domain, std::size_t n, const float* values,
                           const Vec3* points, double* out, std::size_t count) {
    grid_query_batch_impl(domain, n, values, Vec3PtrAccessor{points}, out, count);
}

void grid_query_batch_samples_avx2(const Box& domain, std::size_t n, const float* values,
                                   const Sample* samples, double* out, std::size_t count) {
    grid_query_batch_impl(domain, n, values, SamplePtrAccessor{samples}, out, count);
}
#else
double packed_query_avx2_fma(const Box& domain, const unsigned char* base, const Vec3& p) {
    return packed_query_scalar(domain, base, p);
}

double packed_query_avx2_fma_bmi2(const Box& domain, const unsigned char* base, const Vec3& p) {
    return packed_query_scalar(domain, base, p);
}

void packed_query_batch_avx2(const Box& domain, const unsigned char* base, const Vec3* points,
                             double* out, std::size_t count) {
    packed_query_batch_scalar(domain, base, points, out, count);
}

void packed_query_batch_samples_avx2(const Box& domain, const unsigned char* base,
                                     const Sample* samples, double* out, std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
        out[i] = packed_query_scalar(domain, base, samples[i].point);
    }
}

void grid_query_batch_avx2(const Box& domain, std::size_t n, const float* values,
                           const Vec3* points, double* out, std::size_t count) {
    grid_query_batch_scalar(domain, n, values, points, out, count);
}

void grid_query_batch_samples_avx2(const Box& domain, std::size_t n, const float* values,
                                   const Sample* samples, double* out, std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
        grid_query_batch_scalar(domain, n, values, &samples[i].point, out + i, 1);
    }
}
#endif
} // namespace sdf::detail
