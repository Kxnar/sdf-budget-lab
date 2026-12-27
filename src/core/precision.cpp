#include "sdf/precision.hpp"
#include <cstring>
#include <limits>
#ifndef SDF_USE_SSE2
#if defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#define SDF_USE_SSE2 1
#else
#define SDF_USE_SSE2 0
#endif
#endif
#if SDF_USE_SSE2
#include <emmintrin.h>
#endif
#ifndef SDF_USE_AVX2_DISPATCH
#if SDF_USE_SSE2 && defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define SDF_USE_AVX2_DISPATCH 1
#else
#define SDF_USE_AVX2_DISPATCH 0
#endif
#endif
#if SDF_USE_AVX2_DISPATCH
#include <immintrin.h>
#endif

namespace sdf {
namespace {
template <class T> T read(const unsigned char* p) {
    T x;
    std::memcpy(&x, p, sizeof(x));
    return x;
}

template <class T> void write(unsigned char* p, T x) {
    std::memcpy(p, &x, sizeof(x));
}

bool valid_children(std::size_t parent, std::size_t first, std::size_t count) {
    return first > parent && first <= count && count - first >= 8;
}

std::size_t payload(Encoding e) {
    if (e == Encoding::f32) {
        return 32;
    }
    if (e == Encoding::q16) {
        return 24;
    }
    if (e == Encoding::q8) {
        return 16;
    }
    throw std::invalid_argument("Invalid leaf encoding");
}

#if SDF_USE_SSE2
inline __m128d decode_pair_sse2(__m128d voff, __m128d vscale, __m128i q) {
    const __m128d val = _mm_add_pd(voff, _mm_mul_pd(vscale, _mm_cvtepi32_pd(q)));
    return _mm_cvtps_pd(_mm_cvtpd_ps(val));
}

inline __m128 decode_quad_ps_sse2(__m128d voff, __m128d vscale, __m128i q) {
    const __m128 lo = _mm_cvtpd_ps(_mm_add_pd(voff, _mm_mul_pd(vscale, _mm_cvtepi32_pd(q))));
    const __m128 hi =
        _mm_cvtpd_ps(_mm_add_pd(voff, _mm_mul_pd(vscale, _mm_cvtepi32_pd(_mm_srli_si128(q, 8)))));
    return _mm_movelh_ps(lo, hi);
}
#endif

#if SDF_USE_AVX2_DISPATCH
[[noreturn]] void throw_query_out_of_range() {
    throw std::out_of_range("Query outside packed domain");
}

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#define SDF_AVX2_FMA_ATTR __attribute__((target("avx2,fma"), noinline))
#else
#define SDF_AVX2_FMA_ATTR __attribute__((target("avx2,fma"), optimize("fp-contract=off"), noinline))
#endif

SDF_AVX2_FMA_ATTR double query_avx2_fma(const Box& domain, const unsigned char* base,
                                        bool unit_prefix, double px, double py, double pz) {
    const __m256d pv = _mm256_setr_pd(px, py, pz, 0.0);
    const __m256d half_const = _mm256_set1_pd(0.5);
    std::uint32_t descriptor;
    __m256d uvw;
    if (__builtin_expect(unit_prefix, 1)) {
        const auto abs_p = _mm256_andnot_pd(_mm256_set1_pd(-0.0), pv);
        const auto in = _mm256_cmp_pd(abs_p, _mm256_set1_pd(1.0), _CMP_LE_OQ);
        if (__builtin_expect(_mm256_movemask_pd(in) != 15, 0)) {
            throw_query_out_of_range();
        }

        // The root points to byte four and all eight children are branches.
        // Compute the first two octants without waiting for either descriptor.
        const auto mask0 = _mm256_cmp_pd(_mm256_setzero_pd(), pv, _CMP_LE_OQ);
        const unsigned oct0 = static_cast<unsigned>(_mm256_movemask_pd(mask0)) & 7u;
        __m256d lo = _mm256_andnot_pd(mask0, _mm256_set1_pd(-1.0));
        const auto mid1 = _mm256_add_pd(lo, half_const);
        const auto mask1 = _mm256_cmp_pd(mid1, pv, _CMP_LE_OQ);
        const unsigned oct1 = static_cast<unsigned>(_mm256_movemask_pd(mask1)) & 7u;
        lo = _mm256_blendv_pd(lo, mid1, mask1);
        const auto first = read<std::uint32_t>(base + 4u + 4u * oct0);
        descriptor = read<std::uint32_t>(base + first + 4u * oct1);

        __m256d inv_width = _mm256_set1_pd(2.0);
        __m256d step = _mm256_set1_pd(0.25);
        while ((descriptor & 3u) == 0u) {
            const __m256d mid = _mm256_add_pd(lo, step);
            const __m256d mask = _mm256_cmp_pd(mid, pv, _CMP_LE_OQ);
            const unsigned oct = static_cast<unsigned>(_mm256_movemask_pd(mask)) & 7u;
            lo = _mm256_blendv_pd(lo, mid, mask);
            step = _mm256_mul_pd(step, half_const);
            inv_width = _mm256_add_pd(inv_width, inv_width);
            descriptor = read<std::uint32_t>(base + (descriptor + 4u * oct));
        }
        uvw = _mm256_mul_pd(_mm256_sub_pd(pv, lo), inv_width);
    } else {
        __m256d lo = _mm256_setr_pd(domain.lo.x, domain.lo.y, domain.lo.z, 0.0);
        __m256d hi = _mm256_setr_pd(domain.hi.x, domain.hi.y, domain.hi.z, 1.0);
        const __m256d in =
            _mm256_and_pd(_mm256_cmp_pd(lo, pv, _CMP_LE_OQ), _mm256_cmp_pd(pv, hi, _CMP_LE_OQ));
        if (__builtin_expect((_mm256_movemask_pd(in) & 7) != 7, 0)) {
            throw_query_out_of_range();
        }
        descriptor = read<std::uint32_t>(base);
        while ((descriptor & 3u) == 0u) {
            const __m256d mid = _mm256_mul_pd(_mm256_add_pd(lo, hi), half_const);
            const __m256d mask = _mm256_cmp_pd(mid, pv, _CMP_LE_OQ);
            const unsigned oct = static_cast<unsigned>(_mm256_movemask_pd(mask)) & 7u;
            lo = _mm256_blendv_pd(lo, mid, mask);
            hi = _mm256_blendv_pd(mid, hi, mask);
            descriptor = read<std::uint32_t>(base + (descriptor + 4u * oct));
        }
        uvw = _mm256_div_pd(_mm256_sub_pd(pv, lo), _mm256_sub_pd(hi, lo));
    }

    const unsigned char* const leaf = base + (descriptor & ~3u);
    const unsigned tag = descriptor & 3u;
    __m256d d03, d47;
    if (__builtin_expect(tag == static_cast<unsigned>(Encoding::q8), 1)) {
        // When offset and scale are normal floats with biased exponents 64..191
        // and exponent difference in [-20, +28], offset + scale * q fits within 53 bits,
        // so double addition has zero rounding error and fmaf(scale, float(q), offset)
        // is bit-identical to static_cast<float>(double(offset) + double(scale) * q).
        const std::uint64_t meta64 = read<std::uint64_t>(leaf);
        const std::uint32_t off_exp = static_cast<std::uint32_t>(meta64 >> 23) & 0xFFu;
        const std::uint32_t scl_exp = static_cast<std::uint32_t>(meta64 >> 55) & 0xFFu;
        const bool in_range =
            (((off_exp - 64u) | (scl_exp - 64u)) < 128u) && ((off_exp - scl_exp + 20u) <= 48u);
        if (__builtin_expect(in_range, 1)) {
            std::uint64_t raw_q8{};
            std::memcpy(&raw_q8, leaf + 8, sizeof(raw_q8));
            const __m256 q_f32 = _mm256_cvtepi32_ps(
                _mm256_cvtepu8_epi32(_mm_cvtsi64_si128(static_cast<long long>(raw_q8))));
            const __m256 voff_f = _mm256_set1_ps(read<float>(leaf));
            const __m256 vscale_f = _mm256_set1_ps(read<float>(leaf + 4));
            const __m256 c_f32 = _mm256_fmadd_ps(vscale_f, q_f32, voff_f);
            d03 = _mm256_cvtps_pd(_mm256_castps256_ps128(c_f32));
            d47 = _mm256_cvtps_pd(_mm256_extractf128_ps(c_f32, 1));
        } else {
            const __m256d voff = _mm256_set1_pd(static_cast<double>(read<float>(leaf)));
            const __m256d vscale = _mm256_set1_pd(static_cast<double>(read<float>(leaf + 4)));
            std::uint32_t q_lo{}, q_hi{};
            std::memcpy(&q_lo, leaf + 8, sizeof(q_lo));
            std::memcpy(&q_hi, leaf + 12, sizeof(q_hi));
            const __m256d q03 =
                _mm256_cvtepi32_pd(_mm_cvtepu8_epi32(_mm_cvtsi32_si128(static_cast<int>(q_lo))));
            const __m256d q47 =
                _mm256_cvtepi32_pd(_mm_cvtepu8_epi32(_mm_cvtsi32_si128(static_cast<int>(q_hi))));
            d03 = _mm256_cvtps_pd(_mm256_cvtpd_ps(_mm256_fmadd_pd(vscale, q03, voff)));
            d47 = _mm256_cvtps_pd(_mm256_cvtpd_ps(_mm256_fmadd_pd(vscale, q47, voff)));
        }
    } else if (tag == static_cast<unsigned>(Encoding::f32)) {
        __m128 f03, f47;
        std::memcpy(&f03, leaf, 16);
        std::memcpy(&f47, leaf + 16, 16);
        d03 = _mm256_cvtps_pd(f03);
        d47 = _mm256_cvtps_pd(f47);
    } else {
        const std::uint64_t meta64 = read<std::uint64_t>(leaf);
        const std::uint32_t off_exp = static_cast<std::uint32_t>(meta64 >> 23) & 0xFFu;
        const std::uint32_t scl_exp = static_cast<std::uint32_t>(meta64 >> 55) & 0xFFu;
        const bool in_range =
            (((off_exp - 64u) | (scl_exp - 64u)) < 128u) && ((off_exp - scl_exp + 12u) <= 40u);
        if (__builtin_expect(in_range, 1)) {
            __m128i w;
            std::memcpy(&w, leaf + 8, 16);
            const __m256 q_f32 = _mm256_cvtepi32_ps(_mm256_cvtepu16_epi32(w));
            const __m256 voff_f = _mm256_set1_ps(read<float>(leaf));
            const __m256 vscale_f = _mm256_set1_ps(read<float>(leaf + 4));
            const __m256 c_f32 = _mm256_fmadd_ps(vscale_f, q_f32, voff_f);
            d03 = _mm256_cvtps_pd(_mm256_castps256_ps128(c_f32));
            d47 = _mm256_cvtps_pd(_mm256_extractf128_ps(c_f32, 1));
        } else {
            const __m256d voff = _mm256_set1_pd(static_cast<double>(read<float>(leaf)));
            const __m256d vscale = _mm256_set1_pd(static_cast<double>(read<float>(leaf + 4)));
            std::uint64_t q_lo{}, q_hi{};
            std::memcpy(&q_lo, leaf + 8, sizeof(q_lo));
            std::memcpy(&q_hi, leaf + 16, sizeof(q_hi));
            const __m256d q03 = _mm256_cvtepi32_pd(
                _mm_cvtepu16_epi32(_mm_cvtsi64_si128(static_cast<long long>(q_lo))));
            const __m256d q47 = _mm256_cvtepi32_pd(
                _mm_cvtepu16_epi32(_mm_cvtsi64_si128(static_cast<long long>(q_hi))));
            d03 = _mm256_cvtps_pd(_mm256_cvtpd_ps(_mm256_fmadd_pd(vscale, q03, voff)));
            d47 = _mm256_cvtps_pd(_mm256_cvtpd_ps(_mm256_fmadd_pd(vscale, q47, voff)));
        }
    }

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

bool detect_avx2_fma() {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") != 0 && __builtin_cpu_supports("fma") != 0;
}

const bool kHasAvx2Fma = detect_avx2_fma();
#endif

Corners decode(const unsigned char* p, Encoding e) {
    Corners v;
    if (e == Encoding::f32) {
        std::memcpy(v.data(), p, 32);
    } else if (e == Encoding::q8) {
#if SDF_USE_SSE2
        const __m128d voff = _mm_set1_pd(static_cast<double>(read<float>(p)));
        const __m128d vscale = _mm_set1_pd(static_cast<double>(read<float>(p + 4)));
        __m128i codes = _mm_setzero_si128();
        std::memcpy(&codes, p + 8, 8);
        const __m128i zero = _mm_setzero_si128();
        const __m128i words = _mm_unpacklo_epi8(codes, zero);
        const __m128 f03 = decode_quad_ps_sse2(voff, vscale, _mm_unpacklo_epi16(words, zero));
        const __m128 f47 = decode_quad_ps_sse2(voff, vscale, _mm_unpackhi_epi16(words, zero));
        std::memcpy(v.data(), &f03, 16);
        std::memcpy(v.data() + 4, &f47, 16);
#else
        const double offset = read<float>(p), scale = read<float>(p + 4);
        for (unsigned i = 0; i < 8; ++i) {
            v[i] = static_cast<float>(offset + scale * p[8 + i]);
        }
#endif
    } else {
#if SDF_USE_SSE2
        const __m128d voff = _mm_set1_pd(static_cast<double>(read<float>(p)));
        const __m128d vscale = _mm_set1_pd(static_cast<double>(read<float>(p + 4)));
        __m128i words;
        std::memcpy(&words, p + 8, 16);
        const __m128i zero = _mm_setzero_si128();
        const __m128 f03 = decode_quad_ps_sse2(voff, vscale, _mm_unpacklo_epi16(words, zero));
        const __m128 f47 = decode_quad_ps_sse2(voff, vscale, _mm_unpackhi_epi16(words, zero));
        std::memcpy(v.data(), &f03, 16);
        std::memcpy(v.data() + 4, &f47, 16);
#else
        const double offset = read<float>(p), scale = read<float>(p + 4);
        for (unsigned i = 0; i < 8; ++i) {
            v[i] = static_cast<float>(offset + scale * read<std::uint16_t>(p + 8 + 2 * i));
        }
#endif
    }
    return v;
}
} // namespace

std::size_t EncodedCorners::payload_bytes() const {
    return payload(encoding);
}

Corners EncodedCorners::decode() const {
    return sdf::decode(data.data(), encoding);
}

EncodedCorners encode_corners(const Corners& v, Encoding e) {
    EncodedCorners out;
    out.encoding = e;
    payload(e);
    for (float x : v) {
        if (!std::isfinite(x)) {
            throw std::invalid_argument("Nonfinite corner");
        }
    }
    if (e == Encoding::f32) {
        std::memcpy(out.data.data(), v.data(), 32);
        return out;
    }
    const auto limits = std::minmax_element(v.begin(), v.end());
    const float offset = *limits.first;
    const double maxq = e == Encoding::q16 ? 65535. : 255.;
    const float scale = static_cast<float>((double(*limits.second) - offset) / maxq);
    write(out.data.data(), offset);
    write(out.data.data() + 4, scale);
    for (unsigned i = 0; i < 8; ++i) {
        const auto q = static_cast<unsigned>(
            scale > 0 ? std::clamp(std::round((double(v[i]) - offset) / scale), 0., maxq) : 0.);
        if (e == Encoding::q16) {
            write(out.data.data() + 8 + 2 * i, static_cast<std::uint16_t>(q));
        } else {
            out.data[8 + i] = static_cast<unsigned char>(q);
        }
    }
    for (float x : out.decode()) {
        if (!std::isfinite(x)) {
            throw std::invalid_argument("Quantized corner overflow");
        }
    }
    return out;
}

PrecisionTree::PrecisionTree(const Distance& oracle, const Samples& fit, unsigned depth, Box box,
                             CornerEvaluation evaluation)
    : spatial(oracle, fit, depth, box, evaluation), nodes(spatial.nodes.size()) {
    for (std::size_t v = 0; v < nodes.size(); ++v) {
        for (unsigned e = 0; e < 3; ++e) {
            nodes[v].corners[e] =
                encode_corners(spatial.nodes[v].field.values, static_cast<Encoding>(e + 1));
        }
    }
    // Same points, routing, decoded arithmetic and normalization for every option.
    std::vector<std::array<Corners, 3>> decoded(nodes.size());
    for (std::size_t v = 0; v < nodes.size(); ++v) {
        for (unsigned e = 0; e < 3; ++e) {
            decoded[v][e] = nodes[v].corners[e].decode();
        }
    }
    for (const auto& s : fit) {
        std::size_t v = 0;
        Box b = box;
        for (;;) {
            for (unsigned e = 0; e < 3; ++e) {
                const double error =
                    (interpolate(decoded[v][e], b, s.point) - s.distance) / box.scale();
                nodes[v].loss[e] += error * error;
                if (!std::isfinite(nodes[v].loss[e])) {
                    throw std::invalid_argument("Precision loss overflow");
                }
            }
            const auto first = spatial.nodes[v].field.first_child;
            if (!first) {
                break;
            }
            const auto c = b.octant(s.point);
            v = first + c;
            b = b.child(c);
        }
    }
}

std::vector<RefinementCandidate> PrecisionTree::refine_depth_seven(const Distance& oracle,
                                                                   const Samples& ranking,
                                                                   std::size_t max_parents) {
    if (nodes.empty() || nodes.size() != spatial.nodes.size() || max_parents > 32768 ||
        ranking.empty()) {
        throw std::invalid_argument("Invalid depth-seven ranking request");
    }
    std::vector<RefinementCandidate> terminal;
    std::vector<std::size_t> index(nodes.size(), std::numeric_limits<std::size_t>::max());
    std::function<void(std::size_t, Box, unsigned)> collect = [&](std::size_t v, Box b,
                                                                  unsigned d) {
        auto first = spatial.nodes[v].field.first_child;
        if (first) {
            if (!valid_children(v, first, nodes.size())) {
                throw std::invalid_argument("Invalid child range");
            }
            if (d >= 6) {
                throw std::invalid_argument(
                    "Expected maximum depth six before depth-seven refinement");
            }
            for (unsigned c = 0; c < 8; ++c) {
                collect(first + c, b.child(c), d + 1);
            }
        } else if (d == 6) {
            index[v] = terminal.size();
            terminal.push_back({v, 0, b, 0});
        }
    };
    collect(0, spatial.domain, 0);
    for (auto s : ranking) {
        if (!spatial.domain.contains(s.point) || !std::isfinite(s.distance)) {
            throw std::invalid_argument("Invalid depth-seven ranking sample");
        }
        std::size_t v = 0;
        Box b = spatial.domain;
        while (spatial.nodes[v].field.first_child) {
            auto c = b.octant(s.point);
            v = spatial.nodes[v].field.first_child + c;
            b = b.child(c);
        }
        auto ix = index[v];
        if (ix != std::numeric_limits<std::size_t>::max()) {
            auto& r = terminal[ix];
            ++r.fitting_count;
            double e = (interpolate(nodes[v].corners[2].decode(), b, s.point) - s.distance) /
                       spatial.domain.scale();
            r.q8_loss += e * e;
        }
    }
    terminal.erase(std::remove_if(terminal.begin(), terminal.end(),
                                  [](auto r) { return !r.fitting_count || r.q8_loss <= 0; }),
                   terminal.end());
    std::sort(terminal.begin(), terminal.end(), [](auto a, auto b) {
        return a.q8_loss > b.q8_loss || (a.q8_loss == b.q8_loss && a.node < b.node);
    });
    if (terminal.size() > max_parents) {
        terminal.resize(max_parents);
    }
    for (auto r : terminal) {
        auto first = static_cast<std::uint32_t>(nodes.size());
        spatial.nodes[r.node].field.first_child = first;
        spatial.nodes.resize(nodes.size() + 8);
        nodes.resize(nodes.size() + 8);
        for (unsigned c = 0; c < 8; ++c) {
            auto b = r.box.child(c);
            auto& sn = spatial.nodes[first + c];
            for (unsigned i = 0; i < 8; ++i) {
                double v = oracle(b.corner(i));
                ++spatial.oracle_calls;
                ++spatial.physical_oracle_calls;
                if (!std::isfinite(v)) {
                    throw std::invalid_argument("Invalid depth-seven corner");
                }
                sn.field.values[i] = float(v);
            }
            for (unsigned e = 0; e < 3; ++e) {
                nodes[first + c].corners[e] =
                    encode_corners(sn.field.values, static_cast<Encoding>(e + 1));
            }
        }
    }
    return terminal;
}

std::vector<RefinementCandidate> PrecisionTree::refine_depth_six(const Distance& oracle,
                                                                 const Samples& fit,
                                                                 std::size_t max_parents) {
    if (nodes.size() != 37449 || spatial.nodes.size() != nodes.size() ||
        fit.size() != spatial.sample_count || max_parents > 32768) {
        throw std::invalid_argument(
            "Selective refinement requires full depth five and original fitting pool");
    }
    std::vector<std::vector<std::size_t>> ids(nodes.size());
    for (std::size_t i = 0; i < fit.size(); ++i) {
        if (!spatial.domain.contains(fit[i].point) || !std::isfinite(fit[i].distance)) {
            throw std::invalid_argument("Invalid refinement fitting sample");
        }
        std::size_t v = 0;
        Box b = spatial.domain;
        for (unsigned d = 0; d < 5; ++d) {
            const auto first = spatial.nodes[v].field.first_child;
            if (!valid_children(v, first, nodes.size())) {
                throw std::invalid_argument("Expected full depth-five tree");
            }
            const auto c = b.octant(fit[i].point);
            v = first + c;
            b = b.child(c);
        }
        if (spatial.nodes[v].field.first_child) {
            throw std::invalid_argument("Already refined");
        }
        ids[v].push_back(i);
    }
    std::vector<RefinementCandidate> ranked;
    std::function<void(std::size_t, Box, unsigned)> collect = [&](std::size_t v, Box b,
                                                                  unsigned d) {
        const auto first = spatial.nodes[v].field.first_child;
        if (d == 5) {
            if (first) {
                throw std::invalid_argument("Already refined");
            }
            if (!ids[v].empty() && nodes[v].loss[2] > 0) {
                ranked.push_back({v, ids[v].size(), b, nodes[v].loss[2]});
            }
        } else {
            if (!valid_children(v, first, nodes.size())) {
                throw std::invalid_argument("Expected full depth-five tree");
            }
            for (unsigned c = 0; c < 8; ++c) {
                collect(first + c, b.child(c), d + 1);
            }
        }
    };
    collect(0, spatial.domain, 0);
    std::sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) {
        return a.q8_loss > b.q8_loss || (a.q8_loss == b.q8_loss && a.node < b.node);
    });
    if (ranked.size() > max_parents) {
        ranked.resize(max_parents);
    }
    for (const auto& r : ranked) {
        const auto first = static_cast<std::uint32_t>(nodes.size());
        spatial.nodes[r.node].field.first_child = first;
        spatial.nodes.resize(nodes.size() + 8);
        nodes.resize(nodes.size() + 8);
        for (unsigned c = 0; c < 8; ++c) {
            const Box b = r.box.child(c);
            auto& sn = spatial.nodes[first + c];
            auto& pn = nodes[first + c];
            for (unsigned corner = 0; corner < 8; ++corner) {
                const double value = oracle(b.corner(corner));
                ++spatial.oracle_calls;
                ++spatial.physical_oracle_calls;
                if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<float>::max()) {
                    throw std::invalid_argument("Invalid refinement corner");
                }
                sn.field.values[corner] = static_cast<float>(value);
            }
            for (unsigned e = 0; e < 3; ++e) {
                pn.corners[e] = encode_corners(sn.field.values, static_cast<Encoding>(e + 1));
                const auto decoded = pn.corners[e].decode();
                for (auto i : ids[r.node]) {
                    if (r.box.octant(fit[i].point) == c) {
                        const double err =
                            (interpolate(decoded, b, fit[i].point) - fit[i].distance) /
                            spatial.domain.scale();
                        pn.loss[e] += err * err;
                    }
                }
                if (!std::isfinite(pn.loss[e])) {
                    throw std::invalid_argument("Refinement loss overflow");
                }
            }
            sn.loss = pn.loss[0];
        }
    }
    return ranked;
}

PrecisionDP::PrecisionDP(const PrecisionTree& t, std::size_t max_bytes, Encoding fixed)
    : tree_(t), budget_(max_bytes), tables_(t.nodes.size()) {
    if (t.nodes.empty() || t.nodes.size() != t.spatial.nodes.size() || unsigned(fixed) > 3 ||
        max_bytes < sizeof(PackedField) + 20 ||
        max_bytes >= std::numeric_limits<std::uint32_t>::max()) {
        throw std::invalid_argument("Invalid precision DP input/budget");
    }
    const auto cap = (max_bytes - sizeof(PackedField)) / 4;
    auto prune = [](std::vector<State>& dense) {
        std::vector<State> result;
        double best = std::numeric_limits<double>::infinity();
        for (auto& s : dense) {
            if (s.loss < best) {
                best = s.loss;
                result.push_back(std::move(s));
            }
        }
        return result;
    };
    for (std::size_t v = t.nodes.size(); v-- > 0;) {
        std::vector<State> options;
        for (unsigned e = 1; e <= 3; ++e) {
            if (fixed == Encoding::branch || unsigned(fixed) == e) {
                const auto cost = (4 + payload(static_cast<Encoding>(e))) / 4;
                const double loss = t.nodes[v].loss[e - 1];
                if (!std::isfinite(loss) || loss < 0) {
                    throw std::invalid_argument("Invalid option loss");
                }
                if (cost <= cap) {
                    options.push_back({cost, loss, static_cast<Encoding>(e), {}});
                }
            }
        }
        const auto first = t.spatial.nodes[v].field.first_child;
        if (first) {
            if (!valid_children(v, first, t.nodes.size())) {
                throw std::invalid_argument("Invalid candidate ordering");
            }
            std::vector<State> previous{{1, 0, Encoding::branch, {}}};
            for (unsigned c = 0; c < 8 && !previous.empty(); ++c) {
                const auto& child = tables_[first + c];
                if (child.empty()) {
                    previous.clear();
                    break;
                }
                const auto limit = std::min(cap, previous.back().units + child.back().units);
                std::vector<State> dense(limit + 1);
                for (std::size_t k = 0; k < dense.size(); ++k) {
                    dense[k].units = k;
                    dense[k].loss = std::numeric_limits<double>::infinity();
                }
                for (const auto& a : previous) {
                    for (std::size_t j = 0; j < child.size(); ++j) {
                        const auto& b = child[j];
                        const auto k = a.units + b.units;
                        if (k > limit) {
                            break;
                        }
                        ++transitions;
                        const double loss = a.loss + b.loss;
                        if (loss < dense[k].loss) {
                            dense[k] = a;
                            dense[k].units = k;
                            dense[k].loss = loss;
                            dense[k].children[c] = j;
                        }
                    }
                }
                previous = prune(dense);
            }
            options.insert(options.end(), previous.begin(), previous.end());
        }
        std::stable_sort(options.begin(), options.end(), [](const State& a, const State& b) {
            return a.units < b.units || (a.units == b.units && a.loss < b.loss);
        });
        // Same-cost states after the first cannot survive strict loss pruning.
        tables_[v] = prune(options);
        states += tables_[v].size();
    }
    if (tables_[0].empty()) {
        throw std::invalid_argument("Budget cannot fit requested encoding");
    }
}

PrecisionAllocation PrecisionDP::allocate(std::size_t bytes) const {
    if (bytes > budget_ || bytes < sizeof(PackedField)) {
        throw std::invalid_argument("Budget outside DP range");
    }
    const auto cap = (bytes - sizeof(PackedField)) / 4;
    const auto& root = tables_[0];
    auto it = std::upper_bound(root.begin(), root.end(), cap,
                               [](std::size_t x, const State& s) { return x < s.units; });
    if (it == root.begin()) {
        throw std::invalid_argument("Insufficient encoding budget");
    }
    --it;
    PrecisionAllocation result;
    result.choice.resize(tree_.nodes.size(), Encoding::f32);
    result.loss = it->loss;
    result.bytes = sizeof(PackedField) + it->units * 4;
    std::function<void(std::size_t, const State&)> recover = [&](std::size_t v, const State& s) {
        result.choice[v] = s.encoding;
        if (s.encoding != Encoding::branch) {
            ++result.leaves[unsigned(s.encoding) - 1];
            return;
        }
        ++result.branches;
        const auto first = tree_.spatial.nodes[v].field.first_child;
        for (unsigned c = 0; c < 8; ++c) {
            recover(first + c, tables_[first + c][s.children[c]]);
        }
    };
    recover(0, *it);
    return result;
}

PackedField::PackedField(const PrecisionTree& t, const PrecisionAllocation& a)
    : domain_(t.spatial.domain) {
    if (a.choice.size() != t.nodes.size()) {
        throw std::invalid_argument("Precision allocation size mismatch");
    }
    // The DP already computed the exact size. Pack directly into the retained buffer.
    if (t.nodes.empty() || t.nodes.size() != t.spatial.nodes.size() ||
        a.bytes < sizeof(*this) + 4) {
        throw std::invalid_argument("Invalid packed field size");
    }
    const std::size_t size = a.bytes - sizeof(*this);
    if (size >= std::numeric_limits<std::uint32_t>::max() || 1 + (size - 1) / 36 > t.nodes.size()) {
        throw std::invalid_argument("Packed field exceeds tree or offset limits");
    }
    data_ = std::make_unique<unsigned char[]>(size);
    std::size_t next = 4; // Root descriptor.
    auto reserve = [&](std::size_t n) {
        if (n > size - next) {
            throw std::invalid_argument("Allocation byte accounting mismatch");
        }
        const auto pos = next;
        next += n;
        return static_cast<std::uint32_t>(pos);
    };
    std::function<void(std::size_t, std::size_t)> pack = [&](std::size_t v, std::size_t dst) {
        const auto e = a.choice[v];
        if (e == Encoding::branch) {
            const auto first = t.spatial.nodes[v].field.first_child;
            if (!valid_children(v, first, t.nodes.size())) {
                throw std::invalid_argument("Invalid child range");
            }
            const auto pos = reserve(32);
            write(data_.get() + dst, pos);
            for (unsigned c = 0; c < 8; ++c) {
                pack(first + c, pos + 4 * c);
            }
        } else {
            const auto length = payload(e);
            const auto& corners = t.nodes[v].corners[unsigned(e) - 1];
            if (corners.encoding != e) {
                throw std::invalid_argument("Leaf encoding mismatch");
            }
            const auto pos = reserve(length);
            write(data_.get() + dst, pos | unsigned(e));
            std::memcpy(data_.get() + pos, corners.data.data(), length);
        }
    };
    pack(0, 0);
    if (next != size) {
        throw std::invalid_argument("Allocation byte accounting mismatch");
    }
    finish_packing(size);
}

PackedField::PackedField(const Distance& oracle, unsigned depth, Encoding encoding,
                         std::size_t& oracle_calls, Box domain)
    : domain_(domain) {
    domain.validate();
    payload(encoding);
    if (depth > 6) {
        throw std::invalid_argument("Full diagnostic depth must be <=6");
    }
    const std::size_t leaves = std::size_t(1) << (3 * depth), branches = (leaves - 1) / 7;
    const std::size_t size = 4 * branches + (4 + payload(encoding)) * leaves;
    data_ = std::make_unique<unsigned char[]>(size);
    std::size_t next = 4;
    oracle_calls = 0;
    std::function<void(std::size_t, Box, unsigned)> build = [&](std::size_t dst, Box b,
                                                                unsigned d) {
        const auto pos = next;
        if (d < depth) {
            next += 32;
            write(data_.get() + dst, static_cast<std::uint32_t>(pos));
            for (unsigned c = 0; c < 8; ++c) {
                build(pos + 4 * c, b.child(c), d + 1);
            }
        } else {
            Corners values;
            for (unsigned c = 0; c < 8; ++c) {
                const double value = oracle(b.corner(c));
                ++oracle_calls;
                if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<float>::max()) {
                    throw std::invalid_argument("Invalid full-field corner");
                }
                values[c] = static_cast<float>(value);
            }
            const auto encoded = encode_corners(values, encoding);
            next += encoded.payload_bytes();
            write(data_.get() + dst, static_cast<std::uint32_t>(pos) | unsigned(encoding));
            std::memcpy(data_.get() + pos, encoded.data.data(), encoded.payload_bytes());
        }
    };
    build(0, domain, 0);
    if (next != size) {
        throw std::logic_error("Full-field size mismatch");
    }
    finish_packing(size);
}

void PackedField::finish_packing(std::size_t size) {
    size_and_flags_ = size;
    if (domain_.lo.x != -1 || domain_.lo.y != -1 || domain_.lo.z != -1 || domain_.hi.x != 1 ||
        domain_.hi.y != 1 || domain_.hi.z != 1 || read<std::uint32_t>(data_.get()) != 4u) {
        return;
    }
    for (unsigned oct = 0; oct < 8; ++oct) {
        if (read<std::uint32_t>(data_.get() + 4u + 4u * oct) & 3u) {
            return;
        }
    }
    size_and_flags_ |= unit_prefix;
}

double PackedField::query_xyz(double x, double y, double z) const {
#if SDF_USE_AVX2_DISPATCH
    if (__builtin_expect(kHasAvx2Fma, 1)) {
        return query_avx2_fma(domain_, data_.get(), (size_and_flags_ & unit_prefix) != 0, x, y, z);
    }
#endif
#if SDF_USE_SSE2
    const __m128d p_xy = _mm_set_pd(y, x);
    __m128d lo_xy = _mm_set_pd(domain_.lo.y, domain_.lo.x);
    __m128d hi_xy = _mm_set_pd(domain_.hi.y, domain_.hi.x);
    double lo_z = domain_.lo.z, hi_z = domain_.hi.z;
    const __m128d in_xy = _mm_and_pd(_mm_cmple_pd(lo_xy, p_xy), _mm_cmple_pd(p_xy, hi_xy));
    if (_mm_movemask_pd(in_xy) != 3 || !(z >= lo_z && z <= hi_z)) {
        throw std::out_of_range("Query outside packed domain");
    }
    const __m128d half = _mm_set1_pd(0.5);
    const unsigned char* const base = data_.get();
    std::uint32_t descriptor = read<std::uint32_t>(base);
    while ((descriptor & 3u) == 0u) {
        const __m128d mid_xy = _mm_mul_pd(_mm_add_pd(lo_xy, hi_xy), half);
        const __m128d mask_xy = _mm_cmple_pd(mid_xy, p_xy);
        const double mid_z = (lo_z + hi_z) * 0.5;
        const bool upper_z = z >= mid_z;
        const unsigned oct =
            static_cast<unsigned>(_mm_movemask_pd(mask_xy)) | (static_cast<unsigned>(upper_z) << 2);
        lo_xy = _mm_or_pd(_mm_and_pd(mask_xy, mid_xy), _mm_andnot_pd(mask_xy, lo_xy));
        hi_xy = _mm_or_pd(_mm_and_pd(mask_xy, hi_xy), _mm_andnot_pd(mask_xy, mid_xy));
        lo_z = upper_z ? mid_z : lo_z;
        hi_z = upper_z ? hi_z : mid_z;
        descriptor = read<std::uint32_t>(base + (descriptor + 4u * oct));
    }

    const __m128d uv = _mm_div_pd(_mm_sub_pd(p_xy, lo_xy), _mm_sub_pd(hi_xy, lo_xy));
    const double w = (z - lo_z) / (hi_z - lo_z);

    const unsigned char* const leaf = base + (descriptor & ~3u);
    const unsigned tag = descriptor & 3u;
    __m128d d01, d23, d45, d67;
    if (tag == static_cast<unsigned>(Encoding::q8)) {
        const __m128d voff = _mm_set1_pd(static_cast<double>(read<float>(leaf)));
        const __m128d vscale = _mm_set1_pd(static_cast<double>(read<float>(leaf + 4)));
        __m128i codes = _mm_setzero_si128();
        std::memcpy(&codes, leaf + 8, 8);
        const __m128i zero = _mm_setzero_si128();
        const __m128i words = _mm_unpacklo_epi8(codes, zero);
        const __m128i lo4 = _mm_unpacklo_epi16(words, zero);
        const __m128i hi4 = _mm_unpackhi_epi16(words, zero);
        d01 = decode_pair_sse2(voff, vscale, lo4);
        d23 = decode_pair_sse2(voff, vscale, _mm_srli_si128(lo4, 8));
        d45 = decode_pair_sse2(voff, vscale, hi4);
        d67 = decode_pair_sse2(voff, vscale, _mm_srli_si128(hi4, 8));
    } else if (tag == static_cast<unsigned>(Encoding::f32)) {
        __m128 f03, f47;
        std::memcpy(&f03, leaf, 16);
        std::memcpy(&f47, leaf + 16, 16);
        d01 = _mm_cvtps_pd(f03);
        d23 = _mm_cvtps_pd(_mm_movehl_ps(f03, f03));
        d45 = _mm_cvtps_pd(f47);
        d67 = _mm_cvtps_pd(_mm_movehl_ps(f47, f47));
    } else {
        const __m128d voff = _mm_set1_pd(static_cast<double>(read<float>(leaf)));
        const __m128d vscale = _mm_set1_pd(static_cast<double>(read<float>(leaf + 4)));
        __m128i words;
        std::memcpy(&words, leaf + 8, 16);
        const __m128i zero = _mm_setzero_si128();
        const __m128i lo4 = _mm_unpacklo_epi16(words, zero);
        const __m128i hi4 = _mm_unpackhi_epi16(words, zero);
        d01 = decode_pair_sse2(voff, vscale, lo4);
        d23 = decode_pair_sse2(voff, vscale, _mm_srli_si128(lo4, 8));
        d45 = decode_pair_sse2(voff, vscale, hi4);
        d67 = decode_pair_sse2(voff, vscale, _mm_srli_si128(hi4, 8));
    }

    const __m128d one_minus_uv = _mm_sub_pd(_mm_set1_pd(1.0), uv);
    const __m128d wx = _mm_unpacklo_pd(one_minus_uv, uv);
    const __m128d wy0 = _mm_unpackhi_pd(one_minus_uv, one_minus_uv);
    const __m128d wy1 = _mm_unpackhi_pd(uv, uv);
    const __m128d wz0 = _mm_set1_pd(1.0 - w);
    const __m128d wz1 = _mm_set1_pd(w);
    const __m128d t01 = _mm_mul_pd(_mm_mul_pd(_mm_mul_pd(d01, wx), wy0), wz0);
    const __m128d t23 = _mm_mul_pd(_mm_mul_pd(_mm_mul_pd(d23, wx), wy1), wz0);
    const __m128d t45 = _mm_mul_pd(_mm_mul_pd(_mm_mul_pd(d45, wx), wy0), wz1);
    const __m128d t67 = _mm_mul_pd(_mm_mul_pd(_mm_mul_pd(d67, wx), wy1), wz1);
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
#else
    const Vec3 p{x, y, z};
    if (!domain_.contains(p)) {
        throw std::out_of_range("Query outside packed domain");
    }
    std::size_t v = 0;
    Box b = domain_;
    for (;;) {
        const auto descriptor = read<std::uint32_t>(data_.get() + v);
        const auto e = static_cast<Encoding>(descriptor & 3u);
        const auto offset = descriptor & ~3u;
        if (e != Encoding::branch) {
            return interpolate(decode(data_.get() + offset, e), b, p);
        }
        v = offset + 4 * b.descend(p);
    }
#endif
}
} // namespace sdf
