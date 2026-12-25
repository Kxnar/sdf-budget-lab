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
#if defined(_MSC_VER) && defined(_M_X64)
#include <immintrin.h>
#include <intrin.h>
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

detail::CpuFeatures detect_cpu_features() {
    detail::CpuFeatures features{};
#if defined(_MSC_VER) && defined(_M_X64)
    int info[4]{};
    __cpuid(info, 0);
    const int max_leaf = info[0];
    if (max_leaf >= 7) {
        __cpuid(info, 1);
        const bool has_fma = (info[2] & (1 << 12)) != 0;
        const bool has_osxsave = (info[2] & (1 << 27)) != 0;
        const bool has_avx = (info[2] & (1 << 28)) != 0;
        if (has_osxsave && has_avx) {
            const unsigned long long xcr0 = _xgetbv(0);
            const bool ymm_enabled = (xcr0 & 0x6ULL) == 0x6ULL;
            if (ymm_enabled) {
                __cpuidex(info, 7, 0);
                const bool has_bmi1 = (info[1] & (1 << 3)) != 0;
                const bool has_avx2 = (info[1] & (1 << 5)) != 0;
                const bool has_bmi2 = (info[1] & (1 << 8)) != 0;
                features.avx2_fma = has_avx2 && has_fma;
                features.bmi2 = has_bmi1 && has_bmi2;
            }
        }
    }
#elif defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    __builtin_cpu_init();
    features.avx2_fma = __builtin_cpu_supports("avx2") != 0 && __builtin_cpu_supports("fma") != 0;
    features.bmi2 = __builtin_cpu_supports("bmi") != 0 && __builtin_cpu_supports("bmi2") != 0;
#endif
    return features;
}

const detail::CpuFeatures kCpuFeatures = detect_cpu_features();
const bool kHasAvx2Dispatch = kCpuFeatures.avx2_fma && kCpuFeatures.bmi2;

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
    if (max_parents > 32768 || ranking.empty()) {
        throw std::invalid_argument("Invalid depth-seven ranking request");
    }
    std::vector<RefinementCandidate> terminal;
    std::vector<std::size_t> index(nodes.size(), std::numeric_limits<std::size_t>::max());
    std::function<void(std::size_t, Box, unsigned)> collect = [&](std::size_t v, Box b,
                                                                  unsigned d) {
        auto first = spatial.nodes[v].field.first_child;
        if (first) {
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
            if (!first || first + 7 >= nodes.size()) {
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
            if (!first || first + 7 >= nodes.size()) {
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
            if (first <= v || first + 7 >= t.nodes.size()) {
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
    size_ = a.bytes - sizeof(*this);
    if (size_ >= std::numeric_limits<std::uint32_t>::max() ||
        1 + (size_ - 1) / 36 > t.nodes.size()) {
        throw std::invalid_argument("Packed field exceeds tree or offset limits");
    }
    data_ = std::make_unique<unsigned char[]>(size_);
    std::size_t next = 4; // Root descriptor.
    auto reserve = [&](std::size_t n) {
        if (n > size_ - next) {
            throw std::invalid_argument("Allocation byte accounting mismatch");
        }
        const auto pos = next;
        next += n;
        return static_cast<std::uint32_t>(pos);
    };

    // BFS / level-order layout: pack all branch descriptor blocks contiguously first
    // (root at 0, level 1 at 4, level 2 next, ...), followed by all leaf payloads.
    struct Pending {
        std::size_t node;
        std::size_t dst;
    };

    std::vector<Pending> queue;
    std::vector<Pending> leaves;
    queue.push_back({0, 0});
    for (std::size_t head = 0; head < queue.size(); ++head) {
        const auto [v, dst] = queue[head];
        const auto e = a.choice[v];
        if (e == Encoding::branch) {
            const auto first = t.spatial.nodes[v].field.first_child;
            if (first <= v || first > t.nodes.size() || t.nodes.size() - first < 8) {
                throw std::invalid_argument("Invalid child range");
            }
            const auto pos = reserve(32);
            write(data_.get() + dst, pos);
            for (unsigned c = 0; c < 8; ++c) {
                queue.push_back({first + c, pos + 4 * c});
            }
        } else {
            leaves.push_back({v, dst});
        }
    }
    for (const auto& [v, dst] : leaves) {
        const auto e = a.choice[v];
        const auto length = payload(e);
        const auto& corners = t.nodes[v].corners[unsigned(e) - 1];
        if (corners.encoding != e) {
            throw std::invalid_argument("Leaf encoding mismatch");
        }
        const auto pos = reserve(length);
        write(data_.get() + dst, pos | unsigned(e));
        std::memcpy(data_.get() + pos, corners.data.data(), length);
    }
    if (next != size_) {
        throw std::invalid_argument("Allocation byte accounting mismatch");
    }
}

PackedField::PackedField(const Distance& oracle, unsigned depth, Encoding encoding,
                         std::size_t& oracle_calls, Box domain)
    : domain_(domain) {
    domain.validate();
    payload(encoding);
    if (depth > 6) {
        throw std::invalid_argument("Full diagnostic depth must be <=6");
    }
    const std::size_t leaf_count = std::size_t(1) << (3 * depth), branches = (leaf_count - 1) / 7;
    size_ = 4 * branches + (4 + payload(encoding)) * leaf_count;
    data_ = std::make_unique<unsigned char[]>(size_);
    std::size_t next = 4;
    oracle_calls = 0;

    struct Pending {
        Box box;
        std::size_t dst;
        unsigned level;
    };

    std::vector<Pending> queue;
    queue.reserve(branches + leaf_count);
    std::vector<Pending> leaves;
    leaves.reserve(leaf_count);
    queue.push_back({domain, 0, 0});
    for (std::size_t head = 0; head < queue.size(); ++head) {
        const auto item = queue[head];
        if (item.level < depth) {
            const auto pos = next;
            next += 32;
            write(data_.get() + item.dst, static_cast<std::uint32_t>(pos));
            for (unsigned c = 0; c < 8; ++c) {
                queue.push_back({item.box.child(c), pos + 4 * c, item.level + 1});
            }
        } else {
            leaves.push_back(item);
        }
    }
    for (const auto& item : leaves) {
        Corners values;
        for (unsigned c = 0; c < 8; ++c) {
            const double value = oracle(item.box.corner(c));
            ++oracle_calls;
            if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<float>::max()) {
                throw std::invalid_argument("Invalid full-field corner");
            }
            values[c] = static_cast<float>(value);
        }
        const auto encoded = encode_corners(values, encoding);
        const auto pos = next;
        next += encoded.payload_bytes();
        write(data_.get() + item.dst, static_cast<std::uint32_t>(pos) | unsigned(encoding));
        std::memcpy(data_.get() + pos, encoded.data.data(), encoded.payload_bytes());
    }
    if (next != size_) {
        throw std::logic_error("Full-field size mismatch");
    }
}

namespace detail {
CpuFeatures cpu_features() {
    return kCpuFeatures;
}

void throw_packed_out_of_range() {
    throw std::out_of_range("Query outside packed domain");
}

double packed_query_scalar(const Box& domain, const unsigned char* base, const Vec3& p) {
    if (!domain.contains(p)) {
        throw_packed_out_of_range();
    }
    std::size_t v = 0;
    Box b = domain;
    for (;;) {
        const auto descriptor = read<std::uint32_t>(base + v);
        const auto e = static_cast<Encoding>(descriptor & 3u);
        const auto offset = descriptor & ~3u;
        if (e != Encoding::branch) {
            return interpolate(decode(base + offset, e), b, p);
        }
        v = offset + 4 * b.descend(p);
    }
}

double packed_query_sse2(const Box& domain, const unsigned char* base, const Vec3& p) {
#if SDF_USE_SSE2
    const __m128d p_xy = _mm_set_pd(p.y, p.x);
    __m128d lo_xy = _mm_set_pd(domain.lo.y, domain.lo.x);
    __m128d hi_xy = _mm_set_pd(domain.hi.y, domain.hi.x);
    double lo_z = domain.lo.z, hi_z = domain.hi.z;
    const __m128d in_xy = _mm_and_pd(_mm_cmple_pd(lo_xy, p_xy), _mm_cmple_pd(p_xy, hi_xy));
    if (_mm_movemask_pd(in_xy) != 3 || !(p.z >= lo_z && p.z <= hi_z)) {
        throw_packed_out_of_range();
    }
    const __m128d half = _mm_set1_pd(0.5);
    std::uint32_t descriptor = read<std::uint32_t>(base);
    while ((descriptor & 3u) == 0u) {
        const __m128d mid_xy = _mm_mul_pd(_mm_add_pd(lo_xy, hi_xy), half);
        const __m128d mask_xy = _mm_cmple_pd(mid_xy, p_xy);
        const double mid_z = (lo_z + hi_z) * 0.5;
        const bool upper_z = p.z >= mid_z;
        const unsigned oct =
            static_cast<unsigned>(_mm_movemask_pd(mask_xy)) | (static_cast<unsigned>(upper_z) << 2);
        lo_xy = _mm_or_pd(_mm_and_pd(mask_xy, mid_xy), _mm_andnot_pd(mask_xy, lo_xy));
        hi_xy = _mm_or_pd(_mm_and_pd(mask_xy, hi_xy), _mm_andnot_pd(mask_xy, mid_xy));
        lo_z = upper_z ? mid_z : lo_z;
        hi_z = upper_z ? hi_z : mid_z;
        descriptor = read<std::uint32_t>(base + (descriptor + 4u * oct));
    }

    const __m128d uv = _mm_div_pd(_mm_sub_pd(p_xy, lo_xy), _mm_sub_pd(hi_xy, lo_xy));
    const double w = (p.z - lo_z) / (hi_z - lo_z);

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
    return packed_query_scalar(domain, base, p);
#endif
}

void packed_query_batch_scalar(const Box& domain, const unsigned char* base, const Vec3* points,
                               double* out, std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
        out[i] = packed_query_sse2(domain, base, points[i]);
    }
}
} // namespace detail

double PackedField::query(Vec3 p) const {
    if (kHasAvx2Dispatch) {
        return detail::packed_query_avx2_fma_bmi2(domain_, data_.get(), p);
    }
    return detail::packed_query_sse2(domain_, data_.get(), p);
}

void PackedField::query_batch(const Vec3* points, double* out, std::size_t count) const {
    if (count == 0) {
        return;
    }
    if (kHasAvx2Dispatch) {
        detail::packed_query_batch_avx2(domain_, data_.get(), points, out, count);
    } else {
        detail::packed_query_batch_scalar(domain_, data_.get(), points, out, count);
    }
}

void PackedField::query_batch(const Samples& samples, double* out) const {
    if (samples.empty()) {
        return;
    }
    if (kHasAvx2Dispatch) {
        detail::packed_query_batch_samples_avx2(domain_, data_.get(), samples.data(), out,
                                                samples.size());
    } else {
        for (std::size_t i = 0; i < samples.size(); ++i) {
            out[i] = detail::packed_query_sse2(domain_, data_.get(), samples[i].point);
        }
    }
}
} // namespace sdf
