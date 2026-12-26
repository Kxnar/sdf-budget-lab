#include "query_batch.hpp"
#include <type_traits>
#if defined(_MSC_VER) && defined(SDF_BATCH_AVX2)
#include <intrin.h>
#endif

namespace sdf {
namespace {
#ifdef SDF_BATCH_AVX2
bool supports_batch() {
#if defined(_MSC_VER)
    int info[4]{};
    __cpuid(info, 0);
    if (info[0] < 7) {
        return false;
    }
    __cpuid(info, 1);
    constexpr int required = (1 << 12) | (1 << 27) | (1 << 28); // FMA, OSXSAVE, AVX
    if ((info[2] & required) != required || (_xgetbv(0) & 6) != 6) {
        return false;
    }
    __cpuidex(info, 7, 0);
    // MSVC /arch:AVX2 can also emit BMI instructions.
    constexpr int extended = (1 << 3) | (1 << 5) | (1 << 8);
    return (info[1] & extended) == extended;
#else
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#endif
}
#endif

template <class Field, class Point>
void dispatch(const Field& field, [[maybe_unused]] const Box& domain, const Point* points,
              double* out, std::size_t count) {
#ifdef SDF_BATCH_AVX2
    static const bool enabled = supports_batch();
    if (enabled && count) {
        detail::query_batch_avx2(field, domain, points, out, count);
        return;
    }
#endif
    for (std::size_t i = 0; i < count; ++i) {
        if constexpr (std::is_same_v<Point, Sample>) {
            out[i] = field.query(points[i].point);
        } else {
            out[i] = field.query(points[i]);
        }
    }
}
} // namespace

void PackedField::query_batch(const Vec3* points, double* out, std::size_t count) const {
    dispatch(*this, domain_, points, out, count);
}

void PackedField::query_batch(const Samples& samples, double* out) const {
    dispatch(*this, domain_, samples.data(), out, samples.size());
}

void UniformGrid::query_batch(const Vec3* points, double* out, std::size_t count) const {
    dispatch(*this, domain_, points, out, count);
}

void UniformGrid::query_batch(const Samples& samples, double* out) const {
    dispatch(*this, domain_, samples.data(), out, samples.size());
}

} // namespace sdf
