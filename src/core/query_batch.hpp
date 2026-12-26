#pragma once
#include "sdf/precision.hpp"

namespace sdf::detail {
void query_batch_avx2(const PackedField& field, const Box& domain, const Vec3* points, double* out,
                      std::size_t count);
void query_batch_avx2(const PackedField& field, const Box& domain, const Sample* points,
                      double* out, std::size_t count);
void query_batch_avx2(const UniformGrid& field, const Box& domain, const Vec3* points, double* out,
                      std::size_t count);
void query_batch_avx2(const UniformGrid& field, const Box& domain, const Sample* points,
                      double* out, std::size_t count);
} // namespace sdf::detail
