#pragma once

#include <cstdint>
#include <stdexcept>
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

// psapi.h depends on the Windows types above.
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

namespace sdf::bench {
inline std::uint64_t peak_memory_bytes() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS counters{};
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters))) {
        throw std::runtime_error("Memory query failed");
    }
    return counters.PeakWorkingSetSize;
#else
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0) {
        throw std::runtime_error("Memory query failed");
    }
    const auto peak = static_cast<std::uint64_t>(usage.ru_maxrss);
#ifdef __APPLE__
    return peak; // Darwin reports bytes.
#else
    return peak * 1024; // Linux and BSD report KiB.
#endif
#endif
}
} // namespace sdf::bench
