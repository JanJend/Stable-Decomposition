#pragma once
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <iostream>
#include <mutex>
#include <sys/resource.h>
#include <thread>
#ifdef __APPLE__
#include <mach/mach.h>
#endif

namespace stable_decomposition {

// Optional sampled peak-memory guard for reproducible resource-limited runs.
class ProcessMemoryGuard {
    std::atomic<bool> finished_{false};
    std::mutex mutex_;
    std::condition_variable changed_;
    std::thread thread_;
public:
    explicit ProcessMemoryGuard(double limit_mb) {
        if (limit_mb <= 0) return;
        thread_ = std::thread([this, limit_mb] {
            while (!finished_.load()) {
#ifdef __APPLE__
                // RSS excludes compressed/swapped memory and can miss a huge footprint.
                task_vm_info_data_t usage{};
                mach_msg_type_number_t count = TASK_VM_INFO_COUNT;
                if (task_info(mach_task_self(), TASK_VM_INFO,
                        reinterpret_cast<task_info_t>(&usage), &count) != KERN_SUCCESS)
                    std::_Exit(76);
                const double megabytes = usage.ledger_phys_footprint_peak / (1024.0 * 1024.0);
                const char* metric = "peak physical footprint, including compressed memory";
#else
                rusage usage{};
                if (getrusage(RUSAGE_SELF, &usage)) std::_Exit(76);
                const double megabytes = usage.ru_maxrss / 1024.0;
                const char* metric = "peak RSS";
#endif
                if (megabytes > limit_mb) {
                    std::cerr << "PRUNING_MEMORY_LIMIT " << megabytes << " MiB (" << metric << ")\n";
                    std::_Exit(75);
                }
                std::unique_lock<std::mutex> lock(mutex_);
                changed_.wait_for(lock, std::chrono::milliseconds(200),
                                  [this] { return finished_.load(); });
            }
        });
    }
    ~ProcessMemoryGuard() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            finished_ = true;
        }
        changed_.notify_all();
        if (thread_.joinable()) thread_.join();
    }
};

} // namespace stable_decomposition
