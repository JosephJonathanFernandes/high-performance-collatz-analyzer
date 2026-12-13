#pragma once

#include <vector>
#include <thread>
#include <algorithm>
#include "CollatzResult.h"
#include "CheckedMath.hpp"

namespace collatz {

/**
 * @brief Thread arguments payload
 */
struct ThreadData {
    long long start_val;
    long long end_val;
    long long limit;
    CollatzResult result;
};

/**
 * @brief Thread entry point worker function
 */
inline void CollatzThreadWorker(ThreadData* data) {
    // Thread-local cache: cap size to prevent massive memory usage per thread
    long long local_cache_limit = (std::min)(data->limit, 5000000LL);  
    std::vector<int> local_cache(local_cache_limit + 1, -1);
    local_cache[1] = 0;

    long long local_longest_start = data->start_val;
    int local_max_steps = 0;
    long long local_global_peak = 1;

    for (long long i = data->start_val; i <= data->end_val; ++i) {
        long long current = i;
        int steps = 0;
        long long peak = current;
        
        std::vector<long long> path;
        path.reserve(1000);

        while (current != 1) {
            if (current <= local_cache_limit && local_cache[current] != -1) {
                steps += local_cache[current];
                break;
            }

            path.push_back(current);

            if ((current & 1) == 0) {
                current >>= 1;
            } else {
                current = checked_3n_plus_1_i64(current);
            }

            if (current > peak) {
                peak = current;
            }
            steps++;
        }

        int remaining_steps = steps;
        for (long long node : path) {
            if (node <= local_cache_limit) {
                local_cache[node] = remaining_steps;
            }
            remaining_steps--;
        }

        if (steps > local_max_steps) {
            local_max_steps = steps;
            local_longest_start = i;
        }
        if (peak > local_global_peak) {
            local_global_peak = peak;
        }
    }

    data->result = {local_longest_start, local_max_steps, local_global_peak};
}

/**
 * @brief Cross-platform multi-threaded Collatz optimizer using std::thread.
 *
 * Divides the search limit into chunks and executes in parallel. Uses localized
 * caches to eliminate lock contention completely.
 */
class CollatzMultiThread {
private:
    int num_threads;

public:
    explicit CollatzMultiThread(int threads) : num_threads(threads) {}

    CollatzResult find_longest_chain(long long limit) {
        int active_threads = (std::max)(1, num_threads);
        if (limit < active_threads) active_threads = static_cast<int>(limit);
        
        long long chunk_size = limit / active_threads;
        
        std::vector<std::thread> threads;
        threads.reserve(active_threads);
        std::vector<ThreadData> thread_data(active_threads);

        for (int t = 0; t < active_threads; ++t) {
            thread_data[t].start_val = t * chunk_size + 1;
            thread_data[t].end_val = (t == active_threads - 1) ? limit : (thread_data[t].start_val + chunk_size - 1);
            thread_data[t].limit = limit;

            threads.emplace_back(CollatzThreadWorker, &thread_data[t]);
        }

        for (auto& th : threads) {
            th.join();
        }

        long long best_start = 1;
        int best_steps = 0;
        long long best_peak = 1;

        for (int t = 0; t < active_threads; ++t) {
            CollatzResult res = thread_data[t].result;
            if (res.steps > best_steps) {
                best_steps = res.steps;
                best_start = res.starting_number;
            }
            if (res.peak_value > best_peak) {
                best_peak = res.peak_value;
            }
        }

        return {best_start, best_steps, best_peak};
    }
};

} // namespace collatz
