#ifndef SCHAAPCOMMON_STATIC_FOR_H_
#define SCHAAPCOMMON_STATIC_FOR_H_

#include <algorithm>
#include <atomic>
#include <cassert>
#include <condition_variable>
#include <cstring>
#include <functional>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <vector>

#include <sched.h>

namespace schaapcommon {

/**
 * The StaticFor class implements a parallel for loop that
 * is statically distributed over all threads. It is suitable
 * for large loops that approximately take an equal amount of
 * time per iteration. If one thread finishes its chunk
 * earlier, it won't be rescheduled to do more.
 *
 * The advantage of this is that it doesn't require communication
 * between iterations, and thus the loop is faster, as long as
 * iterations take similar time.
 *
 * StaticFor makes use of the static ThreadPool instance OR if
 * a RecursiveFor instance is alive, it will nest itself inside
 * the RecursiveFor. To use multiple threads, call
 * ThreadPool::GetInstance().SetNThreads() beforehand.
 *
 * An example (unnested) for-loop to count to 1000 in parallel:
 * StaticFor<size_t> loop;
 * loop.Run(0, 1000, [&](size_t start, size_t end) {
 *   for(size_t i=start; i!=end; ++i) {
 *     std::cout << i << '\n';
 *   }
 * }
 *
 * It is also possible to acquire the thread index, by providing
 * a function with 3 parameters. Different parallel invocations of the loop
 * function always receive different thread indices.
 * For a StaticFor, the thread index always equals the chunk index.
 * StaticFor<size_t> loop;
 * loop.Run(0, 1000, [&](size_t start, size_t end, size_t thread) {
 *   for(size_t i=start; i!=end; ++i) {
 *     std::cout << i << " from thread " << thread << '\n';
 *   }
 * }
 *
 * Exceptions are not handled, which implies that an uncaught exception
 * thrown while iterating might get thrown in the main thread or might cause
 * immediate termination when it occurred in a separate thread.
 */
template <typename Iter>
class StaticFor {
 public:
  StaticFor() = default;

  /**
   * Iteratively call a function in parallel. Requires start <= end.
   *
   * The provided function is expected to accept two or three parameters.
   * The first two parameters are the start and end indices of this chunk, e.g.:
   *   void loopFunction(size_t chunk_start, size_t chunk_end);
   * The optional third parameter is the chunk index, e.g.:
   *  void loopFunction(size_t chunk_start, size_t chunk_end, size_t chunk_index);
   */
  template <typename Function>
  void Run(Iter start, Iter end, Function function) {
    DoRun(start, end, function);
  }

  /**
   * Like @ref Run(), but with limited number of threads. This
   * may be useful when: i) each thread takes memory and the total
   * memory needs to be constrained -- in combination with
   * a nested for (using the @ref RecursiveFor class), it may
   * be possible to reduce the memory without affecting performance;
   * ii) if the run is part of a nested run, and synchronization
   * of all threads causes too much overhead.
   *
   * If @p max_threads is set to 1, the provided @p function is
   * directly called without any thread synchronization. This also
   * implies that a nested run does not require a RecursiveFor to
   * exist. This allows conditional nested parallelization without
   * having to duplicate the function for the case that doing a
   * nested run is not efficient (e.g. because the outer loop
   * dimension is large enough to occupy all threads).
   */
  template <typename Function>
  void ConstrainedRun(Iter start, Iter end, size_t max_threads, Function function) {
    DoRun(start, end, function, max_threads);
  }

 private:
  StaticFor(const StaticFor&) = delete;

  template <typename Function>
  void DoRun(Iter start, Iter end, Function& function,
             size_t max_chunks = std::numeric_limits<size_t>::max());

  template <typename Function>
  static void CallFunction(Function& function, Iter start, Iter end, size_t chunk_index) {
    if constexpr (std::is_invocable_v<Function, Iter, Iter>)
      function(start, end);
    else
      function(start, end, chunk_index);
  }

  template <typename Function>
  void Loop(Function& function, size_t chunk_index) {
    const Iter chunk_start = iter_start_ + (iter_end_ - iter_start_) * chunk_index / n_chunks_;
    const Iter chunk_end = iter_start_ + (iter_end_ - iter_start_) * (chunk_index + 1) / n_chunks_;

    CallFunction(function, chunk_start, chunk_end, chunk_index);
  }

  /// The number of chunks (parts) that the full range is divided into.
  size_t n_chunks_;
  Iter iter_start_;
  Iter iter_end_;
};

}  // namespace schaapcommon

#include "recursivefor.h"
#include "threadpool.h"

namespace schaapcommon {

template <typename Iter>
template <typename Function>
inline void StaticFor<Iter>::DoRun(Iter start, Iter end, Function& function, size_t max_chunks) {
  assert(start <= end);
  const size_t n_threads = ThreadPool::GetInstance().NThreads();
  n_chunks_ = std::min({n_threads, end - start, max_chunks});
  if (n_chunks_ <= 1) {
    CallFunction(function, start, end, 0);
  } else {
    iter_start_ = start;
    iter_end_ = end;
    if (RecursiveFor* recursive_for = RecursiveFor::GetInstance(); recursive_for) {
      recursive_for->Run(0, n_chunks_, [&](size_t chunk_index) { Loop(function, chunk_index); });
    } else {
      // When executing 'loop' directly, the chunk index equals the thread index.
      ThreadPool::GetInstance().ExecuteInParallel([&](size_t thread_index) {
        // When the number of threads is larger than the number of chunks,
        // only run the loop for the valid chunks,
        if (thread_index < n_chunks_) Loop(function, thread_index);
      });
    }
  }
}

template <typename Iter>
inline void RunStaticFor(Iter start, Iter end, std::function<void(Iter, Iter)> function) {
  StaticFor<Iter>().Run(start, end, std::move(function));
}

template <typename Iter>
inline void RunStaticFor(Iter start, Iter end, std::function<void(Iter, Iter, size_t)> function) {
  StaticFor<Iter>().Run(start, end, std::move(function));
}

template <typename Iter>
inline void RunConstrainedStaticFor(Iter start, Iter end, size_t max_threads,
                                    std::function<void(Iter, Iter)> function) {
  StaticFor<Iter>().ConstrainedRun(start, end, max_threads, std::move(function));
}

template <typename Iter>
inline void RunConstrainedStaticFor(Iter start, Iter end, size_t max_threads,
                                    std::function<void(Iter, Iter, size_t)> function) {
  StaticFor<Iter>().ConstrainedRun(start, end, max_threads, std::move(function));
}

}  // namespace schaapcommon

#endif
