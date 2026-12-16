#ifndef SCHAAPCOMMON_DYNAMIC_FOR_H_
#define SCHAAPCOMMON_DYNAMIC_FOR_H_

#include "recursivefor.h"
#include "threadpool.h"

#include <cstring>
#include <mutex>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace schaapcommon {

/**
 * Run a loop in parallel. In this class, loops are "load balanced", i.e.,
 * if the iteration of one thread takes more time, other threads will perform
 * more iterations (this is sometimes called "dynamic" timing).
 *
 * The downside of load balancing is that every iteration involves a virtual
 * call, which may be relatively expensive when iterations themselves involve
 * very little work. In those cases, either use the @ref StaticFor class
 * or increase the load per iteration (thereby decreasing the nr of iterations).
 *
 * Once started, the threads are reused in second calls of Run(), and are kept
 * alive until the DynamicFor is destructed.
 */
template <typename IterType>
class DynamicFor {
 public:
  DynamicFor() = default;

  /**
   * Iteratively call a function in parallel (with thread index).
   *
   * The provided function is expected to accept one or two parameters,
   * the loop index and optionally the thread index, e.g.:
   *   void loopFunction(size_t loop_index, size_t thread_index);
   * It is called (end-start) times unless an exception occurs and blocks
   * until all iterations have been done.
   *
   * Different parallel invocations of the loop function always receive
   * different thread indices. Only after a loop function finishes, the same
   * thread index may be reused for another loop function.
   * For a DynamicFor, the thread index is always less than the number of
   * threads in the thread pool. Even if the number of loop iterations is less
   * than the number of threads, the thread index can be larger than or equal
   * to the number of loop iterations when a RecursiveFor loop is active.
   *
   * This function is very similar to RecursiveFor::For(), but does not
   * support recursion. For non-recursive loop, this function will be
   * faster. The function will block until all iterations have been
   * performed.
   *
   * If exceptions occur, the latest occurring exception will be
   * rethrown in the calling thread. In such cases, not all iterations
   * might be performed.
   */
  template <typename Function>
  void Run(IterType start, IterType end, Function function) {
    if (RecursiveFor* recursive_for = RecursiveFor::GetInstance(); recursive_for) {
      // There's a recursive for alive, meaning this call is a nested loop.
      // Dispatch this Run to RecursiveFor:
      recursive_for->Run(start, end, std::move(function));
    } else {
      const size_t n_threads = ThreadPool::GetInstance().NThreads();
      if (end == start + 1 || n_threads == 1) {
        for (IterType iter = start; iter != end; ++iter) {
          CallFunction(function, iter, 0);
        }
      } else {
        current_ = start;
        end_ = end;
        ThreadPool::GetInstance().ExecuteInParallel(
            [&](size_t thread_index) { Loop(function, thread_index); });
        CheckForException();
      }
    }
  }

 private:
  DynamicFor(const DynamicFor&) = delete;

  /**
   * Throw if an exception occurred and reset exception state.
   */
  void CheckForException() {
    if (most_recent_exception_) {
      std::exception_ptr to_throw = std::move(most_recent_exception_);
      most_recent_exception_ = std::exception_ptr();
      std::rethrow_exception(to_throw);
    }
  }

  template <typename Function>
  static void CallFunction(Function& function, IterType iter, size_t thread_index) {
    if constexpr (std::is_invocable_v<Function, IterType>)
      function(iter);
    else
      function(iter, thread_index);
  }

  /**
   * Keep doing iterations until there are no more iterations necessary.
   */
  template <typename Function>
  void Loop(Function& function, size_t thread_index) {
    try {
      IterType iter;
      while (Next(iter)) {
        CallFunction(function, iter, thread_index);
      }
    } catch (std::exception&) {
      std::lock_guard<std::mutex> lock(mutex_);
      most_recent_exception_ = std::current_exception();
    }
  }

  /**
   * Obtain the next iteration number. Method is safe to call from multiple
   * threads.
   * @returns false if there are no more iterations necessary.
   */
  bool Next(IterType& iter) {
    std::lock_guard<std::mutex> lock(mutex_);
    if (current_ == end_) {
      return false;
    } else {
      iter = current_;
      ++current_;
      return true;
    }
  }

  IterType current_;
  IterType end_;
  std::mutex mutex_;
  std::exception_ptr most_recent_exception_;
};

}  // namespace schaapcommon

#endif
