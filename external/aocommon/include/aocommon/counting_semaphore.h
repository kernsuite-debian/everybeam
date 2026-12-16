#ifndef AOCOMMON_COUNTING_SEMAPHORE_H_
#define AOCOMMON_COUNTING_SEMAPHORE_H_

#include <semaphore>

namespace aocommon {

/**
 * Class that uses RAII to acquire a semaphore while the lock is alive.
 */
template <std::ptrdiff_t LeastMaxValue>
class ScopedCountingSemaphoreLock {
 public:
  ScopedCountingSemaphoreLock(std::counting_semaphore<LeastMaxValue>& semaphore)
      : semaphore_(semaphore) {
    semaphore_.acquire();
  }

  ~ScopedCountingSemaphoreLock() { semaphore_.release(); }

 private:
  std::counting_semaphore<LeastMaxValue>& semaphore_;
};

}  // namespace aocommon

#endif  // AOCOMMON_COUNTING_SEMAPHORE_H_
