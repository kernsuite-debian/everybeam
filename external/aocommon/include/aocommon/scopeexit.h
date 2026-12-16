#ifndef AOCOMMON_SCOPE_EXIT_H_
#define AOCOMMON_SCOPE_EXIT_H_

#include <type_traits>
#include <utility>

namespace aocommon {

/**
 * Simple implementation of std::scope_exit until it is available in the
 * standard library.
 */
template <typename Function>
class ScopeExit {
 public:
  explicit ScopeExit(Function&& function) : function_(std::forward<Function>(function)) {}

  ScopeExit(const ScopeExit&) = delete;
  ScopeExit(ScopeExit&& source) : function_(std::move(source.function_)), active_(source.active_) {
    source.active_ = false;
  }

  ScopeExit& operator=(const ScopeExit&) = delete;
  ScopeExit& operator=(ScopeExit&& source) = delete;

  ~ScopeExit() noexcept {
    if (active_) function_();
  }

  void Release() noexcept { active_ = false; }

 private:
  Function function_;
  bool active_ = true;
};

template <typename Function>
ScopeExit(Function&&) -> ScopeExit<std::decay_t<Function>>;

}  // namespace aocommon

#endif
