#ifndef AOCOMMON_CLONED_PTR_H_
#define AOCOMMON_CLONED_PTR_H_

#include <cstddef>
#include <memory>

namespace aocommon {

/**
 * A cloned_ptr is similar to a unique_ptr, but has a copy constructor
 * and copy assignment operator, which will perform a value copy of the object
 * held (using an allocation).
 *
 * In comparison to a normal value, this adds a nullptr state and allows delayed
 * construction. When this is not needed, consider using a direct value instead.
 * If it is needed, another possible alternative is to use std::optional. This
 * also adds a "null" state, but will not perform allocation, which can be
 * an advantage.
 *
 * This leaves cloned_ptr useful for a very narrow range of scenarios. One such
 * scenario is when an object is not necessary (no need to be constructed) in
 * the most common flow of the code, such that no extra memory is required in
 * that most common path. The use of cloned_ptr becomes most compelling when a
 * class needs to own a large nr of such 'most likely to be null' differently
 * typed objects. In that case, the class can use cloned_ptr as a replacement
 * of std::optional to avoid increasing the in-memory size of the class, and
 * as a replacement of std::unique_ptr to still allow easy copying of the
 * class.
 */
template <typename T>
class cloned_ptr {
 public:
  constexpr cloned_ptr() noexcept {}
  constexpr cloned_ptr(std::nullptr_t) noexcept {}
  cloned_ptr(T* object) noexcept : _ptr(object) {}
  cloned_ptr(const cloned_ptr<T>& other)
      : _ptr(other._ptr == nullptr ? nullptr : new T(*other._ptr)) {}
  cloned_ptr(cloned_ptr<T>&& other) noexcept : _ptr(std::move(other._ptr)) {}
  cloned_ptr(std::unique_ptr<T>&& other) noexcept : _ptr(std::move(other)) {}

  cloned_ptr<T>& operator=(std::nullptr_t) noexcept {
    _ptr.reset();
    return *this;
  }
  cloned_ptr<T>& operator=(const cloned_ptr<T>& other) {
    _ptr.reset(other._ptr == nullptr ? nullptr : new T(*other._ptr));
    return *this;
  }
  cloned_ptr<T>& operator=(cloned_ptr<T>&& other) noexcept {
    _ptr = std::move(other._ptr);
    return *this;
  }
  cloned_ptr<T>& operator=(std::unique_ptr<T>&& other) noexcept {
    _ptr = std::move(other);
    return *this;
  }
  void reset() noexcept { _ptr.reset(); }
  void reset(T* object) noexcept { _ptr.reset(object); }

  constexpr explicit operator bool() const noexcept { return _ptr != nullptr; }
  constexpr T& operator*() const noexcept { return *_ptr; }
  constexpr T* operator->() const noexcept { return _ptr.get(); }
  constexpr T* get() const noexcept { return _ptr.get(); }

  constexpr bool operator==(std::nullptr_t) const noexcept { return _ptr == nullptr; }
  constexpr bool operator==(const std::unique_ptr<T>& rhs) const noexcept { return _ptr == rhs; }
  constexpr bool operator==(const cloned_ptr<T>& rhs) const noexcept { return _ptr == rhs._ptr; }
  void swap(cloned_ptr<T>& other) noexcept { std::swap(_ptr, other._ptr); }

 private:
  std::unique_ptr<T> _ptr;
};

template <typename T>
void swap(cloned_ptr<T>& left, cloned_ptr<T>& right) {
  left.swap(right);
}

template <typename T, typename... Args>
cloned_ptr<T> make_cloned(Args&&... args) {
  return cloned_ptr(new T(std::forward<Args>(args)...));
}

}  // namespace aocommon

#endif
