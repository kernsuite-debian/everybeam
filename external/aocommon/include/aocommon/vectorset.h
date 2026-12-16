#ifndef AOCOMMON_VECTOR_SET_H_
#define AOCOMMON_VECTOR_SET_H_

#include <algorithm>
#include <cassert>
#include <limits>
#include <set>
#include <span>
#include <type_traits>

#include "uvector.h"

namespace aocommon {

template <typename T>
concept VectorSetKey = std::is_enum_v<T> ||
                       (std::numeric_limits<T>::is_integer && !std::numeric_limits<T>::is_signed &&
                        std::numeric_limits<T>::max() <= std::numeric_limits<size_t>::max());

template <VectorSetKey T>
class VectorSet;

/**
 * Iterator over a VectorSet.
 */
template <VectorSetKey T>
class VectorSetConstIterator {
 public:
  using value_type = T;
  using pointer = void;
  using reference = T;
  using difference_type = std::ptrdiff_t;
  using iterator_category = std::forward_iterator_tag;

  VectorSetConstIterator& operator++() {
    assert(iterator_ != data_->end());
    ++iterator_;
    while (iterator_ != data_->end() && !*iterator_) ++iterator_;
    return *this;
  }

  VectorSetConstIterator operator++(int) {
    VectorSetConstIterator before(*this);
    ++(*this);
    return before;
  }

  T operator*() const {
    assert(iterator_ != data_->end());
    return static_cast<T>(iterator_ - data_->begin());
  }

  bool operator==(const VectorSetConstIterator& rhs) const { return iterator_ == rhs.iterator_; }
  bool operator!=(const VectorSetConstIterator& rhs) const { return iterator_ != rhs.iterator_; }

 protected:
  friend class VectorSet<T>;
  using parent_const_iterator = UVector<bool>::const_iterator;
  VectorSetConstIterator(const aocommon::UVector<bool>* data, parent_const_iterator iter)
      : data_(data), iterator_(iter) {
    while (iterator_ != data_->end() && !*iterator_) ++iterator_;
  }

  const aocommon::UVector<bool>* data_;
  parent_const_iterator iterator_;
};

/**
 * A set-like class whose key is a size_t. It uses a uvector<bool> indexed by the
 * key, where the bool value represents if the value is in the set or not.
 *
 * The main benefit of this class is that looking up whether the set contains the
 * value is very fast (O(1)). It is useful for integer sets where the integer is
 * positive and spans a relatively small range.
 *
 * It is a counterpart to the VectorMap class, for the cases where just presence
 * needs to be recorded.
 *
 * @tparam T must be a positive integer or enum that fits in a size_t.
 */
template <VectorSetKey T>
class VectorSet {
 public:
  using iterator = VectorSetConstIterator<T>;
  using const_iterator = VectorSetConstIterator<T>;

  VectorSet() noexcept = default;

  template <typename Iterator>
  VectorSet(Iterator begin, Iterator end) {
    Assign(begin, end);
  }

  explicit VectorSet(const std::set<T>& data) { Assign(data.begin(), data.end()); }

  explicit VectorSet(const std::span<const T> data) { Assign(data.begin(), data.end()); }

  explicit VectorSet(std::initializer_list<T> list) { Assign(list.begin(), list.end()); }

  VectorSet(const VectorSet<T>&) = default;
  VectorSet(VectorSet<T>&&) = default;
  VectorSet<T>& operator=(const VectorSet<T>&) = default;
  VectorSet<T>& operator=(VectorSet<T>&&) = default;

  bool Contains(T item) const noexcept {
    if (static_cast<size_t>(item) >= data_.size()) return false;
    return data_[static_cast<size_t>(item)];
  }

  /**
   * Create a VectorSet with a pre-allocated storage. This avoids allocations when the
   * VectorSet is filled.
   * @param max_value The maximum value for which space should be pre-allocated.
   */
  void Reserve(T max_value) {
    assert(static_cast<size_t>(max_value) < std::numeric_limits<size_t>::max());
    if (data_.size() < static_cast<size_t>(max_value) + 1)
      data_.resize(static_cast<size_t>(max_value) + 1, false);
  }

  /**
   * Insert a value into the set. Note that VectorSet is implemented as a dense set, and if
   * one huge value is added, it would allocate a large amount of memory.
   * @returns true if the value was inserted or false when the set already contained the value.
   */
  bool Insert(T item) {
    const size_t val = static_cast<size_t>(item);
    if (data_.size() <= val) {
      data_.resize(val + 1, false);
    }
    const bool was_inserted = !data_[val];
    if (was_inserted) ++size_;
    data_[val] = true;
    return was_inserted;
  }

  template <typename Iterator>
  void Insert(Iterator begin, Iterator end) {
    for (; begin != end; ++begin) {
      Insert(*begin);
    }
  }

  /**
   * Remove a value from the set.
   * @returns true if the value was removed or false if the set didn't contain the value.
   */
  bool Erase(T item) {
    const size_t val = static_cast<size_t>(item);
    if (data_.size() > val) {
      const bool was_removed = data_[val];
      if (was_removed) --size_;
      data_[val] = false;
      return was_removed;
    }
    return false;
  }

  const_iterator Find(T item) const noexcept {
    const size_t val = static_cast<size_t>(item);
    if (Contains(item))
      return const_iterator(&data_, data_.begin() + val);
    else
      return end();
  }

  void Clear() {
    data_.clear();
    data_.shrink_to_fit();
    size_ = 0;
  }

  size_t Size() const noexcept { return size_; }

  bool Empty() const noexcept { return size_ == 0; }

  const_iterator begin() const noexcept { return const_iterator(&data_, data_.begin()); }

  const_iterator end() const noexcept { return const_iterator(&data_, data_.end()); }

 private:
  template <typename Iterator>
  void Assign(Iterator begin, Iterator end) {
    if (begin != end) {
      const size_t max_value = static_cast<size_t>(*std::max_element(begin, end)) + 1;
      assert(max_value < std::numeric_limits<size_t>::max());
      data_.resize(max_value, false);
      for (; begin != end; ++begin) {
        size_t value = static_cast<size_t>(*begin);
        if (!data_[value]) {
          data_[value] = true;
          ++size_;
        }
      }
    }
  }

  size_t size_ = 0;
  aocommon::UVector<bool> data_;
};

}  // namespace aocommon

#endif
