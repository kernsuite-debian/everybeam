#ifndef AOCOMMON_MULTI_ARRAY_H_
#define AOCOMMON_MULTI_ARRAY_H_

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <memory>
#include <span>
#include <tuple>
#include <type_traits>

namespace aocommon {
namespace details {

/**
 * @param divisor must be > 0.
 */
constexpr size_t RoundUp(size_t n, size_t divisor) {
  if (n % divisor != 0) {
    const size_t pad = (divisor - (n % divisor));
    assert(n <= std::numeric_limits<size_t>::max() - pad);
    return n + pad;
  } else {
    return n;
  }
}

constexpr size_t RoundUp(size_t n, size_t divisor, size_t offset_from_start) {
  if ((n + offset_from_start) % divisor != 0) {
    const size_t pad = (divisor - ((n + offset_from_start) % divisor));
    return n + pad;
  } else {
    return n;
  }
}

template <typename Type, typename FollowingType>
constexpr size_t PaddedSize(size_t size, size_t offset_from_start) {
  const size_t align_following = alignof(FollowingType);
  return RoundUp(sizeof(Type) * size, align_following, offset_from_start);
}

template <typename Type>
constexpr size_t MaxAlignment() {
  return alignof(Type);
}

template <typename Type, typename Second, typename... Rest>
constexpr size_t MaxAlignment() {
  return std::max(alignof(Type), MaxAlignment<Second, Rest...>());
}

/**
 * Calculate size including any filling space due to alignment. The @p size and
 * @p offset_from_start have the same meaning in all subsequent functions.
 * @param size Nr of elements in each array
 * @param offset_from_start For calling recursively, the offset that the type at the
 * front of the list
 */
template <typename T>
constexpr size_t AlignedMultiArraySize(size_t size, size_t offset_from_start = 0) {
  return sizeof(T) * size;
}

template <typename FirstType, typename FollowingType, typename... T>
constexpr size_t AlignedMultiArraySize(size_t size, size_t offset_from_start = 0) {
  const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
  const size_t size_following =
      AlignedMultiArraySize<FollowingType, T...>(size, offset_from_start + size_first);
  return size_following + size_first;
}

/**
 * Helper function to retrieve the nth array.
 * @tparam Element what array to return (by index)
 */
template <size_t Element, typename T>
constexpr T* Get(std::byte* data, size_t size, size_t offset_from_start = 0) {
  static_assert(Element == 0, "Index out of bounds");
  return reinterpret_cast<T*>(data);
}

template <size_t Element, typename FirstType, typename FollowingType, typename... Types>
constexpr std::tuple_element_t<Element, std::tuple<FirstType, FollowingType, Types...>>* Get(
    std::byte* data, size_t size, size_t offset_from_start = 0) {
  if constexpr (Element == 0)
    return reinterpret_cast<FirstType*>(data);
  else {
    const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
    return Get<Element - 1, FollowingType, Types...>(data + size_first, size,
                                                     offset_from_start + size_first);
  }
}

/** Constant data version */
template <size_t Element, typename T>
constexpr const T* Get(const std::byte* data, size_t size) {
  static_assert(Element == 0, "Index out of bounds");
  return reinterpret_cast<const T*>(data);
}

template <size_t Element, typename FirstType, typename FollowingType, typename... Types>
constexpr const std::tuple_element_t<Element, std::tuple<FirstType, FollowingType, Types...>>* Get(
    const std::byte* data, size_t size, size_t offset_from_start = 0) {
  if constexpr (Element == 0)
    return reinterpret_cast<const FirstType*>(data);
  else {
    const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
    return Get<Element - 1, FollowingType, Types...>(data + size_first, size,
                                                     offset_from_start + size_first);
  }
}

/**
 * Value initialize all arrays of a multi-array storage.
 */
template <typename FirstType, typename... OtherTypes>
void Initialize(std::byte* data, size_t size, size_t offset_from_start = 0) {
  std::uninitialized_value_construct_n(reinterpret_cast<FirstType*>(data), size);
  try {
    if constexpr (sizeof...(OtherTypes) != 0) {
      using FollowingType = std::tuple_element_t<0, std::tuple<OtherTypes...>>;
      const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
      Initialize<OtherTypes...>(data + size_first, size, offset_from_start + size_first);
    }
  } catch (...) {
    std::destroy_n(reinterpret_cast<FirstType*>(data), size);
    throw;
  }
}

template <typename FirstType, typename... OtherTypes>
void InitializeEndRange(std::byte* data, size_t size, size_t start_element,
                        size_t offset_from_start = 0) {
  std::uninitialized_value_construct_n(reinterpret_cast<FirstType*>(data) + start_element,
                                       size - start_element);
  try {
    if constexpr (sizeof...(OtherTypes) != 0) {
      using FollowingType = std::tuple_element_t<0, std::tuple<OtherTypes...>>;
      const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
      InitializeEndRange<OtherTypes...>(data + size_first, size, start_element,
                                        offset_from_start + size_first);
    }
  } catch (...) {
    std::destroy_n(reinterpret_cast<FirstType*>(data) + start_element, size - start_element);
    throw;
  }
}

template <typename FirstType, typename... OtherTypes>
void Destroy(std::byte* data, size_t size, size_t offset_from_start = 0) {
  std::destroy_n(reinterpret_cast<FirstType*>(data), size);
  if constexpr (sizeof...(OtherTypes) != 0) {
    using FollowingType = std::tuple_element_t<0, std::tuple<OtherTypes...>>;
    const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
    Destroy<OtherTypes...>(data + size_first, size, offset_from_start + size_first);
  }
}

/**
 * Destroys the first @p count elements of the multiarray data of given @p size.
 */
template <typename FirstType, typename... OtherTypes>
void DestroyRange(std::byte* data, size_t size, size_t count, size_t offset_from_start = 0) {
  std::destroy_n(reinterpret_cast<FirstType*>(data), count);
  if constexpr (sizeof...(OtherTypes) != 0) {
    using FollowingType = std::tuple_element_t<0, std::tuple<OtherTypes...>>;
    const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
    DestroyRange<OtherTypes...>(data + size_first, size, count, offset_from_start + size_first);
  }
}

template <typename FirstType, typename... OtherTypes>
void UninitializedCopyMultiArrayData(std::byte* source, std::byte* dest, size_t size,
                                     size_t offset_from_start = 0) {
  std::uninitialized_copy_n(reinterpret_cast<FirstType*>(source), size,
                            reinterpret_cast<FirstType*>(dest));
  try {
    if constexpr (sizeof...(OtherTypes) != 0) {
      using FollowingType = std::tuple_element_t<0, std::tuple<OtherTypes...>>;
      const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
      UninitializedCopyMultiArrayData<OtherTypes...>(source + size_first, dest + size_first, size,
                                                     offset_from_start + size_first);
    }
  } catch (...) {
    std::destroy_n(reinterpret_cast<FirstType*>(dest), size);
    throw;
  }
}

template <typename FirstType, typename... OtherTypes>
void InitializedCopyMultiArrayData(std::byte* source, std::byte* dest, size_t size,
                                   size_t offset_from_start = 0) {
  std::copy_n(reinterpret_cast<FirstType*>(source), size, reinterpret_cast<FirstType*>(dest));
  if constexpr (sizeof...(OtherTypes) != 0) {
    using FollowingType = std::tuple_element_t<0, std::tuple<OtherTypes...>>;
    const size_t size_first = PaddedSize<FirstType, FollowingType>(size, offset_from_start);
    InitializedCopyMultiArrayData<OtherTypes...>(source + size_first, dest + size_first, size,
                                                 offset_from_start + size_first);
  }
}

/**
 * Copies the first @p count values of one array to another. The @p source and @p dest do not have
 * to be the same size. This function is used by @ref Resize(). The destination storage should
 * be uninitialized.
 * @param count Number of elements per array to copy.
 * @param source_size The number of elements per array for the source storage, used to calculate
 * the right positions in the storage.
 * @param dest_size The number of elements per array for the destination storage.
 * @param source_offset The offset of the type at the front of the list inside the storage (similar
 * to offset_from_start in other functions) for the source, used to calculate appropriate alignment
 * padding.
 * @param dest_offset Same as @p source_offset, but for the destination storage.
 */
template <typename FirstType, typename... OtherTypes>
void UninitializedCopyMultiArrayDataRange(std::byte* source, std::byte* dest, size_t count,
                                          size_t source_size, size_t dest_size,
                                          size_t source_offset = 0, size_t dest_offset = 0) {
  std::uninitialized_copy_n(reinterpret_cast<FirstType*>(source), count,
                            reinterpret_cast<FirstType*>(dest));
  try {
    if constexpr (sizeof...(OtherTypes) != 0) {
      using FollowingType = std::tuple_element_t<0, std::tuple<OtherTypes...>>;
      const size_t padded_source_size =
          PaddedSize<FirstType, FollowingType>(source_size, source_offset);
      const size_t padded_dest_size = PaddedSize<FirstType, FollowingType>(dest_size, dest_offset);
      UninitializedCopyMultiArrayDataRange<OtherTypes...>(
          source + padded_source_size, dest + padded_dest_size, count, source_size, dest_size,
          source_offset + padded_source_size, dest_offset + padded_dest_size);
    }
  } catch (...) {
    std::destroy_n(reinterpret_cast<FirstType*>(dest), count);
    throw;
  }
}

}  // namespace details

/**
 * Tag type for the MultiArray constructor. When specified, initialization of
 * the values in the arrays is skipped.
 */
constexpr struct SkipInitializationType {
} kSkipInitialization;

/**
 * A MultiArray holds several dynamically allocated arrays that are of the same  size. It can be
 * useful to use instead of several separately declared arrays, because it only requires one
 * allocation for all arrays, and has to store less data: only one pointer and length for the
 * MultiArray, instead of those for each array. A possible use-case is for example to store the
 * data, model data, flags and weights for each measurement set row.
 *
 * More generally, this class is useful for situations where the arrays need to be consecutive for
 * best performance. A std::vector or std::array with an element type of a pair or tuple are
 * alternatives for this class when interleaving the different types is acceptable.
 *
 * For default constructable types, initialization may be skipped, in which the user should write
 * them on first access. The allocated storage is deallocated on destruction.
 *
 * The data are stored contiguously, and properly aligned by adding padding where necessary. To
 * enforce the smallest allocation possible, the types sould be sorted by alignment (types with
 * largest alignment first).
 *
 * Example:
 * @code
 * MultiArray<std::complex<double>, int, bool> triple_array(1000);
 * std::complex<double>* first_array = triple_array.Get<0>();
 * int* second_array = triple_array.Get<1>();
 * bool* third_array = triple_array.Get<2>();
 * @endcode
 */
template <typename... Types>
class MultiArray {
 public:
  using FirstType = std::tuple_element_t<0, std::tuple<Types...>>;

  constexpr MultiArray() = default;

  /**
   * Construct and allocate the data for multiple arrays of the given size.
   * @param size Number of elements in each individual array (not the combined
   * size)
   */
  explicit MultiArray(size_t size) : data_(Allocate(size)), size_(size) {
    try {
      details::Initialize<Types...>(data_, size_);
    } catch (...) {
      std::free(data_);
      throw;
    }
  }

  /**
   * Same as above, but without initializing the elements. This is only allowed for default
   * constructible types. The second parameter is a tag parameter that accepts
   * @c kSkipInitialization.
   */
  explicit MultiArray(size_t size, SkipInitializationType)
      requires(std::is_default_constructible_v<Types>&&...)
      : data_(Allocate(size)), size_(size) {}

  explicit MultiArray(MultiArray<Types...>&& source) : data_(source.data_), size_(source.size_) {
    source.data_ = nullptr;
    source.size_ = 0;
  }

  explicit MultiArray(const MultiArray<Types...>& source)
      : data_(Allocate(source.size_)), size_(source.size_) {
    details::UninitializedCopyMultiArrayData<Types...>(source.data_, data_, size_);
  }

  ~MultiArray() {
    details::Destroy<Types...>(data_, size_);
    std::free(data_);
  }

  MultiArray<Types...>& operator=(MultiArray<Types...>&& rhs) {
    if (this == &rhs) return *this;
    details::Destroy<Types...>(data_, size_);
    std::free(data_);
    data_ = rhs.data_;
    size_ = rhs.size_;
    rhs.data_ = nullptr;
    rhs.size_ = 0;
    return *this;
  }

  MultiArray<Types...>& operator=(const MultiArray<Types...>& rhs) {
    if (this == &rhs) return *this;
    if (size_ == rhs.size_) {
      details::InitializedCopyMultiArrayData<Types...>(rhs.data_, data_, size_);
    } else {
      Clear();
      data_ = Allocate(rhs.size_);
      size_ = rhs.size_;
      details::UninitializedCopyMultiArrayData<Types...>(rhs.data_, data_, size_);
    }
    return *this;
  }

  constexpr explicit operator bool() const { return size_; }

  /**
   * Number of elements stored in each array.
   */
  constexpr size_t Size() const { return size_; }

  void Clear() {
    details::Destroy<Types...>(data_, size_);
    std::free(data_);
    data_ = nullptr;
    size_ = 0;
  }

  /**
   * Resize all arrays. If the new size is smaller than the current size, the
   * arrays are truncated. If it is larger, the contents of the arrays remain
   * and new elements are value initialized. If initialization is not desired,
   * an alternative way to do the resize is by moving a new multi array over
   * the old one.
   */
  void Resize(size_t new_size) {
    if (new_size != size_) {
      std::byte* new_data = Allocate(new_size);
      try {
        details::UninitializedCopyMultiArrayDataRange<Types...>(
            data_, new_data, std::min(size_, new_size), size_, new_size);
      } catch (...) {
        std::free(new_data);
        throw;
      }
      try {
        if (new_size > size_) details::InitializeEndRange<Types...>(new_data, new_size, size_);
      } catch (...) {
        details::DestroyRange<Types...>(new_data, new_size, size_);
        std::free(new_data);
        throw;
      }
      details::Destroy<Types...>(data_, size_);
      std::free(data_);
      data_ = new_data;
      size_ = new_size;
    }
  }

  /**
   * Total size in bytes of the allocated storage. This includes padding and rounding up according
   * to allocation rules.
   */
  constexpr size_t ByteLength() const { return ByteLength(size_); }

  /**
   * Retrieve one of the stored arrays. The return type of this function is
   * a pointer to the element corresponding to the provided index,
   * e.g.:
   * @code
   * MultiArray<double,short,bool> a;
   * a.Get(0); // returns a double*
   * a.Get(2); // returns a bool*
   * @endcode
   * If the MultiArray is @c const, then a @c const pointer is returned.
   */
  template <size_t index>
  constexpr std::tuple_element_t<index, std::tuple<Types...>>* Get() {
    return details::Get<index, Types...>(data_, size_);
  }

  template <size_t index>
  constexpr const std::tuple_element_t<index, std::tuple<Types...>>* Get() const {
    return details::Get<index, Types...>(data_, size_);
  }

  /**
   * Like @ref Get(), this retrieves the nth array, but then returns it
   * as a span. This makes it easy to iterate over an array, e.g.:
   * @code
   * MultiArray<int, bool> arr(10);
   * for(int& value : arr.Span<0>())
   *   value = 3;
   * @endcode
   */
  template <size_t index>
  constexpr std::span<std::tuple_element_t<index, std::tuple<Types...>>> Span() {
    return std::span(Get<index>(), size_);
  }

  template <size_t index>
  constexpr std::span<const std::tuple_element_t<index, std::tuple<Types...>>> Span() const {
    return std::span(Get<index>(), size_);
  }

 private:
  static constexpr size_t ByteLength(size_t size) {
    constexpr size_t alignment = details::MaxAlignment<Types...>();
    return details::RoundUp(details::AlignedMultiArraySize<Types...>(size), alignment);
  }

  static std::byte* Allocate(size_t size) {
    if (size == 0) return nullptr;
    constexpr size_t alignment = details::MaxAlignment<Types...>();
    void* data = std::aligned_alloc(alignment, ByteLength(size));
    if (data == nullptr) throw std::bad_alloc();
    return reinterpret_cast<std::byte*>(data);
  }

  std::byte* data_ = nullptr;
  size_t size_ = 0;
};

}  // namespace aocommon

#endif
