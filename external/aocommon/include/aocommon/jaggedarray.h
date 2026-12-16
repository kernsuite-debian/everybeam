#ifndef JAGGED_ARRAY_H_
#define JAGGED_ARRAY_H_

#include <cassert>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace aocommon {

/**
 * A jagged array is a two-dimensional array where the columns don't have to have
 * the same number of elements. Functionally, it is therefore similar to a vector
 * of vectors. This class is however more performant, because it stores the data
 * flattened, which improves data locality.
 *
 * This class is aimed at jagged arrays with a static structure, i.e. one where
 * the number of rows and number of elements per row don't change after
 * initializing the array.
 *
 * The indexing type is templated and defaults to uint32_t, to limit the memory
 * needed for the indices array, thereby making the cache more effective. In
 * case really large jagged array are expected, use size_t as indexing type.
 */
template <typename T, typename IndexType = std::uint32_t>
class JaggedArray {
 public:
  JaggedArray() noexcept : indices_{0} {}

  JaggedArray(std::span<const std::vector<T>> data) { SetData(data); }

  JaggedArray(std::vector<std::vector<T>>&& data) { SetData(std::move(data)); }

  JaggedArray(const JaggedArray<T, IndexType>&) = default;
  JaggedArray(JaggedArray<T, IndexType>&&) noexcept = default;

  JaggedArray& operator=(const JaggedArray<T, IndexType>&) = default;
  JaggedArray& operator=(JaggedArray<T, IndexType>&&) = default;

  friend bool operator==(const JaggedArray& lhs, const JaggedArray& rhs) noexcept {
    return lhs.indices_ == rhs.indices_ && lhs.data_ == rhs.data_;
  }
  friend bool operator!=(const JaggedArray& lhs, const JaggedArray& rhs) noexcept {
    return lhs.indices_ != rhs.indices_ || lhs.data_ != rhs.data_;
  }

  bool Empty() const { return data_.empty(); }

  void Clear() {
    data_.clear();
    indices_.assign(1, 0);
  }

  void Assign(std::span<const std::vector<T>> data) {
    data_.clear();
    indices_.clear();
    SetData(data);
  }

  std::size_t RowCount() const { return indices_.size() - 1; }

  std::size_t NTotalValues() const { return data_.size(); }

  IndexType RowSize(std::size_t row_index) const {
    assert(row_index < RowCount());
    return indices_[row_index + 1] - indices_[row_index];
  }

  std::span<T> operator[](std::size_t row_index) {
    assert(row_index < RowCount());
    return std::span<T>(&data_[indices_[row_index]], RowSize(row_index));
  }

  std::span<const T> operator[](std::size_t row_index) const {
    assert(row_index < RowCount());
    return std::span<const T>(&data_[indices_[row_index]], RowSize(row_index));
  }

  T& Get(std::size_t row_index, std::size_t column_index) {
    assert(row_index < RowCount());
    assert(column_index < RowSize(row_index));
    return data_[indices_[row_index] + column_index];
  }

  const T& Get(std::size_t row_index, std::size_t column_index) const {
    assert(row_index < RowCount());
    assert(column_index < RowSize(row_index));
    return data_[indices_[row_index] + column_index];
  }

  std::span<T> AppendRow(std::size_t row_size) {
    const std::size_t start_size = data_.size();
    assert(start_size + row_size <= std::numeric_limits<IndexType>::max());
    data_.resize(start_size + row_size);
    indices_.push_back(data_.size());
    return std::span<T>(&data_[start_size], row_size);
  }

  std::span<T> AppendRow(std::span<const T> new_row_data) {
    const std::size_t start_size = data_.size();
    const std::size_t row_size = new_row_data.size();
    assert(start_size + row_size <= std::numeric_limits<IndexType>::max());
    data_.insert(data_.end(), new_row_data.begin(), new_row_data.end());
    indices_.push_back(data_.size());
    return std::span<T>(&data_[start_size], row_size);
  }

  /**
   * Overload with narrow template to support adding an array of
   * move-only types.
   */
  template <class U>
  requires std::same_as<U, T> std::span<T> AppendRow(std::span<U> new_row_data) {
    const std::size_t start_size = data_.size();
    const std::size_t row_size = new_row_data.size();
    assert(start_size + row_size <= std::numeric_limits<IndexType>::max());
    data_.insert(data_.end(), std::make_move_iterator(new_row_data.begin()),
                 std::make_move_iterator(new_row_data.end()));
    indices_.push_back(data_.size());
    return std::span<T>(&data_[start_size], row_size);
  }

  void RemoveRow() {
    assert(!Empty());
    indices_.pop_back();
    const std::size_t new_size = indices_.back();
    data_.resize(new_size);
  }

 private:
  void SetData(std::span<const std::vector<T>> new_data) {
    indices_.reserve(new_data.size() + 1);
    IndexType index = 0;
    for (const std::vector<T>& row : new_data) {
      indices_.emplace_back(index);
      assert(index + row.size() <= std::numeric_limits<IndexType>::max());
      index += row.size();
    }
    indices_.emplace_back(index);

    data_.reserve(index);
    for (const std::vector<T>& row : new_data) {
      data_.insert(data_.end(), row.begin(), row.end());
    }
  }

  void SetData(std::vector<std::vector<T>>&& new_data) {
    indices_.reserve(new_data.size() + 1);
    IndexType index = 0;
    for (const std::vector<T>& row : new_data) {
      indices_.emplace_back(index);
      assert(index + row.size() <= std::numeric_limits<IndexType>::max());
      index += row.size();
    }
    indices_.emplace_back(index);

    data_.reserve(index);
    for (std::vector<T>& row : new_data) {
      data_.insert(data_.end(), std::make_move_iterator(row.begin()),
                   std::make_move_iterator(row.end()));
    }
  }

  std::vector<T> data_;
  std::vector<IndexType> indices_;
};

/**
 * Sets a single vector in a vector-of-vector structure. If the outer or inner vector
 * is not large enough, they are resized so that the value fits.
 */
template <typename T>
T& GetJaggedValue(std::vector<std::vector<T>>& data, std::size_t row_index,
                  std::size_t column_index) {
  if (data.size() <= row_index) data.resize(row_index + 1);
  if (data[row_index].size() <= column_index) data[row_index].resize(column_index + 1);
  return data[row_index][column_index];
}

/**
 * Same as previous overload, but allows setting the value to which any newly added values are
 * initialized.
 */
template <typename T>
T& GetJaggedValue(std::vector<std::vector<T>>& data, std::size_t row_index,
                  std::size_t column_index, std::size_t default_value) {
  if (data.size() <= row_index) data.resize(row_index + 1);
  if (data[row_index].size() <= column_index)
    data[row_index].resize(column_index + 1, default_value);
  return data[row_index][column_index];
}

}  // namespace aocommon

#endif
