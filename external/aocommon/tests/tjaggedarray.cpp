#include <aocommon/jaggedarray.h>

#include <boost/test/unit_test.hpp>

using aocommon::GetJaggedValue;
using aocommon::JaggedArray;

std::vector<std::vector<int>> kInputDataA{{10, 20, 30}, {}, {50, 60, 70, 80, 90}, {100}};

std::vector<std::vector<int>> kInputDataB{{}, {100}, {}};

BOOST_AUTO_TEST_SUITE(jagged_array)

BOOST_AUTO_TEST_CASE(basic) {
  const JaggedArray<int> empty;
  BOOST_CHECK(empty.Empty());
  BOOST_CHECK_EQUAL(empty.RowCount(), 0);
  BOOST_CHECK_EQUAL(empty.NTotalValues(), 0);
  BOOST_CHECK(empty == empty);

  JaggedArray<int> filled(kInputDataA);
  BOOST_CHECK(!filled.Empty());
  BOOST_CHECK_EQUAL(filled.RowCount(), 4);
  BOOST_CHECK_EQUAL(filled.NTotalValues(), 9);
  BOOST_CHECK(filled == filled);

  for (size_t row = 0; row != kInputDataA.size(); ++row) {
    BOOST_REQUIRE_EQUAL(filled.RowSize(row), kInputDataA[row].size());
    BOOST_REQUIRE_EQUAL(filled[row].size(), kInputDataA[row].size());
    for (size_t i = 0; i != kInputDataA[row].size(); ++i) {
      BOOST_CHECK_EQUAL(filled[row][i], kInputDataA[row][i]);
      BOOST_CHECK_EQUAL(filled.Get(row, i), kInputDataA[row][i]);
    }
  }

  JaggedArray<int> also_empty(std::vector<std::vector<int>>{});
  BOOST_CHECK(empty == also_empty);
  BOOST_CHECK(filled != empty);
}

BOOST_AUTO_TEST_CASE(assign) {
  JaggedArray<int> filled(kInputDataA);
  filled.Assign(kInputDataB);
  BOOST_CHECK(!filled.Empty());
  BOOST_CHECK_EQUAL(filled.RowCount(), 3);
  BOOST_CHECK_EQUAL(filled.NTotalValues(), 1);
  for (size_t row = 0; row != kInputDataB.size(); ++row) {
    BOOST_REQUIRE_EQUAL(filled.RowSize(row), kInputDataB[row].size());
    BOOST_REQUIRE_EQUAL(filled[row].size(), kInputDataB[row].size());
  }
  BOOST_CHECK_EQUAL(filled[1][0], 100);
}

BOOST_AUTO_TEST_CASE(clear) {
  JaggedArray<int> filled(kInputDataA);
  filled.Clear();
  BOOST_CHECK(filled.Empty());
  BOOST_CHECK_EQUAL(filled.RowCount(), 0);
  BOOST_CHECK_EQUAL(filled.NTotalValues(), 0);
}

BOOST_AUTO_TEST_CASE(append_and_remove) {
  JaggedArray<int> ja;

  // Test row size overload
  const std::span row_a = ja.AppendRow(7);

  BOOST_REQUIRE_EQUAL(ja.RowCount(), 1);
  BOOST_CHECK_EQUAL(ja.NTotalValues(), 7);
  BOOST_CHECK_EQUAL(row_a.size(), 7);
  BOOST_CHECK_EQUAL(ja[0].size(), 7);
  for (const int value : row_a) BOOST_CHECK_EQUAL(value, 0);
  for (const int value : ja[0]) BOOST_CHECK_EQUAL(value, 0);

  // Test row data (span) overload
  const std::array kRowValues{10, 20, 30};
  const std::span row_b = ja.AppendRow(std::array(kRowValues));

  BOOST_REQUIRE_EQUAL(ja.RowCount(), 2);
  BOOST_CHECK_EQUAL(ja.NTotalValues(), 10);
  BOOST_CHECK_EQUAL(row_b.size(), 3);
  BOOST_CHECK_EQUAL(ja[0].size(), 7);
  BOOST_CHECK_EQUAL(ja[1].size(), 3);
  for (const int value : ja[0]) BOOST_CHECK_EQUAL(value, 0);
  BOOST_CHECK_EQUAL_COLLECTIONS(row_b.begin(), row_b.end(), kRowValues.begin(), kRowValues.end());
  BOOST_CHECK_EQUAL_COLLECTIONS(ja[1].begin(), ja[1].end(), kRowValues.begin(), kRowValues.end());

  // Test adding empty row
  ja.AppendRow({});
  BOOST_REQUIRE_EQUAL(ja.RowCount(), 3);
  BOOST_CHECK_EQUAL(ja.NTotalValues(), 10);
  BOOST_CHECK_EQUAL(ja[0].size(), 7);
  BOOST_CHECK_EQUAL(ja[1].size(), 3);
  BOOST_CHECK_EQUAL(ja[2].size(), 0);
  for (const int value : ja[0]) BOOST_CHECK_EQUAL(value, 0);
  BOOST_CHECK_EQUAL_COLLECTIONS(ja[1].begin(), ja[1].end(), kRowValues.begin(), kRowValues.end());

  // Test removing rows
  ja.RemoveRow();
  BOOST_REQUIRE_EQUAL(ja.RowCount(), 2);
  BOOST_CHECK_EQUAL(ja.NTotalValues(), 10);
  BOOST_CHECK_EQUAL(ja[0].size(), 7);
  BOOST_CHECK_EQUAL(ja[1].size(), 3);
  for (const int value : ja[0]) BOOST_CHECK_EQUAL(value, 0);
  BOOST_CHECK_EQUAL_COLLECTIONS(ja[1].begin(), ja[1].end(), kRowValues.begin(), kRowValues.end());

  ja.RemoveRow();
  BOOST_REQUIRE_EQUAL(ja.RowCount(), 1);
  BOOST_CHECK_EQUAL(ja.NTotalValues(), 7);
  BOOST_CHECK_EQUAL(ja[0].size(), 7);
  for (const int value : ja[0]) BOOST_CHECK_EQUAL(value, 0);

  ja.RemoveRow();
  BOOST_CHECK_EQUAL(ja.RowCount(), 0);
  BOOST_CHECK_EQUAL(ja.NTotalValues(), 0);
  BOOST_CHECK(ja == JaggedArray<int>());

  // Compilation test to see if this is not giving an ambiguous overload.
  std::vector<int> new_row;
  ja.AppendRow(new_row);
  BOOST_CHECK_EQUAL(ja.RowCount(), 1);
}

BOOST_AUTO_TEST_CASE(move_only_type) {
  std::vector<std::vector<std::unique_ptr<int>>> v;
  GetJaggedValue(v, 2, 3) = std::make_unique<int>(7);
  JaggedArray<std::unique_ptr<int>> jagged_array(std::move(v));
  BOOST_REQUIRE_EQUAL(jagged_array.RowCount(), 3);
  BOOST_REQUIRE_EQUAL(jagged_array.RowSize(2), 4);
  BOOST_CHECK_EQUAL(*jagged_array.Get(2, 3), 7);

  std::vector<std::unique_ptr<int>> row;
  row.push_back(std::make_unique<int>(37));
  jagged_array.AppendRow(std::span<std::unique_ptr<int>>(row));
  BOOST_REQUIRE_EQUAL(jagged_array.RowCount(), 4);
  BOOST_CHECK_EQUAL(*jagged_array.Get(3, 0), 37);
}

BOOST_AUTO_TEST_CASE(get_jagged_values) {
  std::vector<std::vector<int>> v;
  int& value_a = GetJaggedValue<int>(v, 2, 0);

  BOOST_REQUIRE_EQUAL(v.size(), 3);
  BOOST_REQUIRE_EQUAL(v[2].size(), 1);
  BOOST_CHECK_EQUAL(v[2][0], 0);
  BOOST_CHECK_EQUAL(value_a, 0);
  value_a = 42;
  BOOST_CHECK_EQUAL(v[2][0], 42);

  int& value_b = GetJaggedValue<int>(v, 1, 4, 1982);
  BOOST_REQUIRE_EQUAL(v.size(), 3);
  BOOST_REQUIRE_EQUAL(v[1].size(), 5);
  BOOST_CHECK_EQUAL(v[2].size(), 1);
  BOOST_CHECK_EQUAL(v[1][4], 1982);
  BOOST_CHECK_EQUAL(value_b, 1982);
  BOOST_CHECK_EQUAL(v[2][0], 42);
  value_b = 37;
  BOOST_CHECK_EQUAL(value_b, 37);

  int& value_c = GetJaggedValue<int>(v, 1, 3, 4);
  BOOST_CHECK_EQUAL(v.size(), 3);
  BOOST_CHECK_EQUAL(v[1].size(), 5);
  BOOST_CHECK_EQUAL(v[2].size(), 1);
  BOOST_CHECK_EQUAL(v[1][4], 37);
  BOOST_CHECK_EQUAL(v[2][0], 42);
  BOOST_CHECK_EQUAL(value_c, 1982);
}

BOOST_AUTO_TEST_SUITE_END()
