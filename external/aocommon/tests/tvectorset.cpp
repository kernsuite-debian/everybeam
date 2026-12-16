#include <aocommon/vectorset.h>

#include <cstdint>

#include <boost/test/unit_test.hpp>

using aocommon::VectorSet;

BOOST_AUTO_TEST_SUITE(vector_set)

BOOST_AUTO_TEST_CASE(empty) {
  const VectorSet<size_t> set;
  BOOST_CHECK(set.Empty());
  BOOST_CHECK_EQUAL(set.Size(), 0);
  BOOST_CHECK(set.begin() == set.end());
  BOOST_CHECK(!set.Contains(3));
  BOOST_CHECK(set.Find(3) == set.end());
}

BOOST_AUTO_TEST_CASE(insertion) {
  VectorSet<unsigned char> set;
  BOOST_CHECK(set.Insert(1));
  BOOST_CHECK(!set.Empty());
  BOOST_CHECK_EQUAL(set.Size(), 1);
  BOOST_CHECK(set.begin() != set.end());
  BOOST_CHECK(set.Contains(1));
  BOOST_CHECK(!set.Contains(0));
  BOOST_CHECK(!set.Contains(10));
  BOOST_CHECK(set.Find(1) == set.begin());
  BOOST_CHECK(set.Find(0) == set.end());
  BOOST_CHECK(set.Find(10) == set.end());
  BOOST_CHECK(*set.begin() == 1);

  BOOST_CHECK(set.Insert(0));
  BOOST_CHECK_EQUAL(set.Size(), 2);
  BOOST_CHECK(set.Contains(0));
  BOOST_CHECK(set.Contains(1));
  BOOST_CHECK(!set.Contains(2));

  BOOST_CHECK(!set.Insert(1));
  BOOST_CHECK_EQUAL(set.Size(), 2);
  BOOST_CHECK(set.Contains(0));
  BOOST_CHECK(set.Contains(1));
  BOOST_CHECK(!set.Contains(2));
}

BOOST_AUTO_TEST_CASE(iteration) {
  const VectorSet<unsigned short> set{7, 13, 14, 3};
  BOOST_CHECK_EQUAL(set.Size(), 4);
  VectorSet<unsigned short>::const_iterator iter = set.begin();
  BOOST_CHECK_EQUAL(*iter, 3);
  ++iter;
  BOOST_CHECK_EQUAL(*iter, 7);
  ++iter;
  BOOST_CHECK_EQUAL(*iter, 13);
  ++iter;
  BOOST_CHECK_EQUAL(*iter, 14);
  ++iter;
  BOOST_CHECK(iter == set.end());
}

BOOST_AUTO_TEST_CASE(erase) {
  VectorSet<size_t> empty;
  BOOST_CHECK(!empty.Erase(5));
  BOOST_CHECK(empty.Empty());

  VectorSet set{7u, 13u, 14u, 3u};
  BOOST_CHECK(!set.Erase(5));
  BOOST_CHECK(set.Erase(13));
  BOOST_CHECK_EQUAL(set.Size(), 3);
  BOOST_CHECK(set.Erase(14));
  BOOST_CHECK_EQUAL(set.Size(), 2);
  BOOST_CHECK(set.Erase(3));
  BOOST_CHECK_EQUAL(set.Size(), 1);
  BOOST_CHECK(set.Erase(7));
  BOOST_CHECK_EQUAL(set.Size(), 0);
  BOOST_CHECK(!set.Erase(0));
  BOOST_CHECK_EQUAL(set.Size(), 0);
}

BOOST_AUTO_TEST_CASE(clear) {
  VectorSet<unsigned> empty;
  empty.Clear();
  BOOST_CHECK_EQUAL(empty.Size(), 0);

  VectorSet set{7u, 13u, 14u, 3u};
  set.Clear();
  BOOST_CHECK_EQUAL(set.Size(), 0);
}

BOOST_AUTO_TEST_CASE(data_constructors) {
  const std::set<size_t> data_a{1, 9, 8, 2};
  const VectorSet<size_t> a(data_a);
  BOOST_CHECK_EQUAL_COLLECTIONS(a.begin(), a.end(), data_a.begin(), data_a.end());

  const std::array<size_t, 6> data_b{3, 1, 4, 1, 5, 9};
  const std::array<size_t, 5> expected_b{1, 3, 4, 5, 9};
  const VectorSet<size_t> b1(data_b);
  BOOST_CHECK_EQUAL_COLLECTIONS(b1.begin(), b1.end(), expected_b.begin(), expected_b.end());
  const VectorSet<size_t> b2(data_b.begin(), data_b.end());
  BOOST_CHECK_EQUAL_COLLECTIONS(b2.begin(), b2.end(), expected_b.begin(), expected_b.end());
}

BOOST_AUTO_TEST_CASE(reserve) {
  VectorSet<std::uint8_t> set;
  set.Reserve(10);
  BOOST_CHECK_EQUAL(set.Size(), 0);
  set.Insert(4);
  set.Insert(0);
  set.Insert(6);
  BOOST_CHECK_EQUAL(set.Size(), 3);
  set.Reserve(1);
  BOOST_CHECK_EQUAL(set.Size(), 3);
  set.Reserve(20);
  BOOST_CHECK_EQUAL(set.Size(), 3);
}

BOOST_AUTO_TEST_CASE(store_enum) {
  enum class MyEnum { A, B, C };
  VectorSet<MyEnum> set{MyEnum::B, MyEnum::C};
  BOOST_CHECK(!set.Contains(MyEnum::A));
  BOOST_CHECK(set.Contains(MyEnum::B));
  BOOST_CHECK(set.Contains(MyEnum::C));
  BOOST_CHECK_EQUAL(set.Size(), 2);
  BOOST_CHECK(!set.Erase(MyEnum::A));
  BOOST_CHECK(set.Erase(MyEnum::B));
}

BOOST_AUTO_TEST_SUITE_END()
