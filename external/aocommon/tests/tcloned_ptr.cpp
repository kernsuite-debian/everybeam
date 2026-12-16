#include "aocommon/cloned_ptr.h"

#include <boost/test/unit_test.hpp>

using aocommon::cloned_ptr;

BOOST_AUTO_TEST_SUITE(cloned_pointer)

BOOST_AUTO_TEST_CASE(construct) {
  cloned_ptr<int> p1;
  BOOST_CHECK(!p1);
  BOOST_CHECK_EQUAL(p1.get(), nullptr);

  cloned_ptr<int> p2(nullptr);
  BOOST_CHECK(!p2);
  BOOST_CHECK_EQUAL(p2.get(), nullptr);

  int* data = new int(1337);
  cloned_ptr<int> p3(data);
  BOOST_CHECK(p3);
  BOOST_CHECK_EQUAL(p3.get(), data);

  cloned_ptr<int> p4(p3);
  BOOST_CHECK(p4);
  BOOST_CHECK_NE(p4.get(), data);
  BOOST_CHECK_EQUAL(*p4.get(), 1337);

  cloned_ptr<int> p5(std::move(p3));
  BOOST_CHECK(p5);
  BOOST_CHECK_EQUAL(p5.get(), data);
  BOOST_CHECK_EQUAL(*p5.get(), 1337);
  BOOST_CHECK(!p3);
}

BOOST_AUTO_TEST_CASE(reset) {
  cloned_ptr<int> p1(new int);
  p1.reset();
  BOOST_CHECK(!p1);

  p1.reset(new int(42));
  BOOST_CHECK(p1);
  BOOST_CHECK_EQUAL(*p1.get(), 42);
}

BOOST_AUTO_TEST_CASE(assign) {
  cloned_ptr<float> p1(new float(2));
  cloned_ptr<float> p2(new float(3));
  p2 = nullptr;
  BOOST_CHECK(!p2);
  p2 = p1;
  BOOST_CHECK(p2);
  BOOST_CHECK_NE(p1.get(), p2.get());
  const float* p1_data = p1.get();
  p2 = std::move(p1);
  BOOST_CHECK_EQUAL(p2.get(), p1_data);
  BOOST_CHECK(!p1);
}

BOOST_AUTO_TEST_CASE(dereference) {
  std::unique_ptr<char>* u = new std::unique_ptr<char>(new char(17));
  cloned_ptr<std::unique_ptr<char>> p2(u);
  BOOST_CHECK_EQUAL(&*p2, u);
  BOOST_CHECK_EQUAL(**p2, 17);
  BOOST_CHECK_EQUAL(*p2->get(), 17);
}

BOOST_AUTO_TEST_CASE(comparison) {
  cloned_ptr<float> p1;
  cloned_ptr<float> p2(new float(3));
  cloned_ptr<float> p3;

  BOOST_CHECK(p1 == nullptr);
  BOOST_CHECK(p2 != nullptr);

  BOOST_CHECK(p1 == p1);
  BOOST_CHECK(p1 == p3);
  BOOST_CHECK(p2 == p2);
  BOOST_CHECK(p1 != p2);
  BOOST_CHECK(p2 != p1);
  BOOST_CHECK(!(p1 == p2));
  BOOST_CHECK(!(p2 == p1));
  BOOST_CHECK(!(p1 != p1));
  BOOST_CHECK(!(p1 != p3));
  BOOST_CHECK(!(p2 != p2));
}

BOOST_AUTO_TEST_CASE(swap_function) {
  cloned_ptr<short> p1;
  cloned_ptr<short> p2(new short(1982));
  swap(p1, p2);
  BOOST_CHECK(!p2);
  BOOST_CHECK_EQUAL(*p1, 1982);
}

BOOST_AUTO_TEST_CASE(make_cloned_function) {
  const auto p1 = aocommon::make_cloned<bool>(true);
  BOOST_CHECK(*p1);

  const auto p2 = aocommon::make_cloned<std::vector<int>>(2, 3);
  BOOST_REQUIRE_EQUAL(p2->size(), 2);
  BOOST_CHECK_EQUAL((*p2)[0], 3);
  BOOST_CHECK_EQUAL((*p2)[1], 3);
}

BOOST_AUTO_TEST_SUITE_END()
