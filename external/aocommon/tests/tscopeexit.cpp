#include <boost/test/unit_test.hpp>

#include <optional>

#include <aocommon/scopeexit.h>

using aocommon::ScopeExit;

BOOST_AUTO_TEST_SUITE(scope_exit)

BOOST_AUTO_TEST_CASE(executes_on_destruction) {
  bool executed = false;
  {
    aocommon::ScopeExit scope_exit([&]() { executed = true; });
    BOOST_CHECK(!executed);
  }
  BOOST_CHECK(executed);
}

BOOST_AUTO_TEST_CASE(release) {
  bool executed = false;
  {
    aocommon::ScopeExit scope_exit([&]() { executed = true; });
    BOOST_CHECK(!executed);
    scope_exit.Release();
    BOOST_CHECK(!executed);
  }
  BOOST_CHECK(!executed);
}

BOOST_AUTO_TEST_CASE(move_construct) {
  bool executed = false;
  auto function = [&]() { executed = true; };
  std::optional<aocommon::ScopeExit<decltype(function)>> scope_exit(std::move(function));
  BOOST_CHECK(!executed);
  {
    aocommon::ScopeExit moved_scope_exit(std::move(*scope_exit));
    BOOST_CHECK(!executed);
    scope_exit->Release();
    scope_exit.reset();
    BOOST_CHECK(!executed);
  }
  BOOST_CHECK(executed);
}

BOOST_AUTO_TEST_SUITE_END()
