#include "reordering/msselection.h"

#include <boost/test/unit_test.hpp>

namespace schaapcommon::reordering {

BOOST_AUTO_TEST_SUITE(ms_selection)

BOOST_AUTO_TEST_CASE(is_unset) {
  BOOST_CHECK(MSSelection().IsUnset());
  MSSelection selection;
  selection.SetInterval(0, 10);
  BOOST_CHECK(!selection.IsUnset());
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace schaapcommon::reordering
