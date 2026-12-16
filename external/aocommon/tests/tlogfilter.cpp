#include <aocommon/logfilter.h>

#include <iostream>
#include <sstream>
#include <vector>

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>
#include <boost/test/tools/output_test_stream.hpp>

BOOST_AUTO_TEST_SUITE(log_filter)

BOOST_AUTO_TEST_CASE(filter_messages) {
  aocommon::Logger::SetLogTime(false);
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);
  aocommon::Logger::SetLogMemory(false);

  std::stringstream output;
  // Construct a log filter that filters out messages below warning level.
  aocommon::LogFilter log_filter(aocommon::LogLevel::kWarning, output);

  constexpr std::string_view kDebugMessage = "A debug message\n";
  constexpr std::string_view kInfoMessage = "An info message\n";
  constexpr std::string_view kWarningMessage = "A warning message\n";
  constexpr std::string_view kErrorMessage = "An error message\n";
  constexpr std::string_view kFatalMessage = "FATAL ERROR!\n";

  log_filter.Info << kInfoMessage;  // should be filtered
  BOOST_CHECK_EQUAL(output.str(), "");

  log_filter.Debug << kDebugMessage;  // should be filtered
  BOOST_CHECK_EQUAL(output.str(), "");

  log_filter.Warn << kWarningMessage;
  BOOST_CHECK_EQUAL(output.str(), kWarningMessage);

  log_filter.Debug << kDebugMessage;  // should be filtered
  BOOST_CHECK_EQUAL(output.str(), kWarningMessage);

  log_filter.Info << kInfoMessage;  // should be filteed
  BOOST_CHECK_EQUAL(output.str(), kWarningMessage);

  log_filter.Error << kErrorMessage;
  BOOST_CHECK_EQUAL(output.str(), std::string(kWarningMessage) + std::string(kErrorMessage));

  log_filter.Error << kFatalMessage;
  BOOST_CHECK_EQUAL(output.str(), std::string(kWarningMessage) + std::string(kErrorMessage) +
                                      std::string(kFatalMessage));
}

BOOST_AUTO_TEST_SUITE_END()
