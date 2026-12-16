#include <aocommon/logger.h>

#include <iostream>
#include <sstream>
#include <vector>

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>
#include <boost/test/tools/output_test_stream.hpp>

BOOST_AUTO_TEST_SUITE(logger)

BOOST_AUTO_TEST_CASE(set_verbosity) {
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kVerbose);
  BOOST_CHECK_EQUAL(aocommon::Logger::IsVerbose(), true);
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);
  BOOST_CHECK_EQUAL(aocommon::Logger::IsVerbose(), false);
}

BOOST_AUTO_TEST_CASE(log_memory) {
  aocommon::Logger::SetLogTime(false);
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);
  aocommon::Logger::SetLogMemory(true);
  std::stringstream output;
  aocommon::LogReceiver log_receiver(output);
  log_receiver.Info << "Test line.\n";
  BOOST_CHECK_NE(output.str().find(" GB] Test line."), std::string::npos);

  output = std::stringstream();
  aocommon::Logger::SetLogMemory(false);
  log_receiver.Info << "Test line.\n";
  BOOST_CHECK_EQUAL(output.str(), "Test line.\n");
}

BOOST_AUTO_TEST_CASE(logreceiver_messages) {
  aocommon::Logger::SetLogTime(false);
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);
  aocommon::Logger::SetLogMemory(false);

  std::stringstream output;
  aocommon::LogReceiver log_receiver(output);

  std::string str = "is a";
  log_receiver.Info << "T" << 'h' << "is" << ' ' << str;
  BOOST_CHECK_EQUAL(output.str(), "This is a");

  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kQuiet);
  log_receiver.Info << " quiet ";
  BOOST_CHECK_EQUAL(output.str(), "This is a");

  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);

  log_receiver.Info << " test.";
  BOOST_CHECK_EQUAL(output.str(), "This is a test.");

  const size_t my_size_t = 10;
  const double my_double = 9.999;
  log_receiver.Info << " Numerical output? " << my_size_t << "/" << my_double << ".";
  BOOST_CHECK_EQUAL(output.str(), "This is a test. Numerical output? 10/9.999.");
}

BOOST_DATA_TEST_CASE(logreceiver_verbosity, boost::unit_test::data::make({false, true}), verbose) {
  aocommon::Logger::SetLogMemory(false);
  aocommon::Logger::SetLogTime(false);
  aocommon::Logger::SetVerbosity(verbose ? aocommon::LogVerbosityLevel::kVerbose
                                         : aocommon::LogVerbosityLevel::kQuiet);
  const std::string kDebugString = "Debug";
  const std::string kInfoString = "Info";
  const std::string kWarnString = "Warning";
  const std::string kErrorString = "Error";
  const std::string kFatalString = "Fatal";

  std::stringstream stream;
  aocommon::LogReceiver log_receiver(stream);
  log_receiver.Debug << kDebugString;
  log_receiver.Info << kInfoString;
  log_receiver.Warn << kWarnString;
  log_receiver.Error << kErrorString;
  log_receiver.Fatal << kFatalString;
  if (verbose) {
    BOOST_CHECK_EQUAL(stream.str(),
                      kDebugString + kInfoString + kWarnString + kErrorString + kFatalString);
  } else {
    BOOST_CHECK_EQUAL(stream.str(), kErrorString + kFatalString);
  }
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);
}

BOOST_AUTO_TEST_CASE(logreceiver_set_stream) {
  aocommon::Logger::SetLogMemory(false);
  aocommon::Logger::SetLogTime(false);
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);

  const std::string kTestString1 = "Test\n";
  const std::string kTestString2 = "42\n";

  std::stringstream stream;
  aocommon::LogReceiver log_receiver(stream);
  log_receiver.Fatal << kTestString1;
  BOOST_CHECK_EQUAL(stream.str(), kTestString1);

  std::stringstream new_stream;
  log_receiver.SetStream(new_stream);
  log_receiver.Fatal << kTestString2;
  BOOST_CHECK_EQUAL(stream.str(), kTestString1);
  BOOST_CHECK_EQUAL(new_stream.str(), kTestString2);
}

// Ensure that creating a vector of LogReceiver objects is posible.
// This is mainly a compile-time test.
BOOST_AUTO_TEST_CASE(logreceiver_vector) {
  std::vector<aocommon::LogReceiver> vector;
  vector.emplace_back();
  BOOST_CHECK_EQUAL(vector.size(), 1);
}

BOOST_AUTO_TEST_CASE(log_time_placement) {
  aocommon::Logger::SetLogTime(true);
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  // An empty message should not yet cause time to be logged
  logger.Info << "";
  logger.Info.Flush();
  BOOST_CHECK_EQUAL(stream.str(), "");
  // A message without newline should cause time to be logged
  const std::string kMessage = "Hi world!";
  logger.Info << kMessage;
  logger.Info.Flush();
  const size_t log_size = stream.str().size();
  BOOST_CHECK_GT(log_size, kMessage.size());
  // The message should be the last thing in the stream
  BOOST_CHECK_EQUAL(stream.str().find(kMessage), stream.str().size() - kMessage.size());
  // Logging a newline should not yet cause time to be logged, but the newline
  // should be logged.
  logger.Info << '\n';
  BOOST_CHECK_EQUAL(stream.str().size(), log_size + 1);
}

BOOST_AUTO_TEST_CASE(log_timing, *boost::unit_test::disabled()) {
  // This test can be used to see if the displayed times are correct.
  aocommon::Logger::SetLogTime(true);
  aocommon::Logger::Info << "Message A before 1s wait\n";
  sleep(1);
  aocommon::Logger::Info << "Message B before 3s wait\n";
  sleep(3);
  aocommon::Logger::Info << "Message C before 1s wait\n";
  sleep(1);
  aocommon::Logger::Info << "No newline with 1s wait... ";
  sleep(1);
  aocommon::Logger::Info << "Again... ";
  sleep(1);
  aocommon::Logger::Info << "Again...\n";
  sleep(1);
  aocommon::Logger::Info << "Done\n";
}

BOOST_AUTO_TEST_SUITE_END()
