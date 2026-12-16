#include <aocommon/logger.h>
#include <aocommon/progressbar.h>

#include <optional>
#include <sstream>

#include <boost/test/unit_test.hpp>

using aocommon::ProgressBar;

namespace {

void TestEarlyEnding(bool abort) {
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  std::optional<ProgressBar> bar;
  bar.emplace("Task", logger.Info);
  bar->SetStyle("start ", "1st half2nd half", "end");

  bar->SetProgress(50, 100);
  BOOST_CHECK_EQUAL(stream.str(), "Task: start 1st half");

  if (abort) {
    bar->Abort();
    BOOST_CHECK_EQUAL(stream.str(), "Task: start 1st half\n");
  }

  bar.reset();
  BOOST_CHECK_EQUAL(stream.str(), "Task: start 1st half\n");
}

}  // namespace

BOOST_AUTO_TEST_SUITE(progress_bar)

struct LogFixture {
  LogFixture() {
    aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);
    aocommon::Logger::SetLogTime(false);
    aocommon::Logger::SetLogMemory(false);
  }
};

BOOST_FIXTURE_TEST_CASE(normal_use, LogFixture) {
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  std::optional<ProgressBar> bar;
  bar.emplace("Task 1", logger.Info);
  bar->SetStyle("0%", "....10%....20%....30%....40%....50%....60%....70%....80%....90%....100",
                "%");

  BOOST_CHECK_EQUAL(stream.str(), "");

  bar->SetProgress(1, 1000);
  BOOST_CHECK_EQUAL(stream.str(), "Task 1: 0%");

  bar->SetProgress(1, 70);
  BOOST_CHECK_EQUAL(stream.str(), "Task 1: 0%.");

  bar->SetProgress(10, 100);
  BOOST_CHECK_EQUAL(stream.str(), "Task 1: 0%....10%");

  bar->SetProgress(20, 100);
  BOOST_CHECK_EQUAL(stream.str(), "Task 1: 0%....10%....20%");

  bar->SetProgress(30, 100);
  BOOST_CHECK_EQUAL(stream.str(), "Task 1: 0%....10%....20%....30%");

  bar->SetProgress(20, 100);
  BOOST_CHECK_EQUAL(stream.str(), "Task 1: 0%....10%....20%....30%");

  bar->SetProgress(90, 100);
  BOOST_CHECK_EQUAL(stream.str(),
                    "Task 1: 0%....10%....20%....30%....40%....50%....60%....70%....80%....90%");

  bar->SetProgress(99, 100);
  BOOST_CHECK_EQUAL(
      stream.str(),
      "Task 1: 0%....10%....20%....30%....40%....50%....60%....70%....80%....90%....10");

  bar->SetProgress(999, 1000);
  BOOST_CHECK_EQUAL(
      stream.str(),
      "Task 1: 0%....10%....20%....30%....40%....50%....60%....70%....80%....90%....10");

  bar->SetProgress(100, 100);
  BOOST_CHECK_EQUAL(stream.str(),
                    "Task 1: "
                    "0%....10%....20%....30%....40%....50%....60%....70%....80%....90%....100%\n");

  bar.reset();
  BOOST_CHECK_EQUAL(stream.str(),
                    "Task 1: "
                    "0%....10%....20%....30%....40%....50%....60%....70%....80%....90%....100%\n");
}

BOOST_FIXTURE_TEST_CASE(early_destruction, LogFixture) { TestEarlyEnding(false); }

BOOST_FIXTURE_TEST_CASE(abort, LogFixture) { TestEarlyEnding(true); }

BOOST_FIXTURE_TEST_CASE(move_construct, LogFixture) {
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  std::optional<ProgressBar> bar;
  bar.emplace("T", logger.Info);
  bar->SetStyle("a", "bc", "d");

  bar->SetProgress(1, 2);
  BOOST_CHECK_EQUAL(stream.str(), "T: ab");

  std::optional<ProgressBar> new_bar(std::move(bar));
  BOOST_CHECK_EQUAL(stream.str(), "T: ab");

  bar.reset();
  BOOST_CHECK_EQUAL(stream.str(), "T: ab");

  new_bar->SetProgress(2, 2);
  BOOST_CHECK_EQUAL(stream.str(), "T: abcd\n");

  new_bar.reset();
  BOOST_CHECK_EQUAL(stream.str(), "T: abcd\n");
}

BOOST_FIXTURE_TEST_CASE(move_assign, LogFixture) {
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  std::optional<ProgressBar> bar;
  bar.emplace("T", logger.Info);
  bar->SetStyle("a", "bc", "d");

  bar->SetProgress(1, 2);
  BOOST_CHECK_EQUAL(stream.str(), "T: ab");

  std::optional<ProgressBar> new_bar;
  new_bar.emplace("U", logger.Info);
  new_bar->SetStyle("w", "xy", "z");
  BOOST_CHECK_EQUAL(stream.str(), "T: ab");

  *new_bar = std::move(*bar);
  BOOST_CHECK_EQUAL(stream.str(), "T: ab");

  bar.reset();
  BOOST_CHECK_EQUAL(stream.str(), "T: ab");

  new_bar->SetProgress(2, 2);
  BOOST_CHECK_EQUAL(stream.str(), "T: abcd\n");

  new_bar.reset();
  BOOST_CHECK_EQUAL(stream.str(), "T: abcd\n");
}

BOOST_FIXTURE_TEST_CASE(empty_description, LogFixture) {
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  std::optional<ProgressBar> bar;
  bar.emplace("", logger.Info);
  bar->SetStyle("1", "2345", "6");

  bar->SetProgress(1, 4);
  BOOST_CHECK_EQUAL(stream.str(), "12");

  bar->Finish();
  BOOST_CHECK_EQUAL(stream.str(), "123456\n");
}

BOOST_FIXTURE_TEST_CASE(abort_immediately, LogFixture) {
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  std::optional<ProgressBar> bar = ProgressBar("Task", logger.Info);
  BOOST_CHECK_EQUAL(stream.str(), "");

  bar->Abort("Abort");
  BOOST_CHECK_EQUAL(stream.str(), "Task: Abort\n");

  bar.reset();
  BOOST_CHECK_EQUAL(stream.str(), "Task: Abort\n");
}

BOOST_FIXTURE_TEST_CASE(destruct_empty, LogFixture) {
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  std::optional<ProgressBar> bar = ProgressBar("", logger.Info);
  BOOST_CHECK_EQUAL(stream.str(), "");

  bar.reset();
  BOOST_CHECK_EQUAL(stream.str(), "");
}

BOOST_FIXTURE_TEST_CASE(destruct_immediately, LogFixture) {
  std::ostringstream stream;
  aocommon::LogReceiver logger(stream);
  std::optional<ProgressBar> bar = ProgressBar("Task", logger.Info);
  BOOST_CHECK_EQUAL(stream.str(), "");

  bar.reset();
  BOOST_CHECK_EQUAL(stream.str(), "Task:\n");
}

BOOST_FIXTURE_TEST_CASE(example, LogFixture, *boost::unit_test::disabled()) {
  ProgressBar bar;
  for (size_t i = 0; i != 1000; ++i) {
    bar.SetProgress(i, 1000);
    usleep(7000);
  }
  bar.Finish();

  bar = ProgressBar("With description and style");
  bar.SetStyle("[ ", "********************", " ]");
  for (size_t i = 0; i != 1000; ++i) {
    bar.SetProgress(i, 1000);
    usleep(7000);
  }
  bar.Finish();

  bar = ProgressBar("Example with a very large description that does not really fit on one row");
  for (size_t i = 0; i != 1000; ++i) {
    bar.SetProgress(i, 1000);
    usleep(7000);
  }
  bar.Finish();

  bar = ProgressBar("Abort example");
  for (size_t i = 0; i != 563; ++i) {
    bar.SetProgress(i, 1000);
    usleep(7000);
  }
  bar.Abort("Aborted!");

  bar = ProgressBar("Five steps");
  for (size_t i = 0; i != 5; ++i) {
    bar.SetProgress(i, 5);
    usleep(500000);
  }
  bar.Finish();
}

BOOST_AUTO_TEST_SUITE_END()
