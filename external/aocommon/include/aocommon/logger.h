#ifndef AOCOMMON_LOGGER_H_
#define AOCOMMON_LOGGER_H_

#include <sys/time.h>
#include <sys/resource.h>

#include <iostream>
#include <mutex>
#include <sstream>

#include <boost/algorithm/string.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>

namespace aocommon {
enum class LogLevel { kFatal = 4, kError = 3, kWarning = 2, kInfo = 1, kDebug = 0 };

enum class LogVerbosityLevel { kQuiet, kNormal, kVerbose };

inline LogVerbosityLevel StringToLogVerbosityLevel(std::string verbosity_string) {
  boost::algorithm::to_upper(verbosity_string);
  if (verbosity_string == "NORMAL")
    return LogVerbosityLevel::kNormal;
  else if (verbosity_string == "QUIET")
    return LogVerbosityLevel::kQuiet;
  else if (verbosity_string == "VERBOSE")
    return LogVerbosityLevel::kVerbose;
  else
    throw std::runtime_error(
        "Invalid log verbosity level: expected 'normal', 'quiet' or 'verbose'");
}

// Forward declare functions used in LogReceiver, which use Logger.
static LogLevel GetLogLevel();
static bool GetLogTime();
static bool GetLogMemory();

/// A LogReceiver outputs log messages to a specified output stream.
class LogReceiver {
 public:
  LogReceiver(std::ostream& output = std::cout)
      : Fatal(this, LogLevel::kFatal),
        Error(this, LogLevel::kError),
        Warn(this, LogLevel::kWarning),
        Info(this, LogLevel::kInfo),
        Debug(this, LogLevel::kDebug),
        output_(&output),
        at_new_line_(true) {}

  LogReceiver(const LogReceiver&) = delete;
  LogReceiver& operator=(const LogReceiver&) = delete;

  LogReceiver(LogReceiver&& other) : LogReceiver(*other.output_) {
    // Moving other.mutex_ is impossible.
    at_new_line_ = other.at_new_line_;
  }
  LogReceiver& operator=(LogReceiver&& other) {
    std::unique_lock<std::mutex> lock(mutex_);
    // Moving other.mutex_ is impossible.
    output_ = other.output_;
    at_new_line_ = other.at_new_line_;
    return *this;
  }

  virtual ~LogReceiver() = default;

  /// A LevelReceiver handles logging for a specific log level.
  /// It forwards the logged messages to its parent LogReceiver.
  class LevelReceiver {
   public:
    LevelReceiver(LogReceiver* parent, LogLevel level) : parent_(parent), level_(level) {}
    LevelReceiver& operator<<(const std::string& str) {
      parent_->Output(level_, str);
      return *this;
    }
    LevelReceiver& operator<<(const char* str) {
      parent_->Output(level_, std::string(str));
      return *this;
    }
    LevelReceiver& operator<<(char c) {
      parent_->Output(level_, std::string(1, c));
      return *this;
    }
    template <typename S>
    LevelReceiver& operator<<(const S& str) {
      std::ostringstream stream;
      stream << str;
      (*this) << stream.str();
      return *this;
    }
    void Flush() { parent_->Flush(level_); }

   private:
    LogReceiver* parent_;
    LogLevel level_;
  };

  LevelReceiver Fatal;
  LevelReceiver Error;
  LevelReceiver Warn;
  LevelReceiver Info;
  LevelReceiver Debug;

  void SetStream(std::ostream& output) {
    std::unique_lock<std::mutex> lock(mutex_);
    output_ = &output;
  }

 protected:
  virtual void Output(LogLevel level, const std::string& str) {
    if (int(GetLogLevel()) <= int(level) && !str.empty()) {
      std::unique_lock<std::mutex> lock(mutex_);
      size_t start = 0;
      size_t end;
      while (std::string::npos != (end = str.find('\n', start))) {
        OutputLinePart(str.substr(start, end - start + 1), true);
        start = end + 1;
      }
      OutputLinePart(str.substr(start, str.size() - start), false);
    }
  }

  /// Flushes all logs to the output stream.
  virtual void Flush([[maybe_unused]] LogLevel level) {
    std::unique_lock<std::mutex> lock(mutex_);
    output_->flush();
  }

 private:
  void OutputLinePart(const std::string& str, bool ends_with_cr) {
    if (!str.empty()) {
      if (at_new_line_) {
        if (GetLogTime()) OutputTime();
        if (GetLogMemory()) OutputMemory();
      }
      (*output_) << str;
      at_new_line_ = ends_with_cr;
    }
  }

  void OutputTime() {
    boost::posix_time::ptime t(boost::posix_time::microsec_clock::local_time());
    const std::string str = boost::posix_time::to_simple_string(t);
    (*output_) << str << ' ';
  }

  void OutputMemory() {
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    (*output_) << '[' << usage.ru_maxrss / 1000000ul << " GB] ";
  }

  std::mutex mutex_;      // Serializes all operations on output_.
  std::ostream* output_;  // Non-owning pointer.
  bool at_new_line_;
};

class Logger {
 public:
  static void SetVerbosity(LogVerbosityLevel verbosity_level) {
    switch (verbosity_level) {
      case LogVerbosityLevel::kQuiet:
        log_level_ = LogLevel::kError;
        break;
      case LogVerbosityLevel::kNormal:
        log_level_ = LogLevel::kInfo;
        break;
      case LogVerbosityLevel::kVerbose:
        log_level_ = LogLevel::kDebug;
        break;
    }
  }

  static bool IsVerbose() { return log_level_ == LogLevel::kDebug; }

  static void SetLogTime(bool log_time) { log_time_ = log_time; }

  /**
   * Adds a number in front of every line logged that specifies the
   * amount of GBs in use by the current process.
   */
  static void SetLogMemory(bool log_memory) { log_memory_ = log_memory; }

  static LogLevel GetLogLevel() { return log_level_; }

  static bool GetLogTime() { return log_time_; }

  static bool GetLogMemory() { return log_memory_; }

 private:
  static inline LogReceiver log_receiver_;

 public:
  static inline LogReceiver::LevelReceiver& Fatal = log_receiver_.Fatal;
  static inline LogReceiver::LevelReceiver& Error = log_receiver_.Error;
  static inline LogReceiver::LevelReceiver& Warn = log_receiver_.Warn;
  static inline LogReceiver::LevelReceiver& Info = log_receiver_.Info;
  static inline LogReceiver::LevelReceiver& Debug = log_receiver_.Debug;

 private:
  Logger() = default;

  static inline LogLevel log_level_ = LogLevel::kInfo;
  static inline bool log_time_ = false;
  static inline bool log_memory_ = false;
};

// Definitions of the forward-declared functions.
static LogLevel GetLogLevel() { return Logger::GetLogLevel(); }
static bool GetLogTime() { return Logger::GetLogTime(); }
static bool GetLogMemory() { return Logger::GetLogMemory(); }

}  // namespace aocommon
#endif
