#ifndef AOCOMMON_LOG_FILTER_H_
#define AOCOMMON_LOG_FILTER_H_

#include "logger.h"

namespace aocommon {

/**
 * A LogReceiver that filters out all message with a level
 * lower than a specified level.
 */
class LogFilter final : public LogReceiver {
 public:
  LogFilter(aocommon::LogLevel level, std::ostream& output = std::cout)
      : aocommon::LogReceiver(output), level_(level) {}

 private:
  void Output(aocommon::LogLevel level, const std::string& str) override {
    if (int(level_) <= int(level)) {
      aocommon::LogReceiver::Output(level, str);
    }
  }

  void Flush(aocommon::LogLevel level) override {
    if (int(level_) <= int(level)) {
      aocommon::LogReceiver::Flush(level);
    }
  }

  aocommon::LogLevel level_;
};

}  // namespace aocommon

#endif
