#ifndef AOCOMMON_PROGRESS_BAR_H_
#define AOCOMMON_PROGRESS_BAR_H_

#include <cassert>
#include <iostream>
#include <string>
#include <string_view>

#include "logger.h"
#include "optionalnumber.h"

namespace aocommon {

class ProgressBar {
 public:
  /**
   * Start a new progress bar. When progress is made, the task description will
   * be sent to the log followed by a semicolon (unless it is empty), and followed
   * by the progress counter.
   *
   * The class is not thread safe.
   */
  explicit ProgressBar(
      std::string_view task_description = "",
      aocommon::LogReceiver::LevelReceiver& level_receiver = aocommon::Logger::Info)
      : task_description_(task_description), level_receiver_(&level_receiver) {}

  ProgressBar(ProgressBar&& source) noexcept {
    progress_prefix_ = source.progress_prefix_;
    progress_string_ = source.progress_string_;
    progress_postfix_ = source.progress_postfix_;
    displayed_progress_ = source.displayed_progress_;
    level_receiver_ = source.level_receiver_;
    task_description_ = std::move(source.task_description_);
    // Mark moved-from object as finished so its destructor doesn't emit anything
    source.displayed_progress_ = progress_string_.size();
  }

  ProgressBar& operator=(ProgressBar&& rhs) noexcept {
    progress_prefix_ = rhs.progress_prefix_;
    progress_string_ = rhs.progress_string_;
    progress_postfix_ = rhs.progress_postfix_;
    displayed_progress_ = rhs.displayed_progress_;
    level_receiver_ = rhs.level_receiver_;
    task_description_ = std::move(rhs.task_description_);
    // Mark moved-from object as finished so its destructor doesn't emit anything
    rhs.displayed_progress_ = progress_string_.size();
    return *this;
  }

  ~ProgressBar() { Abort(); }

  /**
   * Update the progress bar to the specified progress.
   * If this is the first call, it will also now output the task description.
   */
  void SetProgress(size_t task_index, size_t task_count) {
    if (task_count == 0) {
      task_count = 1;
      task_index = 1;
    }
    task_index = std::min(task_index, task_count);
    if (!displayed_progress_) {
      if (!task_description_.empty()) Log() << task_description_ << ":";
      if (task_description_.size() >= 40)
        Log() << "\n  ";
      else if (!task_description_.empty())
        Log() << " ";
      Log() << progress_prefix_;
      displayed_progress_ = 0;
      Log().Flush();
    }
    const int progress = (task_index * progress_string_.size() / task_count);

    if (progress > *displayed_progress_) {
      do {
        Log() << progress_string_[*displayed_progress_];
        ++(*displayed_progress_);
      } while (progress != *displayed_progress_);
      if (progress == static_cast<int>(progress_string_.size())) Log() << progress_postfix_ << '\n';
      Log().Flush();
    }
  }

  /**
   * Set the style of the progress bar. Only effective when no progress is made yet.
   * The @p counter_string is partially displayed character by character, reflected by
   * the amount of progress made. The @p prefix and @p postfix can be used to add
   * string before/after the counter that are not counted as part of the progress.
   */
  void SetStyle(std::string_view prefix, std::string_view counter_string,
                std::string_view postfix) {
    assert(!counter_string.empty());
    // Ignore style change if progress has already been reported
    if (!displayed_progress_) {
      progress_prefix_ = prefix;
      progress_string_ = counter_string;
      progress_postfix_ = postfix;
    }
  }

  /**
   * Abort the progress bar; output following this call will be placed on a new
   * line. If a message is specified, it is shown at the end of the (unfinished)
   * progress bar.
   */
  void Abort(std::string_view message = "") {
    if (!displayed_progress_) {
      if (task_description_.empty() && message.empty()) return;
      if (!task_description_.empty()) Log() << task_description_ << ":";
      if (task_description_.size() >= 40) Log() << "\n ";
      displayed_progress_ = 0;
    }
    if (displayed_progress_ != static_cast<int>(progress_string_.size())) {
      if (!message.empty()) Log() << " " << message;
      Log() << '\n';
      displayed_progress_ = progress_string_.size();
    }
  }

  /**
   * Updates progress to 100%.
   */
  void Finish() { SetProgress(1, 1); }

 private:
  aocommon::LogReceiver::LevelReceiver& Log() { return *level_receiver_; }
  std::string progress_prefix_ = "0%";
  // This is chosen so that there are 70 characters in the string, and a complete
  // percentage is displayed after every 7 characters (so every 10%).
  std::string progress_string_ =
      "....10%....20%....30%....40%....50%....60%....70%....80%....90%....100";
  std::string progress_postfix_ = "%";
  std::string task_description_;
  aocommon::OptionalNumber<int> displayed_progress_;
  aocommon::LogReceiver::LevelReceiver* level_receiver_;
};

}  // namespace aocommon

#endif
