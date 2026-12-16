#include "recursivefor.h"

namespace schaapcommon {

RecursiveFor* RecursiveFor::instance_ = nullptr;
std::mutex RecursiveFor::weak_instance_mutex_;
std::weak_ptr<RecursiveFor> RecursiveFor::weak_instance_;

}  // namespace schaapcommon
