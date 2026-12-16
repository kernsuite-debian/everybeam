#include "channelrange.h"

#include <algorithm>
#include <numeric>
#include <set>

namespace schaapcommon::reordering {
namespace {
bool IsNotEmpty(const ChannelRange& range) { return !range.Empty(); };

std::set<size_t> GetDataDescIds(const std::vector<aocommon::VectorMap<ChannelRange>>& channels) {
  std::set<size_t> data_desc_ids;
  for (const aocommon::VectorMap<ChannelRange>& ranges : channels) {
    for (size_t data_desc_id = 0; data_desc_id != ranges.Size(); ++data_desc_id) {
      if (!ranges[data_desc_id].Empty()) data_desc_ids.emplace(data_desc_id);
    }
  }
  return data_desc_ids;
}

bool IsFullyRegular(const std::vector<aocommon::VectorMap<ChannelRange>>& channels) {
  for (const aocommon::VectorMap<ChannelRange>& ranges : channels) {
    const size_t n_data_desc_ids = ranges.CountKeysIf(IsNotEmpty);
    if (n_data_desc_ids > 1) {
      return false;
    }
  }
  return true;
}

std::pair<std::map<size_t, size_t>, std::vector<aocommon::OptionalNumber<size_t>>>
MakeRegularMetaFilesMap(const std::vector<aocommon::VectorMap<ChannelRange>>& channels) {
  const std::set<size_t> data_desc_ids = GetDataDescIds(channels);

  // The map links the part index to meta_file index.
  // The vector links file index to data_desc_id if the metafile
  // is associated with only one data_desc_id. If it is associated
  // with multiple data_desc_ids, the optional will be unset.
  std::pair<std::map<size_t, size_t>, std::vector<aocommon::OptionalNumber<size_t>>> result;
  std::map<size_t, size_t>& meta_file_indices = result.first;
  std::vector<aocommon::OptionalNumber<size_t>>& data_desc_id_per_file = result.second;

  // Link all parts with the same data_desc_id to the same meta file,
  // i.e. they will share the same meta data. This is possible because
  // data with the same data desc id comes from the same rows.
  for (const size_t data_desc_id : data_desc_ids) {
    // Determine if this data_desc_id has data
    bool has_data = false;
    for (size_t part = 0; part != channels.size(); ++part) {
      const aocommon::VectorMap<ChannelRange>& ranges = channels[part];
      if (ContainsDataDescId(ranges, data_desc_id)) {
        has_data = true;
        meta_file_indices[part] = data_desc_id_per_file.size();
      }
    }
    if (has_data) {
      data_desc_id_per_file.emplace_back(data_desc_id);
    }
  }
  return result;
}

std::pair<std::map<size_t, size_t>, std::vector<aocommon::OptionalNumber<size_t>>>
MakeIrregularMetaFilesMap(const std::vector<aocommon::VectorMap<ChannelRange>>& channels) {
  const std::set<size_t> data_desc_ids = GetDataDescIds(channels);
  std::pair<std::map<size_t, size_t>, std::vector<aocommon::OptionalNumber<size_t>>> result;
  std::map<size_t, size_t>& meta_file_indices = result.first;
  std::vector<aocommon::OptionalNumber<size_t>>& data_desc_id_per_file = result.second;

  // Make a list of data_desc_id sets per part index
  aocommon::VectorMap<std::set<size_t>> data_descs_per_part;
  for (const aocommon::VectorMap<ChannelRange>& ranges : channels) {
    data_descs_per_part.EmplaceBack(ranges.GetKeysIf(IsNotEmpty));
  }

  // Parts with the same data_desc_ids can share their meta file.
  std::set<size_t> parts_to_process;
  for (size_t i = 0; i != channels.size(); ++i) parts_to_process.emplace(i);

  while (!parts_to_process.empty()) {
    const size_t part = *parts_to_process.begin();
    parts_to_process.erase(parts_to_process.begin());
    const std::set<size_t>& part_data_desc_ids = data_descs_per_part[part];

    // Does this part have the same set of data desc id of other parts? If so,
    // they can share their  meta data.
    std::vector<size_t> shared_parts;
    for (size_t other_part : parts_to_process) {
      const std::set<size_t>& other_data_desc_ids = data_descs_per_part[other_part];
      if (part_data_desc_ids == other_data_desc_ids) {
        shared_parts.emplace_back(other_part);
      }
    }
    const size_t new_meta_file_index = data_desc_id_per_file.size();
    meta_file_indices[part] = new_meta_file_index;
    for (size_t shared_part : shared_parts) {
      meta_file_indices[shared_part] = new_meta_file_index;
      parts_to_process.erase(shared_part);
    }
    // If there is exactly one data desc id for this file, this data desc id is
    // stored. If there are multiple data descs associated with this file, then
    // an empty optional is stored.
    if (part_data_desc_ids.size() == 1) {
      data_desc_id_per_file.emplace_back(*part_data_desc_ids.begin());
    } else {
      data_desc_id_per_file.emplace_back();
    }
  }
  return result;
}

}  // namespace

size_t GetMaxChannels(const aocommon::VectorMap<ChannelRange>& ranges) {
  size_t max_channels = 0;
  for (const ChannelRange& range : ranges) {
    max_channels = std::max(max_channels, range.end - range.start);
  }
  return max_channels;
}

size_t GetMaxChannels(const std::vector<aocommon::VectorMap<ChannelRange>>& channel_ranges) {
  size_t max_channels = 0;
  for (const aocommon::VectorMap<ChannelRange>& file_ranges : channel_ranges) {
    max_channels = std::max(max_channels, GetMaxChannels(file_ranges));
  }
  return max_channels;
}

bool GetNRanges(const aocommon::VectorMap<ChannelRange>& ranges_map, size_t data_desc_id) {
  return std::count_if(ranges_map.begin(), ranges_map.end(),
                       [](const ChannelRange& range) { return range.start != range.end; });
}

std::pair<std::map<size_t, size_t>, std::vector<aocommon::OptionalNumber<size_t>>> MakeMetaFilesMap(
    const std::vector<aocommon::VectorMap<ChannelRange>>& channels) {
  if (IsFullyRegular(channels)) {
    return MakeRegularMetaFilesMap(channels);
  } else {
    return MakeIrregularMetaFilesMap(channels);
  }
}

}  // namespace schaapcommon::reordering
