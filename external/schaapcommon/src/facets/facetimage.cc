// Copyright (C) 2021 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "facetimage.h"

#include <algorithm>
#include <cassert>
#include <functional>

namespace schaapcommon {
namespace facets {

FacetImage::FacetImage(size_t image_width, size_t image_height, size_t nr_spectral_terms)
    : data_(nr_spectral_terms),
      full_image_width_(image_width),
      full_image_height_(image_height),
      box_(),
      horizontal_intersections_() {
  if (nr_spectral_terms == 0 || image_width == 0 || image_height == 0) {
    throw std::invalid_argument("Zero terms/width/height in FacetImage()");
  }
}

void FacetImage::SetFacet(const Facet& facet, bool trimmed) {
  facet_ = facet;
  box_ = trimmed ? facet.GetTrimmedBoundingBox() : facet.GetUntrimmedBoundingBox();

  const size_t data_size = box_.Width() * box_.Height();
  for (std::vector<float>& values : data_) {
    values.assign(data_size, 0.0);
  }

  SetHorizontalIntersections(facet);
}

FacetImage& FacetImage::operator*=(float factor) {
  for (std::vector<float>& term : data_) {
    for (float& val : term) val *= factor;
  }
  return *this;
}

void FacetImage::CopyToFacet(const std::vector<aocommon::UVector<float>>& images) {
  std::vector<const float*> images_ptr;
  for (const aocommon::UVector<float>& image : images) {
    if (image.size() != full_image_width_ * full_image_height_) {
      throw std::invalid_argument("Image size does not match the specified width and height.");
    }
    images_ptr.push_back(image.data());
  }
  CopyToFacet(images_ptr);
}

void FacetImage::CopyToFacet(const std::vector<const float*>& images) {
  if (images.size() != data_.size()) {
    throw std::invalid_argument("Image term count does not match facet term count.");
  }

  if (data_.front().empty()) {
    throw std::runtime_error("Facet data buffer is not initialized. Call SetFacet() first.");
  }

  const int skip_y_values = std::max(0, -OffsetY());

  for (size_t term = 0; term != images.size(); ++term) {
    float* data_y = data_[term].data() + skip_y_values * Width();
    const float* image_y = images[term] + (OffsetY() + skip_y_values) * full_image_width_;

    for (size_t y = skip_y_values; y < horizontal_intersections_.size(); ++y) {
      const std::vector<std::pair<int, int>>& intersections = horizontal_intersections_[y];
      for (const std::pair<int, int>& intersection : intersections) {
        std::copy_n(image_y + intersection.first, intersection.second - intersection.first,
                    data_y + intersection.first - OffsetX());
      }
      data_y += Width();
      image_y += full_image_width_;
    }
  }
}

void FacetImage::AddToImage(const std::vector<float*>& images) const {
  assert(images.size() == data_.size());
  assert(!data_.front().empty());

  const int skip_y_values = std::max(0, -OffsetY());

  for (size_t term = 0; term != data_.size(); ++term) {
    const float* data_y = data_[term].data() + skip_y_values * Width();
    float* image_y = images[term] + (OffsetY() + skip_y_values) * full_image_width_;

    for (size_t y = skip_y_values; y < horizontal_intersections_.size(); ++y) {
      const std::vector<std::pair<int, int>>& intersections = horizontal_intersections_[y];
      for (const std::pair<int, int>& intersection : intersections) {
        const float* facet_begin = data_y + intersection.first - OffsetX();
        const float* facet_end = data_y + intersection.second - OffsetX();
        float* image_begin = image_y + intersection.first;

        // Do an addition-assignment
        std::transform(facet_begin, facet_end, image_begin, image_begin, std::plus<float>());
      }
      data_y += Width();
      image_y += full_image_width_;
    }
  }
}

aocommon::Image FacetImage::MakeMask() const {
  assert(!data_.front().empty());

  aocommon::Image mask(Width(), Height(), 0.0);
  float* mask_y = mask.Data();

  for (const std::vector<std::pair<int, int>>& intersections : horizontal_intersections_) {
    for (const std::pair<int, int>& intersection : intersections) {
      float* mask_begin = mask_y + intersection.first - OffsetX();
      float* mask_end = mask_y + intersection.second - OffsetX();
      std::fill(mask_begin, mask_end, 1.0);
    }
    mask_y += Width();
  }
  return mask;
}

void FacetImage::AddWithMask(float* image, float* weight, const aocommon::Image& mask,
                             size_t term) const {
  assert(!data_.front().empty());

  const float* data_ptr = data_[term].data();
  const float* mask_ptr = mask.Data();

  // Because of alignment, the facet's bounding box may slightly extend past
  // the full image size, so make sure not to cross the boundary:
  const size_t max_x = std::min(Width(), full_image_width_ - OffsetX());
  const size_t max_y = std::min(Height(), full_image_height_ - OffsetY());

  // Similarly, if the facet's offset w.r.t. the centre of the full image is
  // negative, image + OffsetY() * full_image_width_ + OffsetX() will point before
  // the the start of memory associated with the image. To avoid this, we
  // calculate the image and facet-image based indices inside the loop and clamp
  // the bounds.
  const size_t min_x = std::max(0, -OffsetX());
  const size_t min_y = std::max(0, -OffsetY());

  for (size_t y = min_y; y != max_y; ++y) {
    for (size_t x = min_x; x != max_x; ++x) {
      const size_t x_image = static_cast<int>(x) + OffsetX();
      const size_t y_image = static_cast<int>(y) + OffsetY();
      const size_t image_index = x_image + y_image * full_image_width_;
      const size_t facet_index = x + y * Width();

      image[image_index] += mask_ptr[facet_index] * data_ptr[facet_index];
      weight[image_index] += mask_ptr[facet_index];
    }
  }
}

void FacetImage::MultiplyImageInsideFacet(std::vector<float*>& images, float factor) const {
  if (images.size() != data_.size()) {
    throw std::invalid_argument("Image term count does not match facet term count.");
  }

  if (horizontal_intersections_.empty()) {
    throw std::runtime_error(
        "Horizontal intersections are not initialized. Call SetFacet() first.");
  }

  const int skip_y_values = std::max(0, -OffsetY());

  for (size_t term = 0; term != data_.size(); ++term) {
    float* image_y = images[term] + (OffsetY() + skip_y_values) * full_image_width_;

    for (size_t y = skip_y_values; y < horizontal_intersections_.size(); ++y) {
      const std::vector<std::pair<int, int>>& intersections = horizontal_intersections_[y];
      for (const std::pair<int, int>& intersection : intersections) {
        float* image_begin = image_y + intersection.first;
        float* image_end = image_y + intersection.second;
        // Multiply range with factor
        std::for_each(image_begin, image_end, [factor](float& pixel) { pixel *= factor; });
      }
      image_y += full_image_width_;
    }
  }
}

void FacetImage::SetHorizontalIntersections(const Facet& facet) {
  // Pre-calculate horizontal intersections for each y value.
  // Check that all intersections are within the main image.
  horizontal_intersections_.clear();
  horizontal_intersections_.reserve(box_.Height());
  for (int y = box_.Min().y; y != box_.Max().y; ++y) {
    auto isects = facet.HorizontalIntersections(y);
    for (const std::pair<int, int>& isect : isects) {
      if (isect.first < 0 || isect.second > static_cast<int>(full_image_width_) || y < 0 ||
          y > static_cast<int>(full_image_height_)) {
        throw std::invalid_argument("Facet does not fit in main image.");
      }
    }
    horizontal_intersections_.push_back(std::move(isects));
  }
}

}  // namespace facets
}  // namespace schaapcommon
