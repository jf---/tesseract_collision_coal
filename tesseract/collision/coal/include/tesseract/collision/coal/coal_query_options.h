/**
 * @file coal_query_options.h
 * @brief How Coal contact managers answer CLOSEST queries
 *
 * @par License
 * Software License Agreement (Apache License)
 * @par
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 * http://www.apache.org/licenses/LICENSE-2.0
 * @par
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
#ifndef TESSERACT_COLLISION_COAL_QUERY_OPTIONS_H
#define TESSERACT_COLLISION_COAL_QUERY_OPTIONS_H

#include <stdexcept>
#include <string>
#include <string_view>

namespace tesseract::collision::tesseract_collision_coal
{
/// Factory config key selecting how a CLOSEST request is answered on a mesh-shape pair
inline constexpr std::string_view kClosestQueryKey = "closest_query";

/** @brief How a CLOSEST request is answered on a pair of one mesh and one shape */
enum class ClosestQuery
{
  /// coal::collide with an unbounded contact count, as the plugin is built (default)
  COLLIDE,
  /// coal::distance with signed distance on and an upper bound at the pair's margin + the GJK tolerance
  DISTANCE,
};

/** @brief Invalid or unsupported Coal query configuration */
class CoalQueryOptionsError : public std::invalid_argument
{
public:
  using std::invalid_argument::invalid_argument;
};

/** @brief How one manager answers CLOSEST requests. The default uses coal::collide. */
class CoalQueryOptions
{
public:
  CoalQueryOptions() = default;

  /** @throws CoalQueryOptionsError on an invalid closest query */
  static CoalQueryOptions build(ClosestQuery closest_query);

  /** @throws CoalQueryOptionsError naming the key and its unknown value */
  static CoalQueryOptions fromName(const std::string& closest_query);

  ClosestQuery closestQuery() const { return closest_query_; }

  bool operator==(const CoalQueryOptions& other) const { return closest_query_ == other.closest_query_; }
  bool operator!=(const CoalQueryOptions& other) const { return !(*this == other); }

private:
  ClosestQuery closest_query_{ ClosestQuery::COLLIDE };
};

/// Config value names, in the order of the enumerators
std::string_view toName(ClosestQuery value);

}  // namespace tesseract::collision::tesseract_collision_coal

#endif  // TESSERACT_COLLISION_COAL_QUERY_OPTIONS_H
