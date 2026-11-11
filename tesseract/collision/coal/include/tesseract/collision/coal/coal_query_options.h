/**
 * @file coal_query_options.h
 * @brief How the Coal contact managers query a pair: the CLOSEST query and the collision traversal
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
/// Factory config key selecting the collision traversal of every per-pair collision request
inline constexpr std::string_view kCollisionTraversalKey = "collision_traversal";

/** @brief How a CLOSEST request is answered on a pair of one mesh and one shape */
enum class ClosestQuery
{
  /// coal::collide with an unbounded contact count, as the plugin is built (default)
  COLLIDE,
  /// coal::distance with signed distance on and an upper bound at the pair's margin + the GJK tolerance
  DISTANCE,
};

/** @brief Which collision traversal the per-pair collision request asks Coal for */
enum class CollisionTraversal
{
  /// Coal as released: a leaf pair goes to the triangle test without its own box test (default)
  AS_BUILT,
  /// Ablation: each leaf's own box is tested before the triangle test, and the box pruning distance is the
  /// request's collision distance threshold instead of Coal's 1 mm default
  LEAF_BOX,
};

/** @brief A query option name or a combination of options the Coal managers refuse */
class CoalQueryOptionsError : public std::invalid_argument
{
public:
  using std::invalid_argument::invalid_argument;
};

/**
 * @brief The query options one Coal contact manager runs with.
 * @details A default-constructed value is the plugin as built. build() and fromNames() own the error model: the
 * DISTANCE closest query together with the LEAF_BOX traversal is refused, because the ablation measures the
 * collision traversal only.
 */
class CoalQueryOptions
{
public:
  CoalQueryOptions() = default;

  /** @throws CoalQueryOptionsError for DISTANCE together with LEAF_BOX */
  static CoalQueryOptions build(ClosestQuery closest_query, CollisionTraversal collision_traversal);

  /**
   * @brief Parse the factory config values
   * @throws CoalQueryOptionsError naming the key and the value when a value is unknown, and naming both keys
   * for DISTANCE together with LEAF_BOX
   */
  static CoalQueryOptions fromNames(const std::string& closest_query, const std::string& collision_traversal);

  ClosestQuery closestQuery() const { return closest_query_; }
  CollisionTraversal collisionTraversal() const { return collision_traversal_; }

  bool operator==(const CoalQueryOptions& other) const
  {
    return closest_query_ == other.closest_query_ && collision_traversal_ == other.collision_traversal_;
  }
  bool operator!=(const CoalQueryOptions& other) const { return !(*this == other); }

private:
  ClosestQuery closest_query_{ ClosestQuery::COLLIDE };
  CollisionTraversal collision_traversal_{ CollisionTraversal::AS_BUILT };
};

/// Config value names, in the order of the enumerators
std::string_view toName(ClosestQuery value);
std::string_view toName(CollisionTraversal value);

}  // namespace tesseract::collision::tesseract_collision_coal

#endif  // TESSERACT_COLLISION_COAL_QUERY_OPTIONS_H
