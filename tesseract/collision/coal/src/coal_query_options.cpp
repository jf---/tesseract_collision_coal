/**
 * @file coal_query_options.cpp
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

#include <tesseract/collision/coal/coal_query_options.h>

namespace tesseract::collision::tesseract_collision_coal
{
std::string_view toName(ClosestQuery value)
{
  switch (value)
  {
    case ClosestQuery::COLLIDE:
      return "collide";
    case ClosestQuery::DISTANCE:
      return "distance";
  }
  throw CoalQueryOptionsError("closest_query: enumerator out of range");
}

std::string_view toName(CollisionTraversal value)
{
  switch (value)
  {
    case CollisionTraversal::AS_BUILT:
      return "as_built";
    case CollisionTraversal::LEAF_BOX:
      return "leaf_box";
  }
  throw CoalQueryOptionsError("collision_traversal: enumerator out of range");
}

CoalQueryOptions CoalQueryOptions::build(ClosestQuery closest_query, CollisionTraversal collision_traversal)
{
  if (closest_query == ClosestQuery::DISTANCE && collision_traversal == CollisionTraversal::LEAF_BOX)
  {
    throw CoalQueryOptionsError(std::string(kClosestQueryKey) + ": '" + std::string(toName(closest_query)) +
                                "' cannot be combined with " + std::string(kCollisionTraversalKey) + ": '" +
                                std::string(toName(collision_traversal)) +
                                "'; the leaf-box traversal is an ablation of the collide query only");
  }
  CoalQueryOptions options;
  options.closest_query_ = closest_query;
  options.collision_traversal_ = collision_traversal;
  return options;
}

CoalQueryOptions CoalQueryOptions::fromNames(const std::string& closest_query, const std::string& collision_traversal)
{
  ClosestQuery parsed_closest_query{ ClosestQuery::COLLIDE };
  if (closest_query == toName(ClosestQuery::COLLIDE))
    parsed_closest_query = ClosestQuery::COLLIDE;
  else if (closest_query == toName(ClosestQuery::DISTANCE))
    parsed_closest_query = ClosestQuery::DISTANCE;
  else
    throw CoalQueryOptionsError(std::string(kClosestQueryKey) + ": unknown value '" + closest_query +
                                "' (expected 'collide' or 'distance')");

  CollisionTraversal parsed_traversal{ CollisionTraversal::AS_BUILT };
  if (collision_traversal == toName(CollisionTraversal::AS_BUILT))
    parsed_traversal = CollisionTraversal::AS_BUILT;
  else if (collision_traversal == toName(CollisionTraversal::LEAF_BOX))
    parsed_traversal = CollisionTraversal::LEAF_BOX;
  else
    throw CoalQueryOptionsError(std::string(kCollisionTraversalKey) + ": unknown value '" + collision_traversal +
                                "' (expected 'as_built' or 'leaf_box')");

  return build(parsed_closest_query, parsed_traversal);
}

}  // namespace tesseract::collision::tesseract_collision_coal
