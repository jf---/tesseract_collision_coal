/**
 * @file coal_query_options.cpp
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

CoalQueryOptions CoalQueryOptions::build(ClosestQuery closest_query)
{
  static_cast<void>(toName(closest_query));  // Reject out-of-range enumerators before installing the query.
  CoalQueryOptions options;
  options.closest_query_ = closest_query;
  return options;
}

CoalQueryOptions CoalQueryOptions::fromName(const std::string& closest_query)
{
  if (closest_query == toName(ClosestQuery::COLLIDE))
    return build(ClosestQuery::COLLIDE);
  if (closest_query == toName(ClosestQuery::DISTANCE))
    return build(ClosestQuery::DISTANCE);
  throw CoalQueryOptionsError(std::string(kClosestQueryKey) + ": unknown value '" + closest_query +
                              "' (expected 'collide' or 'distance')");
}

}  // namespace tesseract::collision::tesseract_collision_coal
