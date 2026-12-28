/**
 * @file coal_factories.cpp
 * @brief Factories for loading Coal contact managers as plugins
 *
 * @author Roelof Oomen, Levi Armstrong
 * @date October 25, 2021
 *
 * @copyright Copyright (c) 2021, Southwest Research Institute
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

#include <tesseract/collision/coal/coal_factories.h>
#include <tesseract/collision/coal/coal_discrete_managers.h>
#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/collision/coal/coal_utils.h>
#include <tesseract/collision/discrete_contact_manager.h>
#include <tesseract/common/schema_registration.h>
#include <tesseract/common/property_tree.h>

#include <tesseract/common/macros.h>
TESSERACT_COMMON_IGNORE_WARNINGS_PUSH
#include <coal/traversal_stats.h>
#include <stdexcept>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

namespace
{
/**
 * @brief Refuse to create a manager when the loaded coal does not count its traversal.
 * @details The build refuses a coal configured without COAL_ENABLE_TRAVERSAL_STATS; this catches a different coal
 * library loaded at run time, whose narrowphase counts would all read zero.
 * @throws std::runtime_error when coal::traversalStatsEnabled() is false
 */
void requireTraversalStats()
{
  if (!coal::traversalStatsEnabled())
    throw std::runtime_error("The loaded coal library was built without COAL_ENABLE_TRAVERSAL_STATS; "
                             "tesseract_collision_coal needs its traversal counters");
}

/** @brief The cast-only keys; the schema and createImpl must agree on them */
constexpr const char* kDArcCompensationKey = "d_arc_compensation";
constexpr const char* kRelativeCastKey = "relative_cast";

using tesseract::collision::tesseract_collision_coal::ClosestQuery;
using tesseract::collision::tesseract_collision_coal::CoalQueryOptions;
using tesseract::collision::tesseract_collision_coal::kClosestQueryKey;
using tesseract::collision::tesseract_collision_coal::toName;

/** @brief The closest query shared by both factories */
tesseract::common::PropertyTree coalQueryOptionsSchema()
{
  // clang-format off
  return tesseract::common::PropertyTreeBuilder()
      .attribute(tesseract::common::property_attribute::TYPE, tesseract::common::property_type::CONTAINER)
      .string(kClosestQueryKey)
          .doc("Use distance for unfiltered CLOSEST mesh-shape queries with a nonnegative margin, or collide (default)")
          .defaultVal(toName(ClosestQuery::COLLIDE))
          .enumValues({ std::string(toName(ClosestQuery::COLLIDE)), std::string(toName(ClosestQuery::DISTANCE)) })
          .done()
      .build();
  // clang-format on
}

tesseract::common::PropertyTree coalDiscreteBVHManagerFactorySchema()
{
  // clang-format off
  return tesseract::common::PropertyTreeBuilder()
      .attribute(tesseract::common::property_attribute::TYPE, tesseract::common::property_type::CONTAINER)
      .compose(coalQueryOptionsSchema())
      .build();
  // clang-format on
}

tesseract::common::PropertyTree coalCastBVHManagerFactorySchema()
{
  // clang-format off
  return tesseract::common::PropertyTreeBuilder()
      .attribute(tesseract::common::property_attribute::TYPE, tesseract::common::property_type::CONTAINER)
      .boolean(kDArcCompensationKey)
          .defaultVal(tesseract::collision::tesseract_collision_coal::kDefaultDArcCompensation)
          .done()
      .boolean(kRelativeCastKey)
          .defaultVal(tesseract::collision::tesseract_collision_coal::kDefaultRelativeCast)
          .done()
      .compose(coalQueryOptionsSchema())
      .build();
  // clang-format on
}

/** @brief Parse the closest query and reject obsolete configurations. */
CoalQueryOptions parseQueryOptions(const tesseract::common::PropertyTree& config)
{
  // Null values can reach createImpl even through the public factory. Reject the key consistently.
  if (config.find("collision_traversal") != nullptr)
    throw tesseract::common::PropertyTreeValidationError({ "Remove the unsupported collision_traversal key." });
  const auto* value = config.find(kClosestQueryKey);
  if (value == nullptr || value->isNull())
    return {};
  return CoalQueryOptions::fromName(value->as<std::string>());
}
}  // namespace

namespace tesseract::collision::tesseract_collision_coal
{
tesseract::common::PropertyTree CoalDiscreteBVHManagerFactory::schema() const
{
  return coalDiscreteBVHManagerFactorySchema();
}

tesseract::common::PropertyTree CoalCastBVHManagerFactory::schema() const { return coalCastBVHManagerFactorySchema(); }

std::unique_ptr<tesseract::collision::DiscreteContactManager>
CoalDiscreteBVHManagerFactory::createImpl(const std::string& name, const tesseract::common::PropertyTree& config) const
{
  requireTraversalStats();
  return std::make_unique<CoalDiscreteBVHManager>(name, parseQueryOptions(config));
}

std::unique_ptr<tesseract::collision::ContinuousContactManager>
CoalCastBVHManagerFactory::createImpl(const std::string& name, const tesseract::common::PropertyTree& config) const
{
  requireTraversalStats();
  // A null config leaves the schema defaults unapplied, so fall back to them here
  bool d_arc_compensation{ kDefaultDArcCompensation };
  if (const auto* value = config.find(kDArcCompensationKey); value != nullptr && !value->isNull())
    d_arc_compensation = value->as<bool>();

  bool relative_cast{ kDefaultRelativeCast };
  if (const auto* value = config.find(kRelativeCastKey); value != nullptr && !value->isNull())
    relative_cast = value->as<bool>();

  return std::make_unique<CoalCastBVHManager>(name, d_arc_compensation, relative_cast, parseQueryOptions(config));
}

PLUGIN_ANCHOR_IMPL(CoalFactoriesAnchor)  // LCOV_EXCL_LINE

}  // namespace tesseract::collision::tesseract_collision_coal

// NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
TESSERACT_ADD_DISCRETE_MANAGER_PLUGIN(tesseract::collision::tesseract_collision_coal::CoalDiscreteBVHManagerFactory,
                                      CoalDiscreteBVHManagerFactory)
// NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
TESSERACT_ADD_CONTINUOUS_MANAGER_PLUGIN(tesseract::collision::tesseract_collision_coal::CoalCastBVHManagerFactory,
                                        CoalCastBVHManagerFactory);

TESSERACT_SCHEMA_REGISTER(CoalDiscreteBVHManagerFactory, coalDiscreteBVHManagerFactorySchema);
TESSERACT_SCHEMA_REGISTER_DERIVED_TYPE(tesseract::collision::DiscreteContactManagerFactory,
                                       CoalDiscreteBVHManagerFactory);

TESSERACT_SCHEMA_REGISTER(CoalCastBVHManagerFactory, coalCastBVHManagerFactorySchema);
TESSERACT_SCHEMA_REGISTER_DERIVED_TYPE(tesseract::collision::ContinuousContactManagerFactory,
                                       CoalCastBVHManagerFactory);
