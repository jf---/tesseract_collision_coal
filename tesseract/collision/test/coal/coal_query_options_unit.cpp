/**
 * @file coal_query_options_unit.cpp
 * @brief The closest_query factory key and contact equivalence under validation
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

#include <tesseract/common/macros.h>
TESSERACT_COMMON_IGNORE_WARNINGS_PUSH
#include <gtest/gtest.h>
#include <cmath>
#include <memory>
#include <random>
#include <string>
#include <yaml-cpp/yaml.h>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

#include <tesseract/common/property_tree.h>
#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/collision/coal/coal_discrete_managers.h>
#include <tesseract/collision/coal/coal_factories.h>
#include <tesseract/collision/coal/coal_query_options.h>
#include <tesseract/collision/coal/coal_utils.h>
#include <tesseract/collision/contact_result_validator.h>

#include "coal_query_arm_fixture.hpp"

using namespace tesseract::collision;
using namespace tesseract::collision::tesseract_collision_coal;
using tesseract::common::PropertyTree;
using tesseract::common::PropertyTreeValidationError;

// The registration macros run at static initialization of the factories library; the anchor keeps
// that library linked so they run at all.
static const auto& coal_anchor = CoalFactoriesAnchor();

namespace
{
/// Margins of the sweeps (m): touching, then inside the 1 mm break distance, then well beyond it
const std::vector<double> SWEEP_MARGINS_M{ 0.0, 1e-4, 1e-3, 1e-2, 5e-2 };
/// Poses per probe shape and margin
constexpr int SWEEP_POSES = 150;

std::string defaultOf(const PropertyTree& schema, const std::string& key)
{
  const auto value = schema.at(key).getAttribute(tesseract::common::property_attribute::DEFAULT);
  EXPECT_TRUE(value.has_value()) << key;
  return value.has_value() ? value->as<std::string>() : std::string{};  // NOLINT(bugprone-unchecked-optional-access)
}

template <typename Factory>
void expectUnknownValueRefusedAtCreation(const std::string& key, const std::string& value)
{
  const Factory factory;
  YAML::Node config;
  config[key] = value;
  try
  {
    static_cast<void>(factory.create("invalid", config));
    FAIL() << "Expected " << key << ": " << value << " to be refused";
  }
  catch (const PropertyTreeValidationError& exception)
  {
    const std::string message = exception.what();
    EXPECT_NE(message.find(key), std::string::npos) << message;
    EXPECT_NE(message.find(value), std::string::npos) << message;
  }
}

template <typename Factory>
void expectDistanceWithLeafBoxRefusedAtCreation()
{
  const Factory factory;
  const YAML::Node config = YAML::Load("{closest_query: distance, collision_traversal: leaf_box}");
  try
  {
    static_cast<void>(factory.create("invalid", config));
    FAIL() << "Expected closest_query: distance with collision_traversal: leaf_box to be refused";
  }
  catch (const PropertyTreeValidationError& exception)
  {
    const std::string message = exception.what();
    EXPECT_NE(message.find("collision_traversal"), std::string::npos) << message;
  }
}

// A validator must see every candidate. A distance-configured manager must therefore produce exactly
// the same contacts as the default traversal here, including when a different triangle is closest.
struct FiniteDistance : ContactResultValidator
{
  bool operator()(const ContactResult& contact) const override { return std::isfinite(contact.distance); }
};

template <typename Manager>
ContactResultVector validatedContacts(Manager& manager, ContactTestType type)
{
  ContactRequest request(type);
  request.is_valid = std::make_shared<FiniteDistance>();
  ContactResultMap results;
  manager.contactTest(results, request);
  ContactResultVector flat;
  results.flattenCopyResults(flat);
  return flat;
}
void expectSameContacts(const ContactResultVector& expected,
                        const ContactResultVector& actual,
                        const std::string& where)
{
  ASSERT_EQ(expected.size(), actual.size()) << where;
  for (std::size_t i = 0; i < expected.size(); ++i)
  {
    EXPECT_EQ(expected[i].link_ids[0], actual[i].link_ids[0]) << where;
    EXPECT_EQ(expected[i].link_ids[1], actual[i].link_ids[1]) << where;
    EXPECT_EQ(expected[i].shape_id[0], actual[i].shape_id[0]) << where;
    EXPECT_EQ(expected[i].shape_id[1], actual[i].shape_id[1]) << where;
    EXPECT_EQ(expected[i].subshape_id[0], actual[i].subshape_id[0]) << where;
    EXPECT_EQ(expected[i].subshape_id[1], actual[i].subshape_id[1]) << where;
    EXPECT_EQ(expected[i].distance, actual[i].distance) << where;
    EXPECT_TRUE(expected[i].nearest_points[0] == actual[i].nearest_points[0]) << where;
    EXPECT_TRUE(expected[i].nearest_points[1] == actual[i].nearest_points[1]) << where;
    EXPECT_TRUE(expected[i].nearest_points_local[0] == actual[i].nearest_points_local[0]) << where;
    EXPECT_TRUE(expected[i].nearest_points_local[1] == actual[i].nearest_points_local[1]) << where;
    EXPECT_TRUE(expected[i].normal == actual[i].normal) << where;
  }
}

template <typename Manager>
void addSweepLinks(Manager& manager, const tesseract::geometry::Geometry::ConstPtr& probe)
{
  manager.addCollisionObject("mesh_link",
                             0,
                             CollisionShapesConst{ coal_query_arm_fixture::makeUvSphereMesh() },
                             tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  manager.addCollisionObject("probe_link",
                             0,
                             CollisionShapesConst{ probe },
                             tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  manager.setActiveCollisionObjects({ "probe_link" });
}
}  // namespace

TEST(CoalQueryOptionsUnit, DefaultIsThePluginAsBuilt)  // NOLINT
{
  const CoalQueryOptions options;
  EXPECT_EQ(options.closestQuery(), ClosestQuery::COLLIDE);
  EXPECT_EQ(CoalDiscreteBVHManager().getQueryOptions(), options);
  EXPECT_EQ(CoalCastBVHManager().getQueryOptions(), options);
}

TEST(CoalQueryOptionsUnit, BuildRefusesUnknownQueries)  // NOLINT
{
  EXPECT_THROW(CoalQueryOptions::build(static_cast<ClosestQuery>(-1)), CoalQueryOptionsError);  // NOLINT
  EXPECT_NO_THROW(CoalQueryOptions::build(ClosestQuery::DISTANCE));                             // NOLINT
  EXPECT_NO_THROW(CoalQueryOptions::build(ClosestQuery::COLLIDE));                              // NOLINT
}

TEST(CoalQueryOptionsUnit, FromNameRefusesUnknownValuesByName)  // NOLINT
{
  try
  {
    static_cast<void>(CoalQueryOptions::fromName("nearest"));
    FAIL() << "Expected an unknown closest_query to be refused";
  }
  catch (const CoalQueryOptionsError& exception)
  {
    const std::string message = exception.what();
    EXPECT_NE(message.find("closest_query"), std::string::npos) << message;
    EXPECT_NE(message.find("nearest"), std::string::npos) << message;
  }
}

TEST(CoalQueryOptionsUnit, BothFactorySchemasDeclareClosestQuery)  // NOLINT
{
  const PropertyTree discrete = CoalDiscreteBVHManagerFactory().schema();
  const PropertyTree cast = CoalCastBVHManagerFactory().schema();
  for (const PropertyTree* schema : { &discrete, &cast })
  {
    EXPECT_EQ(defaultOf(*schema, "closest_query"), "collide");
    EXPECT_EQ(schema->find("collision_traversal"), nullptr);
  }
  // d_arc_compensation and relative_cast stay cast-only
  for (const char* key : { "d_arc_compensation", "relative_cast" })
  {
    EXPECT_EQ(discrete.find(key), nullptr) << key;
    EXPECT_NE(cast.find(key), nullptr) << key;
  }
  EXPECT_EQ(discrete.size(), 1U);
  EXPECT_EQ(cast.size(), 3U);
}

TEST(CoalQueryOptionsUnit, DiscreteFactoryRefusesUnknownValues)  // NOLINT
{
  expectUnknownValueRefusedAtCreation<CoalDiscreteBVHManagerFactory>("closest_query", "nearest");
}

TEST(CoalQueryOptionsUnit, CastFactoryRefusesUnknownValues)  // NOLINT
{
  expectUnknownValueRefusedAtCreation<CoalCastBVHManagerFactory>("closest_query", "nearest");
}

TEST(CoalQueryOptionsUnit, DiscreteFactoryRefusesUnknownKeys)  // NOLINT
{
  // The discrete schema rejects undeclared keys, including cast-only settings.
  const CoalDiscreteBVHManagerFactory factory;
  for (const char* config : { "not_a_real_key: true", "d_arc_compensation: false" })
  {
    try
    {
      static_cast<void>(factory.create("invalid", YAML::Load(config)));
      FAIL() << "Expected the discrete factory to refuse " << config;
    }
    catch (const PropertyTreeValidationError& exception)
    {
      const std::string message = exception.what();
      const std::string key = std::string(config).substr(0, std::string(config).find(':'));
      EXPECT_NE(message.find(key), std::string::npos) << message;
    }
  }
}

TEST(CoalQueryOptionsUnit, DiscreteFactoryRefusesDistanceWithLeafBox)  // NOLINT
{
  expectDistanceWithLeafBoxRefusedAtCreation<CoalDiscreteBVHManagerFactory>();
}

TEST(CoalQueryOptionsUnit, CastFactoryRefusesDistanceWithLeafBox)  // NOLINT
{
  expectDistanceWithLeafBoxRefusedAtCreation<CoalCastBVHManagerFactory>();
}

TEST(CoalQueryOptionsUnit, FactoriesPassOptionsToTheManagerAndCloneKeepsThem)  // NOLINT
{
  const auto distance = CoalQueryOptions::build(ClosestQuery::DISTANCE);

  auto discrete = CoalDiscreteBVHManagerFactory().create("d", YAML::Load("{closest_query: distance}"));
  ASSERT_NE(discrete, nullptr);
  EXPECT_EQ(dynamic_cast<CoalDiscreteBVHManager&>(*discrete).getQueryOptions(), distance);
  EXPECT_EQ(dynamic_cast<CoalDiscreteBVHManager&>(*discrete->clone()).getQueryOptions(), distance);

  auto cast = CoalCastBVHManagerFactory().create("c", YAML::Load("{closest_query: distance}"));
  ASSERT_NE(cast, nullptr);
  EXPECT_EQ(dynamic_cast<CoalCastBVHManager&>(*cast).getQueryOptions(), distance);
  EXPECT_EQ(dynamic_cast<CoalCastBVHManager&>(*cast->clone()).getQueryOptions(), distance);

  auto collide = CoalCastBVHManagerFactory().create("explicit", YAML::Load("closest_query: collide"));
  ASSERT_NE(collide, nullptr);
  EXPECT_EQ(dynamic_cast<CoalCastBVHManager&>(*collide).getQueryOptions(), CoalQueryOptions());

  // An omitted config is the plugin as built
  auto plain = CoalDiscreteBVHManagerFactory().create("p", YAML::Node());
  ASSERT_NE(plain, nullptr);
  EXPECT_EQ(dynamic_cast<CoalDiscreteBVHManager&>(*plain).getQueryOptions(), CoalQueryOptions());
}

TEST(CoalQueryOptionsUnit, PairRequestUsesDefaultTraversal)  // NOLINT
{
  // Only solver settings differ from Coal's defaults. Compare the full request, including box pruning.
  coal::CollisionRequest expected;
  expected.gjk_variant = coal::GJKVariant::NesterovAcceleration;
  expected.gjk_convergence_criterion = coal::GJKConvergenceCriterion::DualityGap;
  expected.gjk_convergence_criterion_type = coal::GJKConvergenceCriterionType::Relative;
  expected.gjk_initial_guess = coal::BoundingVolumeGuess;
  EXPECT_TRUE(makePairCollisionRequest() == expected);
}

TEST(CoalQueryOptionsUnit, ValidatedDistancePreservesContactsOnSeededDiscreteSweep)  // NOLINT
{
  std::mt19937 rng(coal_query_arm_fixture::SWEEP_SEED);
  std::size_t contacts = 0;
  std::size_t clear_poses = 0;
  for (const auto& probe : coal_query_arm_fixture::makeProbeShapes())
  {
    CoalDiscreteBVHManager as_built_manager("as_built");
    auto factory_manager = CoalDiscreteBVHManagerFactory().create("distance", YAML::Load("closest_query: distance"));
    ASSERT_NE(factory_manager, nullptr);
    addSweepLinks(as_built_manager, probe);
    addSweepLinks(*factory_manager, probe);
    for (const double margin : SWEEP_MARGINS_M)
    {
      as_built_manager.setDefaultCollisionMargin(margin);
      factory_manager->setDefaultCollisionMargin(margin);
      for (int k = 0; k < SWEEP_POSES; ++k)
      {
        const Eigen::Isometry3d pose = coal_query_arm_fixture::randomPose(rng);
        as_built_manager.setCollisionObjectsTransform("probe_link", pose);
        factory_manager->setCollisionObjectsTransform("probe_link", pose);
        for (const auto type : { ContactTestType::ALL, ContactTestType::CLOSEST, ContactTestType::FIRST })
        {
          const auto expected = coal_query_arm_fixture::runContactTest(as_built_manager, type);
          const auto actual = validatedContacts(*factory_manager, type);
          expectSameContacts(expected,
                             actual,
                             "shape " + std::to_string(static_cast<int>(probe->getType())) + " margin " +
                                 std::to_string(margin) + " pose " + std::to_string(k) + " type " +
                                 std::to_string(static_cast<int>(type)));
          contacts += expected.size();
          clear_poses += (type == ContactTestType::ALL && expected.empty()) ? 1U : 0U;
        }
      }
    }
  }
  // Not vacuous: the sweep reaches both contact and clear poses
  EXPECT_GT(contacts, 1000U);
  EXPECT_GT(clear_poses, 100U);
}

TEST(CoalQueryOptionsUnit, ValidatedDistancePreservesContactsOnSeededCastSweep)  // NOLINT
{
  std::mt19937 rng(coal_query_arm_fixture::SWEEP_SEED + 1U);
  std::size_t contacts = 0;
  for (const auto& probe : coal_query_arm_fixture::makeProbeShapes())
  {
    CoalCastBVHManager as_built_manager("as_built");
    auto factory_manager = CoalCastBVHManagerFactory().create("distance", YAML::Load("closest_query: distance"));
    ASSERT_NE(factory_manager, nullptr);
    addSweepLinks(as_built_manager, probe);
    addSweepLinks(*factory_manager, probe);
    for (const double margin : SWEEP_MARGINS_M)
    {
      as_built_manager.setDefaultCollisionMargin(margin);
      factory_manager->setDefaultCollisionMargin(margin);
      for (int k = 0; k < SWEEP_POSES / 3; ++k)
      {
        const Eigen::Isometry3d start = coal_query_arm_fixture::randomPose(rng);
        const Eigen::Isometry3d end = coal_query_arm_fixture::randomPose(rng);
        as_built_manager.setCollisionObjectsTransform("probe_link", start, end);
        factory_manager->setCollisionObjectsTransform("probe_link", start, end);
        for (const auto type : { ContactTestType::ALL, ContactTestType::CLOSEST, ContactTestType::FIRST })
        {
          const auto expected = coal_query_arm_fixture::runContactTest(as_built_manager, type);
          const auto actual = validatedContacts(*factory_manager, type);
          expectSameContacts(expected,
                             actual,
                             "cast shape " + std::to_string(static_cast<int>(probe->getType())) + " margin " +
                                 std::to_string(margin) + " pose " + std::to_string(k));
          contacts += expected.size();
        }
      }
    }
  }
  EXPECT_GT(contacts, 100U);
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
