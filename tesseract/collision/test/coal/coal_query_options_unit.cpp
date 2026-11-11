/**
 * @file coal_query_options_unit.cpp
 * @brief The closest_query and collision_traversal factory keys, and the leaf-box traversal ablation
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
  catch (const CoalQueryOptionsError& exception)
  {
    const std::string message = exception.what();
    EXPECT_NE(message.find("closest_query"), std::string::npos) << message;
    EXPECT_NE(message.find("distance"), std::string::npos) << message;
    EXPECT_NE(message.find("collision_traversal"), std::string::npos) << message;
    EXPECT_NE(message.find("leaf_box"), std::string::npos) << message;
  }
}

/// Two contact vectors from the same poses, field by field. Bitwise: a contact the ablation keeps runs the
/// same leaf GJK, from the same bounding-volume guess, as the as-built traversal.
void expectSameContacts(const ContactResultVector& expected,
                        const ContactResultVector& actual,
                        const std::string& where)
{
  ASSERT_EQ(expected.size(), actual.size()) << where;
  for (std::size_t i = 0; i < expected.size(); ++i)
  {
    EXPECT_EQ(expected[i].link_ids[0], actual[i].link_ids[0]) << where;
    EXPECT_EQ(expected[i].link_ids[1], actual[i].link_ids[1]) << where;
    EXPECT_EQ(expected[i].subshape_id[0], actual[i].subshape_id[0]) << where;
    EXPECT_EQ(expected[i].subshape_id[1], actual[i].subshape_id[1]) << where;
    EXPECT_EQ(expected[i].distance, actual[i].distance) << where;
    EXPECT_TRUE(expected[i].nearest_points[0] == actual[i].nearest_points[0]) << where;
    EXPECT_TRUE(expected[i].nearest_points[1] == actual[i].nearest_points[1]) << where;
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
  EXPECT_EQ(options.collisionTraversal(), CollisionTraversal::AS_BUILT);
  EXPECT_EQ(CoalDiscreteBVHManager().getQueryOptions(), options);
  EXPECT_EQ(CoalCastBVHManager().getQueryOptions(), options);
}

TEST(CoalQueryOptionsUnit, BuildRefusesDistanceWithLeafBox)  // NOLINT
{
  EXPECT_THROW(CoalQueryOptions::build(ClosestQuery::DISTANCE, CollisionTraversal::LEAF_BOX),  // NOLINT
               CoalQueryOptionsError);
  EXPECT_NO_THROW(CoalQueryOptions::build(ClosestQuery::DISTANCE, CollisionTraversal::AS_BUILT));  // NOLINT
  EXPECT_NO_THROW(CoalQueryOptions::build(ClosestQuery::COLLIDE, CollisionTraversal::LEAF_BOX));   // NOLINT
}

TEST(CoalQueryOptionsUnit, FromNamesRefusesUnknownValuesByName)  // NOLINT
{
  try
  {
    static_cast<void>(CoalQueryOptions::fromNames("nearest", "as_built"));
    FAIL() << "Expected an unknown closest_query to be refused";
  }
  catch (const CoalQueryOptionsError& exception)
  {
    const std::string message = exception.what();
    EXPECT_NE(message.find("closest_query"), std::string::npos) << message;
    EXPECT_NE(message.find("nearest"), std::string::npos) << message;
  }
  try
  {
    static_cast<void>(CoalQueryOptions::fromNames("collide", "leaf"));
    FAIL() << "Expected an unknown collision_traversal to be refused";
  }
  catch (const CoalQueryOptionsError& exception)
  {
    const std::string message = exception.what();
    EXPECT_NE(message.find("collision_traversal"), std::string::npos) << message;
    EXPECT_NE(message.find("leaf"), std::string::npos) << message;
  }
}

TEST(CoalQueryOptionsUnit, BothFactorySchemasDeclareBothKeys)  // NOLINT
{
  const PropertyTree discrete = CoalDiscreteBVHManagerFactory().schema();
  const PropertyTree cast = CoalCastBVHManagerFactory().schema();
  for (const PropertyTree* schema : { &discrete, &cast })
  {
    EXPECT_EQ(defaultOf(*schema, "closest_query"), "collide");
    EXPECT_EQ(defaultOf(*schema, "collision_traversal"), "as_built");
  }
  // d_arc_compensation and relative_cast stay cast-only
  for (const char* key : { "d_arc_compensation", "relative_cast" })
  {
    EXPECT_EQ(discrete.find(key), nullptr) << key;
    EXPECT_NE(cast.find(key), nullptr) << key;
  }
  EXPECT_EQ(discrete.size(), 2U);
  EXPECT_EQ(cast.size(), 4U);
}

TEST(CoalQueryOptionsUnit, DiscreteFactoryRefusesUnknownValues)  // NOLINT
{
  expectUnknownValueRefusedAtCreation<CoalDiscreteBVHManagerFactory>("closest_query", "nearest");
  expectUnknownValueRefusedAtCreation<CoalDiscreteBVHManagerFactory>("collision_traversal", "leaf");
}

TEST(CoalQueryOptionsUnit, CastFactoryRefusesUnknownValues)  // NOLINT
{
  expectUnknownValueRefusedAtCreation<CoalCastBVHManagerFactory>("closest_query", "nearest");
  expectUnknownValueRefusedAtCreation<CoalCastBVHManagerFactory>("collision_traversal", "leaf");
}

TEST(CoalQueryOptionsUnit, DiscreteFactoryRefusesUnknownKeys)  // NOLINT
{
  // The discrete schema now has keys, so like the cast schema it rejects an undeclared one, d_arc_compensation
  // among them.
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
  const auto distance = CoalQueryOptions::build(ClosestQuery::DISTANCE, CollisionTraversal::AS_BUILT);
  const auto leaf_box = CoalQueryOptions::build(ClosestQuery::COLLIDE, CollisionTraversal::LEAF_BOX);

  auto discrete = CoalDiscreteBVHManagerFactory().create("d", YAML::Load("{closest_query: distance}"));
  ASSERT_NE(discrete, nullptr);
  EXPECT_EQ(dynamic_cast<CoalDiscreteBVHManager&>(*discrete).getQueryOptions(), distance);
  EXPECT_EQ(dynamic_cast<CoalDiscreteBVHManager&>(*discrete->clone()).getQueryOptions(), distance);

  auto cast = CoalCastBVHManagerFactory().create("c", YAML::Load("{collision_traversal: leaf_box}"));
  ASSERT_NE(cast, nullptr);
  EXPECT_EQ(dynamic_cast<CoalCastBVHManager&>(*cast).getQueryOptions(), leaf_box);
  EXPECT_EQ(dynamic_cast<CoalCastBVHManager&>(*cast->clone()).getQueryOptions(), leaf_box);

  // An omitted config is the plugin as built
  auto plain = CoalDiscreteBVHManagerFactory().create("p", YAML::Node());
  ASSERT_NE(plain, nullptr);
  EXPECT_EQ(dynamic_cast<CoalDiscreteBVHManager&>(*plain).getQueryOptions(), CoalQueryOptions());
}

TEST(CoalQueryOptionsUnit, PairRequestCarriesTheTraversal)  // NOLINT
{
  const coal::CollisionRequest as_built = makePairCollisionRequest(CoalQueryOptions());
  EXPECT_FALSE(as_built.test_leaf_bv);
  EXPECT_EQ(as_built.break_distance, coal::CollisionRequest().break_distance);

  const coal::CollisionRequest leaf_box =
      makePairCollisionRequest(CoalQueryOptions::build(ClosestQuery::COLLIDE, CollisionTraversal::LEAF_BOX));
  EXPECT_TRUE(leaf_box.test_leaf_bv);
  EXPECT_EQ(leaf_box.break_distance, leaf_box.collision_distance_threshold);

  // Everything else is the as-built request
  coal::CollisionRequest restored = leaf_box;
  restored.test_leaf_bv = as_built.test_leaf_bv;
  restored.break_distance = as_built.break_distance;
  EXPECT_TRUE(restored == as_built);
}

TEST(CoalQueryOptionsUnit, LeafBoxArmEqualsAsBuiltArmOnSeededDiscreteSweep)  // NOLINT
{
  std::mt19937 rng(coal_query_arm_fixture::SWEEP_SEED);
  const auto leaf_box = CoalQueryOptions::build(ClosestQuery::COLLIDE, CollisionTraversal::LEAF_BOX);
  std::size_t contacts = 0;
  std::size_t clear_poses = 0;
  for (const auto& probe : coal_query_arm_fixture::makeProbeShapes())
  {
    CoalDiscreteBVHManager as_built_manager("as_built");
    CoalDiscreteBVHManager leaf_box_manager("leaf_box", leaf_box);
    addSweepLinks(as_built_manager, probe);
    addSweepLinks(leaf_box_manager, probe);
    for (const double margin : SWEEP_MARGINS_M)
    {
      as_built_manager.setDefaultCollisionMargin(margin);
      leaf_box_manager.setDefaultCollisionMargin(margin);
      for (int k = 0; k < SWEEP_POSES; ++k)
      {
        const Eigen::Isometry3d pose = coal_query_arm_fixture::randomPose(rng);
        as_built_manager.setCollisionObjectsTransform("probe_link", pose);
        leaf_box_manager.setCollisionObjectsTransform("probe_link", pose);
        for (const auto type : { ContactTestType::ALL, ContactTestType::CLOSEST, ContactTestType::FIRST })
        {
          const auto expected = coal_query_arm_fixture::runContactTest(as_built_manager, type);
          const auto actual = coal_query_arm_fixture::runContactTest(leaf_box_manager, type);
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

TEST(CoalQueryOptionsUnit, LeafBoxArmEqualsAsBuiltArmOnSeededCastSweep)  // NOLINT
{
  std::mt19937 rng(coal_query_arm_fixture::SWEEP_SEED + 1U);
  const auto leaf_box = CoalQueryOptions::build(ClosestQuery::COLLIDE, CollisionTraversal::LEAF_BOX);
  std::size_t contacts = 0;
  for (const auto& probe : coal_query_arm_fixture::makeProbeShapes())
  {
    CoalCastBVHManager as_built_manager("as_built");
    CoalCastBVHManager leaf_box_manager(
        "leaf_box", kDefaultDArcCompensation, kDefaultRelativeCast, leaf_box);
    addSweepLinks(as_built_manager, probe);
    addSweepLinks(leaf_box_manager, probe);
    for (const double margin : SWEEP_MARGINS_M)
    {
      as_built_manager.setDefaultCollisionMargin(margin);
      leaf_box_manager.setDefaultCollisionMargin(margin);
      for (int k = 0; k < SWEEP_POSES / 3; ++k)
      {
        const Eigen::Isometry3d start = coal_query_arm_fixture::randomPose(rng);
        const Eigen::Isometry3d end = coal_query_arm_fixture::randomPose(rng);
        as_built_manager.setCollisionObjectsTransform("probe_link", start, end);
        leaf_box_manager.setCollisionObjectsTransform("probe_link", start, end);
        for (const auto type : { ContactTestType::ALL, ContactTestType::CLOSEST, ContactTestType::FIRST })
        {
          const auto expected = coal_query_arm_fixture::runContactTest(as_built_manager, type);
          const auto actual = coal_query_arm_fixture::runContactTest(leaf_box_manager, type);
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
