/**
 * @file coal_narrowphase_stats_unit.cpp
 * @brief The Coal managers add their narrowphase work to the collision core's per-thread totals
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
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <coal/traversal_stats.h>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

#include <tesseract/collision/narrowphase_stats.h>
#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/collision/coal/coal_discrete_managers.h>
#include <tesseract/collision/coal/coal_query_options.h>
#include <tesseract/geometry/geometries.h>

using namespace tesseract::collision;
using namespace tesseract::collision::tesseract_collision_coal;

namespace
{
/// Margin that keeps every leaf of the cube fixture inside the contact distance (m)
constexpr double WIDE_MARGIN_M = 10.0;
/// Margin of the triangle fixtures (m)
constexpr double TRIANGLE_MARGIN_M = 0.05;

CoalQueryOptions arm(ClosestQuery closest_query, CollisionTraversal traversal)
{
  return CoalQueryOptions::build(closest_query, traversal);
}

tesseract::geometry::Mesh::Ptr makeMesh(const tesseract::common::VectorVector3d& vertices,
                                        const std::vector<std::array<int, 3>>& triangles)
{
  auto v = std::make_shared<tesseract::common::VectorVector3d>(vertices);
  auto f = std::make_shared<Eigen::VectorXi>(static_cast<Eigen::Index>(4 * triangles.size()));
  for (std::size_t i = 0; i < triangles.size(); ++i)
  {
    const auto k = static_cast<Eigen::Index>(4 * i);
    (*f)[k] = 3;
    (*f)[k + 1] = triangles[i][0];
    (*f)[k + 2] = triangles[i][1];
    (*f)[k + 3] = triangles[i][2];
  }
  return std::make_shared<tesseract::geometry::Mesh>(v, f, static_cast<int>(triangles.size()));
}

/// A unit cube centred on the origin, two triangles per face
tesseract::geometry::Mesh::Ptr makeCubeMesh()
{
  const tesseract::common::VectorVector3d v{ { -0.5, -0.5, -0.5 }, { 0.5, -0.5, -0.5 }, { 0.5, 0.5, -0.5 },
                                             { -0.5, 0.5, -0.5 },  { -0.5, -0.5, 0.5 }, { 0.5, -0.5, 0.5 },
                                             { 0.5, 0.5, 0.5 },    { -0.5, 0.5, 0.5 } };
  return makeMesh(v,
                  { { 0, 2, 1 },
                    { 0, 3, 2 },
                    { 4, 5, 6 },
                    { 4, 6, 7 },
                    { 0, 1, 5 },
                    { 0, 5, 4 },
                    { 1, 2, 6 },
                    { 1, 6, 5 },
                    { 2, 3, 7 },
                    { 2, 7, 6 },
                    { 3, 0, 4 },
                    { 3, 4, 7 } });
}

/// Two triangles in z = 0, 1 m apart along x: the probe above the first is beyond the second's box
tesseract::geometry::Mesh::Ptr makeTwoTriangleMesh()
{
  return makeMesh({ { 0, 0, 0 }, { 0.2, 0, 0 }, { 0, 0.2, 0 }, { 1.0, 0, 0 }, { 1.2, 0, 0 }, { 1.0, 0.2, 0 } },
                  { { 0, 1, 2 }, { 3, 4, 5 } });
}

tesseract::geometry::Mesh::Ptr makeOneTriangleMesh()
{
  return makeMesh({ { 0, 0, 0 }, { 0.2, 0, 0 }, { 0, 0.2, 0 } }, { { 0, 1, 2 } });
}

/// A link of two boxes at non-identity, rotated origins inside the cube fixture
CollisionShapesConst twoBoxShapes()
{
  return { std::make_shared<tesseract::geometry::Box>(0.1, 0.2, 0.1),
           std::make_shared<tesseract::geometry::Box>(0.15, 0.1, 0.1) };
}
tesseract::common::VectorIsometry3d twoBoxPoses()
{
  Eigen::Isometry3d a = Eigen::Isometry3d::Identity();
  a.translation() = Eigen::Vector3d(0.1, 0.05, 0);
  a.rotate(Eigen::AngleAxisd(0.3, Eigen::Vector3d::UnitZ()));
  Eigen::Isometry3d b = Eigen::Isometry3d::Identity();
  b.translation() = Eigen::Vector3d(-0.1, 0, 0.05);
  b.rotate(Eigen::AngleAxisd(0.4, Eigen::Vector3d::UnitX()));
  return { a, b };
}

template <typename Manager>
NarrowphaseStats countOne(Manager& manager, ContactTestType type)
{
  ContactResultMap results;
  resetNarrowphaseStats();
  coal::resetTraversalStats();
  manager.contactTest(results, ContactRequest(type));
  const NarrowphaseStats stats = narrowphaseStats();
  // The bracket adds exactly Coal's own counts
  EXPECT_EQ(stats.leaf_tests, coal::traversalStats().leaf_tests);
  EXPECT_EQ(stats.box_tests, coal::traversalStats().bv_tests);
  return stats;
}

template <typename Manager>
void addTriangleScene(Manager& manager, const tesseract::geometry::Mesh::Ptr& mesh)
{
  manager.addCollisionObject("mesh_link",
                             0,
                             CollisionShapesConst{ mesh },
                             tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  Eigen::Isometry3d probe_pose = Eigen::Isometry3d::Identity();
  probe_pose.translation() = Eigen::Vector3d(0.05, 0.05, 0.03);  // 10 mm above the first triangle
  manager.addCollisionObject("probe_link",
                             0,
                             CollisionShapesConst{ std::make_shared<tesseract::geometry::Sphere>(0.02) },
                             tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  manager.setActiveCollisionObjects({ "probe_link" });
  manager.setDefaultCollisionMargin(TRIANGLE_MARGIN_M);
  manager.setCollisionObjectsTransform("probe_link", probe_pose);
}
}  // namespace

TEST(CoalNarrowphaseStatsUnit, CoalCountsItsTraversal)  // NOLINT
{
  // Every count below reads zero from a coal built without COAL_ENABLE_TRAVERSAL_STATS.
  EXPECT_TRUE(coal::traversalStatsEnabled());
}

TEST(CoalNarrowphaseStatsUnit, OneTriangleCountsOneLeafInEveryArm)  // NOLINT
{
  // collide: the single leaf goes straight to the triangle test. leaf_box: its box first. distance: the root box
  // first (the bound), then the triangle.
  struct Expected
  {
    CoalQueryOptions options;
    std::uint64_t box_tests;
  };
  for (const Expected& e : { Expected{ arm(ClosestQuery::COLLIDE, CollisionTraversal::AS_BUILT), 0U },
                             Expected{ arm(ClosestQuery::COLLIDE, CollisionTraversal::LEAF_BOX), 1U },
                             Expected{ arm(ClosestQuery::DISTANCE, CollisionTraversal::AS_BUILT), 1U } })
  {
    CoalDiscreteBVHManager manager("m", e.options);
    addTriangleScene(manager, makeOneTriangleMesh());
    const NarrowphaseStats stats = countOne(manager, ContactTestType::CLOSEST);
    EXPECT_EQ(stats.leaf_tests, 1U);
    EXPECT_EQ(stats.box_tests, e.box_tests);
    EXPECT_EQ(stats.primitive_tests, 0U);
  }
}

TEST(CoalNarrowphaseStatsUnit, TwoTrianglesSeparateTheArms)  // NOLINT
{
  // The probe is 10 mm above the first triangle and ~0.9 m from the second. collide tests the root (an inner
  // node) and both leaves; leaf_box also tests each leaf's box and prunes the far one; distance tests the root
  // (the bound), both children's boxes, and only the near leaf.
  struct Expected
  {
    CoalQueryOptions options;
    std::uint64_t leaf_tests;
    std::uint64_t box_tests;
  };
  for (const Expected& e : { Expected{ arm(ClosestQuery::COLLIDE, CollisionTraversal::AS_BUILT), 2U, 1U },
                             Expected{ arm(ClosestQuery::COLLIDE, CollisionTraversal::LEAF_BOX), 1U, 3U },
                             Expected{ arm(ClosestQuery::DISTANCE, CollisionTraversal::AS_BUILT), 1U, 3U } })
  {
    CoalDiscreteBVHManager manager("m", e.options);
    addTriangleScene(manager, makeTwoTriangleMesh());
    const NarrowphaseStats stats = countOne(manager, ContactTestType::CLOSEST);
    EXPECT_EQ(stats.leaf_tests, e.leaf_tests)
        << toName(e.options.closestQuery()) << "/" << toName(e.options.collisionTraversal());
    EXPECT_EQ(stats.box_tests, e.box_tests)
        << toName(e.options.closestQuery()) << "/" << toName(e.options.collisionTraversal());
    EXPECT_EQ(stats.primitive_tests, 0U);
  }
}

TEST(CoalNarrowphaseStatsUnit, TwoBoxesAgainstTwelveTrianglesCountTwentyFourOnBothManagers)  // NOLINT
{
  // With a 10 m margin every triangle is a contact of both boxes, so each box runs all 12 leaves: 24 leaf tests,
  // and each box walks the 11 inner nodes of the 12-leaf tree: 22 box tests.
  const auto cube = makeCubeMesh();
  CoalDiscreteBVHManager discrete;
  discrete.addCollisionObject("mesh_link",
                              0,
                              CollisionShapesConst{ cube },
                              tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  discrete.addCollisionObject("boxes_link", 0, twoBoxShapes(), twoBoxPoses());
  discrete.setActiveCollisionObjects({ "boxes_link" });
  discrete.setDefaultCollisionMargin(WIDE_MARGIN_M);
  const NarrowphaseStats d = countOne(discrete, ContactTestType::ALL);
  EXPECT_EQ(d.leaf_tests, 24U);
  EXPECT_EQ(d.box_tests, 22U);
  EXPECT_EQ(d.primitive_tests, 0U);

  CoalCastBVHManager cast;
  cast.addCollisionObject("mesh_link",
                          0,
                          CollisionShapesConst{ cube },
                          tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  cast.addCollisionObject("boxes_link", 0, twoBoxShapes(), twoBoxPoses());
  cast.setActiveCollisionObjects({ "boxes_link" });
  cast.setDefaultCollisionMargin(WIDE_MARGIN_M);
  Eigen::Isometry3d end = Eigen::Isometry3d::Identity();
  end.translation() = Eigen::Vector3d(0.3, 0, 0);
  cast.setCollisionObjectsTransform("boxes_link", Eigen::Isometry3d::Identity(), end);
  const NarrowphaseStats c = countOne(cast, ContactTestType::ALL);
  EXPECT_EQ(c.leaf_tests, 24U);
  EXPECT_EQ(c.box_tests, 22U);
  EXPECT_EQ(c.primitive_tests, 0U);
}

TEST(CoalNarrowphaseStatsUnit, PrimitivePairsCountOnePrimitiveTestEach)  // NOLINT
{
  // A link of two boxes against a sphere that overlaps the boxes' AABBs: two primitive narrowphase calls
  CoalDiscreteBVHManager manager;
  manager.addCollisionObject("boxes_link", 0, twoBoxShapes(), twoBoxPoses());
  manager.addCollisionObject("sphere_link",
                             0,
                             CollisionShapesConst{ std::make_shared<tesseract::geometry::Sphere>(0.3) },
                             tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  manager.setActiveCollisionObjects({ "boxes_link" });
  manager.setDefaultCollisionMargin(0.0);
  const NarrowphaseStats stats = countOne(manager, ContactTestType::ALL);
  EXPECT_EQ(stats.primitive_tests, 2U);
  EXPECT_EQ(stats.leaf_tests, 0U);
  EXPECT_EQ(stats.box_tests, 0U);
}

TEST(CoalNarrowphaseStatsUnit, DisabledPairDoesNotRunAPrimitiveTest)  // NOLINT
{
  CoalDiscreteBVHManager manager;
  const auto sphere = std::make_shared<tesseract::geometry::Sphere>(0.5);
  const auto identity = Eigen::Isometry3d::Identity();
  ASSERT_TRUE(manager.addCollisionObject("fixed", 0, { sphere }, { identity }));
  ASSERT_TRUE(manager.addCollisionObject("moving", 0, { sphere }, { identity }));
  manager.setActiveCollisionObjects({ "moving" });
  manager.setDefaultCollisionMargin(0);
  Eigen::Isometry3d pose = identity;
  pose.translation().x() = 0.75;
  manager.setCollisionObjectsTransform("moving", pose);

  ContactResultMap results;
  resetNarrowphaseStats();
  manager.setCollisionMarginPair("fixed", "moving", -std::numeric_limits<double>::infinity());
  manager.contactTest(results, ContactRequest(ContactTestType::ALL));
  EXPECT_TRUE(results.empty());
  EXPECT_EQ(narrowphaseStats().primitive_tests, 0U);

  // The overlap is 0.25 m. A finite negative margin still tests the same pair.
  manager.setCollisionMarginPair("fixed", "moving", -0.125);
  manager.contactTest(results, ContactRequest(ContactTestType::ALL));
  EXPECT_EQ(results.count(), 1);
  EXPECT_EQ(narrowphaseStats().primitive_tests, 1U);
}

TEST(CoalNarrowphaseStatsUnit, DisabledRelativeSweepCountsNoneOfItsParts)  // NOLINT
{
  CoalCastBVHManager manager("cast", false, true);
  const auto sphere = std::make_shared<tesseract::geometry::Sphere>(0.5);
  const auto identity = Eigen::Isometry3d::Identity();
  ASSERT_TRUE(manager.addCollisionObject("a", 0, { sphere }, { identity }));
  ASSERT_TRUE(manager.addCollisionObject("b", 0, { sphere }, { identity }));
  manager.setActiveCollisionObjects({ "a", "b" });
  manager.setDefaultCollisionMargin(0);
  // A quarter turn splits this pair into multiple primitive queries.
  Eigen::Isometry3d start = identity;
  start.translation().x() = 0.75;
  auto end = start;
  end.rotate(Eigen::AngleAxisd(std::acos(0.0), Eigen::Vector3d::UnitZ()));
  manager.setCollisionObjectsTransform("b", start, end);

  ContactResultMap results;
  resetNarrowphaseStats();
  manager.setCollisionMarginPair("a", "b", -std::numeric_limits<double>::infinity());
  manager.contactTest(results, ContactRequest(ContactTestType::ALL));
  EXPECT_TRUE(results.empty());
  EXPECT_EQ(narrowphaseStats().primitive_tests, 0U);
  resetNarrowphaseStats();
  manager.setCollisionMarginPair("a", "b", 0.0);
  manager.contactTest(results, ContactRequest(ContactTestType::ALL));
  EXPECT_EQ(results.count(), 1);
  EXPECT_GT(narrowphaseStats().primitive_tests, 1U);
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
