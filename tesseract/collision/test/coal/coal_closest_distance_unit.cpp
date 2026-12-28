/**
 * @file coal_closest_distance_unit.cpp
 * @brief closest_query: distance answers CLOSEST on a mesh-shape pair through Coal's bounded distance query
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
#include <stdexcept>
#include <string>
#include <vector>
#include <coal/traversal_stats.h>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/collision/coal/coal_discrete_managers.h>
#include <tesseract/collision/coal/coal_query_options.h>
#include <tesseract/collision/coal/coal_utils.h>
#include <tesseract/collision/contact_result_validator.h>

#include "coal_query_arm_fixture.hpp"

using namespace tesseract::collision;
using namespace tesseract::collision::tesseract_collision_coal;

namespace
{
/// The arms must agree on a separated pair's distance to this (m): both run GJK to convergence on the same
/// triangle with the same solver settings (ruling R20); 1e-9 m is far below the 15 um planning resolution
constexpr double ARM_DISTANCE_AGREEMENT_M = 1e-9;
/// Margin of the sweeps (m): wide enough that most poses near the mesh are in-margin contacts
constexpr double SWEEP_MARGIN_M = 0.05;
/// Poses per probe shape in the sweeps
constexpr int SWEEP_POSES = 400;
/// Radius of the face probe (m), and its gap to a face plane when placed outside (m)
constexpr double FACE_PROBE_RADIUS_M = 0.02;
constexpr double FACE_PROBE_GAP_M = 0.005;
/// Depth of the face probe's centre below a face plane when placed inside (m)
constexpr double FACE_PROBE_DEPTH_M = 0.01;

const CoalQueryOptions& distanceArm()
{
  static const CoalQueryOptions options = CoalQueryOptions::build(ClosestQuery::DISTANCE, CollisionTraversal::AS_BUILT);
  return options;
}

template <typename Manager>
void addArmLinks(Manager& manager,
                 const tesseract::geometry::Geometry::ConstPtr& mesh,
                 const tesseract::geometry::Geometry::ConstPtr& probe)
{
  manager.addCollisionObject("mesh_link",
                             0,
                             CollisionShapesConst{ mesh },
                             tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  manager.addCollisionObject("probe_link",
                             0,
                             CollisionShapesConst{ probe },
                             tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() });
  manager.setActiveCollisionObjects({ "probe_link" });
}

/// The index of the link's side of a contact: contacts order the two links by name, so the mesh is side 0
std::size_t meshSide(const ContactResult& contact) { return contact.link_ids[0].name() == "mesh_link" ? 0U : 1U; }

/// Face f's centroid and outward unit normal on a mesh wound outward
std::pair<Eigen::Vector3d, Eigen::Vector3d> faceFrame(const tesseract::geometry::Mesh& mesh, int f)
{
  const auto& v = *mesh.getVertices();
  const auto& faces = *mesh.getFaces();
  const Eigen::Vector3d& a = v[static_cast<std::size_t>(faces[(4 * f) + 1])];
  const Eigen::Vector3d& b = v[static_cast<std::size_t>(faces[(4 * f) + 2])];
  const Eigen::Vector3d& c = v[static_cast<std::size_t>(faces[(4 * f) + 3])];
  return { (a + b + c) / 3.0, (b - a).cross(c - a).normalized() };
}

/// A broad equatorial triangle, independent of the order of the mesh's faces.
int equatorFace(const tesseract::geometry::Mesh& mesh)
{
  int best = 0;
  for (int face = 1; face < static_cast<int>(mesh.getFaceCount()); ++face)
    if (std::abs(faceFrame(mesh, face).second.z()) < std::abs(faceFrame(mesh, best).second.z()))
      best = face;
  return best;
}

int triangleOf(const ContactResult& contact) { return contact.subshape_id[meshSide(contact)]; }

class AllButOneTriangle : public ContactResultValidator
{
public:
  explicit AllButOneTriangle(int refused) : refused_(refused) {}
  bool operator()(const ContactResult& contact) const override { return triangleOf(contact) != refused_; }

private:
  int refused_;
};
}  // namespace

TEST(CoalClosestDistanceUnit, DistanceRequestCopiesCollisionSolverSettings)  // NOLINT
{
  // Every one of the five settings differs from both the CollisionRequest and the DistanceRequest default, so a
  // field that is not copied is caught.
  coal::CollisionRequest collision_request;
  collision_request.gjk_variant = coal::GJKVariant::PolyakAcceleration;
  collision_request.gjk_convergence_criterion = coal::GJKConvergenceCriterion::Hybrid;
  collision_request.gjk_convergence_criterion_type = coal::GJKConvergenceCriterionType::Absolute;
  collision_request.gjk_tolerance = 3.5e-7;
  collision_request.gjk_max_iterations = 77;
  constexpr double margin = 0.0125;

  const coal::DistanceRequest request = makeClosestDistanceRequest(collision_request, margin);
  EXPECT_EQ(request.gjk_variant, collision_request.gjk_variant);
  EXPECT_EQ(request.gjk_convergence_criterion, collision_request.gjk_convergence_criterion);
  EXPECT_EQ(request.gjk_convergence_criterion_type, collision_request.gjk_convergence_criterion_type);
  EXPECT_EQ(request.gjk_tolerance, collision_request.gjk_tolerance);
  EXPECT_EQ(request.gjk_max_iterations, collision_request.gjk_max_iterations);
  EXPECT_TRUE(request.enable_signed_distance);
  EXPECT_EQ(request.distance_upper_bound, margin + collision_request.gjk_tolerance);

  // The pair request the plugin builds: its three set fields reach the distance request, and the initial
  // guess stays the DistanceRequest default (a remaining difference between the arms, not a tolerance)
  const coal::CollisionRequest pair_request = makePairCollisionRequest(distanceArm());
  const coal::DistanceRequest pair_distance = makeClosestDistanceRequest(pair_request, margin);
  EXPECT_EQ(pair_distance.gjk_variant, coal::GJKVariant::NesterovAcceleration);
  EXPECT_EQ(pair_distance.gjk_convergence_criterion, coal::GJKConvergenceCriterion::DualityGap);
  EXPECT_EQ(pair_distance.gjk_convergence_criterion_type, coal::GJKConvergenceCriterionType::Relative);
  EXPECT_EQ(pair_distance.gjk_tolerance, pair_request.gjk_tolerance);
  EXPECT_EQ(pair_distance.gjk_max_iterations, pair_request.gjk_max_iterations);
  EXPECT_EQ(pair_distance.gjk_initial_guess, coal::DistanceRequest().gjk_initial_guess);
}

TEST(CoalClosestDistanceUnit, DistanceArmTestsTheRootBoxOfAOneTriangleMesh)  // NOLINT
{
  // A one-triangle mesh is a single leaf node. The collide traversal sends the leaf straight to the
  // triangle test (no box test); the bounded distance query tests the root box first. So the arm in use is
  // read off Coal's own counters.
  auto vertices = std::make_shared<tesseract::common::VectorVector3d>(
      tesseract::common::VectorVector3d{ { 0, 0, 0 }, { 0.2, 0, 0 }, { 0, 0.2, 0 } });
  auto faces = std::make_shared<Eigen::VectorXi>(4);
  *faces << 3, 0, 1, 2;
  const auto triangle = std::make_shared<tesseract::geometry::Mesh>(vertices, faces, 1);
  const auto probe = std::make_shared<tesseract::geometry::Sphere>(0.02);
  Eigen::Isometry3d pose = Eigen::Isometry3d::Identity();
  pose.translation() = Eigen::Vector3d(0.05, 0.05, 0.03);  // 10 mm above the face

  CoalDiscreteBVHManager collide_manager("collide");
  CoalDiscreteBVHManager distance_manager("distance", distanceArm());
  for (CoalDiscreteBVHManager* manager : { &collide_manager, &distance_manager })
  {
    addArmLinks(*manager, triangle, probe);
    manager->setDefaultCollisionMargin(SWEEP_MARGIN_M);
    manager->setCollisionObjectsTransform("probe_link", pose);
  }

  coal::resetTraversalStats();
  const auto collide = coal_query_arm_fixture::runContactTest(collide_manager, ContactTestType::CLOSEST);
  const coal::TraversalStats collide_stats = coal::traversalStats();
  coal::resetTraversalStats();
  const auto distance = coal_query_arm_fixture::runContactTest(distance_manager, ContactTestType::CLOSEST);
  const coal::TraversalStats distance_stats = coal::traversalStats();

  EXPECT_EQ(collide_stats.leaf_tests, 1U);
  EXPECT_EQ(collide_stats.bv_tests, 0U);
  EXPECT_EQ(distance_stats.leaf_tests, 1U);
  EXPECT_EQ(distance_stats.bv_tests, 1U);

  ASSERT_EQ(collide.size(), 1U);
  ASSERT_EQ(distance.size(), 1U);
  EXPECT_NEAR(collide[0].distance, 0.01, ARM_DISTANCE_AGREEMENT_M);
  EXPECT_NEAR(distance[0].distance, collide[0].distance, ARM_DISTANCE_AGREEMENT_M);
  EXPECT_EQ(distance[0].subshape_id[meshSide(distance[0])], 0);
  EXPECT_EQ(distance[0].subshape_id[1 - meshSide(distance[0])], -1);
}

TEST(CoalClosestDistanceUnit, OtherTestTypesAndPrimitivePairsStayOnCollide)  // NOLINT
{
  // ALL and FIRST on a mesh pair, and CLOSEST on a primitive pair, never reach the distance query: the
  // collide traversal's counts are unchanged under the distance arm.
  const auto mesh = coal_query_arm_fixture::makeUvSphereMesh();
  const auto probe = std::make_shared<tesseract::geometry::Box>(0.2, 0.1, 0.15);
  std::mt19937 rng(coal_query_arm_fixture::SWEEP_SEED + 7U);

  CoalDiscreteBVHManager collide_manager("collide");
  CoalDiscreteBVHManager distance_manager("distance", distanceArm());
  for (CoalDiscreteBVHManager* manager : { &collide_manager, &distance_manager })
  {
    addArmLinks(*manager, mesh, probe);
    manager->setDefaultCollisionMargin(SWEEP_MARGIN_M);
  }
  std::size_t leaf_tests = 0;
  for (int k = 0; k < 50; ++k)
  {
    const Eigen::Isometry3d pose = coal_query_arm_fixture::randomPose(rng);
    collide_manager.setCollisionObjectsTransform("probe_link", pose);
    distance_manager.setCollisionObjectsTransform("probe_link", pose);
    for (const auto type : { ContactTestType::ALL, ContactTestType::FIRST })
    {
      coal::resetTraversalStats();
      const auto expected = coal_query_arm_fixture::runContactTest(collide_manager, type);
      const coal::TraversalStats expected_stats = coal::traversalStats();
      coal::resetTraversalStats();
      const auto actual = coal_query_arm_fixture::runContactTest(distance_manager, type);
      const coal::TraversalStats actual_stats = coal::traversalStats();
      EXPECT_EQ(expected_stats.leaf_tests, actual_stats.leaf_tests);
      EXPECT_EQ(expected_stats.bv_tests, actual_stats.bv_tests);
      ASSERT_EQ(expected.size(), actual.size());
      for (std::size_t i = 0; i < expected.size(); ++i)
        EXPECT_EQ(expected[i].distance, actual[i].distance);
      leaf_tests += expected_stats.leaf_tests;
    }
  }
  EXPECT_GT(leaf_tests, 0U);

  // A primitive pair under CLOSEST: identical contact, no traversal at all
  CoalDiscreteBVHManager primitive_collide("collide");
  CoalDiscreteBVHManager primitive_distance("distance", distanceArm());
  const auto sphere = std::make_shared<tesseract::geometry::Sphere>(0.25);
  Eigen::Isometry3d pose = Eigen::Isometry3d::Identity();
  pose.translation() = Eigen::Vector3d(0.3, 0.05, 0.0);
  for (CoalDiscreteBVHManager* manager : { &primitive_collide, &primitive_distance })
  {
    addArmLinks(*manager, sphere, probe);
    manager->setDefaultCollisionMargin(SWEEP_MARGIN_M);
    manager->setCollisionObjectsTransform("probe_link", pose);
  }
  const auto expected = coal_query_arm_fixture::runContactTest(primitive_collide, ContactTestType::CLOSEST);
  coal::resetTraversalStats();
  const auto actual = coal_query_arm_fixture::runContactTest(primitive_distance, ContactTestType::CLOSEST);
  EXPECT_EQ(coal::traversalStats().leaf_tests, 0U);
  EXPECT_EQ(coal::traversalStats().bv_tests, 0U);
  ASSERT_EQ(expected.size(), 1U);
  ASSERT_EQ(actual.size(), 1U);
  EXPECT_EQ(expected[0].distance, actual[0].distance);
  EXPECT_TRUE(expected[0].nearest_points[0] == actual[0].nearest_points[0]);
  EXPECT_TRUE(expected[0].normal == actual[0].normal);
}

TEST(CoalClosestDistanceUnit, AValidatorIsOfferedEveryTriangle)  // NOLINT
{
  // Refusing the nearest triangle must leave the nearest acceptable triangle.
  const auto mesh = coal_query_arm_fixture::makeUvSphereMesh();
  const auto probe = std::make_shared<tesseract::geometry::Sphere>(FACE_PROBE_RADIUS_M);
  const int face = equatorFace(*mesh);
  const auto [centroid, normal] = faceFrame(*mesh, face);
  Eigen::Isometry3d pose = Eigen::Isometry3d::Identity();
  pose.translation() = centroid + (FACE_PROBE_RADIUS_M + FACE_PROBE_GAP_M) * normal;
  ContactRequest request(ContactTestType::CLOSEST);
  request.is_valid = std::make_shared<AllButOneTriangle>(face);

  std::vector<ContactResultVector> found;
  for (const auto& options : { CoalQueryOptions{}, distanceArm() })
  {
    CoalDiscreteBVHManager manager("manager", options);
    addArmLinks(manager, mesh, probe);
    manager.setDefaultCollisionMargin(SWEEP_MARGIN_M);
    manager.setCollisionObjectsTransform("probe_link", pose);
    ContactResultMap results;
    manager.contactTest(results, request);
    results.flattenMoveResults(found.emplace_back());
  }
  ASSERT_EQ(found[0].size(), 1U);
  ASSERT_EQ(found[1].size(), 1U);
  EXPECT_GT(found[1][0].distance, FACE_PROBE_GAP_M);
  EXPECT_EQ(found[1][0].distance, found[0][0].distance);
  EXPECT_EQ(triangleOf(found[1][0]), triangleOf(found[0][0]));
}

TEST(CoalClosestDistanceUnit, ANegativeMarginIsRefusedNotReportedClear)  // NOLINT
{
  // A bounding-volume distance stops at zero, even when the probe penetrates the mesh.
  const auto mesh = coal_query_arm_fixture::makeUvSphereMesh();
  const auto probe = std::make_shared<tesseract::geometry::Sphere>(FACE_PROBE_RADIUS_M);
  const auto [centroid, normal] = faceFrame(*mesh, equatorFace(*mesh));
  Eigen::Isometry3d pose = Eigen::Isometry3d::Identity();
  pose.translation() = centroid - FACE_PROBE_DEPTH_M * normal;
  for (const auto& options : { CoalQueryOptions{}, distanceArm() })
  {
    CoalDiscreteBVHManager manager("manager", options);
    addArmLinks(manager, mesh, probe);
    manager.setDefaultCollisionMargin(-0.5 * FACE_PROBE_RADIUS_M);
    manager.setCollisionObjectsTransform("probe_link", pose);
    EXPECT_THROW(coal_query_arm_fixture::runContactTest(manager, ContactTestType::CLOSEST),
                 std::invalid_argument)  // NOLINT
        << ((options.closestQuery() == ClosestQuery::DISTANCE) ? "distance" : "collide");
  }
}

TEST(CoalClosestDistanceUnit, DistanceArmReportsTheFaceTriangleOnBothManagers)  // NOLINT
{
  // A small sphere just outside the interior of one face has that face, and no other, as its nearest
  // triangle; placed just inside, it penetrates that face. Both arms must name the face's index, on the mesh's
  // side, and agree on the separated distance.
  const auto mesh = coal_query_arm_fixture::makeUvSphereMesh();
  const auto probe = std::make_shared<tesseract::geometry::Sphere>(FACE_PROBE_RADIUS_M);

  CoalDiscreteBVHManager collide_manager("collide");
  CoalDiscreteBVHManager distance_manager("distance", distanceArm());
  CoalCastBVHManager cast_collide("cast_collide");
  CoalCastBVHManager cast_distance(
      "cast_distance", kDefaultDArcCompensation, kDefaultRelativeCast, distanceArm());
  addArmLinks(collide_manager, mesh, probe);
  addArmLinks(distance_manager, mesh, probe);
  addArmLinks(cast_collide, mesh, probe);
  addArmLinks(cast_distance, mesh, probe);
  collide_manager.setDefaultCollisionMargin(SWEEP_MARGIN_M);
  distance_manager.setDefaultCollisionMargin(SWEEP_MARGIN_M);
  cast_collide.setDefaultCollisionMargin(SWEEP_MARGIN_M);
  cast_distance.setDefaultCollisionMargin(SWEEP_MARGIN_M);

  const int face_count = static_cast<int>(mesh->getFaceCount());
  int checked = 0;
  for (int f = 0; f < face_count; ++f)
  {
    const auto [centroid, normal] = faceFrame(*mesh, f);
    // Fan faces at the poles are thin: their centroid sits close to two edges, so leave them out
    if (std::abs(normal.z()) > 0.95)
      continue;
    for (const bool penetrating : { false, true })
    {
      Eigen::Isometry3d pose = Eigen::Isometry3d::Identity();
      pose.translation() = penetrating ?
                               Eigen::Vector3d(centroid - (FACE_PROBE_DEPTH_M * normal)) :
                               Eigen::Vector3d(centroid + ((FACE_PROBE_RADIUS_M + FACE_PROBE_GAP_M) * normal));
      collide_manager.setCollisionObjectsTransform("probe_link", pose);
      distance_manager.setCollisionObjectsTransform("probe_link", pose);
      cast_collide.setCollisionObjectsTransform("probe_link", pose, pose);
      cast_distance.setCollisionObjectsTransform("probe_link", pose, pose);

      const std::string where = "face " + std::to_string(f) + (penetrating ? " penetrating" : " separated");
      const auto c = coal_query_arm_fixture::runContactTest(collide_manager, ContactTestType::CLOSEST);
      const auto d = coal_query_arm_fixture::runContactTest(distance_manager, ContactTestType::CLOSEST);
      const auto cc = coal_query_arm_fixture::runContactTest(cast_collide, ContactTestType::CLOSEST);
      const auto cd = coal_query_arm_fixture::runContactTest(cast_distance, ContactTestType::CLOSEST);
      ASSERT_EQ(c.size(), 1U) << where;
      ASSERT_EQ(d.size(), 1U) << where;
      ASSERT_EQ(cc.size(), 1U) << where;
      ASSERT_EQ(cd.size(), 1U) << where;
      for (const ContactResult* contact : { &c[0], &d[0], &cc[0], &cd[0] })
        EXPECT_EQ(contact->subshape_id[1 - meshSide(*contact)], -1) << where;
      // The collide arm reports the deepest triangle: the face itself, separated or penetrating
      EXPECT_EQ(c[0].subshape_id[meshSide(c[0])], f) << where;
      EXPECT_EQ(cc[0].subshape_id[meshSide(cc[0])], f) << where;
      if (penetrating)
      {
        // The distance arm reports the first penetrating triangle it reaches, which need not be the face; the arms
        // are compared on the pair being reported at or below 0, never on depth or triangle
        for (const ContactResult* contact : { &d[0], &cd[0] })
        {
          EXPECT_GE(contact->subshape_id[meshSide(*contact)], 0) << where;
          EXPECT_LT(contact->subshape_id[meshSide(*contact)], face_count) << where;
        }
        EXPECT_LE(d[0].distance, 0.0) << where;
        EXPECT_LE(cd[0].distance, 0.0) << where;
        EXPECT_LE(c[0].distance, 0.0) << where;
      }
      else
      {
        EXPECT_EQ(d[0].subshape_id[meshSide(d[0])], f) << where;
        EXPECT_EQ(cd[0].subshape_id[meshSide(cd[0])], f) << where;
        EXPECT_NEAR(c[0].distance, FACE_PROBE_GAP_M, ARM_DISTANCE_AGREEMENT_M) << where;
        EXPECT_NEAR(d[0].distance, c[0].distance, ARM_DISTANCE_AGREEMENT_M) << where;
        EXPECT_NEAR(cd[0].distance, cc[0].distance, ARM_DISTANCE_AGREEMENT_M) << where;
        // Same sides: the normal and the nearest points name the same ends of the gap
        EXPECT_GT(d[0].normal.dot(c[0].normal), 1.0 - 1e-9) << where;
        EXPECT_LT((d[0].nearest_points[0] - c[0].nearest_points[0]).norm(), 1e-9) << where;
        EXPECT_LT((d[0].nearest_points[1] - c[0].nearest_points[1]).norm(), 1e-9) << where;
        // The cast manager fills the continuous fields from the one distance contact
        EXPECT_EQ(cd[0].cc_type[0], cc[0].cc_type[0]) << where;
        EXPECT_EQ(cd[0].cc_type[1], cc[0].cc_type[1]) << where;
        EXPECT_NEAR(cd[0].cc_time[0], cc[0].cc_time[0], 1e-9) << where;
        EXPECT_NEAR(cd[0].cc_time[1], cc[0].cc_time[1], 1e-9) << where;
      }
      ++checked;
    }
  }
  EXPECT_GT(checked, 200);
}

TEST(CoalClosestDistanceUnit, DistanceArmEqualsCollideArmOnSeededSweep)  // NOLINT
{
  // Random poses of three probe shapes around the mesh: the pair is reported by both arms or by neither, and a
  // separated pair's distance agrees within ARM_DISTANCE_AGREEMENT_M. The reported triangle may differ only where
  // two triangles tie for the minimum, so the index is checked for range and side, and the distance carries the
  // comparison.
  std::mt19937 rng(coal_query_arm_fixture::SWEEP_SEED + 3U);
  const auto mesh = coal_query_arm_fixture::makeUvSphereMesh();
  const int face_count = static_cast<int>(mesh->getFaceCount());
  std::size_t separated = 0;
  std::size_t penetrating = 0;
  for (const auto& probe : coal_query_arm_fixture::makeProbeShapes())
  {
    CoalDiscreteBVHManager collide_manager("collide");
    CoalDiscreteBVHManager distance_manager("distance", distanceArm());
    addArmLinks(collide_manager, mesh, probe);
    addArmLinks(distance_manager, mesh, probe);
    collide_manager.setDefaultCollisionMargin(SWEEP_MARGIN_M);
    distance_manager.setDefaultCollisionMargin(SWEEP_MARGIN_M);
    for (int k = 0; k < SWEEP_POSES; ++k)
    {
      const Eigen::Isometry3d pose = coal_query_arm_fixture::randomPose(rng);
      collide_manager.setCollisionObjectsTransform("probe_link", pose);
      distance_manager.setCollisionObjectsTransform("probe_link", pose);
      const auto c = coal_query_arm_fixture::runContactTest(collide_manager, ContactTestType::CLOSEST);
      const auto d = coal_query_arm_fixture::runContactTest(distance_manager, ContactTestType::CLOSEST);
      const std::string where =
          "shape " + std::to_string(static_cast<int>(probe->getType())) + " pose " + std::to_string(k);
      ASSERT_EQ(c.size(), d.size()) << where;
      if (c.empty())
        continue;
      const int tri = d[0].subshape_id[meshSide(d[0])];
      EXPECT_GE(tri, 0) << where;
      EXPECT_LT(tri, face_count) << where;
      EXPECT_EQ(d[0].subshape_id[1 - meshSide(d[0])], -1) << where;
      if (c[0].distance > 0.0)
      {
        EXPECT_NEAR(d[0].distance, c[0].distance, ARM_DISTANCE_AGREEMENT_M) << where;
        EXPECT_GT(d[0].normal.dot(c[0].normal), 0.0) << where;
        ++separated;
      }
      else
      {
        EXPECT_LE(d[0].distance, 0.0) << where;
        ++penetrating;
      }
    }
  }
  EXPECT_GT(separated, 50U);
  EXPECT_GT(penetrating, 50U);
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
