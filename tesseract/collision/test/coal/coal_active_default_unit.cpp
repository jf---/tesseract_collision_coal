#include <tesseract/common/macros.h>
TESSERACT_COMMON_IGNORE_WARNINGS_PUSH
#include <gtest/gtest.h>
#include <Eigen/Geometry>
#include <memory>
#include <vector>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/collision/coal/coal_discrete_managers.h>
#include <tesseract/geometry/impl/box.h>

using namespace tesseract::collision;
using namespace tesseract::collision::tesseract_collision_coal;
using tesseract::common::LinkId;

// A link added while no active list is set is active, as isLinkActive states and as Bullet's and FCL's
// managers treat it: two overlapping links must be checked against each other without any
// setActiveCollisionObjects call. A link added under an active list that does not name it is static.

namespace
{
/// [m] Edge of the two boxes and the offset of box_b along x: they overlap by half an edge.
const double EDGE = 1.0;
const double OFFSET = 0.5;
/// [m] Penetration of the two boxes, EDGE - OFFSET, and the bound on its reported value.
const double DEPTH = EDGE - OFFSET;
const double TOL = 1e-6;

Eigen::Isometry3d translation(double x)
{
  Eigen::Isometry3d pose = Eigen::Isometry3d::Identity();
  pose.translation().x() = x;
  return pose;
}

CollisionObjectSpec boxSpec(const char* id)
{
  CollisionObjectSpec spec;
  spec.id = LinkId(id);
  spec.shapes = { std::make_shared<tesseract::geometry::Box>(EDGE, EDGE, EDGE) };
  spec.shape_poses = { Eigen::Isometry3d::Identity() };
  return spec;
}

/// Add box_a and box_b one at a time (@p batch false) or in one batch.
template <typename Manager>
void addBoxes(Manager& checker, bool batch)
{
  if (batch)
  {
    EXPECT_TRUE(checker.addCollisionObjects(std::vector<CollisionObjectSpec>{ boxSpec("box_a"), boxSpec("box_b") }));
    return;
  }
  for (const auto& spec : { boxSpec("box_a"), boxSpec("box_b") })
    EXPECT_TRUE(checker.addCollisionObject(spec.id, spec.mask_id, spec.shapes, spec.shape_poses));
}

template <typename Manager>
ContactResultVector contacts(Manager& checker)
{
  ContactResultMap result;
  checker.contactTest(result, ContactRequest(ContactTestType::ALL));
  ContactResultVector result_vector;
  result.flattenMoveResults(result_vector);
  return result_vector;
}

void expectOverlap(const ContactResultVector& result)
{
  ASSERT_EQ(result.size(), 1);
  EXPECT_NEAR(result.front().distance, -DEPTH, TOL);
}

// A cell expressed in projected coordinates can have a large world offset. The cache
// must not discard a micrometre-scale change merely because the translation is large.
template <typename Manager>
void checkWorldOffset(Manager& checker)
{
  constexpr double world_offset_m = 10000000;
  constexpr double gap_m = 0.000002;  // 2 micrometres on either side of the common box face
  addBoxes(checker, false);
  checker.setActiveCollisionObjects({ "box_a" });
  checker.setDefaultCollisionMargin(0);
  checker.setCollisionObjectsTransform("box_a", translation(world_offset_m));
  const auto outside = translation(world_offset_m + EDGE + gap_m);
  const auto inside = translation(world_offset_m + EDGE - gap_m);
  checker.setCollisionObjectsTransform("box_b", outside);
  EXPECT_TRUE(contacts(checker).empty());
  checker.setCollisionObjectsTransform("box_b", inside);
  EXPECT_EQ(checker.getCollisionObjectsTransform("box_b").matrix(), inside.matrix());
  const auto hits = contacts(checker);
  ASSERT_FALSE(hits.empty());
  EXPECT_LT(hits.front().distance, 0);
  checker.setCollisionObjectsTransform("box_b", outside);
  EXPECT_TRUE(contacts(checker).empty());
}

TEST(CoalActiveDefaultUnit, StaticPoseAtLargeWorldOffset)  // NOLINT
{
  CoalDiscreteBVHManager discrete;
  checkWorldOffset(discrete);
  CoalCastBVHManager cast;
  checkWorldOffset(cast);
}

template <typename Manager>
void runNoActiveList(Manager& checker, bool batch)
{
  addBoxes(checker, batch);
  checker.setCollisionObjectsTransform("box_b", translation(OFFSET));
  EXPECT_TRUE(checker.getActiveCollisionObjects().empty());
  expectOverlap(contacts(checker));

  // A clone keeps the links active.
  auto clone = checker.clone();
  expectOverlap(contacts(*clone));
}

template <typename Manager>
void runActiveListBeforeAdd(Manager& checker, bool batch)
{
  // box_a is listed, box_b is not: box_b is static and box_a is checked against it.
  checker.setActiveCollisionObjects({ "box_a" });
  addBoxes(checker, batch);
  checker.setCollisionObjectsTransform("box_b", translation(OFFSET));
  expectOverlap(contacts(checker));

  // Neither is listed: two static links are never checked.
  checker.setActiveCollisionObjects({ "other_link" });
  EXPECT_TRUE(contacts(checker).empty());
}

template <typename Manager>
void checkRemovalOfLastActiveLink()
{
  for (const bool batch : { false, true })
  {
    SCOPED_TRACE(batch ? "batch" : "one at a time");
    Manager checker;
    runActiveListBeforeAdd(checker, batch);
    const auto active = boxSpec("other_link");
    ASSERT_TRUE(checker.addCollisionObject(active.id, active.mask_id, active.shapes, active.shape_poses));
    checker.setCollisionObjectsTransform(active.id, translation(EDGE + EDGE));
    EXPECT_TRUE(contacts(checker).empty());

    // Once the last named link is gone, the survivors must be checked against each other again.
    ASSERT_TRUE(batch ? checker.removeCollisionObjects({ active.id }) : checker.removeCollisionObject(active.id));
    EXPECT_TRUE(checker.getActiveCollisionObjects().empty());
    expectOverlap(contacts(checker));
    expectOverlap(contacts(*checker.clone()));
  }
}
}  // namespace

TEST(CoalActiveDefaultUnit, DiscreteRemovalOfLastActiveLink)  // NOLINT
{
  checkRemovalOfLastActiveLink<CoalDiscreteBVHManager>();
}

TEST(CoalActiveDefaultUnit, CastRemovalOfLastActiveLink)  // NOLINT
{
  checkRemovalOfLastActiveLink<CoalCastBVHManager>();
}

TEST(CoalActiveDefaultUnit, DiscreteNoActiveList)  // NOLINT
{
  for (const bool batch : { false, true })
  {
    SCOPED_TRACE(batch ? "batch" : "one at a time");
    CoalDiscreteBVHManager checker;
    runNoActiveList(checker, batch);
  }
}

TEST(CoalActiveDefaultUnit, CastNoActiveList)  // NOLINT
{
  for (const bool batch : { false, true })
  {
    SCOPED_TRACE(batch ? "batch" : "one at a time");
    CoalCastBVHManager checker;
    runNoActiveList(checker, batch);

    // An active link can be swept: box_b swept further into box_a reaches the full edge of overlap.
    checker.setCollisionObjectsTransform("box_b", translation(OFFSET), translation(0.0));
    const ContactResultVector swept = contacts(checker);
    ASSERT_EQ(swept.size(), 1);
    EXPECT_NEAR(swept.front().distance, -EDGE, TOL);
  }
}

TEST(CoalActiveDefaultUnit, DiscreteActiveListBeforeAdd)  // NOLINT
{
  for (const bool batch : { false, true })
  {
    SCOPED_TRACE(batch ? "batch" : "one at a time");
    CoalDiscreteBVHManager checker;
    runActiveListBeforeAdd(checker, batch);
  }
}

TEST(CoalActiveDefaultUnit, CastActiveListBeforeAdd)  // NOLINT
{
  for (const bool batch : { false, true })
  {
    SCOPED_TRACE(batch ? "batch" : "one at a time");
    CoalCastBVHManager checker;
    runActiveListBeforeAdd(checker, batch);
  }
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);

  return RUN_ALL_TESTS();
}
