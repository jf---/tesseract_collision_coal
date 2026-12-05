#include <tesseract/common/macros.h>
TESSERACT_COMMON_IGNORE_WARNINGS_PUSH
#include <gtest/gtest.h>
#include <Eigen/Geometry>
#include <memory>
#include <stdexcept>
#include <string>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/collision/coal/coal_utils.h>
#include <tesseract/geometry/impl/plane.h>
#include <tesseract/geometry/impl/sphere.h>

using namespace tesseract::collision;
using namespace tesseract::collision::tesseract_collision_coal;

namespace
{
/// Make every link the test adds static: an active list naming none of them. An empty list (or none) makes every
/// link active (isLinkActive, tesseract collision/core/include/tesseract/collision/common.h:53-58).
void makeAddedLinksStatic(CoalCastBVHManager& checker) { checker.setActiveCollisionObjects({ "other_link" }); }

/// Add the link plane_link, which holds the plane z = 0.
bool addPlaneLink(CoalCastBVHManager& checker)
{
  const CollisionShapesConst shapes{ std::make_shared<tesseract::geometry::Plane>(0, 0, 1, 0) };
  const tesseract::common::VectorIsometry3d poses{ Eigen::Isometry3d::Identity() };
  return checker.addCollisionObject("plane_link", 0, shapes, poses);
}
}  // namespace

TEST(CoalPlaneCastUnit, StaticPlaneLinkIsDeferred)  // NOLINT
{
  CoalCastBVHManager checker;
  makeAddedLinksStatic(checker);
  ASSERT_TRUE(addPlaneLink(checker));

  const auto* cast_cow = checker.getCastCollisionObject("plane_link");
  ASSERT_NE(cast_cow, nullptr);

  EXPECT_TRUE(castCowNeedsSweptBuild(*cast_cow));
  ASSERT_FALSE(cast_cow->getCollisionObjects().empty());
  EXPECT_EQ(cast_cow->getCollisionObjects()[0]->collisionGeometryPtr()->getNodeType(), coal::GEOM_PLANE);
}

/// A plane has no swept form: an active plane link stays uncast, and sweeping it raises naming the link.
void expectActiveUncastPlane(CoalCastBVHManager& checker)
{
  const auto* cast_cow = checker.getCastCollisionObject("plane_link");
  ASSERT_NE(cast_cow, nullptr);
  EXPECT_TRUE(isActiveUncast(*cast_cow));

  Eigen::Isometry3d moved = Eigen::Isometry3d::Identity();
  moved.translation().x() = 0.5;
  try
  {
    checker.setCollisionObjectsTransform("plane_link", Eigen::Isometry3d::Identity(), moved);
    FAIL() << "expected std::runtime_error";
  }
  catch (const std::runtime_error& e)
  {
    EXPECT_NE(std::string(e.what()).find("Link 'plane_link'"), std::string::npos) << e.what();
  }
}

TEST(CoalPlaneCastUnit, PromotingPlaneLinkKeepsItUncast)  // NOLINT
{
  CoalCastBVHManager checker;
  makeAddedLinksStatic(checker);
  ASSERT_TRUE(addPlaneLink(checker));

  EXPECT_NO_THROW(checker.setActiveCollisionObjects({ "plane_link" }));  // NOLINT
  expectActiveUncastPlane(checker);
}

TEST(CoalPlaneCastUnit, AddingAPlaneLinkThatIsAlreadyActiveKeepsItUncast)  // NOLINT
{
  // The other public entry point that promotes a link: addCollisionObject applies the active set to the
  // link it has just added.
  CoalCastBVHManager checker;
  checker.setActiveCollisionObjects({ "plane_link" });

  EXPECT_TRUE(addPlaneLink(checker));
  expectActiveUncastPlane(checker);
}

TEST(CoalPlaneCastUnit, ActivePlaneCollidesWithASweptSphere)  // NOLINT
{
  // With no active list every link is active, the plane link among them, as tesseract's Environment adds them
  // before it sets its active list. The plane collides as itself with a sphere swept through it.
  CoalCastBVHManager checker;
  ASSERT_TRUE(addPlaneLink(checker));
  const double radius = 0.1;
  ASSERT_TRUE(checker.addCollisionObject("sphere_link",
                                         0,
                                         CollisionShapesConst{ std::make_shared<tesseract::geometry::Sphere>(radius) },
                                         tesseract::common::VectorIsometry3d{ Eigen::Isometry3d::Identity() }));
  expectActiveUncastPlane(checker);

  // The sphere's centre half a radius above the plane all along the sweep: it crosses the plane.
  Eigen::Isometry3d start = Eigen::Isometry3d::Identity();
  start.translation() = Eigen::Vector3d(-0.5, 0.0, radius / 2);
  Eigen::Isometry3d end = start;
  end.translation().x() = 0.5;
  checker.setCollisionObjectsTransform("plane_link", Eigen::Isometry3d::Identity());
  checker.setCollisionObjectsTransform("sphere_link", start, end);

  ContactResultMap result;
  checker.contactTest(result, ContactRequest(ContactTestType::ALL));
  ContactResultVector found;
  result.flattenMoveResults(found);
  ASSERT_EQ(found.size(), 1U);
  EXPECT_LT(found[0].distance, 0.0);

  // Control: swept a radius and a half above the plane, it never reaches it.
  start.translation().z() = 1.5 * radius;
  end.translation().z() = 1.5 * radius;
  checker.setCollisionObjectsTransform("sphere_link", start, end);
  ContactResultMap clear;
  checker.contactTest(clear, ContactRequest(ContactTestType::ALL));
  EXPECT_TRUE(clear.empty());
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
