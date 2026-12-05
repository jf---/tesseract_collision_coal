/**
 * @brief A plane is seen up to the full contact margin, and a static plane is collided against a swept shape.
 *
 * Coal's broadphase tests a plane's partner against the plane itself rather than against the plane's AABB, so the
 * half of the margin the plane's AABB carries was lost and a sphere was reported only within half the margin.
 * And Coal pairs a plane with a swept hull through GJK, which cannot take a plane. A 0.1 m sphere and the plane
 * z = 0: the distance is the sphere's height above the plane less its radius, and a sweep that ends or starts
 * nearest the plane is pinned to that end.
 */
#include <tesseract/common/macros.h>
TESSERACT_COMMON_IGNORE_WARNINGS_PUSH
#include <gtest/gtest.h>
#include <Eigen/Geometry>
#include <memory>
#include <string>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/collision/coal/coal_discrete_managers.h>
#include <tesseract/geometry/geometries.h>

using namespace tesseract::collision;
using tesseract::collision::tesseract_collision_coal::CoalCastBVHManager;
using tesseract::collision::tesseract_collision_coal::CoalDiscreteBVHManager;
using tesseract::common::LinkId;

namespace
{
constexpr double RADIUS = 0.1;
/// Coal's plane distance is closed form, so a distance is exact to rounding.
constexpr double TOLERANCE = 1e-9;

Eigen::Isometry3d at(double x, double z)
{
  Eigen::Isometry3d tf{ Eigen::Isometry3d::Identity() };
  tf.translation() = Eigen::Vector3d(x, 0.0, z);
  return tf;
}

/// The sphere's centre height for a gap of @p gap above the plane.
double above(double gap) { return RADIUS + gap; }

template <typename Manager>
void addPlaneAndSphere(Manager& checker, double margin)
{
  const tesseract::common::VectorIsometry3d poses{ Eigen::Isometry3d::Identity() };
  const CollisionShapesConst plane{ std::make_shared<tesseract::geometry::Plane>(0.0, 0.0, 1.0, 0.0) };
  const CollisionShapesConst sphere{ std::make_shared<tesseract::geometry::Sphere>(RADIUS) };
  checker.addCollisionObject(LinkId("plane"), 0, plane, poses, true);
  checker.addCollisionObject(LinkId("sphere"), 0, sphere, poses, true);
  checker.setDefaultCollisionMargin(margin);
}

template <typename Manager>
ContactResultVector contacts(Manager& checker)
{
  ContactResultMap result;
  checker.contactTest(result, ContactRequest(ContactTestType::CLOSEST));
  ContactResultVector flat;
  result.flattenMoveResults(flat);
  return flat;
}

std::size_t slotOf(const ContactResult& contact, const std::string& link)
{
  return (contact.link_ids[0].name() == link) ? 0U : 1U;
}
}  // namespace

TEST(CoalPlaneMarginUnit, DiscretePlaneIsSeenUpToTheMargin)  // NOLINT
{
  for (const double margin : { 0.05, 0.1 })
  {
    // Either side of half the margin, where the plane used to be lost, and either side of the margin itself.
    for (const double gap : { 0.024, 0.026, 0.9 * margin, 1.1 * margin })
    {
      // The plane static and the sphere active, then both active: a static and a dynamic tree pair them, then the
      // dynamic tree alone.
      for (const bool plane_active : { false, true })
      {
        SCOPED_TRACE("margin " + std::to_string(margin) + ", gap " + std::to_string(gap) +
                     (plane_active ? ", plane active" : ", plane static"));
        CoalDiscreteBVHManager checker;
        addPlaneAndSphere(checker, margin);
        if (plane_active)
          checker.setActiveCollisionObjects({ LinkId("plane"), LinkId("sphere") });
        else
          checker.setActiveCollisionObjects({ LinkId("sphere") });
        checker.setCollisionObjectsTransform("sphere", at(0.0, above(gap)));

        const ContactResultVector found = contacts(checker);
        if (gap > margin)
        {
          EXPECT_TRUE(found.empty());
          continue;
        }
        ASSERT_EQ(found.size(), 1U);
        EXPECT_NEAR(found[0].distance, gap, TOLERANCE);
      }
    }
  }
}

TEST(CoalPlaneMarginUnit, SphereSweptPastAStaticPlane)  // NOLINT
{
  constexpr double margin = 0.05;
  // Beyond half the margin, so the broadphase must carry the plane's half too.
  constexpr double near_gap = 0.04;
  constexpr double far_gap = 0.08;
  constexpr double high = 0.4;

  struct Sweep
  {
    std::string what;
    Eigen::Isometry3d start;
    Eigen::Isometry3d end;
    ContinuousCollisionType type;
    double cc_time;
  };
  // The sphere's lowest point is nearest the plane at the end it is lowest: the contact is pinned there.
  const Sweep closing{
    "closing", at(-0.5, high), at(0.5, above(near_gap)), ContinuousCollisionType::CCType_Time1, 1.0
  };
  const Sweep parting{
    "parting", at(-0.5, above(near_gap)), at(0.5, high), ContinuousCollisionType::CCType_Time0, 0.0
  };

  for (const Sweep& sweep : { closing, parting })
  {
    SCOPED_TRACE(sweep.what);
    CoalCastBVHManager checker;
    // Before the adds: with no active list the plane link would be added active, which a cast manager refuses.
    checker.setActiveCollisionObjects({ LinkId("sphere") });
    addPlaneAndSphere(checker, margin);
    checker.setCollisionObjectsTransform("sphere", sweep.start, sweep.end);

    const ContactResultVector found = contacts(checker);
    ASSERT_EQ(found.size(), 1U);
    const ContactResult& contact = found[0];
    const std::size_t sphere = slotOf(contact, "sphere");
    EXPECT_NEAR(contact.distance, near_gap, TOLERANCE);
    EXPECT_EQ(contact.cc_type[sphere], sweep.type);
    EXPECT_EQ(contact.cc_time[sphere], sweep.cc_time);
    EXPECT_EQ(contact.cc_type[1U - sphere], ContinuousCollisionType::CCType_None);

    // The sphere's lowest point at the pinned end, and the plane's point below it.
    const Eigen::Isometry3d& pinned = (sweep.type == ContinuousCollisionType::CCType_Time1) ? sweep.end : sweep.start;
    const Eigen::Vector3d lowest = pinned.translation() - Eigen::Vector3d(0.0, 0.0, RADIUS);
    EXPECT_LT((contact.nearest_points[sphere] - lowest).norm(), TOLERANCE);
    EXPECT_LT((contact.nearest_points[1U - sphere] - Eigen::Vector3d(lowest.x(), 0.0, 0.0)).norm(), TOLERANCE);
    // The normal points from slot 0 to slot 1, so up from the plane when the plane is in slot 0.
    const Eigen::Vector3d up = Eigen::Vector3d::UnitZ();
    EXPECT_LT((contact.normal - ((sphere == 1U) ? up : Eigen::Vector3d(-up))).norm(), TOLERANCE);
    // The contact point through the sphere's start pose.
    EXPECT_LT((contact.nearest_points_local[sphere] - sweep.start.inverse() * lowest).norm(), TOLERANCE);
  }

  // Sweeping level with the plane, the sphere is as near all through: the contact lies between the ends.
  {
    CoalCastBVHManager checker;
    checker.setActiveCollisionObjects({ LinkId("sphere") });
    addPlaneAndSphere(checker, margin);
    checker.setCollisionObjectsTransform("sphere", at(-0.5, above(near_gap)), at(0.5, above(near_gap)));
    const ContactResultVector found = contacts(checker);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_NEAR(found[0].distance, near_gap, TOLERANCE);
    EXPECT_EQ(found[0].cc_type[slotOf(found[0], "sphere")], ContinuousCollisionType::CCType_Between);
  }

  // Ending beyond the margin, the sweep is never near enough.
  {
    CoalCastBVHManager checker;
    checker.setActiveCollisionObjects({ LinkId("sphere") });
    addPlaneAndSphere(checker, margin);
    checker.setCollisionObjectsTransform("sphere", at(-0.5, high), at(0.5, above(far_gap)));
    EXPECT_TRUE(contacts(checker).empty());
  }
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
