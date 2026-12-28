#include <gtest/gtest.h>
#include <coal/narrowphase/narrowphase_defaults.h>
#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/geometry/geometries.h>
#include <cmath>
#include <memory>

namespace
{
using namespace tesseract::collision;
using namespace tesseract::geometry;
using V = Eigen::Vector3d;
using Type = ContinuousCollisionType;

void checkSweep(const CollisionShapeConstPtr& shape,
                const V& travel,
                const V& probe,
                double first,
                double last,
                Type type = Type::CCType_Between)
{
  tesseract_collision_coal::CoalCastBVHManager manager;
  const auto id = Eigen::Isometry3d::Identity();
  auto offset = id;
  offset.translation().x() = 0.5;
  ASSERT_TRUE(manager.addCollisionObject("moving", 0, { shape }, { offset }));
  ASSERT_TRUE(manager.addCollisionObject("probe", 0, { std::make_shared<Sphere>(0.125) }, { id }));
  manager.setActiveCollisionObjects({ "moving" });
  manager.setDefaultCollisionMargin(0.25);
  auto end = offset.inverse();
  end.translation() += travel;
  manager.setCollisionObjectsTransform("moving", offset.inverse(), end);
  auto fixed = id;
  fixed.translation() = probe;
  manager.setCollisionObjectsTransform("probe", fixed);

  ContactResultMap results;
  manager.contactTest(results, ContactRequest(ContactTestType::ALL));
  ContactResultVector contacts;
  results.flattenMoveResults(contacts);
  ASSERT_EQ(contacts.size(), 1U);
  const auto& c = contacts.front();
  const std::size_t i = c.link_ids[0].name() == "moving" ? 0U : 1U;
  const double t = c.cc_time[i];
  // Probe centre at most 1/4 m from the support plane. A distance error e
  // allows tangential error sqrt((1/4 + e)^2 - (1/4)^2) on a metre sweep.
  constexpr double e = coal::GJK_DEFAULT_TOLERANCE;
  const double tol = std::sqrt(e * (0.5 + e));
  EXPECT_EQ(c.cc_type[i], type);
  EXPECT_GE(t, first - tol);
  EXPECT_LE(t, last + tol);
  if (type == Type::CCType_Between)
  {
    ASSERT_TRUE(c.cc_supports[i]);
    EXPECT_EQ(c.cc_supports[i]->start_local, c.nearest_points_local[i]);
    EXPECT_EQ(c.cc_supports[i]->end_local, c.nearest_points_local[i]);
    const V world = c.transform[i] * c.nearest_points_local[i] + t * travel;
    EXPECT_LE((world - c.nearest_points[i]).norm(), e);
  }
}

TEST(CoalCastTranslation, BoxFaceAndDiagonalSlip)
{
  const auto box = std::make_shared<Box>(0.5, 1, 2);
  checkSweep(box, V::UnitX(), { 0.5, 0.75, 0 }, 0.5, 0.5);
  checkSweep(box, V::UnitX(), { 0, 0.75, 0.75 }, 0.125, 0.125);
  checkSweep(box, -V::UnitX(), { -1, 0.75, 0.75 }, 0.875, 0.875);
  checkSweep(box, { 1, 0, 1 }, { 0.125, 0.75, 1.25 }, 0.25, 0.375);
  checkSweep(box, { 1, 1.0 / 128, 0 }, { 1, 0.75, 0.75 }, 1, 1, Type::CCType_Time1);
}

TEST(CoalCastTranslation, SphereAndCylinder)
{
  checkSweep(std::make_shared<Sphere>(0.5), V::UnitX(), { 0.25, 0.75, 0 }, 0.25, 0.25);
  checkSweep(std::make_shared<Cylinder>(0.5, 2), V::UnitX(), { 0.25, 0.75, 0.75 }, 0.25, 0.25);
  checkSweep(std::make_shared<Cylinder>(0.5, 2), V::UnitZ(), { 0, 0.75, -0.75 }, 0.125, 0.125);
  // The cap chord at y = 31/32 has half-length sqrt(63)/32 < 1/4.
  checkSweep(std::make_shared<Cylinder>(1, 1), V::UnitX(), { 0, 31.0 / 32, 0.75 }, 0, 0.25);
}
}  // namespace
