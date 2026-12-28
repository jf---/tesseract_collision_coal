#include <tesseract/common/macros.h>
TESSERACT_COMMON_IGNORE_WARNINGS_PUSH
#include <Eigen/Geometry>
#include <gtest/gtest.h>
#include <octomap/OcTree.h>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

#include <tesseract/collision/coal/coal_cast_managers.h>
#include <tesseract/collision/coal/coal_discrete_managers.h>
#include <tesseract/collision/coal/coal_utils.h>
#include <tesseract/common/types.h>
#include <tesseract/geometry/geometries.h>
#include <memory>
#include <type_traits>

namespace tesseract::collision::tesseract_collision_coal
{
namespace
{
using tesseract::geometry::OctreeSubType;

template <class Manager>
void checkLeaf(OctreeSubType kind)
{
  constexpr double probe_radius = 0.1;  // Metres, less than the corner deficit of the face-diagonal radius.
  constexpr double gap = 0.001;         // Probe positions 1 mm either side of tangency.
  const bool outside = kind == OctreeSubType::SPHERE_OUTSIDE;

  // As in box_2m.bt, a 1 m leaf at 0.5 m resolution. Isolate it so no neighbour can hide a miss.
  const Eigen::Vector3d center(1.5, -0.5, 0.5);
  auto tree = std::make_shared<octomap::OcTree>(0.5);
  tesseract::common::VectorVector3d corners;
  for (double x : { -0.5, 0.5 })
    for (double y : { -0.5, 0.5 })
      for (double z : { -0.5, 0.5 })
      {
        corners.emplace_back(x, y, z);
        const Eigen::Vector3d child = center + 0.5 * corners.back();
        tree->updateNode(child.x(), child.y(), child.z(), true);
      }
  tree->prune();
  ASSERT_EQ(tree->getNumLeafNodes(), 1U);
  ASSERT_EQ(tree->begin_leafs().getSize(), 1.0);

  auto voxel = std::make_shared<tesseract::geometry::Octree>(tree, kind);
  auto probe = std::make_shared<tesseract::geometry::Sphere>(probe_radius);
  const Eigen::Isometry3d shape = Eigen::Translation3d(1, 2, 3) * Eigen::AngleAxisd(0.7, Eigen::Vector3d::UnitZ());
  const Eigen::Isometry3d link = Eigen::Translation3d(-2, 1, 0) * Eigen::AngleAxisd(0.4, Eigen::Vector3d::UnitX());
  const Eigen::Isometry3d world = link * shape;

  Manager manager;
  ASSERT_TRUE(manager.addCollisionObject("voxel", 0, { voxel }, { shape }));
  ASSERT_TRUE(manager.addCollisionObject("probe", 0, { probe }, { Eigen::Isometry3d::Identity() }));
  manager.setActiveCollisionObjects({ "voxel" });
  manager.setDefaultCollisionMargin(0.0);

  auto check = [&](const Eigen::Vector3d& offset, bool hit) {
    SCOPED_TRACE(testing::Message() << "outside=" << outside << " offset=" << offset.transpose());
    Eigen::Isometry3d pose = Eigen::Isometry3d::Identity();
    pose.translation() = world * (center + offset);
    manager.setCollisionObjectsTransform("probe", pose);
    if constexpr (std::is_same_v<Manager, CoalCastBVHManager>)
    {
      // Sweep the leaf perpendicular to the radius. Both endpoints clear the probe.
      const Eigen::Vector3d tangent = (world.linear() * offset).unitOrthogonal();
      Eigen::Isometry3d start = link, end = link;
      start.translation() -= tangent;
      end.translation() += tangent;
      manager.setCollisionObjectsTransform("voxel", start, end);
    }
    else
      manager.setCollisionObjectsTransform("voxel", link);

    ContactResultMap result;
    manager.contactTest(result, ContactRequest(ContactTestType::CLOSEST));
    ContactResultVector contacts;
    result.flattenMoveResults(contacts);
    ASSERT_EQ(contacts.size(), hit ? 1U : 0U);
    if (hit)
    {
      EXPECT_LT(contacts.front().distance, 0.0);
    }
  };

  check(Eigen::Vector3d(0.5, 0, 0), true);
  check(Eigen::Vector3d(0.5 + probe_radius + gap, 0, 0), outside);
  for (const auto& corner : corners)
  {
    check(corner, outside);
    const double radius = outside ? corner.norm() : 0.5;
    check((radius + probe_radius - gap) * corner.normalized(), true);
    check((radius + probe_radius + gap) * corner.normalized(), false);
  }
}

const Eigen::Vector3d far_center(24576.5, -0.5, 0.5);

auto makeFarLeafOctree()
{
  auto tree = std::make_shared<octomap::OcTree>(1.0);
  for (double x : { 0.5, 1.5 })
    for (double y : { -1.5, -0.5 })
      for (double z : { 0.5, 1.5 })
        tree->updateNode(x, y, z, true);
  tree->updateNode(4.5, -0.5, 0.5, false);
  tree->updateNode(far_center.x(), far_center.y(), far_center.z(), true);
  tree->prune();
  return std::make_shared<tesseract::geometry::Octree>(tree, OctreeSubType::SPHERE_OUTSIDE);
}

void expectFarLeafX(const CollisionObjectWrapperBase* cow, double x)
{
  ASSERT_NE(cow, nullptr);
  ASSERT_EQ(cow->getCollisionObjects().size(), 2U);
  const auto& leaf = cow->getCollisionObjects().back();
  ASSERT_EQ(leaf->getSourceSubshapeIndex(), 1);
  EXPECT_EQ(leaf->getTransform().getTranslation().x(), x);
  EXPECT_EQ(leaf->getAABB().center().x(), x);
}
}  // namespace

TEST(CoalSphereOctreeUnit, LinkTranslationPreservesRotatedLeafOffset)  // NOLINT
{
  const auto voxel = makeFarLeafOctree();
  for (double angle : { 0.0, 0x1p-40, 0x1p-39 })
  {
    const Eigen::Isometry3d local(Eigen::AngleAxisd(angle, Eigen::Vector3d::UnitZ()));
    CollisionObjectWrapper cow("voxel", 0, { voxel }, { local });
    ASSERT_EQ(cow.getCollisionObjects().size(), 2U);
    const auto& leaf = cow.getCollisionObjects().back();
    EXPECT_EQ(leaf->getSourceSubshapeIndex(), 1);
    const double y = (local * far_center).y();
    EXPECT_EQ(leaf->getTransform().getTranslation().y(), y);
    cow.setCollisionObjectsTransform(Eigen::Isometry3d(Eigen::Translation3d(0, 0, 1)));
    EXPECT_EQ(leaf->getTransform().getTranslation().y(), y);
  }
}

TEST(CoalSphereOctreeUnit, ClonePreservesSmallLeafTranslation)  // NOLINT
{
  const auto voxel = makeFarLeafOctree();
  auto check = [&](double angle, double dx) {
    SCOPED_TRACE(testing::Message() << "angle=" << angle << " dx=" << dx);
    const Eigen::Isometry3d local =
        Eigen::Translation3d(-far_center.x(), 0, 0) * Eigen::AngleAxisd(angle, Eigen::Vector3d::UnitX());
    const Eigen::Isometry3d pose(Eigen::Translation3d(dx, 0, 0));

    CollisionObjectWrapper regular("voxel", 0, { voxel }, { local });
    regular.setCollisionObjectsTransform(pose);
    expectFarLeafX(&regular, dx);

    CoalCastBVHManager manager;
    ASSERT_TRUE(manager.addCollisionObject("voxel", 0, { voxel }, { local }));
    manager.setActiveCollisionObjects({ "voxel" });
    ASSERT_TRUE(manager.disableCollisionObject("voxel"));
    manager.setCollisionObjectsTransform("voxel", pose, pose);
    ASSERT_TRUE(manager.enableCollisionObject("voxel"));
    expectFarLeafX(manager.getCastCollisionObject("voxel"), dx);

    const auto clone = manager.clone();
    const auto* cast_clone = dynamic_cast<const CoalCastBVHManager*>(clone.get());
    ASSERT_NE(cast_clone, nullptr);
    expectFarLeafX(cast_clone->getCastCollisionObject("voxel"), dx);
  };

  // Rotation about X leaves x unchanged. At 24576.5, d is a quarter of one ulp.
  constexpr double d = 0x1p-40;
  check(d, d);
  check(0.0, d);
  check(d, 0x1p-38);
}

TEST(CoalSphereOctreeUnit, DiscreteCorners)  // NOLINT
{
  checkLeaf<CoalDiscreteBVHManager>(OctreeSubType::SPHERE_OUTSIDE);
  checkLeaf<CoalDiscreteBVHManager>(OctreeSubType::SPHERE_INSIDE);
}

TEST(CoalSphereOctreeUnit, CastCorners)  // NOLINT
{
  checkLeaf<CoalCastBVHManager>(OctreeSubType::SPHERE_OUTSIDE);
  checkLeaf<CoalCastBVHManager>(OctreeSubType::SPHERE_INSIDE);
}
}  // namespace tesseract::collision::tesseract_collision_coal
