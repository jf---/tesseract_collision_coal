#ifndef TESSERACT_COLLISION_TEST_COAL_QUERY_ARM_FIXTURE_HPP
#define TESSERACT_COLLISION_TEST_COAL_QUERY_ARM_FIXTURE_HPP

#include <tesseract/common/macros.h>
TESSERACT_COMMON_IGNORE_WARNINGS_PUSH
#include <gtest/gtest.h>
#include <cmath>
#include <cstdint>
#include <memory>
#include <random>
#include <string>
#include <vector>
#include <Eigen/Geometry>
TESSERACT_COMMON_IGNORE_WARNINGS_POP

#include <tesseract/collision/types.h>
#include <tesseract/geometry/geometries.h>

/**
 * Shared scenes for comparing two query arms of the Coal managers on the same poses: a closed UV-sphere mesh
 * as a static link, and one primitive as the moving link.
 */
namespace coal_query_arm_fixture
{
/// Seed of every sweep (the date the sweep was specified); fixed so a failure names a reproducible pose
inline constexpr std::uint32_t SWEEP_SEED = 20261111U;
/// Radius of the UV-sphere mesh (m)
inline constexpr double MESH_RADIUS_M = 0.3;
/// Latitude bands and longitude segments of the UV-sphere mesh: 12 x 16 gives 352 triangles
inline constexpr int MESH_LAT_BANDS = 12;
inline constexpr int MESH_LON_SEGMENTS = 16;
/// Half-width of the cube the probe's origin is drawn from (m): reaches past the mesh by the probe's size
inline constexpr double SWEEP_HALF_WIDTH_M = 0.45;

/// A closed UV sphere centred on the origin, outward-wound triangles, poles shared by their fans
inline tesseract::geometry::Mesh::Ptr makeUvSphereMesh()
{
  auto vertices = std::make_shared<tesseract::common::VectorVector3d>();
  auto faces = std::make_shared<Eigen::VectorXi>();
  vertices->emplace_back(0, 0, MESH_RADIUS_M);
  for (int lat = 1; lat < MESH_LAT_BANDS; ++lat)
  {
    const double theta = M_PI * lat / MESH_LAT_BANDS;
    for (int lon = 0; lon < MESH_LON_SEGMENTS; ++lon)
    {
      const double phi = 2.0 * M_PI * lon / MESH_LON_SEGMENTS;
      vertices->emplace_back(MESH_RADIUS_M * std::sin(theta) * std::cos(phi),
                             MESH_RADIUS_M * std::sin(theta) * std::sin(phi),
                             MESH_RADIUS_M * std::cos(theta));
    }
  }
  vertices->emplace_back(0, 0, -MESH_RADIUS_M);
  const int south = static_cast<int>(vertices->size()) - 1;
  auto ring = [](int lat, int lon) { return 1 + ((lat - 1) * MESH_LON_SEGMENTS) + (lon % MESH_LON_SEGMENTS); };

  std::vector<int> tris;
  for (int lon = 0; lon < MESH_LON_SEGMENTS; ++lon)
  {
    tris.insert(tris.end(), { 0, ring(1, lon), ring(1, lon + 1) });
    tris.insert(tris.end(), { south, ring(MESH_LAT_BANDS - 1, lon + 1), ring(MESH_LAT_BANDS - 1, lon) });
  }
  for (int lat = 1; lat < MESH_LAT_BANDS - 1; ++lat)
  {
    for (int lon = 0; lon < MESH_LON_SEGMENTS; ++lon)
    {
      tris.insert(tris.end(), { ring(lat, lon), ring(lat + 1, lon), ring(lat + 1, lon + 1) });
      tris.insert(tris.end(), { ring(lat, lon), ring(lat + 1, lon + 1), ring(lat, lon + 1) });
    }
  }
  const auto face_count = static_cast<int>(tris.size() / 3);
  faces->resize(face_count * 4);
  for (int f = 0; f < face_count; ++f)
  {
    (*faces)[(4 * f) + 0] = 3;
    (*faces)[(4 * f) + 1] = tris[(3 * static_cast<std::size_t>(f)) + 0];
    (*faces)[(4 * f) + 2] = tris[(3 * static_cast<std::size_t>(f)) + 1];
    (*faces)[(4 * f) + 3] = tris[(3 * static_cast<std::size_t>(f)) + 2];
  }
  return std::make_shared<tesseract::geometry::Mesh>(vertices, faces, face_count);
}

/// The probe primitives the sweeps run: a box, a cylinder and a sphere, each smaller than the mesh
inline std::vector<tesseract::geometry::Geometry::ConstPtr> makeProbeShapes()
{
  return { std::make_shared<tesseract::geometry::Box>(0.2, 0.1, 0.15),
           std::make_shared<tesseract::geometry::Cylinder>(0.05, 0.2),
           std::make_shared<tesseract::geometry::Sphere>(0.08) };
}

/// A pose with its origin uniform in the sweep cube and a uniformly random rotation
inline Eigen::Isometry3d randomPose(std::mt19937& rng)
{
  std::uniform_real_distribution<double> position(-SWEEP_HALF_WIDTH_M, SWEEP_HALF_WIDTH_M);
  std::normal_distribution<double> gauss(0.0, 1.0);
  Eigen::Quaterniond q(gauss(rng), gauss(rng), gauss(rng), gauss(rng));
  q.normalize();
  Eigen::Isometry3d pose = Eigen::Isometry3d::Identity();
  pose.linear() = q.toRotationMatrix();
  pose.translation() = Eigen::Vector3d(position(rng), position(rng), position(rng));
  return pose;
}

/// Run one contact test on a discrete or a cast manager and flatten its results
template <typename Manager>
tesseract::collision::ContactResultVector runContactTest(Manager& manager, tesseract::collision::ContactTestType type)
{
  tesseract::collision::ContactResultMap results;
  manager.contactTest(results, tesseract::collision::ContactRequest(type));
  tesseract::collision::ContactResultVector flat;
  results.flattenCopyResults(flat);
  return flat;
}

}  // namespace coal_query_arm_fixture

#endif  // TESSERACT_COLLISION_TEST_COAL_QUERY_ARM_FIXTURE_HPP
