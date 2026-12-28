#pragma once

#include <coal/math/transform.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace tesseract::collision::tesseract_collision_coal::detail
{
using SupportFaces = std::array<std::vector<coal::Vec3s>, 2>;

// Expand just the free coordinates of a supporting box face or edge.
inline void boxFace(std::vector<coal::Vec3s>& vertices, const coal::Vec3s& centre, const coal::Vec3s& half)
{
  vertices.push_back(centre);
  for (Eigen::Index axis = 0; axis < 3; ++axis)
    if (centre[axis] == 0)
    {
      const auto count = vertices.size();
      for (std::size_t i = 0; i < count; ++i)
      {
        vertices.push_back(vertices[i]);
        vertices[i][axis] = -half[axis];
        vertices.back()[axis] = half[axis];
      }
    }
}

// An extreme vertex of the swept face, expressed in the shape frame of
// the pose it belongs to. x,y are coordinates relative to the witness
// in the common support plane, in metres.
struct FaceVertex
{
  const coal::Vec3s* local{ nullptr };
  std::size_t pose{ 0 };
  double x{ 0 };
  double y{ 0 };
};

// Recover a convex combination of exposed vertices that actually gives
// the witness. Work in the initial shape frame to keep the world origin
// out of all differences. A unique vertex at each pose needs no correction.
inline void resolveFaceWitness(const SupportFaces& faces,
                               const coal::Transform3s& cast,
                               const coal::Vec3s& normal,
                               const coal::Vec3s& witness,
                               coal::Vec3s& start,
                               coal::Vec3s& end,
                               double& time)
{
  // The face means give a point A in the swept polygon. The witness is
  // the origin. Find a chord crossing the negative x ray, opposite A.
  const coal::Vec3s a = (1 - time) * start + time * cast.transform(end) - witness;
  const coal::Vec3s side = normal.cross(a);
  const double distance = side.stableNorm();
  // Dot products and the two transforms introduce rounding at the local scale.
  const double roundoff = 16 * std::numeric_limits<double>::epsilon() *
                          std::max({ start.norm(), end.norm(), witness.norm(), cast.getTranslation().norm() });
  if (distance <= roundoff)
    return;

  const coal::Vec3s y = side / distance;
  const coal::Vec3s x = y.cross(normal);
  std::array<FaceVertex, 2> limits;
  FaceVertex on_ray;
  for (std::size_t pose = 0; pose < faces.size(); ++pose)
  {
    for (const auto& point : faces[pose])
    {
      const coal::Vec3s offset = (pose == 0 ? point : cast.transform(point)) - witness;
      const FaceVertex p{ &point, pose, x.dot(offset), y.dot(offset) };
      if (std::abs(p.y) <= roundoff)
      {
        if (p.x <= 0 && (on_ray.local == nullptr || p.x < on_ray.x))
          on_ray = p;
        continue;
      }

      // A segment crosses behind the origin iff x+/|y+| + x-/|y-| <= 0.
      // Keep just the minimum on each side. This visits each vertex once.
      auto& best = limits[p.y > 0 ? 1U : 0U];
      const double lhs = p.x * std::abs(best.y);
      const double rhs = best.x * std::abs(p.y);
      if (best.local == nullptr || lhs < rhs || (lhs == rhs && std::abs(p.y) > std::abs(best.y)))
        best = p;
    }
  }

  double fraction = 0;
  if (on_ray.local != nullptr)
    limits = { on_ray, on_ray };
  else
  {
    if (limits[0].local == nullptr || limits[1].local == nullptr)
      return;  // Normal or witness outside the supporting polygon at solver precision.
    fraction = -limits[0].y / (limits[1].y - limits[0].y);
  }

  const double crossing = (1 - fraction) * limits[0].x + fraction * limits[1].x;
  if (crossing > roundoff)
    return;

  // Blend A with the chord, then regroup the three weights by pose.
  // Normalizing within each pose restores its own local lever arm.
  const double chord = distance / (distance - std::min(crossing, 0.0));
  std::array<double, 2> weights{ (1 - chord) * (1 - time), (1 - chord) * time };
  std::array<coal::Vec3s, 2> moments{ weights[0] * start, weights[1] * end };
  for (std::size_t i = 0; i < limits.size(); ++i)
  {
    const auto& vertex = limits[i];
    const double weight = chord * (i == 0 ? 1 - fraction : fraction);
    weights[vertex.pose] += weight;
    moments[vertex.pose] += weight * *vertex.local;
  }
  if (weights[0] > 0)
    start = moments[0] / weights[0];
  if (weights[1] > 0)
    end = moments[1] / weights[1];
  time = weights[1] / (weights[0] + weights[1]);
}
}  // namespace tesseract::collision::tesseract_collision_coal::detail
