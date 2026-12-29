#pragma once

#include <coal/shape/geometric_shapes.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace tesseract::collision::tesseract_collision_coal::detail
{
// A rotation preserves a box exactly when it permutes equal-length
// axes and may reverse their signs. Only the rotation matrix incurs
// roundoff. Distinct half lengths must remain distinct.
inline bool preservesBox(const coal::ShapeBase& shape, const Eigen::Matrix3d& rotation)
{
  if (shape.getNodeType() != coal::GEOM_BOX)
    return false;

  // Two composed 3D rotations and the sine/cosine evaluation.
  constexpr double rotation_roundoff = 8 * std::numeric_limits<double>::epsilon();
  const Eigen::Matrix3d axes = rotation.cwiseAbs();
  const Eigen::Matrix3d permutation = axes.array().round();
  if ((axes - permutation).cwiseAbs().maxCoeff() > rotation_roundoff)
    return false;
  const auto& half = static_cast<const coal::Box&>(shape).halfSide;
  return permutation * half == half;
}

// With translation d, a fixed shape-frame point p - t d can generate p
// exactly when it lies in the primitive. All coordinates here are in metres
// in the initial shape frame. The interval midpoint reverses with the cast.
inline std::optional<double> translationTime(const coal::ShapeBase& shape,
                                             const Eigen::Vector3d& p,
                                             const Eigen::Vector3d& d)
{
  const double travel = d.stableNorm();
  if (travel == 0)
    return std::nullopt;

  double first = 0;
  double last = 1;
  // Projecting travel onto a local axis takes a three-term dot product.
  // Do not divide by its roundoff on a parallel slab (e.g. cos(pi/2)).
  const double axis_roundoff = 4 * std::numeric_limits<double>::epsilon() * travel;
  const auto clip = [&](double position, double displacement, double half) {
    if (std::abs(displacement) <= axis_roundoff)
      return;
    const double a = (position - half) / displacement;
    const double b = (position + half) / displacement;
    first = std::max(first, std::min(a, b));
    last = std::min(last, std::max(a, b));
  };

  switch (shape.getNodeType())
  {
    case coal::GEOM_BOX:
    {
      const auto& h = static_cast<const coal::Box&>(shape).halfSide;
      for (Eigen::Index i = 0; i < 3; ++i)
        clip(p[i], d[i], h[i]);
      break;
    }
    case coal::GEOM_CYLINDER:
    {
      const auto& cylinder = static_cast<const coal::Cylinder&>(shape);
      clip(p.z(), d.z(), cylinder.halfLength);
      const double travel_xy = d.head<2>().stableNorm();
      if (travel_xy > 0)
      {
        const Eigen::Vector2d along = d.head<2>() / travel_xy;
        const double across = std::abs(along.x() * p.y() - along.y() * p.x());
        const double radius = cylinder.radius;
        // A grazing point at the solver's distance tolerance can lie just outside the disk.
        const double chord = std::sqrt(std::max(0.0, (radius - across) * (radius + across)));
        clip(along.dot(p.head<2>()), travel_xy, chord);
      }
      break;
    }
    case coal::GEOM_SPHERE:
      return std::clamp(p.dot(d / travel) / travel, 0.0, 1.0);
    default:
      return std::nullopt;
  }

  return std::clamp((first + last) / 2, 0.0, 1.0);
}
}  // namespace tesseract::collision::tesseract_collision_coal::detail
