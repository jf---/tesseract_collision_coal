#pragma once

#include <coal/data_types.h>
#include <vector>
#include <tesseract/collision/cast_support.h>

namespace tesseract::collision::tesseract_collision_coal::detail
{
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

}  // namespace tesseract::collision::tesseract_collision_coal::detail
