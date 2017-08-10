#ifndef VOLUME_INTERFACE_CL
#define VOLUME_INTERFACE_CL

#include "kernel_base.cl"

#ifndef CLIPP_HOST_CL


Vector2 barycenter_2(const SizeType n_vertices, const Scalar *poly);
Vector3 barycenter_3(const SizeType n_vertices, const Scalar *poly);

Scalar polygon_area_2(const SizeType n_vertices, const Scalar *poly);
Scalar trapezoid_area_2(const Vector2 p1, const Vector2 p2, const Vector2 p3);
Scalar trapezoid_area_3(const Vector3 p1, const Vector3 p2, const Vector3 p3);
Scalar polygon_area_3(const SizeType n_vertices, const Scalar *poly);

#endif //CLIPP_HOST_CL

#endif //VOLUME_INTERFACE_CL
