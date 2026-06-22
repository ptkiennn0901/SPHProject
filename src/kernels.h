// kernels.h — Các hàm kernel SPH 3D theo Müller, Charypar, Gross (2003) [ref 1].
// Hằng số chuẩn hóa cho KHÔNG GIAN 3D (khác với 2D).
//
//   Poly6      -> dùng tính MẬT ĐỘ        (mượt, ổn định)
//   Spiky grad -> dùng tính LỰC ÁP SUẤT   (đỉnh nhọn -> chống tụ cụm hạt)
//   Visc lap   -> dùng tính LỰC NHỚT      (Laplacian luôn dương)
#pragma once
#include <cmath>
#include "vec3.h"

namespace kernel {

constexpr double PI = 3.14159265358979323846;

// W_poly6(r,h) = 315/(64 pi h^9) * (h^2 - r^2)^3  với 0 <= r <= h, ngược lại = 0.
// Nhận vào r2 = r^2 (tránh sqrt thừa). h2 = h^2, h9 = h^9.
inline double poly6(double r2, double h2, double h9) {
    if (r2 >= h2) return 0.0;
    double diff = h2 - r2;
    return (315.0 / (64.0 * PI * h9)) * diff * diff * diff;
}

// Gradient của kernel Spiky: grad W = -45/(pi h^6) * (h-r)^2 * (rij / r)
// Trả về vector. rij = r_i - r_j, r = |rij| (> 0).
inline Vec3 spikyGrad(const Vec3& rij, double r, double h, double h6) {
    if (r <= 0.0 || r >= h) return {0.0, 0.0, 0.0};
    double coef = -45.0 / (PI * h6) * (h - r) * (h - r) / r;
    return rij * coef;
}

// Laplacian của kernel Viscosity: lap W = 45/(pi h^6) * (h - r)
inline double viscLap(double r, double h, double h6) {
    if (r >= h) return 0.0;
    return 45.0 / (PI * h6) * (h - r);
}

} // namespace kernel
