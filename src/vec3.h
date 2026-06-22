// vec3.h — Toán vector 3D cơ bản dùng chung cho toàn bộ mô phỏng SPH.
// Mọi đại lượng vật lý (vị trí, vận tốc, lực) đều là vector 3 chiều.
#pragma once
#include <cmath>

struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;

    Vec3() = default;
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}

    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s)      const { return {x * s, y * s, z * s}; }
    Vec3 operator/(double s)      const { return {x / s, y / s, z / s}; }

    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }

    double dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    double norm2()            const { return x * x + y * y + z * z; }   // bình phương độ dài
    double norm()             const { return std::sqrt(norm2()); }       // độ dài Euclid
};
