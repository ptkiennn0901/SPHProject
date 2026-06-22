// particle.h — Cấu trúc hạt SPH. Là POD (plain-old-data) gồm toàn double liên tiếp
// nên có thể gửi qua MPI bằng MPI_BYTE một cách an toàn (không con trỏ bên trong).
#pragma once
#include <vector>
#include "vec3.h"

struct Particle {
    Vec3   pos;     // vị trí (x,y,z)
    Vec3   vel;     // vận tốc
    Vec3   force;   // tích lũy lực trong mỗi bước
    double rho = 0; // mật độ
    double p   = 0; // áp suất
};

using ParticleList = std::vector<Particle>;
