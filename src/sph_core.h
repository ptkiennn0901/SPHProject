// sph_core.h — Lõi vật lý SPH 3D dùng chung. Bốn bước (mục 3.3):
//   1) Mật độ:   rho_i = sum_j m_j * W_poly6(|r_i-r_j|, h)
//   2) Áp suất:  p_i   = k * (rho_i - rho0)
//   3) Lực:      F = F_pressure + F_viscosity + F_gravity
//   4) Tích phân: v += dt*F/m ; r += dt*v   (Euler semi-implicit) + xử lý biên.
//
// Quy ước cho MPI: mảng `ps` chứa hạt CỤC BỘ ở [0, nLocal) rồi tới hạt GHOST.
// Ta cập nhật/cộng lực cho hạt cục bộ, nhưng quét lân cận trên TOÀN mảng (kể cả ghost).
#pragma once
#include <vector>
#include "particle.h"
#include "grid.h"
#include "kernels.h"
#include "params.h"

namespace sph {

// Tạo khối nước dam-break: lưới hạt đều cạnh dx, đặt ở góc (0,0,0) của bể.
inline ParticleList initDamBlock(const Params& P) {
    ParticleList ps;
    int nx = (int)(P.waterX / P.dx);
    int ny = (int)(P.waterY / P.dx);
    int nz = (int)(P.waterZ / P.dx);
    double off = 0.5 * P.dx;   // lệch nửa ô để hạt không nằm ngay trên tường
    for (int i = 0; i < nx; ++i)
    for (int j = 0; j < ny; ++j)
    for (int k = 0; k < nz; ++k) {
        Particle p;
        p.pos = { off + i * P.dx, off + j * P.dx, off + k * P.dx };
        ps.push_back(p);
    }
    return ps;
}

// Bước 1+2: mật độ và áp suất cho hạt cục bộ [0,nLocal). neigh: buffer tái dùng.
inline void computeDensityPressure(ParticleList& ps, int nLocal,
                                   const Grid& grid, const Params& P) {
    const double m  = P.mass();
    const double h2 = P.h * P.h;
    const double h9 = std::pow(P.h, 9);
    std::vector<int> neigh;
    for (int i = 0; i < nLocal; ++i) {
        grid.neighbors(ps[i].pos, neigh);
        double rho = 0.0;
        for (int j : neigh) {
            double r2 = (ps[i].pos - ps[j].pos).norm2();
            rho += m * kernel::poly6(r2, h2, h9);
        }
        ps[i].rho = rho;
        ps[i].p   = P.k * (rho - P.rho0);   // phương trình trạng thái
    }
}

// Bước 3: lực áp suất + nhớt + trọng lực cho hạt cục bộ [0,nLocal).
// Yêu cầu rho,p của cả hạt cục bộ lẫn ghost đã được tính/đồng bộ trước đó.
inline void computeForces(ParticleList& ps, int nLocal,
                          const Grid& grid, const Params& P) {
    const double m  = P.mass();
    const double h6 = std::pow(P.h, 6);
    std::vector<int> neigh;
    for (int i = 0; i < nLocal; ++i) {
        Vec3 fPress{0,0,0}, fVisc{0,0,0};
        grid.neighbors(ps[i].pos, neigh);
        for (int j : neigh) {
            if (j == i) continue;
            Vec3 rij = ps[i].pos - ps[j].pos;
            double r = rij.norm();
            if (r <= 0.0 || r >= P.h) continue;
            if (ps[j].rho <= 1e-9) continue;
            // Lực áp suất (đối xứng hóa) : -m * (p_i+p_j)/(2 rho_j) * gradW_spiky
            Vec3 grad = kernel::spikyGrad(rij, r, P.h, h6);
            fPress += grad * (-m * (ps[i].p + ps[j].p) / (2.0 * ps[j].rho));
            // Lực nhớt : mu * m * (v_j - v_i)/rho_j * lapW_visc
            double lap = kernel::viscLap(r, P.h, h6);
            fVisc += (ps[j].vel - ps[i].vel) * (P.mu * m / ps[j].rho * lap);
        }
        Vec3 fGrav = P.g * ps[i].rho;       // trọng lực theo mật độ
        ps[i].force = fPress + fVisc + fGrav;
    }
}

// Bước 4: tích phân Euler nửa-ẩn + phản xạ tường cho hạt cục bộ [0,nLocal).
// xMin/xMax: biên domain theo trục x mà rank này chịu trách nhiệm va chạm tường
//            (với serial thì = 0..Lx; với MPI tường thật chỉ ở 2 đầu domain tổng).
inline void integrate(ParticleList& ps, int nLocal, const Params& P,
                      double wallXmin, double wallXmax) {
    const double d = P.damping;
    for (int i = 0; i < nLocal; ++i) {
        Particle& a = ps[i];
        if (a.rho <= 1e-9) a.rho = P.rho0;          // an toàn số học
        // Müller (2003): force/density tính ra là MẬT ĐỘ LỰC -> gia tốc = F/rho.
        a.vel += a.force * (P.dt / a.rho);          // v += dt * (F/rho)
        a.pos += a.vel * P.dt;                       // r += dt * v

        // 6 mặt tường: nếu vượt biên thì kéo về và đảo dấu vận tốc (giảm damping).
        if (a.pos.x < wallXmin) { a.pos.x = wallXmin; a.vel.x = -a.vel.x * d; }
        if (a.pos.x > wallXmax) { a.pos.x = wallXmax; a.vel.x = -a.vel.x * d; }
        if (a.pos.y < 0)      { a.pos.y = 0;      a.vel.y = -a.vel.y * d; }
        if (a.pos.y > P.Ly)   { a.pos.y = P.Ly;   a.vel.y = -a.vel.y * d; }
        if (a.pos.z < 0)      { a.pos.z = 0;      a.vel.z = -a.vel.z * d; }
        if (a.pos.z > P.Lz)   { a.pos.z = P.Lz;   a.vel.z = -a.vel.z * d; }
    }
}

} // namespace sph
