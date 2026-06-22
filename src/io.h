// io.h — Ghi mỗi frame ra file CSV: x,y,z,vx,vy,vz,rho,p,rank
// Script Python sẽ đọc các frame này để dựng hoạt ảnh 3D.
#pragma once
#include <cstdio>
#include <string>
#include "particle.h"

namespace io {

// Ghi nLocal hạt đầu của ps ra output/frame_XXXX.csv. rank dùng để tô màu theo máy/rank.
inline void writeFrame(const std::string& dir, int frame,
                       const ParticleList& ps, int nLocal, int rank,
                       bool writeHeader = true) {
    char path[512];
    std::snprintf(path, sizeof(path), "%s/frame_%04d.csv", dir.c_str(), frame);
    // rank 0 mở mới + ghi header; các rank khác nối thêm (MPI). Serial: rank=0.
    FILE* f = std::fopen(path, rank == 0 ? "w" : "a");
    if (!f) return;
    if (rank == 0 && writeHeader)
        std::fprintf(f, "x,y,z,vx,vy,vz,rho,p,rank\n");
    for (int i = 0; i < nLocal; ++i) {
        const Particle& a = ps[i];
        std::fprintf(f, "%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.2f,%.2f,%d\n",
                     a.pos.x, a.pos.y, a.pos.z,
                     a.vel.x, a.vel.y, a.vel.z, a.rho, a.p, rank);
    }
    std::fclose(f);
}

} // namespace io
