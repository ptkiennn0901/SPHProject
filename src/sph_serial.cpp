// sph_serial.cpp — Bản SERIAL (1 tiến trình) của SPH 3D dam-break.
// Đây là NỀN TẢNG (Pha 1). Phải chạy đúng trước khi làm MPI.
//
// Dùng: ./sph_serial [steps] [dx]
//   steps : số bước thời gian (mặc định lấy từ Params)
//   dx    : khoảng cách hạt (nhỏ hơn -> nhiều hạt hơn)
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include "params.h"
#include "sph_core.h"
#include "io.h"

int main(int argc, char** argv) {
    Params P;
    if (argc >= 2) P.steps = std::atoi(argv[1]);
    if (argc >= 3) P.dx    = std::atof(argv[2]);
    P.finalize();   // h = 2*dx

    ParticleList ps = sph::initDamBlock(P);
    std::printf("[serial] N = %zu hạt | dx=%.3f h=%.3f | %d bước | dt=%.5f\n",
                ps.size(), P.dx, P.h, P.steps, P.dt);

    Grid grid(P.h, {0,0,0});
    int frame = 0;
    auto t0 = std::chrono::high_resolution_clock::now();

    for (int step = 0; step < P.steps; ++step) {
        grid.build(ps);                                       // xây lưới lân cận
        sph::computeDensityPressure(ps, ps.size(), grid, P);  // bước 1+2
        sph::computeForces(ps, ps.size(), grid, P);           // bước 3
        sph::integrate(ps, ps.size(), P, 0.0, P.Lx);          // bước 4 + biên

        if (step % P.outEvery == 0) {
            io::writeFrame("output", frame++, ps, ps.size(), 0);
            // In một chút thống kê để theo dõi (mật độ trung bình nên ~ rho0).
            double rhoSum = 0; for (auto& a : ps) rhoSum += a.rho;
            std::printf("  bước %5d | frame %3d | rho_tb=%.1f\n",
                        step, frame - 1, rhoSum / ps.size());
        }
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("[serial] Xong %d bước trong %.3f s (%.1f bước/s)\n",
                P.steps, sec, P.steps / sec);
    return 0;
}
