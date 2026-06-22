// sph_mpi.cpp — Bản MPI MULTI-NODE của SPH 3D dam-break (mục 5 & 6).
//
// Phân rã miền 1D theo trục x ("slab"): domain x in [0,Lx] chia thành P lát.
// Rank r sở hữu lát [r*W, (r+1)*W) với W = Lx/P.
//
// Mỗi bước thời gian (mục 6):
//   1) Ghost exchange   — gửi hạt sát biên cho rank lân cận (QUA MẠNG nếu khác máy)
//   2) Density+Pressure — tính trên (local + ghost)
//   3) Forces           — tính cho hạt cục bộ
//   4) Integrate        — cập nhật v,r + tường ở 2 đầu domain tổng
//   5) Migration        — hạt vượt biên lát -> chuyển sang rank đúng (2 pha)
//   6) Output           — MPI_Gatherv về rank 0
//
// Dùng: mpirun -np P ./sph_mpi [steps] [dx]
#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cmath>
#include "params.h"
#include "sph_core.h"
#include "io.h"

// Gửi 'send' tới dst, nhận từ src, nối vào 'recvBuf'. Pha 1: trao đổi count; pha 2: data.
// dst/src có thể là MPI_PROC_NULL (rank biên) -> coi như không gửi/nhận.
static void exchange(const std::vector<Particle>& send, int dst, int src,
                     std::vector<Particle>& recvBuf) {
    int sendN = (int)send.size(), recvN = 0;
    MPI_Sendrecv(&sendN, 1, MPI_INT, dst, 0,
                 &recvN, 1, MPI_INT, src, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    std::vector<Particle> tmp(recvN);
    MPI_Sendrecv(send.data(), sendN * (int)sizeof(Particle), MPI_BYTE, dst, 1,
                 tmp.data(),  recvN * (int)sizeof(Particle), MPI_BYTE, src, 1,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    recvBuf.insert(recvBuf.end(), tmp.begin(), tmp.end());
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank, P;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &P);

    Params par;
    if (argc >= 2) par.steps = std::atoi(argv[1]);
    if (argc >= 3) par.dx    = std::atof(argv[2]);
    par.finalize();

    const double W   = par.Lx / P;                 // bề rộng mỗi lát
    const double sMin = rank * W;                  // biên trái lát của rank này
    const double sMax = (rank + 1) * W;            // biên phải
    const int    left  = (rank == 0)     ? MPI_PROC_NULL : rank - 1;
    const int    right = (rank == P - 1) ? MPI_PROC_NULL : rank + 1;

    // --- Khởi tạo: mỗi rank dựng full khối nước rồi GIỮ hạt thuộc lát của mình ---
    ParticleList full = sph::initDamBlock(par);
    ParticleList ps;
    for (auto& a : full) {
        int owner = (int)std::floor(a.pos.x / W);
        if (owner < 0) owner = 0; if (owner >= P) owner = P - 1;
        if (owner == rank) ps.push_back(a);
    }
    int nLocal = (int)ps.size();

    long long nTot = 0, nl = nLocal;
    MPI_Reduce(&nl, &nTot, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    if (rank == 0)
        std::printf("[mpi] P=%d ranks | N_tong=%lld hat | dx=%.3f h=%.3f | %d buoc\n",
                    P, nTot, par.dx, par.h, par.steps);

    Grid grid(par.h, {0,0,0});
    int frame = 0;
    double tComm = 0.0, tComp = 0.0;          // tách thời gian truyền thông / tính toán
    MPI_Barrier(MPI_COMM_WORLD);
    double tWall0 = MPI_Wtime();

    for (int step = 0; step < par.steps; ++step) {
        // bỏ ghost của bước trước, chỉ giữ hạt cục bộ
        ps.resize(nLocal);

        // ---- (1) GHOST EXCHANGE lần 1: VỊ TRÍ (cho bước tính mật độ) ----
        double c0 = MPI_Wtime();
        auto buildHalo = [&](std::vector<Particle>& L, std::vector<Particle>& R){
            L.clear(); R.clear();
            for (int i = 0; i < nLocal; ++i) {
                if (ps[i].pos.x < sMin + par.h) L.push_back(ps[i]);
                if (ps[i].pos.x > sMax - par.h) R.push_back(ps[i]);
            }
        };
        std::vector<Particle> toLeft, toRight;
        buildHalo(toLeft, toRight);
        exchange(toLeft,  left,  right, ps);   // gửi trái, nhận từ phải
        exchange(toRight, right, left,  ps);   // gửi phải, nhận từ trái
        tComm += MPI_Wtime() - c0;

        // ---- (2) MẬT ĐỘ + ÁP SUẤT cho hạt CỤC BỘ ----
        // Mật độ chỉ cần vị trí hàng xóm (ghost cung cấp đủ) -> chính xác cho hạt cục bộ.
        double k0 = MPI_Wtime();
        grid.build(ps);
        sph::computeDensityPressure(ps, nLocal, grid, par);
        tComp += MPI_Wtime() - k0;

        // ---- GHOST EXCHANGE lần 2: ρ,p (để hạt ghost có áp suất đúng cho bước tính lực) ----
        c0 = MPI_Wtime();
        ps.resize(nLocal);                     // bỏ ghost cũ (chưa có ρ,p đúng)
        buildHalo(toLeft, toRight);            // halo bây giờ đã mang ρ,p vừa tính
        exchange(toLeft,  left,  right, ps);
        exchange(toRight, right, left,  ps);
        tComm += MPI_Wtime() - c0;

        // ---- (3) LỰC + (4) TÍCH PHÂN cho hạt CỤC BỘ ----
        k0 = MPI_Wtime();
        grid.build(ps);                        // vị trí không đổi, dựng lại để gồm ghost mới
        sph::computeForces(ps, nLocal, grid, par);
        double wallMin = (rank == 0)     ? 0.0      : -1e30;    // tường thật chỉ ở 2 đầu
        double wallMax = (rank == P - 1) ? par.Lx   :  1e30;
        sph::integrate(ps, nLocal, par, wallMin, wallMax);
        tComp += MPI_Wtime() - k0;

        // ---- (5) MIGRATION: hạt vượt biên lát -> rank lân cận (truyền thông) ----
        c0 = MPI_Wtime();
        std::vector<Particle> migL, migR, keep;
        keep.reserve(nLocal);
        for (int i = 0; i < nLocal; ++i) {
            if (ps[i].pos.x < sMin && left != MPI_PROC_NULL)        migL.push_back(ps[i]);
            else if (ps[i].pos.x >= sMax && right != MPI_PROC_NULL) migR.push_back(ps[i]);
            else keep.push_back(ps[i]);
        }
        ps.swap(keep);
        exchange(migL, left,  right, ps);
        exchange(migR, right, left,  ps);
        nLocal = (int)ps.size();
        tComm += MPI_Wtime() - c0;

        // ---- (6) OUTPUT: gather về rank 0 ----
        if (step % par.outEvery == 0) {
            c0 = MPI_Wtime();
            int sendBytes = nLocal * (int)sizeof(Particle);
            std::vector<int> counts(P), displs(P);
            MPI_Gather(&sendBytes, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
            ParticleList gathered;
            if (rank == 0) {
                int total = 0;
                for (int i = 0; i < P; ++i) { displs[i] = total; total += counts[i]; }
                gathered.resize(total / sizeof(Particle));
                MPI_Gatherv(ps.data(), sendBytes, MPI_BYTE,
                            gathered.data(), counts.data(), displs.data(), MPI_BYTE,
                            0, MPI_COMM_WORLD);
            } else {
                MPI_Gatherv(ps.data(), sendBytes, MPI_BYTE,
                            nullptr, nullptr, nullptr, MPI_BYTE, 0, MPI_COMM_WORLD);
            }
            tComm += MPI_Wtime() - c0;
            if (rank == 0) {
                // ghi 1 lần (rank 0) toàn bộ hạt đã gom. rank cột cuối = chủ sở hữu để tô màu.
                FILE* f = nullptr; char path[512];
                std::snprintf(path, sizeof(path), "output/frame_%04d.csv", frame);
                f = std::fopen(path, "w");
                std::fprintf(f, "x,y,z,vx,vy,vz,rho,p,rank\n");
                for (auto& a : gathered) {
                    int ow = (int)std::floor(a.pos.x / W); if (ow<0) ow=0; if (ow>=P) ow=P-1;
                    std::fprintf(f, "%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.2f,%.2f,%d\n",
                        a.pos.x,a.pos.y,a.pos.z,a.vel.x,a.vel.y,a.vel.z,a.rho,a.p,ow);
                }
                std::fclose(f);
                std::printf("  buoc %5d | frame %3d | N=%zu\n", step, frame, gathered.size());
            }
            frame++;
        }
    }

    MPI_Barrier(MPI_COMM_WORLD);
    double tWall = MPI_Wtime() - tWall0;

    // Tổng hợp thời gian: lấy max comm/comp qua các rank để báo cáo (mục 9.4).
    double maxComm, maxComp;
    MPI_Reduce(&tComm, &maxComm, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&tComp, &maxComp, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    if (rank == 0) {
        std::printf("[mpi] Tong thoi gian   : %.3f s\n", tWall);
        std::printf("[mpi] Compute (max)    : %.3f s\n", maxComp);
        std::printf("[mpi] Communication    : %.3f s (ghost+migration+gather)\n", maxComm);
        std::printf("[mpi] Comm/Total        : %.1f%%\n", 100.0 * maxComm / tWall);
    }

    MPI_Finalize();
    return 0;
}
