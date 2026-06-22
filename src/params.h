// params.h — Tham số mô phỏng cho kịch bản Dam Break 3D (mục 7 tài liệu).
// Tất cả tham số gom về một chỗ để dễ chỉnh và để cả serial lẫn MPI dùng chung.
#pragma once
#include "vec3.h"

struct Params {
    // --- Kích thước bể (m) ---  L = 1.0 x 0.6 x 0.6
    double Lx = 1.0, Ly = 0.6, Lz = 0.6;

    // --- Khối nước ban đầu (góc trái bể): 0.3 x 0.4 x 0.4 m ---
    double waterX = 0.3, waterY = 0.4, waterZ = 0.4;

    // --- Rời rạc hóa hạt ---
    double dx = 0.02;          // khoảng cách hạt (0.02 -> ~12K hạt; 0.015 -> ~28K)
    double h  = 0.04;          // bán kính hỗ trợ = 2*dx (gán lại trong code)

    // --- Vật lý chất lưu ---
    double rho0 = 1000.0;      // mật độ nghỉ của nước (kg/m^3)
    double k    = 2000.0;      // độ cứng (hệ số phương trình trạng thái)
    double mu   = 1.0;         // độ nhớt động lực (Pa.s)
    Vec3   g    = {0.0, 0.0, -9.81};  // trọng lực hướng -z

    // --- Tích phân thời gian ---
    double dt    = 0.0004;     // bước thời gian (0.0001 - 0.0005)
    int    steps = 2000;       // tổng số bước
    int    outEvery = 20;      // ghi 1 frame mỗi bao nhiêu bước

    // --- Điều kiện biên (6 mặt tường) ---
    double damping = 0.5;      // hệ số giảm vận tốc khi va tường (phản xạ)

    // Khối lượng mỗi hạt: chọn sao cho khối nước có mật độ ~ rho0.
    // m = rho0 * thể_tích_mỗi_hạt = rho0 * dx^3
    double mass() const { return rho0 * dx * dx * dx; }

    // Gọi sau khi chỉnh dx để h luôn = 2*dx.
    void finalize() { h = 2.0 * dx; }
};
