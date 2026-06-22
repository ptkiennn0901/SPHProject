// grid.h — Lưới không gian đều để tìm lân cận với độ phức tạp O(N) thay vì O(N^2).
// Ô lập phương cạnh h. Mỗi hạt chỉ cần quét 27 ô (3x3x3) xung quanh nó (mục 4).
//
// Khóa ô = (i,j,k) băm thành 1 số nguyên 64-bit -> unordered_map -> danh sách chỉ số hạt.
#pragma once
#include <unordered_map>
#include <vector>
#include <cmath>
#include <cstdint>
#include "particle.h"

class Grid {
public:
    // cellSize nên bằng h (bán kính hỗ trợ). origin = góc nhỏ nhất của miền lưới.
    Grid(double cellSize, const Vec3& origin) : cell_(cellSize), origin_(origin) {}

    void clear() { map_.clear(); }

    // Nạp toàn bộ danh sách hạt vào lưới (gọi mỗi bước thời gian sau khi vị trí đổi).
    void build(const ParticleList& ps) {
        clear();
        map_.reserve(ps.size() * 2);
        for (int i = 0; i < (int)ps.size(); ++i)
            map_[hash(cellIndex(ps[i].pos))].push_back(i);
    }

    // Trả về danh sách chỉ số hạt nằm trong 27 ô lân cận quanh vị trí p.
    // Ghi kết quả vào 'out' (được clear trước) để tránh cấp phát lại.
    void neighbors(const Vec3& p, std::vector<int>& out) const {
        out.clear();
        int ci = (int)std::floor((p.x - origin_.x) / cell_);
        int cj = (int)std::floor((p.y - origin_.y) / cell_);
        int ck = (int)std::floor((p.z - origin_.z) / cell_);
        for (int di = -1; di <= 1; ++di)
        for (int dj = -1; dj <= 1; ++dj)
        for (int dk = -1; dk <= 1; ++dk) {
            auto it = map_.find(hash({ci + di, cj + dj, ck + dk}));
            if (it != map_.end())
                out.insert(out.end(), it->second.begin(), it->second.end());
        }
    }

private:
    struct Cell { int i, j, k; };

    Cell cellIndex(const Vec3& p) const {
        return { (int)std::floor((p.x - origin_.x) / cell_),
                 (int)std::floor((p.y - origin_.y) / cell_),
                 (int)std::floor((p.z - origin_.z) / cell_) };
    }

    // Băm (i,j,k) -> int64. Dịch +512 để xử lý chỉ số âm, gói trong 10 bit mỗi trục.
    static int64_t hash(const Cell& c) {
        int64_t i = (int64_t)(c.i + 512) & 0x3FF;
        int64_t j = (int64_t)(c.j + 512) & 0x3FF;
        int64_t k = (int64_t)(c.k + 512) & 0x3FF;
        return (i << 20) | (j << 10) | k;
    }

    double cell_;
    Vec3   origin_;
    std::unordered_map<int64_t, std::vector<int>> map_;
};
