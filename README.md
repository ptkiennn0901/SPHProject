# 3D SPH Fluid Simulation — Parallel (OpenMPI, multi-machine)

Mô phỏng chất lưu SPH 3D (kịch bản **dam break**) song song bằng **MPI**, phân rã
miền 1D theo trục x để chạy trên cụm nhiều máy. Có sẵn bản **serial** (nền tảng) và
bản **MPI multi-node**, dùng chung lõi vật lý.

## Cấu trúc

```
sph3d/
├── src/
│   ├── vec3.h          # toán vector 3D
│   ├── params.h        # tham số mô phỏng (dam break, mục 7 tài liệu)
│   ├── kernels.h       # kernel SPH 3D: Poly6 / Spiky grad / Viscosity lap
│   ├── particle.h      # struct hạt (POD, gửi qua MPI bằng MPI_BYTE)
│   ├── grid.h          # lưới không gian đều -> tìm lân cận O(N) (27 ô)
│   ├── sph_core.h      # 4 bước SPH: mật độ -> áp suất -> lực -> tích phân
│   ├── io.h            # ghi frame CSV
│   ├── sph_serial.cpp  # bản 1 tiến trình (Pha 1 - nền tảng)
│   ├── sph_mpi.cpp     # bản MPI: domain decomp + ghost + migration + gather
│   └── hello_mpi.cpp   # test cluster cơ bản (mục 2.8)
├── scripts/
│   ├── visualize.py    # dựng hoạt ảnh 3D từ output/*.csv (matplotlib)
│   └── benchmark.sh    # đo strong/weak scaling (mục 9)
├── Makefile
├── hostfile.example    # cụm 3 máy x 2 rank = 6 rank
└── output/             # các frame CSV sinh ra
```

## Build

```bash
make            # tạo: hello, sph_serial, sph_mpi
```

## Chạy thử nhanh trên 1 máy (kiểm chứng đúng đắn)

```bash
# Bản serial: 300 bước, dx=0.04 (~700 hạt)
./sph_serial 300 0.04

# Bản MPI giả lập 3 máy trên 1 máy (oversubscribe):
mpirun --oversubscribe -np 3 ./sph_mpi 300 0.04
```
Mật độ trung bình phải dao động quanh ρ₀=1000. Trọng tâm khối nước của serial và MPI
phải trùng nhau (~0.0005 m sai khác do thứ tự cộng song song) — đó là dấu hiệu MPI đúng.

## Chạy trên cụm 3 máy thật (mục 2 tài liệu)

1. Cài trên **cả 3 máy**: `build-essential g++ openmpi-bin libopenmpi-dev` (cùng phiên bản OpenMPI).
2. Cấu hình SSH không mật khẩu từ master sang các worker (mục 2.3).
3. Khai báo `/etc/hosts` (node1/node2/node3) trên cả 3 máy (mục 2.4).
4. Đồng bộ mã nguồn qua NFS hoặc rsync (mục 2.6) — binary phải **cùng đường dẫn** trên mọi máy.
5. Tạo `~/hostfile` (xem `hostfile.example`).
6. Test cluster: `mpirun --hostfile ~/hostfile -np 6 ./hello` → phải thấy hostname cả 3 máy.
7. Chạy mô phỏng:
   ```bash
   mpirun --hostfile ~/hostfile -np 6 ./sph_mpi 2000 0.02
   # Nếu lỗi SSH:    thêm  --mca plm_rsh_args "-o StrictHostKeyChecking=no"
   # Nếu lỗi mạng:   thêm  --mca btl_tcp_if_include <interface, vd eth0/wlan0>
   ```

## Trực quan hóa

```bash
pip3 install numpy matplotlib
python3 scripts/visualize.py --color rank          # GIF, tô màu theo rank/máy
python3 scripts/visualize.py --frame 20 --color speed   # 1 frame -> PNG, màu theo |v|
```
Với cụm lớn / chất lượng cao: nạp các file `output/frame_*.csv` vào **ParaView**.

## Benchmark (mục 9)

```bash
# Trên cụm, trỏ tới hostfile:
export HOSTFILE=~/hostfile
./scripts/benchmark.sh strong     # cố định N, tăng P: 1->2->3->6 rank
./scripts/benchmark.sh weak       # cố định N/rank
```
Chương trình tự in **Compute** vs **Communication** mỗi lần chạy (mục 9.4) — dùng để
vẽ stacked bar chart và phân tích overhead mạng.

## Vật lý SPH (tóm tắt, theo Müller et al. 2003)

| Bước | Công thức |
|------|-----------|
| Mật độ   | ρ_i = Σ_j m_j · W_poly6(\|r_i−r_j\|, h) |
| Áp suất  | p_i = k·(ρ_i − ρ₀) |
| Lực      | F = F_áp_suất (−∇W_spiky) + F_nhớt (μ∇²W_visc) + trọng_lực (ρg) |
| Tích phân| a = F/ρ;  v += dt·a;  r += dt·v  (Euler nửa-ẩn) + phản xạ 6 tường |

**Lưu ý quan trọng:** gia tốc = **F/ρ** (các đại lượng tính ra là *mật độ lực* per Müller),
KHÔNG phải F/m — đây là lỗi dễ mắc làm mô phỏng nổ.

## Thiết kế MPI (mục 5–6)

- **Phân rã miền 1D:** domain x∈[0,Lx] chia P lát đều; rank r giữ lát [r·W, (r+1)·W).
- **Ghost exchange 2 pha/bước:**
  1. trao đổi **vị trí** hạt sát biên → tính mật độ/áp suất cho hạt cục bộ;
  2. trao đổi **ρ,p** của halo → tính lực đúng cho hạt biên.
  Dùng `MPI_Sendrecv` + `MPI_PROC_NULL` cho rank biên.
- **Migration:** hạt vượt biên lát chuyển sang rank lân cận, 2 pha (gửi count rồi data).
- **Output:** `MPI_Gatherv` toàn bộ hạt về rank 0 rồi ghi 1 file CSV/frame.
- **Đo thời gian:** tách riêng compute và communication bằng `MPI_Wtime`.

> Ranh giới lát giữa các **máy khác nhau** (vd rank1↔rank2) sẽ trao đổi qua **mạng LAN**,
> chậm hơn ranh giới cùng máy (rank0↔rank1) — đây là điểm then chốt để benchmark overhead mạng.
