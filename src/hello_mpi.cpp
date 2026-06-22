// hello_mpi.cpp — Test MPI cơ bản (mục 2.8). Mỗi rank in ra rank của nó
// và HOSTNAME của máy đang chạy -> phải thấy đủ hostname của cả 3 máy.
//
//   mpic++ -o hello hello_mpi.cpp
//   mpirun --hostfile ~/hostfile -np 6 ./hello
#include <mpi.h>
#include <cstdio>
#include <unistd.h>   // gethostname

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    char host[256];
    gethostname(host, sizeof(host));

    std::printf("Xin chào từ rank %d / %d trên máy '%s'\n", rank, size, host);

    MPI_Finalize();
    return 0;
}
