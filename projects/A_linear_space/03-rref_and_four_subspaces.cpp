// 用 FullPivLU 求矩阵的秩与零空间（核）
// Compute rank and null space (kernel) via FullPivLU

#include <Eigen/Dense>
#include <iostream>

int main() {
    Eigen::Matrix3d A;

    A << 1, 2, 1,
         2, 4, 3,
         1, 2, 2;

    Eigen::FullPivLU<Eigen::Matrix3d> lu(A);

    std::cout << "Rank: "
              << lu.rank() << "\n";

    // FullPivLU 分解：P^{-1} L U Q^{-1} = A
    // FullPivLU decomposition: P^{-1} L U Q^{-1} = A
    Eigen::Matrix3d L = lu.matrixLU().triangularView<Eigen::UnitLower>();
    Eigen::Matrix3d U = lu.matrixLU().triangularView<Eigen::Upper>();

    std::cout << "\nL matrix:\n" << L << "\n";
    std::cout << "\nU matrix:\n" << U << "\n";

    Eigen::MatrixXd N = lu.kernel();

    std::cout << "\nKernel basis:\n"
              << N << "\n";

    std::cout << "Residual norm: "
              << (A * N).norm() << "\n";
}
