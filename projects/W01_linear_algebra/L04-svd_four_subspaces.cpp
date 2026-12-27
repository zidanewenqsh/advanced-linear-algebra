#include <Eigen/Dense>
#include <iostream>

// ── SVD 计算四个基本子空间与正交性验证 ─────────────────────────────────────────
// SVD-based four fundamental subspaces computation and orthogonality verification

int main() {
    Eigen::MatrixXd A(4, 3);

    A << 1, 2, 1,
         2, 4, 2,
         1, 2, 1,
         0, 0, 0;

    Eigen::JacobiSVD<Eigen::MatrixXd> svd(
        A,
        Eigen::ComputeFullU |
        Eigen::ComputeFullV
    );

    // 显式指定相对阈值，便于实验复现
    // Explicitly set relative threshold for reproducibility
    svd.setThreshold(1e-12);

    Eigen::Index rank = svd.rank();

    Eigen::MatrixXd U = svd.matrixU();
    Eigen::MatrixXd V = svd.matrixV();

    Eigen::Index m = A.rows();
    Eigen::Index n = A.cols();

    Eigen::MatrixXd colBasis = U.leftCols(rank);
    Eigen::MatrixXd leftNullBasis = U.rightCols(m - rank);

    Eigen::MatrixXd rowBasis = V.leftCols(rank);
    Eigen::MatrixXd nullBasis = V.rightCols(n - rank);

    std::cout << "Rank: " << rank << "\n";

    std::cout << "Column space dimension: " << colBasis.cols() << "\n";
    std::cout << "Row space dimension: " << rowBasis.cols() << "\n";
    std::cout << "Null space dimension: " << nullBasis.cols() << "\n";
    std::cout << "Left null space dimension: " << leftNullBasis.cols() << "\n";

    // 验证零空间 / Verify null space
    std::cout << "||A N||: "
              << (A * nullBasis).norm() << "\n";

    // 验证左零空间 / Verify left null space
    std::cout << "||A.T L||: "
              << (A.transpose() * leftNullBasis).norm()
              << "\n";

    // 验证正交性 / Verify orthogonality
    std::cout << "Row-Null orthogonality: "
              << (rowBasis.transpose() * nullBasis).norm()
              << "\n";

    std::cout << "Col-LeftNull orthogonality: "
              << (colBasis.transpose() * leftNullBasis).norm()
              << "\n";

    return 0;
}
