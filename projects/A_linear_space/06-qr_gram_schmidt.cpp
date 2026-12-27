#include <Eigen/Dense>
#include <iostream>

// Householder QR 分解与正交性验证
// Householder QR decomposition and orthogonality verification

int main() {
    Eigen::MatrixXd A(3, 2);

    A << 1.0, 1.0,
         1.0, 0.0,
         0.0, 1.0;

    Eigen::HouseholderQR<Eigen::MatrixXd> qr(A);

    Eigen::MatrixXd Q =
        qr.householderQ() *
        Eigen::MatrixXd::Identity(3, 2);

    Eigen::MatrixXd R =
        qr.matrixQR()
          .topLeftCorner(2, 2)
          .template triangularView<Eigen::Upper>();

    std::cout << "Q:\n" << Q << "\n";
    std::cout << "R:\n" << R << "\n";

    std::cout << "Orthogonality error: "
              << (Q.transpose() * Q
                  - Eigen::Matrix2d::Identity()).norm()
              << "\n";

    std::cout << "Reconstruction error: "
              << (A - Q * R).norm()
              << "\n";
}
