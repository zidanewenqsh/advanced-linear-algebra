#include <Eigen/Dense>
#include <iostream>

int main() {
    Eigen::MatrixXd A(3, 2);

    A << 1.0, 0.0,
         1.0, 1.0,
         0.0, 1.0;

    Eigen::VectorXd b(3);
    b << 1.0, 2.0, 2.0;

    // QR least squares
    Eigen::VectorXd x_qr =
        A.colPivHouseholderQr().solve(b);

    // SVD least squares
    Eigen::VectorXd x_svd =
        A.bdcSvd<Eigen::ComputeThinU | Eigen::ComputeThinV>().solve(b);

    std::cout << "QR solution:\n"
              << x_qr << "\n";

    std::cout << "SVD solution:\n"
              << x_svd << "\n";

    std::cout << "QR residual norm: "
              << (A*x_qr - b).norm() << "\n";

    std::cout << "SVD residual norm: "
              << (A*x_svd - b).norm() << "\n";

    return 0;
}
