// 奇异值与数值秩的稳定性实验
// Stability experiment on singular values and numerical rank

#include <Eigen/Dense>
#include <iostream>

int main() {
    Eigen::Matrix2d A;
    A << 1.0, 1.0,
         1.0, 1.0 + 1e-8;

    Eigen::JacobiSVD<Eigen::Matrix2d> svd(A);

    std::cout << "Singular values:\n"
              << svd.singularValues() << "\n";

    std::cout << "Numerical rank: "
              << svd.rank() << "\n";
}
