#include <Eigen/Dense>
#include <iostream>
#include <cassert>

// 基变换：新基坐标、向量恢复与线性映射的矩阵表示
// Change of basis: new coordinates, vector recovery, and matrix representation of a linear map

int main() {
    Eigen::Matrix2d P;

    P << 1.0, 1.0,
         1.0, -1.0;

    Eigen::Vector2d v(3.0, 2.0);

    // 使用线性求解器获得新基坐标
    // Solve for coordinates in the new basis
    Eigen::Vector2d coord =
        P.colPivHouseholderQr().solve(v);

    Eigen::Vector2d recovered = P * coord;

    std::cout << "Coordinates:\n"
              << coord << "\n";

    std::cout << "Recovered:\n"
              << recovered << "\n";

    assert((recovered - v).norm() < 1e-12);

    // 线性映射在新基下的表示
    // Matrix representation of a linear map in the new basis
    Eigen::Matrix2d A;
    A << 2.0, 0.0,
         0.0, 3.0;

    Eigen::Matrix2d B =
        P.colPivHouseholderQr().solve(A * P);

    std::cout << "New representation:\n"
              << B << "\n";

    return 0;
}
