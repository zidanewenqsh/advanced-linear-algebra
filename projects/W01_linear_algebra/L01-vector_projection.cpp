#include <Eigen/Dense>
#include <iostream>
#include <cassert>
#include <cmath>

int main() {
    Eigen::Vector2d a(3.0, 4.0);
    Eigen::Vector2d b(2.0, 0.0);

    Eigen::Vector2d p =
        (a.dot(b) / b.squaredNorm()) * b;

    Eigen::Vector2d r = a - p;

    std::cout << "projection: "
              << p.transpose() << '\n';

    std::cout << "residual: "
              << r.transpose() << '\n';

    assert(std::abs(b.dot(r)) < 1e-12);
}
