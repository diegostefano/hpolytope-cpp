// Copyright (C) 2026 Diego Stéfano Fonseca Ferreira
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <limits>
#include <stdexcept>

#include <Eigen/Dense>

#include "hpolytope-cpp/hpolytope.hpp"
#include "test_helpers.hpp"
#include "test_polytopes.hpp"

namespace {

TEST(HPolytopeLinearMap, MatchesMpt3) {
  const hpolytope::HPolytope p = hpolytope::test::MakeP();
  const Eigen::Matrix2d M = hpolytope::test::MakeM();

  const hpolytope::HPolytope actual = p.linearMap(M);

  Eigen::MatrixXd A(4, 2);
  A << -1, 1, -1, -2, 1, 2, 1, -1;

  Eigen::VectorXd b(4);
  b << 3, 6, 9, 6;

  const hpolytope::HPolytope expected(A, b);

  EXPECT_TRUE(actual == expected);
}

TEST(HPolytopeLinearMap, OperatorMatchesNamedMethod) {
  const hpolytope::HPolytope p = hpolytope::test::MakeP();
  const Eigen::Matrix2d M = hpolytope::test::MakeM();

  EXPECT_TRUE((M * p) == p.linearMap(M));
}

TEST(HPolytopeLinearMap, ProjectsRectangleOntoXAxis) {
  const auto p = hpolytope::test::MakeP();

  Eigen::MatrixXd M(1, 2);
  M << 1, 0;

  const auto actual = p.linearMap(M);

  Eigen::MatrixXd A(2, 1);
  A << 1, -1;

  Eigen::VectorXd b(2);
  b << 2, 1;

  const hpolytope::HPolytope expected(A, b);

  EXPECT_EQ(actual.dimension(), 1);
  EXPECT_TRUE(actual == expected);
}

TEST(HPolytopeLinearMap, MapsRectangleToLineSegment) {
  const auto p = hpolytope::test::MakeP();

  Eigen::Matrix2d M;
  M << 1, 0, 0, 0;

  const auto actual = p.linearMap(M);

  Eigen::MatrixXd A(4, 2);
  A << 1, 0, -1, 0, 0, 1, 0, -1;

  Eigen::VectorXd b(4);
  b << 2, 1, 0, 0;

  const hpolytope::HPolytope expected(A, b);

  EXPECT_EQ(actual.dimension(), 2);
  EXPECT_FALSE(actual.isEmpty());
  EXPECT_TRUE(actual == expected);
}

TEST(HPolytopeLinearMap, EmbedsRectangleInThreeDimensions) {
  const auto p = hpolytope::test::MakeP();

  Eigen::MatrixXd M(3, 2);
  M << 1, 0, 0, 1, 0, 0;

  const auto actual = p.linearMap(M);

  Eigen::MatrixXd A(6, 3);
  A << 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1;

  Eigen::VectorXd b(6);
  b << 2, 1, 3, 2, 0, 0;

  const hpolytope::HPolytope expected(A, b);

  EXPECT_EQ(actual.dimension(), 3);
  EXPECT_FALSE(actual.isEmpty());
  EXPECT_TRUE(actual == expected);
}

TEST(HPolytopeLinearMap, ThinEmbeddingPreservesSupportInInequalities) {
  const auto rectangle = hpolytope::test::MakeP();
  constexpr double width = 1e-8;

  Eigen::MatrixXd M(3, 2);
  M << 1.0, 0.0, 0.0, width, 0.0, 0.0;

  const auto image = rectangle.linearMap(M);

  // Pull back the exported inequalities into coordinates with comparable
  // widths.
  const Eigen::DiagonalMatrix<double, 3> scale(1.0, width, 1.0);
  const auto inequalities =
      hpolytope::HPolytope(image.A() * scale, image.b()).normalized();
  ASSERT_FALSE(inequalities.hasCachedGenerators());

  for (const auto &direction : {Eigen::Vector3d(0.0, 1.0 / width, 0.0),
                                Eigen::Vector3d(1.0, -1.0 / width, 1.0),
                                Eigen::Vector3d(0.0, 0.0, -1.0)}) {
    const double expected =
        rectangle.supportFunction(M.transpose() * direction);

    EXPECT_NEAR(image.supportFunction(direction), expected,
                hpolytope::test::kOracleTolerance);
    EXPECT_NEAR(inequalities.supportFunction(scale * direction), expected,
                hpolytope::test::kOracleTolerance);
  }
}

TEST(HPolytopeLinearMap, TranslatedThinImagePreservesSupportInInequalities) {
  Eigen::MatrixXd A(6, 3);
  A << Eigen::Matrix3d::Identity(), -Eigen::Matrix3d::Identity();

  Eigen::VectorXd b = Eigen::VectorXd::Ones(6);
  b(5) = -1.0;

  const hpolytope::HPolytope rectangle(A, b);

  constexpr double width = 1e-8;
  Eigen::Matrix3d M = Eigen::Matrix3d::Zero();
  M(0, 0) = 1.0;
  M(1, 1) = width;
  M(1, 2) = 3.0;

  const auto image = rectangle.linearMap(M);
  const Eigen::DiagonalMatrix<double, 3> scale(1.0, width, 1.0);
  const Eigen::Vector3d center(0.0, 3.0, 0.0);

  const Eigen::MatrixXd image_A = image.A();
  const auto inequalities =
      hpolytope::HPolytope(image_A * scale, image.b() - image_A * center)
          .normalized();

  for (double sign : {-1.0, 1.0}) {
    const Eigen::Vector3d direction(1.0, sign / width, 0.0);
    const double expected =
        rectangle.supportFunction(M.transpose() * direction);

    EXPECT_NEAR(image.supportFunction(direction), expected, 1e-6);
    EXPECT_NEAR(inequalities.supportFunction(scale * direction),
                expected - direction.dot(center), 1e-6);
  }
}

TEST(HPolytopeLinearMap, NearlySingularImagesPreserveSupportInInequalities) {
  const auto rectangle = hpolytope::test::MakeP();
  for (double width : {1e-12, 1e-16}) {
    SCOPED_TRACE(width);

    Eigen::Matrix2d M;
    M << 1.0, 0.0, 0.0, width;

    const auto image = rectangle.linearMap(M);
    const auto inequalities =
        hpolytope::HPolytope(image.A() * M, image.b()).normalized();

    const Eigen::Vector2d direction(1.0, 1.0 / width);
    const Eigen::Vector2d pulled_direction = M.transpose() * direction;
    const double expected = rectangle.supportFunction(pulled_direction);

    EXPECT_NEAR(image.supportFunction(direction), expected,
                hpolytope::test::kOracleTolerance);
    EXPECT_NEAR(inequalities.supportFunction(pulled_direction), expected,
                hpolytope::test::kOracleTolerance);
  }
}

TEST(HPolytopeLinearMap, ExpandedCoordinateHasFiniteSupportFromInequalities) {
  const auto rectangle = hpolytope::test::MakeP();

  Eigen::MatrixXd M(3, 2);
  M << 1.0, 0.0, 0.0, 1e8, 0.0, 0.0;

  const auto image = rectangle.linearMap(M);
  const hpolytope::HPolytope inequalities(image.A(), image.b());

  const Eigen::Vector3d direction(0.0, 1e-8, 0.0);

  EXPECT_NEAR(inequalities.supportFunction(direction),
              rectangle.supportFunction(M.transpose() * direction),
              hpolytope::test::kOracleTolerance);
}

TEST(HPolytopeLinearMap, ZeroMapProducesSingleton) {
  const auto p = hpolytope::test::MakeP();
  const Eigen::Matrix2d M = Eigen::Matrix2d::Zero();

  const auto actual = p.linearMap(M);

  Eigen::MatrixXd A(4, 2);
  A << 1, 0, -1, 0, 0, 1, 0, -1;

  const Eigen::VectorXd b = Eigen::VectorXd::Zero(4);
  const hpolytope::HPolytope expected(A, b);

  EXPECT_EQ(actual.dimension(), 2);
  EXPECT_FALSE(actual.isEmpty());
  EXPECT_TRUE(actual == expected);
  EXPECT_TRUE(actual.contains(Eigen::Vector2d(0, 0)));
  EXPECT_FALSE(actual.contains(Eigen::Vector2d(1, 0)));
}

TEST(HPolytopeLinearMap, MapsEmptySetToEmptySetInOutputDimension) {
  const hpolytope::HPolytope p(2);

  Eigen::MatrixXd M(3, 2);
  M << 1, 0, 0, 1, 0, 0;

  const auto actual = p.linearMap(M);

  const hpolytope::HPolytope expected(3);

  EXPECT_EQ(actual.dimension(), 3);
  EXPECT_TRUE(actual.isEmpty());
  EXPECT_TRUE(actual == expected);
}

TEST(HPolytopeLinearMap, RejectsIncompatibleInputDimension) {
  const auto p = hpolytope::test::MakeP();

  const Eigen::MatrixXd M = Eigen::MatrixXd::Zero(2, 3);

  EXPECT_THROW(p.linearMap(M), std::invalid_argument);
}

TEST(HPolytopeLinearMap, RejectsZeroDimensionalAmbientSpaces) {
  const hpolytope::HPolytope point(Eigen::MatrixXd(0, 0), Eigen::VectorXd(0));
  const hpolytope::HPolytope empty(2);

  const auto rectangle = hpolytope::test::MakeP();
  const Eigen::MatrixXd zero_to_zero(0, 0);
  const Eigen::MatrixXd zero_to_plane(2, 0);
  const Eigen::MatrixXd plane_to_zero(0, 2);

  EXPECT_THROW(point.linearMap(zero_to_zero), std::invalid_argument);
  EXPECT_THROW(point.linearMap(zero_to_plane), std::invalid_argument);
  EXPECT_THROW(rectangle.linearMap(plane_to_zero), std::invalid_argument);
  EXPECT_THROW(empty.linearMap(plane_to_zero), std::invalid_argument);
  EXPECT_THROW(plane_to_zero * rectangle, std::invalid_argument);
}

TEST(HPolytopeLinearMap, RejectsOverflowedVertexCoordinates) {
  const auto p = hpolytope::test::MakeP();
  Eigen::MatrixXd M(1, 2);
  M << std::numeric_limits<double>::max(), 0.0;

  EXPECT_THROW(p.linearMap(M), std::invalid_argument);
}

TEST(HPolytopePreImage, MatchesMpt3) {
  const hpolytope::HPolytope p = hpolytope::test::MakeP();
  const Eigen::Matrix2d M = hpolytope::test::MakeM();

  const hpolytope::HPolytope actual = p.preImage(M);

  Eigen::MatrixXd A(4, 2);
  A << 2, 1, -2, -1, -1, 1, 1, -1;

  Eigen::VectorXd b(4);
  b << 2, 1, 3, 2;

  const hpolytope::HPolytope expected(A, b);

  EXPECT_TRUE(actual == expected);
}

TEST(HPolytopePreImage, RejectsIncompatibleOutputDimension) {
  const hpolytope::HPolytope p = hpolytope::test::MakeP();
  const Eigen::MatrixXd wrong = Eigen::MatrixXd::Zero(3, 2);

  EXPECT_THROW(p.preImage(wrong), std::invalid_argument);
}

TEST(HPolytopePreImage, RejectsZeroDimensionalAmbientSpaces) {
  const hpolytope::HPolytope point(Eigen::MatrixXd(0, 0), Eigen::VectorXd(0));

  const auto rectangle = hpolytope::test::MakeP();
  const Eigen::MatrixXd zero_to_zero(0, 0);
  const Eigen::MatrixXd zero_to_plane(2, 0);
  const Eigen::MatrixXd plane_to_zero(0, 2);

  EXPECT_THROW(point.preImage(zero_to_zero), std::invalid_argument);
  EXPECT_THROW(point.preImage(plane_to_zero), std::invalid_argument);
  EXPECT_THROW(rectangle.preImage(zero_to_plane), std::invalid_argument);
}

TEST(HPolytopeOperators, PointContainmentOperatorMatchesMethod) {
  const hpolytope::HPolytope p = hpolytope::test::MakeP();
  const Eigen::Vector2d point(0.0, 0.0);

  EXPECT_EQ(p >= point, p.contains(point));
}

} // namespace
