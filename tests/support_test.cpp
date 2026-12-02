// Copyright (C) 2026 Diego Stéfano Fonseca Ferreira
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gtest/gtest.h>

#include <limits>

#include <Eigen/Dense>

#include "hpolytope-cpp/hpolytope.hpp"
#include "test_helpers.hpp"
#include "test_polytopes.hpp"

namespace {

TEST(HPolytopeSupport, IntervalPositiveDirectionMatchesMpt3) {
  const hpolytope::HPolytope interval = hpolytope::test::MakeInterval();
  const Eigen::VectorXd direction = Eigen::VectorXd::Constant(1, 1.0);

  const double actual_right = interval.supportFunction(direction);

  EXPECT_NEAR(actual_right, 3.0, hpolytope::test::kOracleTolerance);
}

TEST(HPolytopeSupport, IntervalNegativeDirectionMatchesMpt3) {
  const hpolytope::HPolytope interval = hpolytope::test::MakeInterval();
  const Eigen::VectorXd direction = Eigen::VectorXd::Constant(1, -1.0);

  const double actual_left = interval.supportFunction(direction);

  EXPECT_NEAR(actual_left, 2.0, hpolytope::test::kOracleTolerance);
}

TEST(HPolytopeSupport, TranslatedSingletonIsIndependentOfConstraintOrder) {
  Eigen::MatrixXd A(2, 1);
  A << 1.0, -1.0;
  const Eigen::Vector2d b(-4.0, 4.0);
  const Eigen::VectorXd direction = Eigen::VectorXd::Ones(1);

  const hpolytope::HPolytope singleton(A, b);
  const hpolytope::HPolytope reordered(A.colwise().reverse(), b.reverse());

  EXPECT_NEAR(singleton.supportFunction(direction), -4.0,
              hpolytope::test::kOracleTolerance);
  EXPECT_NEAR(reordered.supportFunction(direction), -4.0,
              hpolytope::test::kOracleTolerance);
}

struct SupportCase2D {
  Eigen::Vector2d direction;
  double expected;
};

class RectangleSupportTest : public ::testing::TestWithParam<SupportCase2D> {};

TEST_P(RectangleSupportTest, MatchesMpt3) {
  const auto p = hpolytope::test::MakeP();
  const auto &sample = GetParam();

  const double actual = p.supportFunction(sample.direction);
  EXPECT_NEAR(actual, sample.expected, hpolytope::test::kOracleTolerance);
}

INSTANTIATE_TEST_SUITE_P(
    Mpt3, RectangleSupportTest,
    ::testing::Values(SupportCase2D{Eigen::Vector2d{1.0, 0.0}, 2.0},
                      SupportCase2D{Eigen::Vector2d{-1.0, 0.0}, 1.0},
                      SupportCase2D{Eigen::Vector2d{0.0, 1.0}, 3.0},
                      SupportCase2D{Eigen::Vector2d{0.0, -1.0}, 2.0},
                      SupportCase2D{Eigen::Vector2d{1.0, 2.0}, 8.0},
                      SupportCase2D{Eigen::Vector2d{-2.0, 1.0}, 5.0}));

class DiamondSupportTest : public ::testing::TestWithParam<SupportCase2D> {};

TEST_P(DiamondSupportTest, MatchesMpt3) {
  const hpolytope::HPolytope diamond = hpolytope::test::MakeQ();
  const SupportCase2D &sample = GetParam();

  const double actual = diamond.supportFunction(sample.direction);
  EXPECT_NEAR(actual, sample.expected, hpolytope::test::kOracleTolerance);
}

INSTANTIATE_TEST_SUITE_P(
    Mpt3, DiamondSupportTest,
    ::testing::Values(SupportCase2D{Eigen::Vector2d{1, 1}, 1},
                      SupportCase2D{Eigen::Vector2d{2, -3}, 3},
                      SupportCase2D{Eigen::Vector2d{-4, 0.5}, 4}));

TEST(HPolytopeSupport, RejectsDirectionWithWrongDimension) {
  const hpolytope::HPolytope p = hpolytope::test::MakeP();
  const Eigen::Vector3d wrong_direction(1.0, 0.0, 0.0);

  EXPECT_THROW(p.supportFunction(wrong_direction), std::invalid_argument);
}

TEST(HPolytopeSupport, RejectsNonfiniteDirectionsForCachedAndUncachedSets) {
  const auto uncached = hpolytope::test::MakeP();
  const auto cached = hpolytope::test::MakeP();
  ASSERT_FALSE(cached.generators().empty());
  const hpolytope::HPolytope empty(2);
  const double infinity = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();

  for (double value : {nan, infinity, -infinity}) {
    SCOPED_TRACE(value);
    const Eigen::Vector2d direction(value, 1.0);
    EXPECT_THROW(uncached.supportFunction(direction), std::invalid_argument);
    EXPECT_THROW(cached.supportFunction(direction), std::invalid_argument);
    EXPECT_THROW(empty.supportFunction(direction), std::invalid_argument);
  }
}

TEST(HPolytopeSupport, CachedAndUncachedPathsAgree) {
  hpolytope::HPolytope p = hpolytope::test::MakeP();
  const Eigen::Vector2d direction(1.0, 2.0);

  const double before = p.supportFunction(direction);
  (void)p.generators();
  const double after = p.supportFunction(direction);

  EXPECT_NEAR(before, 8.0, hpolytope::test::kOracleTolerance);
  EXPECT_NEAR(after, 8.0, hpolytope::test::kOracleTolerance);
}

TEST(HPolytopeSupport, IsPositivelyHomogeneousAcrossObjectiveScales) {
  const auto rectangle = hpolytope::test::MakeP();
  const Eigen::Vector2d direction(-2.0, 1.0);
  const double support = rectangle.supportFunction(direction);

  for (double scale :
       {std::numeric_limits<double>::denorm_min(), 1e-12, 2.0, 1e200}) {
    SCOPED_TRACE(scale);

    EXPECT_NEAR(rectangle.supportFunction(scale * direction) / scale, support,
                hpolytope::test::kOracleTolerance);
  }
}

TEST(HPolytopeSupport, HasFiniteSupportAlongTheNormalOfAnUnboundedLine) {
  Eigen::MatrixXd A(2, 2);
  A << 1.0, 3.0, -1.0, -3.0;
  const Eigen::Vector2d b(6.0, -6.0);
  const hpolytope::HPolytope line(A, b);

  EXPECT_NEAR(line.supportFunction(Eigen::Vector2d(1.0, 3.0)), 6.0,
              hpolytope::test::kOracleTolerance);
}

TEST(HPolytopeSupport, EmptySetHasNegativeInfiniteSupportInAnyQueryOrder) {
  const double negative_infinity = -std::numeric_limits<double>::infinity();
  const Eigen::Vector2d free_direction(0.0, 1.0);

  const hpolytope::HPolytope support_first = hpolytope::test::MakeEmpty2D();
  EXPECT_EQ(support_first.supportFunction(free_direction), negative_infinity);
  EXPECT_TRUE(support_first.isEmpty());
  EXPECT_EQ(support_first.supportFunction(Eigen::Vector2d::Zero()),
            negative_infinity);

  const hpolytope::HPolytope emptiness_first = hpolytope::test::MakeEmpty2D();
  ASSERT_TRUE(emptiness_first.isEmpty());
  EXPECT_EQ(emptiness_first.supportFunction(free_direction), negative_infinity);

  const hpolytope::HPolytope generators_first = hpolytope::test::MakeEmpty2D();
  ASSERT_TRUE(generators_first.generators().empty());
  EXPECT_EQ(generators_first.supportFunction(free_direction),
            negative_infinity);
}

TEST(HPolytopeSupport, StripHasFiniteAndInfiniteSupport) {
  Eigen::MatrixXd A(2, 2);
  A << 1.0, 0.0, -1.0, 0.0;
  const Eigen::Vector2d b(2.0, 1.0);
  const hpolytope::HPolytope strip(A, b);

  EXPECT_NEAR(strip.supportFunction(Eigen::Vector2d(1.0, 0.0)), 2.0,
              hpolytope::test::kOracleTolerance);
  EXPECT_EQ(strip.supportFunction(Eigen::Vector2d(0.0, 1.0)),
            std::numeric_limits<double>::infinity());
  EXPECT_EQ(strip.supportFunction(Eigen::Vector2d::Zero()), 0.0);
}

TEST(HPolytopeSupport, RayHasFiniteAndInfiniteSupport) {
  const Eigen::MatrixXd A = Eigen::MatrixXd::Constant(1, 1, -1.0);
  const Eigen::VectorXd b = Eigen::VectorXd::Constant(1, -2.0);
  const hpolytope::HPolytope ray(A, b);

  for (double scale : {std::numeric_limits<double>::denorm_min(), 1e-12, 1.0}) {
    SCOPED_TRACE(scale);

    const Eigen::VectorXd direction = Eigen::VectorXd::Constant(1, scale);
    EXPECT_EQ(ray.supportFunction(direction),
              std::numeric_limits<double>::infinity());
    EXPECT_NEAR(ray.supportFunction(-direction) / scale, -2.0,
                hpolytope::test::kOracleTolerance);
  }

  EXPECT_EQ(ray.supportFunction(Eigen::VectorXd::Zero(1)), 0.0);
}
}; // namespace
