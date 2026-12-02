// Copyright (C) 2026 Diego Stéfano Fonseca Ferreira
// SPDX-License-Identifier: GPL-3.0-or-later

#include "adapter.hpp"

#include "runtime.hpp"

#include <algorithm>
#include <numeric>
#include <stdexcept>

namespace hpolytope::cddlib {

MatrixOwner makeCddMatrix(const Eigen::MatrixXd &A, const Eigen::VectorXd &b) {
  if (A.rows() != b.size()) {
    throw std::invalid_argument("Invalid input inequalities!");
  }

  if (!A.allFinite() || !b.allFinite()) {
    throw std::invalid_argument(
        "Constraint coefficients and bounds must be finite.");
  }

  ensureCddlibInitialized();

  MatrixOwner cdd_matrix =
      MatrixOwner(dd_CreateMatrix(static_cast<dd_rowrange>(A.rows()),
                                  static_cast<dd_rowrange>(A.cols() + 1)));

  cdd_matrix->numbtype = dd_Real;
  cdd_matrix->representation = dd_Inequality;
  set_emptyset(cdd_matrix->linset);

  for (dd_rowrange row = 0; row < cdd_matrix->rowsize; row++) {
    Eigen::Index eig_row = static_cast<Eigen::Index>(row);
    dd_set_d(cdd_matrix->matrix[row][0], b(eig_row));

    for (dd_colrange col = 1; col < cdd_matrix->colsize; col++) {
      Eigen::Index eig_col = static_cast<Eigen::Index>(col - 1);
      dd_set_d(cdd_matrix->matrix[row][col], -A(eig_row, eig_col));
    }
  }

  return cdd_matrix;
}

PolyhedraOwner eigenInequalitiesToCddPoly(const Eigen::MatrixXd &A,
                                          const Eigen::VectorXd &b) {
  if (A.rows() != b.size()) {
    throw std::invalid_argument("Invalid input inequalities!");
  }

  ensureCddlibInitialized();

  MatrixOwner cdd_matrix = makeCddMatrix(A, b);

  dd_ErrorType err;
  PolyhedraOwner output =
      PolyhedraOwner(dd_DDMatrix2Poly(cdd_matrix.get(), &err));

  if (err != dd_NoError) {
    std::stringstream ss;
    ss << "cddlib error(" << err
       << "): error creating polytope from inequalities!";
    throw std::runtime_error(ss.str());
  }
  return output;
}

std::pair<Eigen::MatrixXd, Eigen::VectorXd>
cddMatrixToEigenInequalities(const MatrixOwner inequality_matrix) {
  const dd_rowrange rows = inequality_matrix->rowsize;
  const dd_colrange cols = inequality_matrix->colsize;

  size_t equality_count = 0;
  for (dd_rowrange row = 0; row < rows; ++row) {
    equality_count += set_member(row + 1, inequality_matrix->linset) != 0;
  }

  const Eigen::Index eig_rows =
      static_cast<Eigen::Index>(rows + equality_count);
  const Eigen::Index eig_cols = static_cast<Eigen::Index>(cols - 1);

  Eigen::MatrixXd A;
  A.resize(eig_rows, eig_cols);

  Eigen::VectorXd b;
  b.resize(eig_rows);

  Eigen::Index output_row = 0;
  for (dd_rowrange row = 0; row < rows; row++) {
    const bool is_equality = set_member(row + 1, inequality_matrix->linset);

    b(output_row) = dd_get_d(inequality_matrix->matrix[row][0]);

    for (dd_colrange col = 1; col < cols; col++) {
      const Eigen::Index eig_col = static_cast<Eigen::Index>(col - 1);
      A(output_row, eig_col) = -dd_get_d(inequality_matrix->matrix[row][col]);
    }

    ++output_row;

    if (is_equality) {
      b(output_row) = -b(output_row - 1);
      A.row(output_row) = -A.row(output_row - 1);
      ++output_row;
    }
  }

  return {A, b};
}

/*
 * Condition the generators using the affine coordinate change
 *
 *   z = S^{-1}(x - c)
 *
 * where c is the bounding-box center and S is a diagonal
 * matrix containing the coordinate half-widths.
 *
 * After computing A_z * z <= b_z using cddlib, recover
 * the original H-representation:
 *
 *   A_x = A_z * S^{-1}
 *   b_x = b_z + A_x * c
 *
 * Constant coordinates use a scale of one.
 */
std::pair<Eigen::MatrixXd, Eigen::VectorXd>
inequalitiesFromVertices(const std::vector<Eigen::VectorXd> &vertices) {
  if (vertices.size() == 0) {
    throw std::invalid_argument("Input vertices set cannot be empty!");
  }

  const Eigen::Index vertex_dim = vertices.front().size();

#ifndef GMPRATIONAL
  Eigen::VectorXd lower = vertices.front();
  Eigen::VectorXd upper = lower;
#endif

  for (const Eigen::VectorXd &vertex : vertices) {
    if (vertex_dim != vertex.size()) {
      throw std::invalid_argument("Inconsistent vertex dimensions!");
    }

    if (!vertex.allFinite()) {
      throw std::invalid_argument("Vertex coordinates must be finite.");
    }
#ifndef GMPRATIONAL
    lower = lower.cwiseMin(vertex);
    upper = upper.cwiseMax(vertex);
#endif
  }

#ifndef GMPRATIONAL
  // Center and scale each coordinate by its spread before hull conversion.
  Eigen::VectorXd center(vertex_dim);
  Eigen::VectorXd scale(vertex_dim);

  for (Eigen::Index col = 0; col < vertex_dim; ++col) {
    center(col) = std::midpoint(lower(col), upper(col));

    const double radius =
        std::max(center(col) - lower(col), upper(col) - center(col));

    scale(col) = radius > 0.0 ? radius : 1.0;
  }
#endif

  ensureCddlibInitialized();

  MatrixOwner cdd_matrix =
      MatrixOwner(dd_CreateMatrix(static_cast<dd_rowrange>(vertices.size()),
                                  static_cast<dd_rowrange>(vertex_dim + 1)));

  cdd_matrix->numbtype = dd_Real;
  cdd_matrix->representation = dd_Generator;
  set_emptyset(cdd_matrix->linset);

  for (dd_rowrange row = 0; row < cdd_matrix->rowsize; row++) {
    Eigen::Index eig_row = static_cast<Eigen::Index>(row);
    dd_set_d(cdd_matrix->matrix[row][0], 1.0);

    const Eigen::VectorXd &vertex = vertices[static_cast<size_t>(row)];
    for (dd_colrange col = 1; col < cdd_matrix->colsize; col++) {
      Eigen::Index eig_col = static_cast<Eigen::Index>(col - 1);
      double coordinate = vertex[eig_col];
#ifndef GMPRATIONAL
      coordinate = (coordinate - center(eig_col)) / scale(eig_col);
#endif
      dd_set_d(cdd_matrix->matrix[row][col], coordinate);
    }
  }

  dd_ErrorType err;
  PolyhedraOwner poly =
      PolyhedraOwner(dd_DDMatrix2Poly(cdd_matrix.get(), &err));

  if (err != dd_NoError) {
    std::stringstream ss;
    ss << "cddlib error(" << err << "): error creating polytope from vertices!";
    throw std::runtime_error(ss.str());
  }

  cdd_matrix.reset();

  MatrixOwner inequality_matrix = MatrixOwner(dd_CopyInequalities(poly.get()));
  auto [A, b] = cddMatrixToEigenInequalities(std::move(inequality_matrix));

#ifndef GMPRATIONAL
  A.array().rowwise() /= scale.transpose().array();

  // Keep small normals from expanded coordinates visible to floating-point LPs.
  for (Eigen::Index row = 0; row < A.rows(); ++row) {
    const double magnitude = A.row(row).lpNorm<Eigen::Infinity>();

    if (magnitude > 0.0 && magnitude < 1.0) {
      A.row(row) /= magnitude;
      b(row) /= magnitude;
    }
  }

  b.noalias() += A * center;
#endif

  if (!A.allFinite() || !b.allFinite()) {
    throw std::overflow_error(
        "Hull conversion produced nonfinite inequalities.");
  }

  return {std::move(A), std::move(b)};
}

std::vector<Eigen::VectorXd>
verticesFromInequalities(const Eigen::MatrixXd &A, const Eigen::VectorXd &b) {
  ensureCddlibInitialized();

  PolyhedraOwner poly = eigenInequalitiesToCddPoly(A, b);

  MatrixOwner generators = MatrixOwner(dd_CopyGenerators(poly.get()));

  const dd_rowrange rows = generators->rowsize;
  const dd_colrange cols = generators->colsize;

  std::vector<Eigen::VectorXd> vertices(static_cast<size_t>(rows));
  for (dd_rowrange row = 0; row < rows; row++) {
    const double type = dd_get_d(generators->matrix[row][0]);
    if (type == 0.0) {
      throw std::runtime_error("This operation currently supports bounded "
                               "H-polytopes only (input has rays).");
    }

    Eigen::VectorXd &vertex = vertices[static_cast<size_t>(row)];
    vertex.resize(static_cast<Eigen::Index>(cols - 1));

    for (dd_colrange col = 1; col < cols; col++) {
      const Eigen::Index eig_col = static_cast<Eigen::Index>(col - 1);
      vertex(eig_col) = dd_get_d(generators->matrix[row][col]);
    }
  }

  return vertices;
}

std::pair<Eigen::MatrixXd, Eigen::VectorXd>
canonicalizeInequalities(const Eigen::MatrixXd &A, const Eigen::VectorXd &b) {
  if (A.rows() != b.size()) {
    throw std::invalid_argument("Invalid input inequalities!");
  }

  ensureCddlibInitialized();

  MatrixOwner cdd_matrix = makeCddMatrix(A, b);

  dd_MatrixPtr raw_matrix = cdd_matrix.release();
  dd_rowset implicit_linearity_rows = nullptr;
  dd_rowset redundant_rows = nullptr;
  dd_rowindex new_positions = nullptr;
  dd_ErrorType err;
  dd_MatrixCanonicalize(&raw_matrix, &implicit_linearity_rows, &redundant_rows,
                        &new_positions, &err);

  cdd_matrix = MatrixOwner(raw_matrix);

  if (implicit_linearity_rows != nullptr) {
    set_free(implicit_linearity_rows);
  }

  if (redundant_rows != nullptr) {
    set_free(redundant_rows);
  }

  if (new_positions != nullptr) {
    std::free(new_positions);
  }

  if (err != dd_NoError) {
    std::stringstream ss;
    ss << "cddlib error(" << err
       << "): error creating canonicalized matrix from inequalities!";
    throw std::runtime_error(ss.str());
  }

  return cddMatrixToEigenInequalities(std::move(cdd_matrix));
}

} // namespace hpolytope::cddlib
