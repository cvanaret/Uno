// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_BLASMATRIX_H
#define UNO_BLASMATRIX_H

#include "Vector.hpp"
#include "linear_algebra/BLAS.hpp"
#include "linear_algebra/LAPACK.hpp"
#include "View.hpp"
#include "symbolic/Inverse.hpp"
#include "symbolic/Multiplication.hpp"
#include "symbolic/Sum.hpp"
#include "symbolic/Transpose.hpp"
#include "symbolic/Triangular.hpp"
#include "tools/Logger.hpp"
#include "tools/Exceptions.hpp"

namespace uno {
   template <typename T>
   class BLASMatrix {
   public:
      using value_type = T;

      BLASMatrix(size_t number_rows, size_t number_columns, size_t leading_dimension);
      BLASMatrix(const BLASMatrix&) = default;
      virtual ~BLASMatrix() = default;

      // copy an existing matrix into this object
      BLASMatrix<T>& operator=(const BLASMatrix& other);

      // specialized operator= for C := beta * C + A*Bᵀ
      template <typename Matrix1, typename Matrix2, typename Matrix3>
      BLASMatrix& operator=(Sum<ScalarMultiple<Matrix1>, Multiplication<Matrix2, Transpose<Matrix3>>>&& expression);

      // specialized operator= for C += Aᵀ*B
      template <typename Matrix1, typename Matrix2>
      BLASMatrix<T>& operator+=(Multiplication<Transpose<Matrix1>, Matrix2>&& expression);

      // specialized operator= for rank-k initialization C := A Aᵀ
      template <typename Matrix>
      BLASMatrix& operator=(Multiplication<Matrix, Transpose<Matrix>>&& expression);

      // specialized operator= for rank-k initialization C := alpha Aᵀ A
      template <typename Matrix>
      BLASMatrix<T>& operator=(ScalarMultiple<Multiplication<Transpose<Matrix>, Matrix>>&& expression);

      // specialized operator+= for rank-k update C += alpha Aᵀ A
      template <typename Matrix>
      BLASMatrix& operator+=(ScalarMultiple<Multiplication<Transpose<Matrix>, Matrix>>&& expression);

      // specialized operator= for B := B L⁻ᵀ with unit lower triangular L
      template <typename Matrix>
      BLASMatrix<T>& operator*=(Transpose<Inverse<LowerUnitTriangular<Matrix>>>&& expression);

      // specialized operator= for B := B L⁻ᵀ with lower triangular L
      template <typename Matrix>
      BLASMatrix& operator*=(Transpose<Inverse<LowerTriangular<Matrix>>>&& expression);

      [[nodiscard]] bool compute_cholesky_factorization();
      [[nodiscard]] std::pair<bool, std::vector<int>> compute_bunch_kaufman_factorization();

      [[nodiscard]] virtual T* data() = 0;
      [[nodiscard]] virtual const T* data() const = 0;

      const size_t number_rows, number_columns, leading_dimension;
   };

   template <typename T>
   BLASMatrix<T>::BLASMatrix(size_t number_rows, size_t number_columns, size_t leading_dimension):
         number_rows(number_rows), number_columns(number_columns), leading_dimension(leading_dimension) {
   }

   // copy an existing matrix into this object. Careful, there may be padding
   template <typename T>
   BLASMatrix<T>& BLASMatrix<T>::operator=(const BLASMatrix& other) {
      if (other.number_rows != this->number_rows || other.number_columns != this->number_columns) {
         throw InvalidArgument("Dimension mismatch in BLASMatrix::operator=(const BLASMatrix&)");
      }
      // copy each column
      for (size_t column_index = 0; column_index < this->number_columns; ++column_index) {
         blas1::copy(this->number_rows, other.data() + column_index * other.leading_dimension,
            this->data() + column_index * this->leading_dimension);
      }
      return *this;
   }

   // specialized operator= for C := beta * C + A*Bᵀ
   // use different matrix types in case one of them has a different type (e.g., submatrix)
   template <typename T>
   template <typename Matrix1, typename Matrix2, typename Matrix3>
   BLASMatrix<T>& BLASMatrix<T>::operator=(Sum<ScalarMultiple<Matrix1>, Multiplication<Matrix2,
         Transpose<Matrix3>>>&& expression) {
      const T beta = expression.get_left().get_factor();
      const auto& C = expression.get_left().get_expression();
      const auto& A = expression.get_right().get_left();
      const auto& B = expression.get_right().get_right().get_matrix();
      // check that "this" is indeed on the left side of the sum
      if (&C != this) {
         throw std::runtime_error("BLASMatrix::operator= is not defined when C != this");
      }
      if (this->number_rows != A.number_rows || this->number_columns != B.number_rows) {
         throw std::runtime_error("Dimension mismatch in BLASMatrix::operator=(Sum)");
      }
      blas3::matrix_matrix_product('N', 'T', A.number_rows, A.number_columns, B.number_rows, B.number_columns,
         this->number_rows, this->number_columns, 1., A.data(), A.leading_dimension, B.data(), B.leading_dimension, beta,
         this->data(), this->leading_dimension);
      return *this;
   }

   // specialized operator= for C += Aᵀ*B
   // use different matrix types in case one of them has a different type (e.g., submatrix)
   template <typename T>
   template <typename Matrix1, typename Matrix2>
   BLASMatrix<T>& BLASMatrix<T>::operator+=(Multiplication<Transpose<Matrix1>, Matrix2>&& expression) {
      const auto& A = expression.get_left().get_matrix();
      const auto& B = expression.get_right();
      if (A.number_rows != B.number_rows) {
         throw std::runtime_error("Dimension mismatch in BLASMatrix::operator+=(Multiplication)");
      }
      blas3::matrix_matrix_product('T', 'N', A.number_rows, A.number_columns, B.number_rows, B.number_columns,
         this->number_rows, this->number_columns, 1., A.data(), A.leading_dimension, B.data(), B.leading_dimension, 1.,
         this->data(), this->leading_dimension);
      return *this;
   }

   // specialized operator= for rank-k update C := A Aᵀ
   template <typename T>
   template <typename Matrix>
   BLASMatrix<T>& BLASMatrix<T>::operator=(Multiplication<Matrix, Transpose<Matrix>>&& expression) {
      if (this->number_rows != this->number_columns) {
         throw InvalidArgument("The matrix is not square");
      }
      // decode expression as alpha A Bᵀ
      const auto& A = expression.get_left();
      const auto& B = expression.get_right().get_matrix();
      const size_t correction_rank = A.number_columns;
      DEBUG << "Performing rank " << correction_rank << " update\n";
      // check that A and B are the same object
      if (&A != &B) {
         throw std::runtime_error("BLASMatrix::operator=: rank-k update called on two different correction matrices");
      }
      blas3::symmetric_rank_k_update('L', 'N', this->number_rows, A.number_rows, A.number_columns, 1., A.data(),
         A.leading_dimension, 0., this->data(), this->leading_dimension);
      return *this;
   }

   // specialized operator= for rank-k initialization C := alpha Aᵀ A
   template <typename T>
   template <typename Matrix>
   BLASMatrix<T>& BLASMatrix<T>::operator=(ScalarMultiple<Multiplication<Transpose<Matrix>, Matrix>>&& expression) {
      if (this->number_rows != this->number_columns) {
         throw InvalidArgument("The matrix is not square");
      }
      // decode expression as alpha Aᵀ B
      const T alpha = expression.get_factor();
      const auto& A = expression.get_expression().get_left().get_matrix();
      const auto& B = expression.get_expression().get_right();
      const size_t correction_rank = A.number_columns;
      DEBUG << "Performing rank " << correction_rank << " update\n";
      // check that A and B are the same object
      if (&A != &B) {
         throw std::runtime_error("BLASMatrix::operator=: rank-k update called on two different correction matrices");
      }
      blas3::symmetric_rank_k_update('L', 'T', this->number_rows, A.number_rows, A.number_columns, alpha, A.data(),
         A.leading_dimension, 0., this->data(), this->leading_dimension);
      return *this;
   }

   // specialized operator+= for rank-k update C += alpha Aᵀ A
   template <typename T>
   template <typename Matrix>
   BLASMatrix<T>& BLASMatrix<T>::operator+=(ScalarMultiple<Multiplication<Transpose<Matrix>, Matrix>>&& expression) {
      if (this->number_rows != this->number_columns) {
         throw InvalidArgument("The matrix is not square");
      }
      // decode expression as alpha Aᵀ B
      const T alpha = expression.get_factor();
      const auto& A = expression.get_expression().get_left().get_matrix();
      const auto& B = expression.get_expression().get_right();
      const size_t correction_rank = A.number_columns;
      DEBUG << "Performing rank " << correction_rank << " update\n";
      // check that A and B are the same object
      if (&A != &B) {
         throw std::runtime_error("BLASMatrix::operator+=: rank-k update called on two different correction matrices");
      }
      blas3::symmetric_rank_k_update('L', 'T', this->number_rows, A.number_rows, A.number_columns, alpha, A.data(),
         A.leading_dimension, 1., this->data(), this->leading_dimension);
      return *this;
   }

   // specialized operator= for B *= L⁻ᵀ with *unit* lower triangular  (solve X Lᵀ := B and overwrite B with X)
   template <typename T>
   template <typename Matrix>
   BLASMatrix<T>& BLASMatrix<T>::operator*=(Transpose<Inverse<LowerUnitTriangular<Matrix>>>&& expression) {
      const auto& L = expression.get_matrix().get_matrix().get_matrix();
      if (this->number_columns != L.number_columns) {
         throw std::runtime_error("Dimension mismatch in BLASMatrix::operator*=");
      }
      blas3::triangular_back_solve('R', 'L', 'T', 'U' /* unit */, this->number_rows, this->number_columns, 1., L.data(),
         L.leading_dimension, this->data(), this->leading_dimension);
      return *this;
   }

   // specialized operator*= for B *= L⁻ᵀ with L lower triangular (solve X Lᵀ := B and overwrite B with X)
   template <typename T>
   template <typename Matrix>
   BLASMatrix<T>& BLASMatrix<T>::operator*=(Transpose<Inverse<LowerTriangular<Matrix>>>&& expression) {
      const auto& L = expression.get_matrix().get_matrix().get_matrix();
      if (this->number_columns != L.number_columns) {
         throw std::runtime_error("Dimension mismatch in BLASMatrix::operator*=");
      }
      blas3::triangular_back_solve('R', 'L', 'T', 'N' /* non-unit */, this->number_rows, this->number_columns, 1., L.data(),
         L.leading_dimension, this->data(), this->leading_dimension);
      return *this;
   }

   template <typename T>
   bool BLASMatrix<T>::compute_cholesky_factorization() {
      return lapack::cholesky_factorization('L', this->number_rows, this->data(), this->leading_dimension);
   }

   template <typename T>
   std::pair<bool, std::vector<int>> BLASMatrix<T>::compute_bunch_kaufman_factorization() {
      return lapack::bunch_kaufman_factorization('L', this->number_rows, this->data(), this->leading_dimension);
   }

   template <typename T>
   bool solve_bunch_kaufman(const BLASMatrix<T>& matrix, const Vector<double>& rhs, Vector<double>& result,
         const std::vector<int>& ipiv) {
      // copy the RHS into the result
      result = rhs;
      // solve A X = B
      return lapack::bunch_kaufman_solve('L', matrix.number_rows, matrix.data(), matrix.leading_dimension, ipiv.data(),
         result.data());
   }
} // namespace

#endif // UNO_BLASMATRIX_H