// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_COMPENSATEDSUM_H
#define UNO_COMPENSATEDSUM_H

#include <cmath>

namespace uno {
   // Neumaier summation: retain the correction until every term, including the right-hand side, has been added.
   // This also works when a model reader restricts x87 arithmetic to double precision.
   inline void compensated_add(double& sum, double& correction, double term) {
      const double next = sum + term;
      if (std::isfinite(next)) {
         correction += (std::abs(sum) < std::abs(term)) ? (term - next) + sum : (sum - next) + term;
      }
      else {
         correction = 0.;
      }
      sum = next;
   }

   // FMA recovers the product's rounding error before cancellation can hide it in the accumulated sum.
   inline void compensated_add_product(double& sum, double& correction, double left, double right) {
      const double product = left * right;
      compensated_add(sum, correction, product);
      if (std::isfinite(product)) {
         compensated_add(sum, correction, std::fma(left, right, -product));
      }
   }
} // namespace

#endif // UNO_COMPENSATEDSUM_H
