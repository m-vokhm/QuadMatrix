/*

 Copyright 2021-2023 M.Vokhmentsev

 Licensed under the Apache License, Version 2.0 (the "License");
 you may not use this file except in compliance with the License.
 You may obtain a copy of the License at

     http://www.apache.org/licenses/LICENSE-2.0

 Unless required by applicable law or agreed to in writing, software
 distributed under the License is distributed on an "AS IS" BASIS,
 WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 See the License for the specific language governing permissions and
 limitations under the License.

*/

package com.mvohm.quadmatrix;

import com.mvohm.quadmatrix.Matrix.ErrorCodes;
import com.mvohm.quadruple.QuadMath;
import com.mvohm.quadruple.Quadruple;

import static com.mvohm.quadmatrix.Util.*;



class QuadrupleMatrixSolver extends MatrixSolver {

  // TODO_for_next_release 2023-05-27 11:10:12 Reorder methods accordingly with their usage

  enum SolutionMethod {NONE, CHOLESKY, LU};

  private final int size;
  private final Quadruple[][] matrix;  // Original matrix
  private Quadruple[] vector;          // Original vector, used for refinement

  private SolutionMethod lastSolvedWith = SolutionMethod.NONE;
  private ErrorCodes errorCode = ErrorCodes.OK;

  private Quadruple[][] luDecomposition;
  private boolean luDecompositionError;

  private Quadruple[][] choleskyDecomposition;
  private boolean choleskyDecompositionError;

  private int[] pivot;              // filled by decomposeLU(), used by solveLU()
  private Quadruple[] rowScales;
  private Quadruple[] solution;

  private Quadruple[][] inversion = null;

  private int detSignCorrection = 1;            // To correct the determinant sign in case of swapping rows while pivoting
  private Quadruple determinant = Quadruple.nan();      // Unless already computed
  private Quadruple norm;




  QuadrupleMatrixSolver(Quadruple[][] matrix, boolean needToScale) {
    this.size = matrix.length;
    this.matrix = matrix;
    this.needToScale = needToScale;
  }



  /* *******************************************************************************
  /***** Solutions with respect of vectors *****************************************
  /*********************************************************************************/

  /**
   * Solves a system formed by the matrix and the given vector
   * using LU-decomposition
   * @param vector
   * @return the solution
   */
  Quadruple[] solveLU(Quadruple[] vector) {
    this.vector = deepCopyOf(vector);
    solution = solveLUInternally(vector);
    lastSolvedWith = SolutionMethod.LU;
    return solution.clone();                  // To protect the internally stored solutions for possible subsequent retrievals
  }

  Quadruple[] solveLUAccurately(Quadruple[] vector) {
    this.vector = deepCopyOf(vector);
    solution = solveLUInternally(vector);
    lastSolvedWith = SolutionMethod.LU;
    refine();
    return solution.clone();
  }

  Quadruple[] solveCholesky(Quadruple[] vector) {
    this.vector = deepCopyOf(vector);
    solution = solveCholeskyInternally(vector);
    lastSolvedWith = SolutionMethod.CHOLESKY;
    return solution.clone();                  // To protect the internally stored solutions for possible subsequent retrievals
  }

  Quadruple[] solveCholeskyAccurately(Quadruple[] vector) {
    this.vector = deepCopyOf(vector);
    solution = solveCholeskyInternally(vector);
    lastSolvedWith = SolutionMethod.CHOLESKY;
    refine();
    return solution.clone();
  }

  Quadruple[] getSolution() {
    return solution;
  }

  String errorCode() {
    return errorCode.toString();
  }

  /* ********************************************************************************
  /*** Solutions with respect of matrices *******************************************
  /* ********************************************************************************/

  /** Attention -- spoils the matrixB, but returns a newly-created array */
  Quadruple[][] solve(Quadruple[][] matrixB) {
    if (luDecompositionError)
      throwNonInvertibleError();

    if (luDecomposition == null) { // The very first invocation.
      scaleAndDecompose();
    }

    // Copy right hand side with pivoting and scaling
    final Quadruple[][] matrixX = scaleAndPermute(matrixB, pivot); // Spoils matrixB, and returns a new array
    // The columns of X are independent of each other
    Parallel.forEachRange(size, 0, size, (from, to) -> solveColumns(matrixX, from, to));
    return matrixX;
  }

  /** Solves {@code L * U * X = Y} for the columns of X from {@code from} (inclusive) to {@code to} (exclusive) */
  private void solveColumns(Quadruple[][] matrixX, int from, int to) {
    final Quadruple product = new Quadruple();
    // Solve L*Y = B(piv,:)
    for (int k = 0; k < size; k++) {
      for (int i = k + 1; i < size; i++) {
        for (int j = from; j < to; j++) {
          matrixX[i][j].subtract(product.assign(matrixX[k][j]).multiply(luDecomposition[i][k]));
        }
      }
    }

    // Solve U * X = Y;
    for (int k = size - 1; k >= 0; k--) {
      for (int j = from; j < to; j++) {
        matrixX[k][j].divide(luDecomposition[k][k]);
      }
      for (int i = 0; i < k; i++) {
        for (int j = from; j < to; j++) {
          matrixX[i][j].subtract(product.assign(matrixX[k][j]).multiply(luDecomposition[i][k]));
        }
      }
    }
  }

  /* ********************************************************************************
  /*** Inverse **********************************************************************
  /* ********************************************************************************/

  Quadruple[][] inverse() {
    if (inversion == null)
      inversion = solve(unityMatrix());
    return inversion;
  }

  Quadruple[][] inverseAccurately() {
    return solveAccurately(unityMatrix());
  }

  /**
   * Creates a new two-dimentional double array and fills it with the transposition of the source array
   * @param matrix
   * @return
   */
  Quadruple[][] transpose(Quadruple[][] matrix) {
    final int size = matrix.length;
    final Quadruple[][] result = new Quadruple[size][size];
    for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
        result[i][j] = new Quadruple(matrix[j][i]);
      }
    }
    return result;
  }

  Quadruple[][] unityMatrix() {
    final Quadruple[][] result = new Quadruple[size][size];
    for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
        result[i][j] = new Quadruple();
      }
      result[i][i] = Quadruple.one();
    }
    return result;
  }

  /* *******************************************************************************
  /* **** Multiplications **********************************************************
  /*********************************************************************************/


  Quadruple[][] multiply(Quadruple[][] factor) {
    // The columns of the factor become rows, so that the inner loop goes along two arrays, with fewer cache misses
    final Quadruple[][] transposed = transpose(factor);
    final Quadruple[][] product = new Quadruple[size][size];
    Parallel.forEachRange(size, 0, size, (from, to) -> {
      final Quadruple[] prodVector = new Quadruple[size];
      for (int i = from; i < to; i++) {
        for (int j = 0; j < size; j++) {
          for (int k = 0; k < size; k++) {
            prodVector[k] = Quadruple.multiply(matrix[i][k], transposed[j][k]);
          }
          product[i][j] = sumOfVector(prodVector);
        }
      }
    });
    return product;
  }

  Quadruple[] multiply(Quadruple[] factor) {
    final int size = factor.length;
    final Quadruple[] product = new Quadruple[size];
    for (int i = 0; i < size; i++) {
      final Quadruple[] rowProduct = multiplyElements(matrix[i], factor);
      product[i] = sumOfVector(rowProduct);
    }
    return product;
  }

  Quadruple[][] multiply(Quadruple scalar) {
    final Quadruple[][] product = new Quadruple[size][size];
    for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
        product[i][j] = Quadruple.multiply(scalar, matrix[i][j]);
      }
    }
    return product;
  }

  /* *******************************************************************************
  /* **** Additions and subtractions ***********************************************
  /*********************************************************************************/

  static Quadruple[][] addMatrices(Quadruple[][] summandA, Quadruple[][] summandB) {
    final int size = summandA.length;
    final Quadruple[][] sum = new Quadruple[size][size];
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++) {
        sum[i][j] = Quadruple.add(summandA[i][j], summandB[i][j]);
      }
    return sum;
  }

  static Quadruple[][] subtractMatrices(Quadruple[][] minuend, Quadruple[][] subtrahend) {
    final int size = minuend.length;
    final Quadruple[][] difference = new Quadruple[size][size];
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++) {
        difference[i][j] = Quadruple.subtract(minuend[i][j], subtrahend[i][j]);
      }
    return difference;
  }

  Quadruple determinant() {
    if (determinant.isNaN()) {
      if (luDecompositionError) {
        determinant = new Quadruple();
      } else {
        try {
          determinant = computeDeterminant();
        } catch (final IllegalArgumentException x) { // Non-invertible
          determinant = new Quadruple();
        }
      }
    }
    return determinant;
  }

  Quadruple norm() {
    if (norm == null)
      norm = computeNorm(matrix);
    return norm;
  }

  double cond() {
    if (errorCode == ErrorCodes.NON_INVERTIBLE)
      return Double.POSITIVE_INFINITY;
    final double matrixNorm = computeNorm(matrix).doubleValue();
    try {
      final double inversionNorm = computeNorm(inverse()).doubleValue();
      return matrixNorm * inversionNorm;
    } catch (final IllegalArgumentException x) { // Matrix is non-invertible
      return Double.POSITIVE_INFINITY;
    }
  }

  /* ************************************************************************************
  /*** Private methods ******************************************************************
  /**************************************************************************************/

  private static final int MAX_REFINEMENT_ITERATIONS = 20;
  /** The refinement stops when the correction becomes less than this part of the solution, the relative precision of {@code Quadruple} */
  private static final double REFINEMENT_EPSILON = 0x1p-129;

  /**
   * @param vector
   * @return a newly-created vector containing the solution
   */
  private Quadruple[] solveLUInternally(Quadruple[] vector) {
    if (matrix == null || vector == null || size != vector.length)
      throw new IllegalArgumentException("Matrix and vector must be of equal size");

    if (luDecompositionError)
      throwNonInvertibleError();

    errorCode = ErrorCodes.OK;                                    // May remain after failed SPD decomposition
    vector = deepCopyOf(vector);                                  // preserve the data passed-in

    if (luDecomposition == null) {                                // The very first invocation.
      vector = scaleMatrixAndVector(vector);          // creates luDecomposition and a scaled copy of matrix
      decomposeLU();                                              // modifies luDecomposition and creates pivot.
    } else {
      vector = scaleVector(vector);                               // scales and returns vector
    }

    final Quadruple[] solution = getPermutted(vector, pivot);     // returns a new array

    // Solve L * Y = B(piv,:)
    for (int k = 0; k < size; k++)
     for (int i = k + 1; i < size; i++) {
       solution[i].subtract(Quadruple.multiply(solution[k], luDecomposition[i][k]));    // (N^2 - N) / 2
     }

    // Solve U * X = Y;
    for (int k = size - 1; k >= 0; k--) {
      solution[k].divide(luDecomposition[k][k]);                  // N
      for (int i = 0; i < k; i++) {
        solution[i].subtract(Quadruple.multiply(solution[k], luDecomposition[i][k]));   // (N^2 - N) / 2
      }
    }

    // (N^2 - N) multiplications and subtractions, N divisions
    return solution;
  }

  private void throwNonInvertibleError() {
    errorCode = ErrorCodes.NON_INVERTIBLE;
    this.luDecompositionError = true;
    throw new IllegalArgumentException(String.format("Matrix is unsolvable (%s)",
                                                     errorCode.name()));
  }

  /**
   * Creates luDecomposition and fills it with the scaled matrix
   * Scales and returns vector
   * @param vector
   * @return
   */
  private Quadruple[] scaleMatrixAndVector(Quadruple[] vector) {
    scaleMatrix();
    if (needToScale)
      vector = scaleVector(vector);
    return vector;
  }

  /**
   * Solves a system formed by the matrix and the given vector
   * using Cholesky decomposition
   * @param vector
   * @return the solution
   */
  private Quadruple[] solveCholeskyInternally(Quadruple[] vector) {
    if (matrix == null || vector == null || size != vector.length)
      throw new IllegalArgumentException("Matrix and vector must be of equal size");

    if (choleskyDecompositionError)
      throwCholeskyError(errorCode);

    if (choleskyDecomposition == null)
      decomposeCholesky();

    final Quadruple[] solution = vector.clone();

    // Solve L*Y = B;
    for (int i = 0; i < size; i++) {
      for (int k = 0; k < i ; k++) {
        solution[i].subtract(Quadruple.multiply(solution[k], choleskyDecomposition[i][k]));
      }
      solution[i].divide(choleskyDecomposition[i][i]);
    }

    // Solve L'*X = Y;
    for (int k = size - 1; k >= 0; k--) {
      for (int i = k + 1; i < size ; i++) {
        solution[k].subtract(Quadruple.multiply(solution[i], choleskyDecomposition[i][k]));
      }
      solution[k].divide(choleskyDecomposition[k][k]);
    }

    return solution;
  }

  /**
   * Iteratively refines the last found solution.
   * At each iteration, the residual {@code A * x - b} is computed with about twice the precision of {@code Quadruple}
   * (see {@link DotProduct}), and the solution of the system with this residual is subtracted from the solution.
   * The iterations stop when the correction becomes negligible (less than {@link #REFINEMENT_EPSILON} of the solution),
   * or when it decreases less than twice in comparison with the previous one, i.e. further iterations would gain little.
   * If the correction doesn't decrease at all (the matrix is too ill-conditioned for the refinement), it is not applied.
   * The refined solution can be obtained via {@linkplain #getSolution()}.
   */
  private void refine() {
    double previousRatio = Double.POSITIVE_INFINITY;
    for (int i = 0; i < MAX_REFINEMENT_ITERATIONS; i++) {
      final Quadruple[] correction = solve(residual(solution));
      final double ratio = correctionRatio(correction, solution);
      // A correction that is not less than the solution means that the solution has no correct digits, so that
      // the refinement can't converge, or that the correction itself is noise, which happens beyond the limits
      // of the applicability of the method; in both cases it's useless or harmful
      if (!(ratio < previousRatio) || ratio >= 1)   // Doesn't converge, or NaN, or the correction is too large
        return;
      for (int j = 0; j < size; j++)
        solution[j].subtract(correction[j]);
      if (ratio <= REFINEMENT_EPSILON || ratio > previousRatio / 2)
        return;
      previousRatio = ratio;
    }
  }

  /** Computes the residual {@code A * x - b}, where {@code A} is the matrix and {@code b} is the vector of the last solved system */
  private Quadruple[] residual(Quadruple[] x) {
    final Quadruple[] result = new Quadruple[size];
    final DotProduct dotProduct = new DotProduct();
    for (int i = 0; i < size; i++) {
      dotProduct.startWith(vector[i]);
      for (int k = 0; k < size; k++)
        dotProduct.add(matrix[i][k], x[k]);
      result[i] = dotProduct.value();
    }
    return result;
  }

  /**
   * Computes {@code -c + sum(a[k] * b[k])} with about twice the precision of {@code Quadruple}:
   * the rounding error of each product is found exactly with {@code QuadMath.fma()},
   * and the errors of the additions are found exactly with the TwoSum algorithm (the algorithm Dot2 of Ogita, Rump and Oishi).
   * The instances are reused, so that no memory is allocated for the intermediate results, except the results of {@code fma()}.
   */
  private static final class DotProduct {
    private final Quadruple sum = new Quadruple(), error = new Quadruple(), product = new Quadruple(),
                            t = new Quadruple(), z = new Quadruple(), w = new Quadruple();

    /** Starts a new sum, with the initial value {@code -c} */
    void startWith(Quadruple c) {
      sum.assign(c).negate();
      error.assign(0L);
    }

    void add(Quadruple a, Quadruple b) {
      product.assign(a).multiply(b);
      error.add(QuadMath.fma(a, b, w.assign(product).negate()));    // The exact error of the product
      t.assign(sum).add(product);
      z.assign(t).subtract(sum);
      error.add(sum.subtract(w.assign(t).subtract(z)))              // The exact error of the sum: (sum - (t - z)) + (product - z)
           .add(product.subtract(z));
      sum.assign(t);
    }

    Quadruple value() {
      return new Quadruple(sum).add(error);
    }
  }

  /** The ratio of the greatest absolute value of the correction to the greatest absolute value of the solution */
  private static double correctionRatio(Quadruple[] correction, Quadruple[] solution) {
    Quadruple maxCorrection = new Quadruple(), maxSolution = new Quadruple();
    for (int i = 0; i < solution.length; i++) {
      if (correction[i].isNaN())
        return Double.NaN;
      if (correction[i].compareMagnitudeTo(maxCorrection) > 0)
        maxCorrection = correction[i];
      if (solution[i].compareMagnitudeTo(maxSolution) > 0)
        maxSolution = solution[i];
    }
    return ratio(maxCorrection, maxSolution);
  }

  private static double ratio(Quadruple correction, Quadruple solution) {
    return correction.isZero() ? 0 : Quadruple.divide(correction, solution).abs().doubleValue();
  }

  private Quadruple[] solve(Quadruple[] deltaB) {
    if (lastSolvedWith == SolutionMethod.LU)
      return solveLUInternally(deltaB);
    else
      return solveCholeskyInternally(deltaB);
  }

  private static Quadruple[] multiplyElements(Quadruple[] a, Quadruple[] b) {
    final int length = a.length;
    final Quadruple[] result = new Quadruple[length];
    for (int i = 0; i < length; i++)
      result[i] = Quadruple.multiply(a[i], b[i]);
    return result;
  }

  // Bare Kahan summation
  private static Quadruple sumOfVector(Quadruple[] vector) {
    Quadruple sum = new Quadruple();
    Quadruple c = new Quadruple();
    for (int i = 0; i < vector.length; i++) {
      final Quadruple y = Quadruple.subtract(vector[i], c);
      final Quadruple t = Quadruple.add(sum, y);
      c = Quadruple.subtract(t, sum).subtract(y);
      sum = t;
    }
    return sum;
  }

  private void scaleAndDecompose() {
    scaleMatrix(); // creates luDecomposition and a scaled copy of matrix
    decomposeLU(); // modifies luDecomposition and creates pivot.
  }

  /**
   * Solves the system {@code A * X = B} and refines the solution iteratively, the same way as {@link #refine()} does it
   * for a vector. The corrections are compared column by column, and the greatest ratio of the correction
   * to the solution decides when to stop.
   */
  Quadruple[][] solveAccurately(Quadruple[][] matrixB) {
    final Quadruple[][] matrixX = solve(deepCopyOf(matrixB));
    double previousRatio = Double.POSITIVE_INFINITY;
    for (int i = 0; i < MAX_REFINEMENT_ITERATIONS; i++) {
      final Quadruple[][] correction = solve(residual(matrixX, matrixB));
      final double ratio = correctionRatio(correction, matrixX);
      if (!(ratio < previousRatio))                 // Doesn't converge, or NaN
        break;
      for (int j = 0; j < size; j++)
        for (int k = 0; k < size; k++)
          matrixX[j][k].subtract(correction[j][k]);
      if (ratio <= REFINEMENT_EPSILON || ratio > previousRatio / 2)
        break;
      previousRatio = ratio;
    }
    return matrixX;
  }

  /** Computes the residual {@code A * X - B} with about twice the precision of {@code Quadruple}, see {@link DotProduct} */
  private Quadruple[][] residual(Quadruple[][] matrixX, Quadruple[][] matrixB) {
    // The columns of X become rows, so that the inner loop goes along two arrays, with fewer cache misses
    final Quadruple[][] transposed = transpose(matrixX);
    final Quadruple[][] result = new Quadruple[size][size];
    Parallel.forEachRange(size, 0, size, (from, to) -> {
      final DotProduct dotProduct = new DotProduct();
      for (int i = from; i < to; i++) {
        for (int j = 0; j < size; j++) {
          dotProduct.startWith(matrixB[i][j]);
          for (int k = 0; k < size; k++)
            dotProduct.add(matrix[i][k], transposed[j][k]);
          result[i][j] = dotProduct.value();
        }
      }
    });
    return result;
  }

  /** The greatest over the columns ratio of the greatest absolute value of the correction to that of the solution */
  private static double correctionRatio(Quadruple[][] correction, Quadruple[][] solution) {
    final int size = solution.length;
    final Quadruple[] maxCorrections = new Quadruple[size], maxSolutions = new Quadruple[size];
    final Quadruple zero = new Quadruple();
    java.util.Arrays.fill(maxCorrections, zero);
    java.util.Arrays.fill(maxSolutions, zero);
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++) {
        if (correction[i][j].isNaN())
          return Double.NaN;
        if (correction[i][j].compareMagnitudeTo(maxCorrections[j]) > 0)
          maxCorrections[j] = correction[i][j];
        if (solution[i][j].compareMagnitudeTo(maxSolutions[j]) > 0)
          maxSolutions[j] = solution[i][j];
      }
    double result = 0;
    for (int j = 0; j < size; j++)
      result = Math.max(result, ratio(maxCorrections[j], maxSolutions[j]));
    return result;
  }

  /* *****************************************************************************
   * Private methods used by solveLU *********************************************
   *******************************************************************************/

  private void decomposeLU() {
    pivot = new int[size];
    for (int i = 0; i < size; i++) {
      pivot [i] = i;
    }

    for (int i = 0; i < size; i++) {
      int p = i;
      for (int j = i + 1; j < size; j++) {
        if (luDecomposition[j][i].abs().compareTo(luDecomposition[p][i].abs()) > 0)
          p = j;
      }

      if (p != i) {                     // swap rows p and i
        final Quadruple[] t = luDecomposition[p]; luDecomposition[p] = luDecomposition[i]; luDecomposition[i] = t;
        final int tt = pivot[p]; pivot[p] = pivot[i]; pivot[i] = tt;
        detSignCorrection *= -1;        // Swapped rows, the determinant changes sign
      }

      final Quadruple[] row_i = luDecomposition[i];
      if (!row_i[i].isZero()) { // To compute some threshold here?
        final Quadruple row_i_i = Quadruple.one().divide(row_i[i]);
        final int column = i;
        // The rows below the i-th are independent of each other
        Parallel.forEachRange(size, i + 1, size, (from, to) -> eliminate(row_i, row_i_i, column, from, to));
      } else {
        throwNonInvertibleError();
      }
    }

  }

  /** Subtracts the multiples of the given row from the rows of {@code luDecomposition} from {@code from} (inclusive) to {@code to} (exclusive) */
  private void eliminate(Quadruple[] row_i, Quadruple row_i_i, int i, int from, int to) {
    final Quadruple product = new Quadruple();
    for (int j = from; j < to; j++) {
      final Quadruple[] row_j = luDecomposition[j];
      if (!row_j[i].isZero()) {
        final Quadruple row_j_i = row_j[i].multiply(row_i_i);
        for (int k = i + 1; k < size; k++) {
          row_j[k].subtract(product.assign(row_i[k]).multiply(row_j_i));
        }
      }
    }
  }

  /**
   * Cholesky decomposition, column by column: the diagonal element of the column first, then the elements below it,
   * which are independent of each other and are computed in parallel for large matrices.
   * Each element is computed by the same operations in the same order as in the row-by-row algorithm,
   * and the errors are detected in the same order: an asymmetry of a row is reported instead of its diagonal element.
   */
  private void decomposeCholesky() {
    choleskyDecomposition = new Quadruple[size][size];   // If we are here, decomosition == null (called from within if statement)
    final int asymmetricRow = firstAsymmetricRow();
    final Quadruple[] sums2 = new Quadruple[size];        // The sums of the squares of the found elements of each row
    for (int i = 0; i < size; i++) {
      sums2[i] = new Quadruple();
      for (int j = 0; j <= i; j++)                        // Row by row, so that the elements of a row are close in memory:
        choleskyDecomposition[i][j] = new Quadruple();    // it is faster for large matrices
    }

    for (int j = 0; j < size; j++) {
      if (j == asymmetricRow)
        throwCholeskyError(ErrorCodes.ASYMMETRIC);

      final Quadruple dd = Quadruple.subtract(matrix[j][j], sums2[j]);
      if (dd.isNegative() || dd.isInfinite() || dd.isNaN()) {
        throwCholeskyError(ErrorCodes.NON_SPD);
      }

      choleskyDecomposition[j][j].assign(dd).sqrt();
      final int column = j;
      Parallel.forEachRange(size, j + 1, size, (from, to) -> choleskyColumn(column, sums2, from, to));
    }
  }

  /** The index of the first row that differs from the corresponding column to the left of the diagonal, or size if none */
  private int firstAsymmetricRow() {
    for (int i = 0; i < size; i++)
      for (int j = 0; j < i; j++)
        if (matrix[i][j].compareTo(matrix[j][i]) != 0)
          return i;
    return size;
  }

  /** Computes the elements of the given column of the Cholesky decomposition in the rows from {@code from} to {@code to} */
  private void choleskyColumn(int column, Quadruple[] sums2, int from, int to) {
    final Quadruple[] row_j = choleskyDecomposition[column];
    final Quadruple product = new Quadruple();
    for (int i = from; i < to; i++) {
      final Quadruple[] row_i = choleskyDecomposition[i];
      final Quadruple sum = new Quadruple();
      for (int k = 0; k < column; k++)
        sum.add(product.assign(row_i[k]).multiply(row_j[k]));

      final Quadruple s = row_i[column].assign(matrix[i][column]).subtract(sum).divide(row_j[column]);
      sums2[i].add(product.assign(s).multiply(s));
    }
  }

  /**
   */
  private void throwCholeskyError(ErrorCodes errorCode) {
    this.errorCode = errorCode;
    choleskyDecompositionError = true;
    throw new IllegalArgumentException(String.format("holeskyDecompose: matrix must be %s",
            errorCode == ErrorCodes.NON_SPD ? "positively defined" : "symmetric"));
  }


  /**
   * Puts the scaled matrix to the luDecomposition array.
   * Direct or indirect call to it is always followed by call to decomposeLU(),
   * so that luDecomposition is always either null or contains the LU-decomposition
   */
  private void scaleMatrix() {
    rowScales = new Quadruple[size];
    luDecomposition = new Quadruple[size][size];
    if (needToScale) {
      for (int i = 0; i < size; i++) {
        final Quadruple rowSum = sumOfAbsValues(matrix[i]);
        final Quadruple scale = (rowSum.compareTo(new Quadruple()) > 0) ?
            Quadruple.one().divide(rowSum) :
            Quadruple.one();
        rowScales[i] = scale;
        for (int j = 0; j < size; j++)
          luDecomposition[i][j] = Quadruple.multiply(matrix[i][j], scale);
      }
    } else {
      for (int i = 0; i < size; i++) {
        rowScales[i] = Quadruple.one();
        luDecomposition[i] = deepCopyOf(matrix[i]);    // New instances: the decomposition modifies them in place
      }
    }
  }

  /** Attention -- spoils the matrix, returns a new array */
  private Quadruple[][] scaleAndPermute(Quadruple[][] matrix, int[] indices) {
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++)
        matrix[i][j].multiply(rowScales[i]);
    final Quadruple[][] result = new Quadruple[size][size];
    for (int i = 0; i < size; i++)
      result[i] = matrix[indices[i]];
    return result;
  }

  private Quadruple[] scaleVector(Quadruple[] vector) {
    for (int i = 0; i < size; i++)
      vector[i].multiply(rowScales[i]);
    return vector;
  }

  private Quadruple sumOfAbsValues(Quadruple[] vector) {
    final Quadruple[] absValues = new Quadruple[size];
    for (int i = 0; i < size; i++)
      absValues[i] = vector[i].abs();
    return sumOfVector(absValues);
  }

  private static Quadruple[] getPermutted(Quadruple[] vector, int[] indices) {
    final Quadruple[] result = new Quadruple[vector.length];
    for (int i = 0; i < vector.length; i++)
      result[i] = vector[indices[i]];
    return result;
  }

  private Quadruple computeDeterminant() {
    if (luDecomposition == null) { // The very first invocation.
      scaleAndDecompose();
    }

    final Quadruple result = new Quadruple(1.0);
    final Quadruple scale = new Quadruple(1.0);;

    if (needToScale) {
      for (int i = 0; i < size; i++) {
        result.multiply(luDecomposition[i][i]);
        scale.multiply(rowScales[i]);
      }
      result.divide(scale);
    } else {
      for (int i = 0; i < size; i++) {
        result.multiply(luDecomposition[i][i]);
      }
    }
    return result.multiply(detSignCorrection);
  }

  private Quadruple computeNorm(Quadruple[][] matrix) { // May be used to find the norm of the inversion
    Quadruple result = new Quadruple();
    for (int i = 0; i < size; i++) {
      final Quadruple rowNorm = new Quadruple();
      for (int j = 0; j < size; j++) {
        rowNorm.add(matrix[i][j].abs());
      }
      result = Quadruple.max(result, rowNorm);
    }
    return result;
  }

}
