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
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;

import static com.mvohm.quadmatrix.Util.*;

class BigDecimalMatrixSolver extends MatrixSolver {

  // TODO_for_next_release 2023-05-27 11:10:12 Reorder methods accordingly with their usage

  enum SolutionMethod {NONE, CHOLESKY, LU};

  private final int size;
  private final BigDecimal[][] matrix;  // Original matrix
  private BigDecimal[] vector;          // Original vector, used for refinement

  private SolutionMethod lastSolvedWith = SolutionMethod.NONE;
  private ErrorCodes errorCode = ErrorCodes.OK;

  private BigDecimal[][] luDecomposition;
  private boolean luDecompositionError;

  private BigDecimal[][] choleskyDecomposition;
  private boolean choleskyDecompositionError;

  private int[] pivot;              // filled by decomposeLU(), used by solveLU()
  private BigDecimal[] rowScales;
  private BigDecimal[] solution;

  private BigDecimal[][] inversion = null;

  private int detSignCorrection = 1;            // To correct the determinant sign in case of swapping rows while pivoting
  private BigDecimal determinant = null;      // Unless already computed
  private BigDecimal norm;

  private final MathContext mc;
  private final MathContext mc2;
  /** For the residuals in the iterative refinement: twice the precision of the computations */
  private final MathContext mcResidual;
  /** The refinement stops when the correction becomes less than this part of the solution, the relative precision of the computations */
  private final BigDecimal refinementEpsilon;

  BigDecimalMatrixSolver(BigDecimal[][] matrix, boolean needToScale, MathContext mc) {
    this.size = matrix.length;
    this.matrix = matrix;
    this.needToScale = needToScale;
    this.mc = mc;
    this.mc2 = new MathContext(mc.getPrecision() + 10, RoundingMode.HALF_EVEN); // For cases where the error can accumulate
    this.mcResidual = new MathContext(mc.getPrecision() * 2 + 10, RoundingMode.HALF_EVEN);
    this.refinementEpsilon = BigDecimal.ONE.scaleByPowerOfTen(-mc.getPrecision());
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
  BigDecimal[] solveLU(BigDecimal[] vector) {
    this.vector = deepCopyOf(vector);
    solution = solveLUInternally(vector);
    lastSolvedWith = SolutionMethod.LU;
    return solution.clone();                  // To protect the internally stored solutions for possible subsequent retrievals
  }

  BigDecimal[] solveLUAccurately(BigDecimal[] vector) {
    this.vector = deepCopyOf(vector);
    solution = solveLUInternally(vector);
    lastSolvedWith = SolutionMethod.LU;
    refine();
    return solution.clone();
  }

  BigDecimal[] solveCholesky(BigDecimal[] vector) {
    this.vector = deepCopyOf(vector);
    solution = solveCholeskyInternally(vector);
    lastSolvedWith = SolutionMethod.CHOLESKY;
    return solution.clone();                  // To protect the internally stored solutions for possible subsequent retrievals
  }

  BigDecimal[] solveCholeskyAccurately(BigDecimal[] vector) {
    this.vector = deepCopyOf(vector);
    solution = solveCholeskyInternally(vector);
    lastSolvedWith = SolutionMethod.CHOLESKY;
    refine();
    return solution.clone();
  }

  BigDecimal[] getSolution() {
    return solution;
  }

  String errorCode() {
    return errorCode.toString();
  }

  /* ********************************************************************************
  /*** Solutions with respect of matrices *******************************************
  /* ********************************************************************************/

  /** Attention -- spoils the matrixB, but returns a newly-created array */
  BigDecimal[][] solve(BigDecimal[][] matrixB) {
    if (luDecompositionError)
      throwNonInvertibleError();

    if (luDecomposition == null) { // The very first invocation.
      scaleAndDecompose();
    }

    // Copy right hand side with pivoting and scaling
    final BigDecimal[][] matrixX = scaleAndPermute(matrixB, pivot); // Spoils matrixB, and returns a new array
    // The columns of X are independent of each other
    Parallel.forEachRange(size, 0, size, (from, to) -> solveColumns(matrixX, from, to));
    return matrixX;
  }

  /** Solves {@code L * U * X = Y} for the columns of X from {@code from} (inclusive) to {@code to} (exclusive) */
  private void solveColumns(BigDecimal[][] matrixX, int from, int to) {
    // Solve L*Y = B(piv,:)
    for (int k = 0; k < size; k++) {
      for (int i = k + 1; i < size; i++) {
        for (int j = from; j < to; j++) {
          matrixX[i][j] = matrixX[i][j].subtract(matrixX[k][j].multiply(luDecomposition[i][k], mc), mc);
        }
      }
    }

    // Solve U * X = Y;
    for (int k = size - 1; k >= 0; k--) {
      for (int j = from; j < to; j++) {
        matrixX[k][j] = matrixX[k][j].divide(luDecomposition[k][k], mc);
      }
      for (int i = 0; i < k; i++) {
        for (int j = from; j < to; j++) {
          matrixX[i][j] = matrixX[i][j].subtract(matrixX[k][j].multiply(luDecomposition[i][k], mc), mc);
        }
      }
    }
  }

  /* ********************************************************************************
  /*** Inverse **********************************************************************
  /* ********************************************************************************/

  BigDecimal[][] inverse() {
    if (inversion == null)
      inversion = solve(unityMatrix());
    return inversion;
  }

  BigDecimal[][] inverseAccurately() {
    return solveAccurately(unityMatrix());
  }

  /**
   * Creates a new two-dimentional double array and fills it with the transposition of the source array
   * @param matrix
   * @return
   */
  BigDecimal[][] transpose(BigDecimal[][] matrix) {
    final int size = matrix.length;
    final BigDecimal[][] result = new BigDecimal[size][size];
    for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
        result[i][j] = matrix[j][i];
      }
    }
    return result;
  }

  BigDecimal[][] unityMatrix() {
    final BigDecimal[][] result = new BigDecimal[size][size];
    for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
        result[i][j] = BigDecimal.ZERO;
      }
      result[i][i] = BigDecimal.ONE;
    }
    return result;
  }

  /* *******************************************************************************
  /* **** Multiplications **********************************************************
  /*********************************************************************************/


  BigDecimal[][] multiply(BigDecimal[][] factor) {
    // The columns of the factor become rows, so that the inner loop goes along two arrays, with fewer cache misses
    final BigDecimal[][] transposed = transpose(factor);
    final BigDecimal[][] product = new BigDecimal[size][size];
    Parallel.forEachRange(size, 0, size, (from, to) -> {
      final BigDecimal[] prodVector = new BigDecimal[size];
      for (int i = from; i < to; i++) {
        for (int j = 0; j < size; j++) {
          for (int k = 0; k < size; k++) {
            prodVector[k] = matrix[i][k].multiply(transposed[j][k], mc);
          }
          product[i][j] = sumOfVector(prodVector);
        }
      }
    });
    return product;
  }

  BigDecimal[] multiply(BigDecimal[] factor) {
    final int size = factor.length;
    final BigDecimal[] product = new BigDecimal[size];
    for (int i = 0; i < size; i++) {
      final BigDecimal[] rowProduct = multiplyElements(matrix[i], factor);
      product[i] = sumOfVector(rowProduct);
    }
    return product;
  }

  BigDecimal[][] multiply(BigDecimal scalar) {
    final BigDecimal[][] product = new BigDecimal[size][size];
    for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
        product[i][j] = scalar.multiply(matrix[i][j], mc);
      }
    }
    return product;
  }

  /* *******************************************************************************
  /* **** Additions and subtractions ***********************************************
  /*********************************************************************************/

  BigDecimal[][] addMatrices(BigDecimal[][] summandA, BigDecimal[][] summandB) {
    final int size = summandA.length;
    final BigDecimal[][] sum = new BigDecimal[size][size];
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++) {
        sum[i][j] = summandA[i][j].add(summandB[i][j], mc);
      }
    return sum;
  }

  BigDecimal[][] subtractMatrices(BigDecimal[][] minuend, BigDecimal[][] subtrahend) {
    final int size = minuend.length;
    final BigDecimal[][] difference = new BigDecimal[size][size];
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++) {
        difference[i][j] = minuend[i][j].subtract(subtrahend[i][j], mc);
      }
    return difference;
  }

  BigDecimal determinant() {
    if (determinant == null) {
      if (luDecompositionError) {
        determinant = BigDecimal.ZERO;
      } else {
        try {
          determinant = computeDeterminant();
        } catch (final IllegalArgumentException x) { // Non-invertible
          determinant = BigDecimal.ZERO;
        }
      }
    }
    return determinant;
  }

  BigDecimal norm() {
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
  private static final BigDecimal TWO = BigDecimal.valueOf(2);

  /**
   * @param vector
   * @return a newly-created vector containing the solution
   */
  private BigDecimal[] solveLUInternally(BigDecimal[] vector) {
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

    final BigDecimal[] solution = getPermutted(vector, pivot);     // returns a new array

    // Solve L * Y = B(piv,:)
    for (int k = 0; k < size; k++)
     for (int i = k + 1; i < size; i++) {
       solution[i] = solution[i].subtract(solution[k].multiply(luDecomposition[i][k], mc), mc);    // (N^2 - N) / 2
     }

    // Solve U * X = Y;
    for (int k = size - 1; k >= 0; k--) {
      solution[k] = solution[k].divide(luDecomposition[k][k], mc);                  // N
      for (int i = 0; i < k; i++) {
        solution[i] = solution[i].subtract(solution[k].multiply(luDecomposition[i][k], mc), mc);    // (N^2 - N) / 2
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
  private BigDecimal[] scaleMatrixAndVector(BigDecimal[] vector) {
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
  private BigDecimal[] solveCholeskyInternally(BigDecimal[] vector) {
    if (matrix == null || vector == null || size != vector.length)
      throw new IllegalArgumentException("Matrix and vector must be of equal size");

    if (choleskyDecompositionError)
      throwCholeskyError(errorCode);

    if (choleskyDecomposition == null)
      decomposeCholesky();

    final BigDecimal[] solution = vector.clone();

    // Solve L*Y = B;
    for (int i = 0; i < size; i++) {
      for (int k = 0; k < i ; k++) {
        solution[i] = solution[i].subtract(solution[k].multiply(choleskyDecomposition[i][k], mc), mc);
      }
      solution[i] = solution[i].divide(choleskyDecomposition[i][i], mc);
    }

    // Solve L'*X = Y;
    for (int k = size - 1; k >= 0; k--) {
      for (int i = k + 1; i < size ; i++) {
        solution[k] = solution[k].subtract(solution[i].multiply(choleskyDecomposition[i][k], mc), mc);
      }
      solution[k] = solution[k].divide(choleskyDecomposition[k][k], mc);
    }

    return solution;
  }

  /**
   * Iteratively refines the last found solution.
   * At each iteration, the residual {@code A * x - b} is computed with twice the precision of the computations
   * (see {@link #residual(BigDecimal[])}), and the solution of the system with this residual is subtracted from the solution.
   * The iterations stop when the correction becomes negligible (less than {@link #refinementEpsilon} of the solution),
   * or when it decreases less than twice in comparison with the previous one, i.e. further iterations would gain little.
   * If the correction doesn't decrease at all (the matrix is too ill-conditioned for the refinement), it is not applied.
   * The solution is corrected with {@link #mc2}, and the result is rounded to {@link #mc}.
   * The refined solution can be obtained via {@linkplain #getSolution()}.
   */
  private void refine() {
    BigDecimal previousRatio = null;                // Infinity
    for (int i = 0; i < MAX_REFINEMENT_ITERATIONS; i++) {
      final BigDecimal[] correction = solve(residual(solution));
      final BigDecimal ratio = correctionRatio(correction, solution);
      // A correction that is not less than the solution means that the solution has no correct digits, so that
      // the refinement can't converge, or that the correction itself is noise, which happens beyond the limits
      // of the applicability of the method; in both cases it's useless or harmful
      if (!isLess(ratio, previousRatio) || ratio.compareTo(BigDecimal.ONE) >= 0) // Doesn't converge, or the correction is too large
        break;
      for (int j = 0; j < size; j++)
        solution[j] = solution[j].subtract(correction[j], mc2);
      if (isNegligibleOrSlow(ratio, previousRatio))
        break;
      previousRatio = ratio;
    }
    for (int j = 0; j < size; j++)
      solution[j] = solution[j].round(mc);          // The solution is accumulated with extra digits, the result has the precision set
  }

  /**
   * Computes the residual {@code A * x - b}, where {@code A} is the matrix and {@code b} is the vector of the last solved system,
   * with twice the precision of the computations: the products are exact, and the sums are rounded to {@link #mcResidual}.
   */
  private BigDecimal[] residual(BigDecimal[] x) {
    final BigDecimal[] result = new BigDecimal[size];
    for (int i = 0; i < size; i++) {
      BigDecimal sum = vector[i].negate();
      for (int k = 0; k < size; k++)
        sum = sum.add(matrix[i][k].multiply(x[k]), mcResidual);
      result[i] = sum.round(mc2);
    }
    return result;
  }

  /** The ratio of the greatest absolute value of the correction to the greatest absolute value of the solution, {@code null} for infinity */
  private static BigDecimal correctionRatio(BigDecimal[] correction, BigDecimal[] solution) {
    BigDecimal maxCorrection = BigDecimal.ZERO, maxSolution = BigDecimal.ZERO;
    for (int i = 0; i < solution.length; i++) {
      maxCorrection = maxCorrection.max(correction[i].abs());
      maxSolution = maxSolution.max(solution[i].abs());
    }
    return ratio(maxCorrection, maxSolution);
  }

  private static BigDecimal ratio(BigDecimal correction, BigDecimal solution) {
    if (correction.signum() == 0)
      return BigDecimal.ZERO;
    if (solution.signum() == 0)
      return null;
    return correction.divide(solution, MathContext.DECIMAL32);
  }

  /** Whether the ratio is less than the previous one, {@code null} stands for infinity */
  private static boolean isLess(BigDecimal ratio, BigDecimal previousRatio) {
    return ratio != null && (previousRatio == null || ratio.compareTo(previousRatio) < 0);
  }

  /** Whether the correction is negligible, or it has decreased less than twice, so that it's no use to continue */
  private boolean isNegligibleOrSlow(BigDecimal ratio, BigDecimal previousRatio) {
    return ratio.compareTo(refinementEpsilon) <= 0
        || previousRatio != null && ratio.multiply(TWO).compareTo(previousRatio) > 0;
  }

  private BigDecimal[] solve(BigDecimal[] deltaB) {
    if (lastSolvedWith == SolutionMethod.LU)
      return solveLUInternally(deltaB);
    else
      return solveCholeskyInternally(deltaB);
  }

  private BigDecimal[] multiplyElements(BigDecimal[] a, BigDecimal[] b) {
    final int length = a.length;
    final BigDecimal[] result = new BigDecimal[length];
    for (int i = 0; i < length; i++)
      result[i] = a[i].multiply(b[i], mc);
    return result;
  }

  // Bare Kahan summation
  private BigDecimal sumOfVector(BigDecimal[] vector) {
    BigDecimal sum = BigDecimal.ZERO;
    BigDecimal c = BigDecimal.ZERO;
    for (int i = 0; i < vector.length; i++) {
      final BigDecimal y = vector[i].subtract(c, mc2);
      final BigDecimal t = sum.add(y, mc2);
      c = t.subtract(sum, mc2).subtract(y, mc2);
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
  BigDecimal[][] solveAccurately(BigDecimal[][] matrixB) {
    final BigDecimal[][] matrixX = solve(deepCopyOf(matrixB));
    BigDecimal previousRatio = null;                // Infinity
    for (int i = 0; i < MAX_REFINEMENT_ITERATIONS; i++) {
      final BigDecimal[][] correction = solve(residual(matrixX, matrixB));
      final BigDecimal ratio = correctionRatio(correction, matrixX);
      if (!isLess(ratio, previousRatio))            // Doesn't converge
        break;
      for (int j = 0; j < size; j++)
        for (int k = 0; k < size; k++)
          matrixX[j][k] = matrixX[j][k].subtract(correction[j][k], mc2);
      if (isNegligibleOrSlow(ratio, previousRatio))
        break;
      previousRatio = ratio;
    }
    for (int j = 0; j < size; j++)
      for (int k = 0; k < size; k++)
        matrixX[j][k] = matrixX[j][k].round(mc);    // The solution is accumulated with extra digits, the result has the precision set
    return matrixX;
  }

  /** Computes the residual {@code A * X - B} with twice the precision of the computations, as {@link #residual(BigDecimal[])} */
  private BigDecimal[][] residual(BigDecimal[][] matrixX, BigDecimal[][] matrixB) {
    // The columns of X become rows, so that the inner loop goes along two arrays, with fewer cache misses
    final BigDecimal[][] transposed = transpose(matrixX);
    final BigDecimal[][] result = new BigDecimal[size][size];
    Parallel.forEachRange(size, 0, size, (from, to) -> {
      for (int i = from; i < to; i++) {
        for (int j = 0; j < size; j++) {
          BigDecimal sum = matrixB[i][j].negate();
          for (int k = 0; k < size; k++)
            sum = sum.add(matrix[i][k].multiply(transposed[j][k]), mcResidual);
          result[i][j] = sum.round(mc2);
        }
      }
    });
    return result;
  }

  /** The greatest over the columns ratio of the greatest absolute value of the correction to that of the solution, {@code null} for infinity */
  private static BigDecimal correctionRatio(BigDecimal[][] correction, BigDecimal[][] solution) {
    final int size = solution.length;
    final BigDecimal[] maxCorrections = new BigDecimal[size], maxSolutions = new BigDecimal[size];
    java.util.Arrays.fill(maxCorrections, BigDecimal.ZERO);
    java.util.Arrays.fill(maxSolutions, BigDecimal.ZERO);
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++) {
        maxCorrections[j] = maxCorrections[j].max(correction[i][j].abs());
        maxSolutions[j] = maxSolutions[j].max(solution[i][j].abs());
      }
    BigDecimal result = BigDecimal.ZERO;
    for (int j = 0; j < size; j++) {
      final BigDecimal ratio = ratio(maxCorrections[j], maxSolutions[j]);
      if (ratio == null)
        return null;
      result = result.max(ratio);
    }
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
        final BigDecimal[] t = luDecomposition[p]; luDecomposition[p] = luDecomposition[i]; luDecomposition[i] = t;
        final int tt = pivot[p]; pivot[p] = pivot[i]; pivot[i] = tt;
        detSignCorrection *= -1;        // Swapped rows, the determinant changes its sign
      }

      final BigDecimal[] row_i = luDecomposition[i];
      if (row_i[i].doubleValue() != 0) {                // Do we better compute some threshold here?
                                                        // Some practically unsolvable matrices may have non-zero here
        final BigDecimal row_i_i = BigDecimal.ONE.divide(row_i[i], mc);
        final int column = i;
        // The rows below the i-th are independent of each other
        Parallel.forEachRange(size, i + 1, size, (from, to) -> {
          for (int j = from; j < to; j++) {
            final BigDecimal[] row_j = luDecomposition[j];
            if (row_j[column].doubleValue() != 0) {
              final BigDecimal row_j_i = row_j[column] = row_j[column].multiply(row_i_i, mc); // !!!
              for (int k = column + 1; k < size; k++) {
                row_j[k] = row_j[k].subtract(row_i[k].multiply(row_j_i, mc), mc);
              }
            }
          }
        });
      } else {
        throwNonInvertibleError();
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
    choleskyDecomposition = new BigDecimal[size][size];   // If we are here, decomosition == null (called from within if statement)
    final int asymmetricRow = firstAsymmetricRow();
    final BigDecimal[] sums2 = new BigDecimal[size];      // The sums of the squares of the found elements of each row
    java.util.Arrays.fill(sums2, BigDecimal.ZERO);

    for (int j = 0; j < size; j++) {
      if (j == asymmetricRow)
        throwCholeskyError(ErrorCodes.ASYMMETRIC);

      final BigDecimal dd = matrix[j][j].subtract(sums2[j], mc);
      if (dd.signum() < 0 || Double.isInfinite(dd.doubleValue())) {
        throwCholeskyError(ErrorCodes.NON_SPD);
      }

      choleskyDecomposition[j][j] = dd.sqrt(mc);
      final int column = j;
      if (dd.signum() != 0)
        Parallel.forEachRange(size, j + 1, size, (from, to) -> choleskyColumn(column, sums2, from, to));
      else {                      // The division by 0 in the next row throws ArithmeticException, if the row is symmetric
        if (j + 1 == asymmetricRow && asymmetricRow < size)
          throwCholeskyError(ErrorCodes.ASYMMETRIC);
        choleskyColumn(column, sums2, j + 1, size);
      }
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
  private void choleskyColumn(int column, BigDecimal[] sums2, int from, int to) {
    final BigDecimal[] row_j = choleskyDecomposition[column];
    for (int i = from; i < to; i++) {
      final BigDecimal[] row_i = choleskyDecomposition[i];
      BigDecimal sum = BigDecimal.ZERO;
      for (int k = 0; k < column; k++)
        sum = sum.add(row_i[k].multiply(row_j[k], mc), mc);

      final BigDecimal s = row_i[column] = matrix[i][column].subtract(sum, mc).divide(row_j[column], mc);
      sums2[i] = sums2[i].add(s.multiply(s, mc), mc);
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
    rowScales = new BigDecimal[size];
    luDecomposition = new BigDecimal[size][size];
    if (needToScale) {
      for (int i = 0; i < size; i++) {
        final BigDecimal rowSum = sumOfAbsValues(matrix[i]);
        final BigDecimal scale = (rowSum.signum() > 0) ?
            BigDecimal.ONE.divide(rowSum, mc) :
            BigDecimal.ONE;
        rowScales[i] = scale;
        for (int j = 0; j < size; j++)
          luDecomposition[i][j] = matrix[i][j].multiply(scale, mc);
      }
    } else {
      for (int i = 0; i < size; i++) {
        rowScales[i] = BigDecimal.ONE;
        luDecomposition[i] = matrix[i].clone() ;
      }
    }
  }

  /** Attention -- spoils the matrix, returns a new array */
  private BigDecimal[][] scaleAndPermute(BigDecimal[][] matrix, int[] indices) {
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++)
        matrix[i][j] = matrix[i][j].multiply(rowScales[i], mc2);
    final BigDecimal[][] result = new BigDecimal[size][size];
    for (int i = 0; i < size; i++)
      result[i] = matrix[indices[i]];
    return result;
  }

  private BigDecimal[] scaleVector(BigDecimal[] vector) {
    for (int i = 0; i < size; i++)
      vector[i] = vector[i].multiply(rowScales[i], mc2);
    return vector;
  }

  private BigDecimal sumOfAbsValues(BigDecimal[] vector) {
    final BigDecimal[] absValues = new BigDecimal[size];
    for (int i = 0; i < size; i++)
      absValues[i] = vector[i].abs();
    return sumOfVector(absValues);
  }

  private static BigDecimal[] getPermutted(BigDecimal[] vector, int[] indices) {
    final BigDecimal[] result = new BigDecimal[vector.length];
    for (int i = 0; i < vector.length; i++)
      result[i] = vector[indices[i]];
    return result;
  }

  private BigDecimal computeDeterminant() {
    if (luDecomposition == null) { // The very first invocation.
      scaleAndDecompose();
    }

    BigDecimal result = new BigDecimal(1.0);
    BigDecimal scale = new BigDecimal(1.0);;

    if (needToScale) {
      for (int i = 0; i < size; i++) {
        result = result.multiply(luDecomposition[i][i], mc);
        scale = scale.multiply(rowScales[i], mc);
      }
      result = result.divide(scale, mc);
    } else {
      for (int i = 0; i < size; i++) {
        result = result.multiply(luDecomposition[i][i], mc);
      }
    }
    return result.multiply(new BigDecimal(detSignCorrection));
  }

  private BigDecimal computeNorm(BigDecimal[][] matrix) { // May be used to find the norm of the inversion
    BigDecimal result = BigDecimal.ZERO;
    for (int i = 0; i < size; i++) {
      BigDecimal rowNorm = BigDecimal.ZERO;;
      for (int j = 0; j < size; j++) {
        rowNorm = rowNorm.add(matrix[i][j].abs(), mc);
      }
      result = result.max(rowNorm);
    }
    return result;
  }

}
