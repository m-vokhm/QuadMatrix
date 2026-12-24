/*

 Copyright 2026 M.Vokhmentsev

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

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.EnumSource;

import com.mvohm.quadruple.Quadruple;

/**
 * The iterative refinement of the accurate methods ({@code solveAccurately()}, {@code solveSPDAccurately()},
 * {@code inverseAccurately()}) on systems with exactly known solutions.
 * <p>
 * The matrices are {@code A = L * U}, where {@code L} and {@code U} are lower and upper triangular matrices
 * with ones on the diagonals and small integer elements below or above them, so that {@code A} is an integer matrix
 * with the determinant 1, and its inverse is an integer matrix too, computed exactly with {@code BigInteger}.
 * The symmetric positively defined matrices are {@code L * diag(2^e) * L^T} with odd {@code e},
 * so that their Cholesky factors contain {@code sqrt(2)} and are rounded. The right-hand sides are random,
 * the exact solutions {@code A^-1 * b} are computed with {@code BigDecimal} and rounded to the type of the matrix.
 * The condition numbers of the matrices reach the limits where the refinement still converges,
 * so that it takes several iterations with the residuals computed with the doubled precision.
 * <p>
 * For a set of matrices of different sizes, condition numbers and scales of the rows, the errors are compared
 * with the precision of the type, relative to the greatest element of the solution (that's what the refinement
 * guarantees: it stops when the corrections become negligible in comparison with the solution). For a few matrices
 * selected so that the regressions of the refinement affect them, the solutions must be exactly the correctly
 * rounded exact ones. The selection was made with a set of mutations of the refinement code:
 * the residuals computed with the precision of the type, a single iteration, a too large threshold to stop,
 * a premature stop when the convergence is slow, the ratio of the corrections over the columns of a matrix solution
 * taken as the minimum instead of the maximum, {@code BigDecimal} solutions not rounded or accumulated without
 * extra digits. Each of them makes some of these tests fail.
 */
class RefinementTests {

  /** The types of matrices, with methods to create them from exact values and to round exact values to their precision */
  enum Type {
    DOUBLE(BigDecimal.valueOf(Math.ulp(1.0))) {
      @Override Matrix matrix(BigDecimal[][] data, boolean scaling) { return new DoubleMatrix(toDoubles(data), scaling); }
      @Override BigDecimal rounded(BigDecimal value)   { return new BigDecimal(value.doubleValue()); }
    },
    QUADRUPLE(new BigDecimal(BigInteger.ONE).divide(new BigDecimal(BigInteger.TWO.pow(128)))) {
      @Override Matrix matrix(BigDecimal[][] data, boolean scaling) { return new QuadrupleMatrix(toDoubles(data), scaling); }
      @Override BigDecimal rounded(BigDecimal value)   { return new Quadruple(value).bigDecimalValue(); }
    },
    BIGDECIMAL(BigDecimal.ONE.scaleByPowerOfTen(-PRECISION + 1)) {
      @Override Matrix matrix(BigDecimal[][] data, boolean scaling) { return new BigDecimalMatrix(data, scaling, PRECISION); }
      @Override BigDecimal rounded(BigDecimal value)   { return value.round(MC); }
      @Override boolean isDecimal()                    { return true; }
    };

    /** The distance between 1 and the next value of the type, the tolerance relative to the greatest element */
    final BigDecimal epsilon;

    Type(BigDecimal epsilon) {
      this.epsilon = epsilon;
    }

    /** A matrix with the given scaling (see {@link DoubleMatrix#setDefaultScaling(boolean)}) */
    abstract Matrix matrix(BigDecimal[][] data, boolean scaling);
    abstract BigDecimal rounded(BigDecimal value);

    /** A matrix with scaling, independently of the default scaling */
    Matrix matrix(BigDecimal[][] data) { return matrix(data, true); }

    /** The scales of the rows are powers of 10 for BigDecimalMatrix, powers of 2 for the others, so that the data remain exact */
    boolean isDecimal() { return false; }
  }

  private static final int PRECISION = 40;
  private static final MathContext MC = new MathContext(PRECISION, RoundingMode.HALF_EVEN);
  /** The number of non-zero columns of the right-hand side B of the equation A * X = B, the other columns are zero */
  private static final int COLUMNS = 3;

  /** The greatest condition numbers (in the infinity norm) of the matrices in the sets, for each type */
  private static double conditionLimit(Type type) {
    return type == Type.DOUBLE ? 1e15 : 1e36;
  }

  //==== Sets of matrices: the errors don't exceed the precision of the type ==================

  @ParameterizedTest(name = "{0}")
  @EnumSource(Type.class)
  @DisplayName("solveAccurately(), solveAccurately(Matrix) and inverseAccurately() are accurate for a set of matrices, with and without scaling")
  void testAccurateSolutionsAreAccurate(Type type) {
    final List<String> failures = new ArrayList<>();
    int count = 0;
    for (final int n : new int[] {10, 20, 30, 40, 60})
      for (final int k : new int[] {1, 2, 3, 4})
        for (final double density : new double[] {0.5, 1.0})
          for (final boolean scaled : new boolean[] {false, true}) {
            final TestSystem system = TestSystem.lu(n, k, density, 1, scaled ? 1000 + n + k : 0, type);
            if (system.condition > conditionLimit(type) || system.condition < 1e3)
              continue;
            count++;
            for (final boolean scaling : new boolean[] {true, false}) {
              final String name = system + (scaling ? "" : ", without scaling");
              checkNormwise(failures, name + " solveAccurately()",
                  column(type.matrix(system.matrix, scaling).solveAccurately(system.vector)), column(system.solution), type);
              checkNormwise(failures, name + " solveAccurately(Matrix)",
                  bigDecimals(type.matrix(system.matrix, scaling).solveAccurately(system.matrixB).getData()), system.matrixSolution, type);
              checkNormwise(failures, name + " inverseAccurately()",
                  bigDecimals(type.matrix(system.matrix, scaling).inverseAccurately().getData()), system.inverse, type);
            }
          }
    assertThat(count).as("The number of matrices in the set").isGreaterThanOrEqualTo(20);
    assertThat(failures).as("Inaccurate solutions").isEmpty();
  }

  @ParameterizedTest(name = "{0}")
  @EnumSource(Type.class)
  @DisplayName("solveSPDAccurately() is accurate for a set of matrices, with and without scaling")
  void testAccurateSPDSolutionsAreAccurate(Type type) {
    final List<String> failures = new ArrayList<>();
    int count = 0;
    for (final int n : new int[] {10, 20, 30, 40})
      for (final int k : new int[] {1, 2, 3})
        for (final double density : new double[] {0.5, 1.0})
          for (final int seed : new int[] {1, 2}) {
            final TestSystem system = TestSystem.spd(n, k, density, seed, type);
            if (system.condition > conditionLimit(type) || system.condition < 1e3)
              continue;
            count++;
            for (final boolean scaling : new boolean[] {true, false})
              checkNormwise(failures, system + (scaling ? "" : ", without scaling") + " solveSPDAccurately()",
                  column(type.matrix(system.matrix, scaling).solveSPDAccurately(system.vector)), column(system.solution), type);
          }
    assertThat(count).as("The number of matrices in the set").isGreaterThanOrEqualTo(20);
    assertThat(failures).as("Inaccurate solutions").isEmpty();
  }

  //==== Selected matrices: the solutions are correctly rounded ===============================

  @ParameterizedTest(name = "{0}")
  @EnumSource(Type.class)
  @DisplayName("For a selected ill-conditioned matrix, the accurate solutions are the correctly rounded exact ones")
  void testAccurateSolutionsAreCorrectlyRounded(Type type) {
    final TestSystem system = type == Type.DOUBLE    ? TestSystem.lu(20, 4, 0.7, 1, 0, type)
                            : type == Type.QUADRUPLE ? TestSystem.lu(40, 4, 0.7, 4, 0, type)
                            :                          TestSystem.lu(40, 4, 1.0, 1, 0, type);
    assertIllConditioned(system, column(type.matrix(system.matrix).solve(system.vector)), type);

    assertCorrectlyRounded(system + " solveAccurately()",
        column(type.matrix(system.matrix).solveAccurately(system.vector)), column(system.solution), type);
    assertCorrectlyRounded(system + " solveAccurately(Matrix)",
        bigDecimals(type.matrix(system.matrix).solveAccurately(system.matrixB).getData()), system.matrixSolution, type);

    // The elements of the inverse that are exactly 0 are found with errors negligible in comparison with the greatest ones
    final List<String> failures = new ArrayList<>();
    final BigDecimal[][] inverse = bigDecimals(type.matrix(system.matrix).inverseAccurately().getData());
    checkNormwise(failures, system + " inverseAccurately()", inverse, system.inverse, type);
    for (int i = 0; i < system.size; i++)
      for (int j = 0; j < system.size; j++)
        if (system.inverse[i][j].signum() != 0 && inverse[i][j].compareTo(system.inverse[i][j]) != 0)
          failures.add(String.format("%s inverseAccurately(): [%d][%d] = %s, expected %s", system, i, j, inverse[i][j], system.inverse[i][j]));
    assertThat(failures).as("Inexact elements of the inverse").isEmpty();
  }

  @ParameterizedTest(name = "{0}")
  @EnumSource(Type.class)
  @DisplayName("For a selected ill-conditioned SPD matrix, the accurate solution is the correctly rounded exact one")
  void testAccurateSPDSolutionIsCorrectlyRounded(Type type) {
    final TestSystem system = type == Type.DOUBLE    ? TestSystem.spd(20, 3, 1.0, 1, type)
                            : type == Type.QUADRUPLE ? TestSystem.spd(40, 3, 1.0, 1, type)
                            :                          TestSystem.spd(40, 3, 1.0, 2, type);
    assertIllConditioned(system, column(type.matrix(system.matrix).solveSPD(system.vector)), type);
    assertCorrectlyRounded(system + " solveSPDAccurately()",
        column(type.matrix(system.matrix).solveSPDAccurately(system.vector)), column(system.solution), type);
  }

  @ParameterizedTest(name = "{0}")
  @EnumSource(value = Type.class, names = {"QUADRUPLE", "BIGDECIMAL"})
  @DisplayName("For a matrix at the limit of the convergence, the refinement goes on as long as the corrections decrease")
  void testSlowRefinementIsAccurate(Type type) {
    final TestSystem system = TestSystem.lu(60, 4, 0.9, 2, 0, type);
    assertIllConditioned(system, column(type.matrix(system.matrix).solve(system.vector)), type);

    assertCorrectlyRounded(system + " solveAccurately()",
        column(type.matrix(system.matrix).solveAccurately(system.vector)), column(system.solution), type);
    final List<String> failures = new ArrayList<>();
    checkNormwise(failures, system + " solveAccurately(Matrix)",
        bigDecimals(type.matrix(system.matrix).solveAccurately(system.matrixB).getData()), system.matrixSolution, type);
    assertThat(failures).as("Inaccurate solutions").isEmpty();
  }

  @ParameterizedTest(name = "{0}")
  @EnumSource(Type.class)
  @DisplayName("Beyond the limits of applicability, the accurate solution is not worse than the simple one")
  void testAccurateSolutionIsNotWorseBeyondLimits(Type type) {
    // The Cholesky factor of L * L^T is exact, and so the simple solution is accurate, despite the condition number;
    // a correction found with the same decomposition is noise, without the check of its size the error was up to 1e59
    final TestSystem system = type == Type.DOUBLE ? TestSystem.cholesky(60, 6, 1.0, 1, type)
                                                  : TestSystem.cholesky(80, 8, 1.0, 1, type);
    assertThat(system.condition).as("%s: the condition number", system).isGreaterThan(1 / type.epsilon.doubleValue() * 1e10);
    final double simpleError = relativeError(column(type.matrix(system.matrix).solveSPD(system.vector)), system.solution);
    assertThat(simpleError).as("%s: the error of the simple solution", system).isLessThan(type.epsilon.doubleValue() * 100);
    final double accurateError = relativeError(column(type.matrix(system.matrix).solveSPDAccurately(system.vector)), system.solution);
    assertThat(accurateError).as("%s: the error of the accurate solution", system).isLessThanOrEqualTo(simpleError);
  }

  //==== Checks ==============================================================================

  /** The greatest error relative to the greatest element of the exact solution */
  private static double relativeError(BigDecimal[][] actual, BigDecimal[] exact) {
    BigDecimal max = BigDecimal.ZERO, maxError = BigDecimal.ZERO;
    for (int i = 0; i < exact.length; i++) {
      max = max.max(exact[i].abs());
      maxError = maxError.max(actual[i][0].subtract(exact[i]).abs());
    }
    return maxError.divide(max, MathContext.DECIMAL64).doubleValue();
  }

  /**
   * Checks that, in each column, the errors don't exceed the precision of the type relative to the greatest
   * element of the exact solution (for a zero column, the solution must be zero)
   */
  private static void checkNormwise(List<String> failures, String name, BigDecimal[][] actual, BigDecimal[][] expected, Type type) {
    final int rows = expected.length, columns = expected[0].length;
    for (int j = 0; j < columns; j++) {
      BigDecimal max = BigDecimal.ZERO, maxError = BigDecimal.ZERO;
      for (int i = 0; i < rows; i++) {
        max = max.max(expected[i][j].abs());
        maxError = maxError.max(actual[i][j].subtract(expected[i][j]).abs());
      }
      if (maxError.compareTo(max.multiply(type.epsilon)) > 0) {
        failures.add(String.format("%s, column %d: error %.3e of the greatest element", name, j,
            maxError.divide(max.signum() == 0 ? BigDecimal.ONE : max, MathContext.DECIMAL64)));
        return;
      }
    }
  }

  /** The solution must be exactly the correctly rounded exact one */
  private static void assertCorrectlyRounded(String name, BigDecimal[][] actual, BigDecimal[][] exact, Type type) {
    final List<String> failures = new ArrayList<>();
    for (int i = 0; i < exact.length; i++)
      for (int j = 0; j < exact[0].length; j++) {
        final BigDecimal expected = type.rounded(exact[i][j]);
        if (actual[i][j].compareTo(expected) != 0)
          failures.add(String.format("[%d][%d] = %s, expected %s", i, j, actual[i][j], expected));
      }
    assertThat(failures).as("%s: elements differing from the correctly rounded exact solution", name).isEmpty();
  }

  /** The simple solution must have an error of at least 1000 units of the precision, so that the refinement has something to do */
  private static void assertIllConditioned(TestSystem system, BigDecimal[][] simpleSolution, Type type) {
    BigDecimal max = BigDecimal.ZERO, maxError = BigDecimal.ZERO;
    for (int i = 0; i < system.size; i++) {
      max = max.max(system.solution[i].abs());
      maxError = maxError.max(simpleSolution[i][0].subtract(system.solution[i]).abs());
    }
    assertThat(maxError).as("%s: the error of the simple solution", system)
                        .isGreaterThan(max.multiply(type.epsilon).multiply(BigDecimal.valueOf(1000)));
  }

  //==== Conversions =========================================================================

  private static double[][] toDoubles(BigDecimal[][] data) {
    final double[][] result = new double[data.length][data[0].length];
    for (int i = 0; i < data.length; i++)
      for (int j = 0; j < data[0].length; j++) {
        result[i][j] = data[i][j].doubleValue();
        assert new BigDecimal(result[i][j]).compareTo(data[i][j]) == 0 : "Inexact double value";
      }
    return result;
  }

  private static BigDecimal toBigDecimal(Number value) {
    return value instanceof Quadruple  ? ((Quadruple)value).bigDecimalValue()
         : value instanceof BigDecimal ? (BigDecimal)value
         :                               new BigDecimal(value.doubleValue());
  }

  /** A vector as a matrix of one column */
  private static BigDecimal[][] column(Number[] vector) {
    final BigDecimal[][] result = new BigDecimal[vector.length][1];
    for (int i = 0; i < vector.length; i++)
      result[i][0] = toBigDecimal(vector[i]);
    return result;
  }

  private static BigDecimal[][] bigDecimals(Number[][] data) {
    final BigDecimal[][] result = new BigDecimal[data.length][data[0].length];
    for (int i = 0; i < data.length; i++)
      for (int j = 0; j < data[0].length; j++)
        result[i][j] = toBigDecimal(data[i][j]);
    return result;
  }

  //==== Test systems ========================================================================

  /** A matrix with its exact inverse, the right-hand sides {@code b} and {@code B}, and the exact solutions */
  private static final class TestSystem {
    final String description;
    final int size;
    final BigDecimal[][] matrix, inverse, matrixB, matrixSolution;
    final BigDecimal[] vector, solution;
    final double condition;

    /**
     * {@code A = L * U}, with the rows multiplied by random powers of 2 (or 10, for {@code BigDecimalMatrix}),
     * if {@code scaleSeed != 0}. {@code b} and {@code B} are random, their rows are scaled in the same way,
     * so that the solutions remain the same.
     */
    static TestSystem lu(int n, int k, double density, int seed, int scaleSeed, Type type) {
      final Random random = new Random(seed * 1000 + n * 10 + k);
      final long[][] l = new long[n][n], u = new long[n][n];
      for (int i = 0; i < n; i++) {
        l[i][i] = u[i][i] = 1;
        for (int j = 0; j < i; j++) {
          if (random.nextDouble() < density) l[i][j] = random.nextInt(2 * k + 1) - k;
          if (random.nextDouble() < density) u[j][i] = random.nextInt(2 * k + 1) - k;
        }
      }
      final BigDecimal[] scales = rowScales(n, scaleSeed, type);
      final BigDecimal[][] matrix = scaleRows(toBigDecimals(multiply(l, u)), scales);
      // (S * A)^-1 = A^-1 * S^-1
      final BigDecimal[][] inverse = toBigDecimals(multiply(inverseOfUpper(u), inverseOfLower(l)));
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          inverse[i][j] = inverse[i][j].divide(scales[j]);
      return new TestSystem(String.format("%s %dx%d, k = %d, density %.1f, seed %d%s", type, n, n, k, density, seed,
                            scaleSeed == 0 ? "" : ", scaled"), matrix, inverse, random, scales, type);
    }

    /** {@code A = L * L^T}, generated as {@link #lu(int, int, double, int, int, Type)} with {@code U = L^T} */
    static TestSystem cholesky(int n, int k, double density, int seed, Type type) {
      final Random random = new Random(seed * 1000 + n * 10 + k);
      final long[][] l = new long[n][n], lt = new long[n][n];
      for (int i = 0; i < n; i++) {
        l[i][i] = 1;
        for (int j = 0; j < i; j++) {
          if (random.nextDouble() < density) l[i][j] = random.nextInt(2 * k + 1) - k;
          if (random.nextDouble() < density) random.nextInt(2 * k + 1);     // The element of U in lu()
        }
      }
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          lt[i][j] = l[j][i];
      return new TestSystem(String.format("%s L*L^T %dx%d, k = %d, density %.1f, seed %d", type, n, n, k, density, seed),
                            toBigDecimals(multiply(l, lt)), toBigDecimals(multiply(inverseOfUpper(lt), inverseOfLower(l))),
                            random, rowScales(n, 0, type), type);
    }

    /** {@code A = L * diag(2^e) * L^T}, {@code e} is 1 or 3 */
    static TestSystem spd(int n, int k, double density, int seed, Type type) {
      final Random random = new Random(seed * 1000 + n * 10 + k);
      final long[][] l = new long[n][n], dlt = new long[n][n], lt = new long[n][n];
      final int[] e = new int[n];
      for (int i = 0; i < n; i++) {
        l[i][i] = 1;
        for (int j = 0; j < i; j++)
          if (random.nextDouble() < density) l[i][j] = random.nextInt(2 * k + 1) - k;
        e[i] = random.nextBoolean() ? 1 : 3;
      }
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
          dlt[i][j] = l[j][i] << e[i];
          lt[i][j] = l[j][i];
        }
      final BigInteger[][] inverseOfL = inverseOfLower(l), inverseOfLt = inverseOfUpper(lt);
      final BigDecimal[][] inverse = new BigDecimal[n][n];           // L^-T * diag(2^-e) * L^-1
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
          BigDecimal sum = BigDecimal.ZERO;
          for (int m = 0; m < n; m++)
            sum = sum.add(new BigDecimal(inverseOfLt[i][m].multiply(inverseOfL[m][j])).divide(BigDecimal.valueOf(1L << e[m])));
          inverse[i][j] = sum;
        }
      final BigDecimal[] scales = rowScales(n, 0, type);
      return new TestSystem(String.format("%s SPD %dx%d, k = %d, density %.1f, seed %d", type, n, n, k, density, seed),
                            toBigDecimals(multiply(l, dlt)), inverse, random, scales, type);
    }

    private TestSystem(String description, BigDecimal[][] matrix, BigDecimal[][] inverse, Random random, BigDecimal[] scales, Type type) {
      this.description = description;
      this.size = matrix.length;
      this.matrix = matrix;
      this.inverse = inverse;
      vector = new BigDecimal[size];
      for (int i = 0; i < size; i++)
        vector[i] = randomValue(random, type).multiply(scales[i]);
      matrixB = new BigDecimal[size][size];
      for (int i = 0; i < size; i++)
        for (int j = 0; j < size; j++)
          matrixB[i][j] = j < COLUMNS ? randomValue(random, type).multiply(scales[i]) : BigDecimal.ZERO;
      solution = multiply(inverse, vector);
      matrixSolution = new BigDecimal[size][size];
      for (int j = 0; j < size; j++) {
        final BigDecimal[] columnB = new BigDecimal[size];
        for (int i = 0; i < size; i++)
          columnB[i] = matrixB[i][j];
        final BigDecimal[] columnX = multiply(inverse, columnB);
        for (int i = 0; i < size; i++)
          matrixSolution[i][j] = columnX[i];
      }
      condition = normInf(matrix) * normInf(inverse);
    }

    @Override
    public String toString() {
      return String.format("%s (condition number %.1e)", description, condition);
    }

    /** A random value from -1 to 1 with 53 significant bits; for BigDecimalMatrix, its decimal form (as BigDecimal.valueOf()) */
    private static BigDecimal randomValue(Random random, Type type) {
      final double value = random.nextDouble() * 2 - 1;
      return type.isDecimal() ? BigDecimal.valueOf(value) : new BigDecimal(value);
    }

    private static BigDecimal[] rowScales(int n, int scaleSeed, Type type) {
      final BigDecimal[] scales = new BigDecimal[n];
      final Random random = new Random(scaleSeed);
      for (int i = 0; i < n; i++)
        scales[i] = scaleSeed == 0      ? BigDecimal.ONE
                  : type.isDecimal()    ? BigDecimal.ONE.scaleByPowerOfTen(random.nextInt(61) - 30)
                  :                       new BigDecimal(Math.scalb(1.0, random.nextInt(201) - 100));
      return scales;
    }

    private static BigDecimal[][] scaleRows(BigDecimal[][] matrix, BigDecimal[] scales) {
      for (int i = 0; i < matrix.length; i++)
        for (int j = 0; j < matrix.length; j++)
          matrix[i][j] = matrix[i][j].multiply(scales[i]);
      return matrix;
    }

    private static BigInteger[][] multiply(long[][] a, long[][] b) {
      final int n = a.length;
      final BigInteger[][] result = new BigInteger[n][n];
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
          long sum = 0;
          for (int k = 0; k < n; k++)
            sum = Math.addExact(sum, Math.multiplyExact(a[i][k], b[k][j]));
          result[i][j] = BigInteger.valueOf(sum);
        }
      return result;
    }

    private static BigInteger[][] multiply(BigInteger[][] a, BigInteger[][] b) {
      final int n = a.length;
      final BigInteger[][] result = new BigInteger[n][n];
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
          BigInteger sum = BigInteger.ZERO;
          for (int k = 0; k < n; k++)
            sum = sum.add(a[i][k].multiply(b[k][j]));
          result[i][j] = sum;
        }
      return result;
    }

    private static BigDecimal[] multiply(BigDecimal[][] a, BigDecimal[] x) {
      final BigDecimal[] result = new BigDecimal[x.length];
      for (int i = 0; i < x.length; i++) {
        BigDecimal sum = BigDecimal.ZERO;
        for (int j = 0; j < x.length; j++)
          sum = sum.add(a[i][j].multiply(x[j]));
        result[i] = sum;
      }
      return result;
    }

    /** The exact inverse of a lower triangular integer matrix with ones on the diagonal */
    private static BigInteger[][] inverseOfLower(long[][] l) {
      final int n = l.length;
      final BigInteger[][] result = new BigInteger[n][n];
      for (int j = 0; j < n; j++) {
        for (int i = 0; i < j; i++)
          result[i][j] = BigInteger.ZERO;
        result[j][j] = BigInteger.ONE;
        for (int i = j + 1; i < n; i++) {
          BigInteger sum = BigInteger.ZERO;
          for (int k = j; k < i; k++)
            sum = sum.add(BigInteger.valueOf(l[i][k]).multiply(result[k][j]));
          result[i][j] = sum.negate();
        }
      }
      return result;
    }

    private static BigInteger[][] inverseOfUpper(long[][] u) {
      final int n = u.length;
      final long[][] transposed = new long[n][n];
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          transposed[i][j] = u[j][i];
      final BigInteger[][] inverse = inverseOfLower(transposed), result = new BigInteger[n][n];
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          result[i][j] = inverse[j][i];
      return result;
    }

    private static BigDecimal[][] toBigDecimals(BigInteger[][] data) {
      final BigDecimal[][] result = new BigDecimal[data.length][data.length];
      for (int i = 0; i < data.length; i++)
        for (int j = 0; j < data.length; j++)
          result[i][j] = new BigDecimal(data[i][j]);
      return result;
    }

    private static double normInf(BigDecimal[][] matrix) {
      double max = 0;
      for (final BigDecimal[] row : matrix) {
        double sum = 0;
        for (final BigDecimal value : row)
          sum += value.abs().doubleValue();
        max = Math.max(max, sum);
      }
      return max;
    }
  }

}
