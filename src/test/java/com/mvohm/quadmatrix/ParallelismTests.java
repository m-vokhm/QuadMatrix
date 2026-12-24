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
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.util.List;
import java.util.Random;
import java.util.function.Function;
import java.util.stream.Stream;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

/**
 * {@link Matrix#setParallelismThreshold(int)} and {@link Matrix#getParallelismThreshold()};
 * the results of the operations performed in parallel are the same as those performed in a single thread.
 */
class ParallelismTests {

  /** Odd, to have subranges of different lengths */
  private static final int SIZE = 67;
  private static final Random RANDOM = new Random(20261224);
  private static final double[][] DATA = randomMatrix();
  private static final double[][] OTHER = randomMatrix();
  private static final double[] VECTOR = OTHER[0];
  private static final double[][] SPD = spdMatrix(DATA);

  private static final List<Function<double[][], Matrix>> CONSTRUCTORS =
      List.of(DoubleMatrix::new, QuadrupleMatrix::new, BigDecimalMatrix::new);

  private int savedThreshold;

  @BeforeEach
  void saveThreshold() {
    savedThreshold = Matrix.getParallelismThreshold();
  }

  @AfterEach
  void restoreThreshold() {
    Matrix.setParallelismThreshold(savedThreshold);
  }

  //==== The threshold =============================

  @Test
  @DisplayName("The default threshold is 50")
  void testDefaultThreshold() {
    Matrix.setParallelismThreshold(0);
    assertThat(Matrix.getParallelismThreshold()).isEqualTo(Parallel.DEFAULT_THRESHOLD).isEqualTo(50);
  }

  @Test
  @DisplayName("getParallelismThreshold() returns the value set with setParallelismThreshold()")
  void testThresholdIsSet() {
    for (final int threshold : new int[] {20, 21, 50, 1000, Integer.MAX_VALUE}) {
      Matrix.setParallelismThreshold(threshold);
      assertThat(Matrix.getParallelismThreshold()).isEqualTo(threshold);
    }
  }

  @Test
  @DisplayName("setParallelismThreshold() with 0 or a negative value sets the default threshold")
  void testNonPositiveThresholdSetsDefault() {
    for (final int threshold : new int[] {0, -1, -100, Integer.MIN_VALUE}) {
      Matrix.setParallelismThreshold(1000);
      Matrix.setParallelismThreshold(threshold);
      assertThat(Matrix.getParallelismThreshold()).isEqualTo(Parallel.DEFAULT_THRESHOLD);
    }
  }

  @Test
  @DisplayName("setParallelismThreshold() with a value from 1 to 19 throws IllegalArgumentException and keeps the threshold")
  void testTooSmallThresholdThrowsException() {
    Matrix.setParallelismThreshold(1000);
    for (final int threshold : new int[] {1, 2, 10, 19}) {
      assertThatThrownBy(() -> Matrix.setParallelismThreshold(threshold))
          .isInstanceOf(IllegalArgumentException.class)
          .hasMessageContaining("setParallelismThreshold").hasMessageContaining("20");
      assertThat(Matrix.getParallelismThreshold()).isEqualTo(1000);
    }
  }

  //==== The results ===============================

  private interface Operation { Object perform(Matrix matrix); }

  static Stream<Arguments> operations() {
    final List<Object[]> operations = List.of(
        op("solve(Matrix)",             m -> m.solve(OTHER).getData()),
        op("solveAccurately(Matrix)",   m -> m.solveAccurately(OTHER).getData()),
        op("inverse()",                 m -> m.inverse().getData()),
        op("inverseAccurately()",       m -> m.inverseAccurately().getData()),
        op("multiply(Matrix)",          m -> m.multiply(new DoubleMatrix(OTHER)).getData()),
        op("solve(double[])",           m -> m.solve(VECTOR)),
        op("solveAccurately(double[])", m -> m.solveAccurately(VECTOR)),
        op("determinant()",             m -> m.determinant()),
        spdOp("solveSPD(double[])",           m -> m.solveSPD(VECTOR)),
        spdOp("solveSPDAccurately(double[])", m -> m.solveSPDAccurately(VECTOR))
    );
    return CONSTRUCTORS.stream().flatMap(constructor -> operations.stream().map(op ->
        Arguments.of(constructor.apply(DATA).getClass().getSimpleName(), op[0], constructor, op[1], op[2])));
  }

  @ParameterizedTest(name = "{0}.{1}")
  @MethodSource("operations")
  @DisplayName("The results computed in parallel are the same as those computed in a single thread")
  void testParallelResultsAreTheSame(String className, String opName, Function<double[][], Matrix> constructor,
                                     double[][] data, Operation operation) {
    Matrix.setParallelismThreshold(Integer.MAX_VALUE);
    final Object expected = operation.perform(constructor.apply(data));
    Matrix.setParallelismThreshold(Parallel.MIN_THRESHOLD);
    final Object actual = operation.perform(constructor.apply(data));

    assertThat(actual)
        .withFailMessage("%s.%s computed in parallel differs from that computed in a single thread", className, opName)
        .isEqualTo(expected);
  }

  static Stream<Arguments> constructors() {
    return CONSTRUCTORS.stream().map(constructor -> Arguments.of(constructor.apply(DATA).getClass().getSimpleName(), constructor));
  }

  @ParameterizedTest(name = "{0}")
  @MethodSource("constructors")
  @DisplayName("In parallel, the Cholesky decomposition reports the first wrong row, asymmetric or not positively defined")
  void testParallelCholeskyErrorsAreDetectedInOrder(String className, Function<double[][], Matrix> constructor) {
    Matrix.setParallelismThreshold(Parallel.MIN_THRESHOLD);
    assertThat(choleskyError(constructor, 10, 40)).as("Not positively defined row 10, asymmetric row 40").isEqualTo("NON_SPD");
    assertThat(choleskyError(constructor, 40, 10)).as("Not positively defined row 40, asymmetric row 10").isEqualTo("ASYMMETRIC");
  }

  /** The error code after solveSPD() of the SPD matrix spoiled at the given rows */
  private static String choleskyError(Function<double[][], Matrix> constructor, int nonSpdRow, int asymmetricRow) {
    final double[][] data = spdMatrix(DATA);
    data[nonSpdRow][nonSpdRow] = -1;
    data[asymmetricRow][asymmetricRow / 2] += 0.5;
    final Matrix matrix = constructor.apply(data);
    assertThatThrownBy(() -> matrix.solveSPD(VECTOR)).isInstanceOf(IllegalArgumentException.class);
    return matrix.getErrorCode();
  }

  private static Object[] op(String name, Operation operation) {
    return new Object[] {name, DATA, operation};
  }

  private static Object[] spdOp(String name, Operation operation) {
    return new Object[] {name, SPD, operation};
  }

  /** a * a^T + SIZE / 10 * I */
  private static double[][] spdMatrix(double[][] a) {
    final double[][] result = new double[SIZE][SIZE];
    for (int i = 0; i < SIZE; i++)
      for (int j = 0; j < SIZE; j++) {
        double sum = i == j ? SIZE / 10.0 : 0;
        for (int k = 0; k < SIZE; k++)
          sum += a[i][k] * a[j][k];
        result[i][j] = sum;
      }
    return result;
  }

  private static double[][] randomMatrix() {
    final double[][] result = new double[SIZE][SIZE];
    for (int i = 0; i < SIZE; i++)
      for (int j = 0; j < SIZE; j++)
        result[i][j] = RANDOM.nextDouble() - 0.5;
    return result;
  }

}
