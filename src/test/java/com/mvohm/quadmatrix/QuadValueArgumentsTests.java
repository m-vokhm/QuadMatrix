/*

 Copyright 2021 M.Vokhmentsev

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

import java.math.BigDecimal;
import java.util.List;
import java.util.Random;
import java.util.function.Function;
import java.util.stream.Stream;

import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

import com.mvohm.quadruple.QuadValue;
import com.mvohm.quadruple.Quadruple;

/**
 * Arrays and scalars of {@link QuadValue} are accepted wherever {@link Quadruple} ones are, and give the same results;
 * the methods returning {@code QuadValue} return the same values as their counterparts returning {@code Quadruple}.
 */
class QuadValueArgumentsTests {

  private static final int SIZE = 6;
  private static final Random RANDOM = new Random(20261218);

  /** A symmetric matrix with a dominant positive diagonal, i.e. positive definite, with full 128-bit mantissas */
  private static final Quadruple[][] DATA = symmetricMatrix();
  private static final Quadruple[][] OTHER = randomMatrix();
  private static final Quadruple[] VECTOR = OTHER[0];

  private static final List<Function<Number[][], Matrix>> CONSTRUCTORS =
      List.of(DoubleMatrix::new, QuadrupleMatrix::new, BigDecimalMatrix::new);

  private interface Operation { Object perform(Matrix matrix, boolean withQuadValues); }

  static Stream<Arguments> operations() {
    final List<Object[]> operations = List.of(
        op("solve(Number[])",              (m, v) -> m.solve(vector(v))),
        op("solveSPD(Number[])",           (m, v) -> m.solveSPD(vector(v))),
        op("solveAccurately(Number[])",    (m, v) -> m.solveAccurately(vector(v))),
        op("solveSPDAccurately(Number[])", (m, v) -> m.solveSPDAccurately(vector(v))),
        op("multiply(Number[])",           (m, v) -> m.multiply(vector(v))),
        op("solve(Number[][])",            (m, v) -> m.solve(matrix(v)).getData()),
        op("solveAccurately(Number[][])",  (m, v) -> m.solveAccurately(matrix(v)).getData()),
        op("multiply(Number[][])",         (m, v) -> m.multiply(matrix(v)).getData()),
        op("add(Number[][])",              (m, v) -> m.add(matrix(v)).getData()),
        op("subtract(Number[][])",         (m, v) -> m.subtract(matrix(v)).getData()),
        op("multiply(Number)",             (m, v) -> m.multiply(v ? new QuadValue(OTHER[1][2]) : (Number)OTHER[1][2]).getData()));
    return CONSTRUCTORS.stream().flatMap(c -> operations.stream().map(o -> {
      final Matrix matrix = c.apply(DATA);
      return Arguments.of(matrix.getClass().getSimpleName(), o[0], matrix, o[1]);
    }));
  }

  private static Object[] op(String name, Operation operation) { return new Object[] {name, operation}; }

  static Stream<Arguments> matrices() {
    return CONSTRUCTORS.stream().map(c -> Arguments.of(c.apply(DATA).getClass().getSimpleName(), c));
  }

  @ParameterizedTest(name = "new {0}(QuadValue[][])")
  @MethodSource("matrices")
  @DisplayName("Constructors with QuadValue[][] create the same matrices as with Quadruple[][]")
  void testConstructor(String name, Function<Number[][], Matrix> constructor) {
    assertThat(constructor.apply(matrix(true))).isEqualTo(constructor.apply(matrix(false)));
  }

  @ParameterizedTest(name = "{0}.{1} with QuadValue")
  @MethodSource("operations")
  @DisplayName("Operations with QuadValue arguments give the same results as with Quadruple ones")
  void testOperation(String name, String operationName, Matrix matrix, Operation operation) {
    final Object expected = operation.perform(matrix, false);
    final Object actual = operation.perform(matrix, true);
    assertThat(actual).isEqualTo(expected);
  }

  @ParameterizedTest(name = "{0}")
  @MethodSource("matrices")
  @DisplayName("The methods returning QuadValue return the same values as those returning Quadruple")
  void testGetters(String name, Function<Number[][], Matrix> constructor) {
    final Matrix matrix = constructor.apply(DATA);
    assertThat(matrix.getQuadValueSolution()).isNull();
    assertThat(matrix.getQuadValueMatrixSolution()).isNull();
    assertSameValues(matrix.getQuadValueData(), matrix.getQuadrupleData());
    assertSameValues(matrix.determinantAsQuadValue(), matrix.determinantAsQuadruple());
    assertSameValues(matrix.normAsQuadValue(), matrix.normAsQuadruple());

    matrix.solve(VECTOR);
    assertSameValues(matrix.getQuadValueSolution(), matrix.getQuadrupleSolution());
    matrix.solve(OTHER);
    assertSameValues(matrix.getQuadValueMatrixSolution(), matrix.getQuadrupleMatrixSolution());
    assertSameValues(matrix.inverse().getQuadValueData(), matrix.inverse().getQuadrupleData());
  }

  /*
   * A finite Quadruple or QuadValue beyond the range of double used to be rejected by multiply(Number)
   */

  static Stream<Arguments> hugeScalars() {
    final Quadruple huge = new Quadruple("3.5e400");
    return Stream.of(
        Arguments.of("QuadrupleMatrix", "Quadruple", (Function<Number[][], Matrix>)QuadrupleMatrix::new, huge),
        Arguments.of("QuadrupleMatrix", "QuadValue", (Function<Number[][], Matrix>)QuadrupleMatrix::new, new QuadValue(huge)),
        Arguments.of("BigDecimalMatrix", "Quadruple", (Function<Number[][], Matrix>)BigDecimalMatrix::new, huge),
        Arguments.of("BigDecimalMatrix", "QuadValue", (Function<Number[][], Matrix>)BigDecimalMatrix::new, new QuadValue(huge)));
  }

  @ParameterizedTest(name = "{0}.multiply({1} 3.5e400)")
  @MethodSource("hugeScalars")
  @DisplayName("multiply(Number) accepts finite values beyond the range of double")
  void testMultiplicationByHugeScalar(String name, String type, Function<Number[][], Matrix> constructor, Number scalar) {
    final Quadruple factor = new Quadruple("3.5e400");
    final Quadruple[][] expected = new Quadruple[SIZE][SIZE];
    for (int i = 0; i < SIZE; i++)
      for (int j = 0; j < SIZE; j++)
        expected[i][j] = Quadruple.multiply(DATA[i][j], factor);
    final Matrix product = constructor.apply(DATA).multiply(scalar);
    if (product instanceof QuadrupleMatrix) {
      assertThat(product.getQuadrupleData()).isEqualTo(expected);
    } else {
      final BigDecimal[][] actual = product.getBigDecimalData();
      for (int i = 0; i < SIZE; i++)
        for (int j = 0; j < SIZE; j++)       // The default precision of BigDecimalMatrix is 40 digits, Quadruple has 38-39
          assertThat(actual[i][j].subtract(expected[i][j].bigDecimalValue()).abs()
              .compareTo(actual[i][j].abs().movePointLeft(37))).as("element [%s][%s]", i, j).isLessThan(0);
    }
  }

  @Test
  @DisplayName("multiply(Number) of DoubleMatrix rejects finite values beyond the range of double")
  void testDoubleMatrixMultiplicationByHugeScalar() {
    assertThatThrownBy(() -> new DoubleMatrix(DATA).multiply(new QuadValue("3.5e400")))
        .isExactlyInstanceOf(IllegalArgumentException.class);
  }

  /* ****************************************************************************** */

  private static Number[] vector(boolean withQuadValues) {
    return withQuadValues ? toQuadValues(VECTOR) : VECTOR;
  }

  private static Number[][] matrix(boolean withQuadValues) {
    if (!withQuadValues) return OTHER;
    final QuadValue[][] result = new QuadValue[SIZE][];
    for (int i = 0; i < SIZE; i++)
      result[i] = toQuadValues(OTHER[i]);
    return result;
  }

  private static QuadValue[] toQuadValues(Quadruple[] source) {
    final QuadValue[] result = new QuadValue[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = new QuadValue(source[i]);
    return result;
  }

  private static void assertSameValues(QuadValue actual, Quadruple expected) {
    assertThat(actual.compareTo(expected)).as("%s vs %s", actual, expected).isZero();
    assertThat(new Quadruple(actual)).isEqualTo(expected);
  }

  private static void assertSameValues(QuadValue[] actual, Quadruple[] expected) {
    assertThat(actual.length).isEqualTo(expected.length);
    for (int i = 0; i < expected.length; i++)
      assertSameValues(actual[i], expected[i]);
  }

  private static void assertSameValues(QuadValue[][] actual, Quadruple[][] expected) {
    assertThat(actual.length).isEqualTo(expected.length);
    for (int i = 0; i < expected.length; i++)
      assertSameValues(actual[i], expected[i]);
  }

  /** A random value in [-1, 1) using all the 128 bits of the mantissa */
  private static Quadruple randomValue() {
    final Quadruple q = new Quadruple(RANDOM.nextBoolean(), Quadruple.EXPONENT_OF_ONE - 1 - RANDOM.nextInt(3),
                                      RANDOM.nextLong(), RANDOM.nextLong());
    return q;
  }

  private static Quadruple[][] randomMatrix() {
    final Quadruple[][] result = new Quadruple[SIZE][SIZE];
    for (int i = 0; i < SIZE; i++)
      for (int j = 0; j < SIZE; j++)
        result[i][j] = randomValue();
    return result;
  }

  private static Quadruple[][] symmetricMatrix() {
    final Quadruple[][] result = new Quadruple[SIZE][SIZE];
    for (int i = 0; i < SIZE; i++) {
      for (int j = 0; j < i; j++)
        result[i][j] = result[j][i] = randomValue();
      result[i][i] = Quadruple.add(randomValue().abs(), SIZE);
    }
    return result;
  }

}
