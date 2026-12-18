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
import java.util.ArrayList;
import java.util.List;
import java.util.function.Function;
import java.util.stream.Stream;

import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

import com.mvohm.quadruple.QuadValue;
import com.mvohm.quadruple.Quadruple;

/**
 * The elements of an argument of type {@code Number[]} or {@code Number[][]} must all be of the same type,
 * one of {@code Double}, {@code BigDecimal}, {@code Quadruple} and {@code QuadValue}; the type of the array itself
 * doesn't matter. The same types are allowed for the scalar argument of {@code multiply(Number)}.
 */
class ArgumentTypesTests {

  private static final String TYPES = "Double, BigDecimal, Quadruple or QuadValue";
  private static final double[][] SAMPLE_DATA = {{2, 1}, {1, 3}};

  private interface MatrixOperation { Object perform(Matrix matrix, Number[][] argument); }
  private interface VectorOperation { Object perform(Matrix matrix, Number[] argument); }

  private static final List<Function<Number[][], Matrix>> CONSTRUCTORS =
      List.of(DoubleMatrix::new, QuadrupleMatrix::new, BigDecimalMatrix::new);

  private static List<Matrix> matrices() {
    return List.of(new DoubleMatrix(SAMPLE_DATA), new QuadrupleMatrix(SAMPLE_DATA), new BigDecimalMatrix(SAMPLE_DATA));
  }

  /** Arrays with the values of SAMPLE_DATA that violate the rule, with their descriptions */
  static List<Object[]> invalidArrays() {
    final Number[][] mixedRow = {{2.0, new Quadruple(1)}, {1.0, 3.0}};                      // Number[] rows
    final Number[][] rowsOfDifferentTypes = {new Double[] {2.0, 1.0}, new Quadruple[] {new Quadruple(1), new Quadruple(3)}};
    final Number[][] quadValueAndQuadruple = {new QuadValue[] {QuadValue.TWO, QuadValue.ONE},
                                              new Quadruple[] {new Quadruple(1), new Quadruple(3)}};
    return List.of(
        new Object[] {"Float[][]",                       new Float[][]   {{2f, 1f}, {1f, 3f}}},
        new Object[] {"Integer[][]",                     new Integer[][] {{2, 1}, {1, 3}}},
        new Object[] {"Long[][]",                        new Long[][]    {{2L, 1L}, {1L, 3L}}},
        new Object[] {"Number[][] with Integer",         new Number[][]  {{2.0, 1.0}, {1.0, 3}}},
        new Object[] {"a row mixing Double and Quadruple", mixedRow},
        new Object[] {"rows of Double and Quadruple",    rowsOfDifferentTypes},
        new Object[] {"rows of QuadValue and Quadruple", quadValueAndQuadruple});
  }

  /** Arrays with the values of SAMPLE_DATA whose elements are of the same allowed type, though the arrays are Number[] */
  static List<Object[]> validArrays() {
    return List.of(
        new Object[] {"Number[][] of Double",     new Number[][] {{2.0, 1.0}, {1.0, 3.0}}},
        new Object[] {"Number[][] of BigDecimal", new Number[][] {{BigDecimal.valueOf(2), BigDecimal.ONE},
                                                                  {BigDecimal.ONE, BigDecimal.valueOf(3)}}},
        new Object[] {"Number[][] of Quadruple",  new Number[][] {{new Quadruple(2), new Quadruple(1)},
                                                                  {new Quadruple(1), new Quadruple(3)}}},
        new Object[] {"Number[][] of QuadValue",  new Number[][] {{QuadValue.TWO, QuadValue.ONE},
                                                                  {QuadValue.ONE, new QuadValue(3)}}});
  }

  static Stream<Arguments> invalidConstructorArguments() {
    final List<Arguments> result = new ArrayList<>();
    for (final Function<Number[][], Matrix> constructor: CONSTRUCTORS)
      for (final Object[] array: invalidArrays())
        result.add(Arguments.of(nameOf(constructor), array[0], constructor, array[1]));
    return result.stream();
  }

  static Stream<Arguments> validConstructorArguments() {
    final List<Arguments> result = new ArrayList<>();
    for (final Function<Number[][], Matrix> constructor: CONSTRUCTORS)
      for (final Object[] array: validArrays())
        result.add(Arguments.of(nameOf(constructor), array[0], constructor, array[1]));
    return result.stream();
  }

  private static final Object[][] MATRIX_OPERATIONS = {
      {"solve",           (MatrixOperation)Matrix::solve},
      {"solveAccurately", (MatrixOperation)Matrix::solveAccurately},
      {"multiply",        (MatrixOperation)Matrix::multiply},
      {"add",             (MatrixOperation)Matrix::add},
      {"subtract",        (MatrixOperation)Matrix::subtract}};

  private static final Object[][] VECTOR_OPERATIONS = {
      {"solve",              (VectorOperation)Matrix::solve},
      {"solveAccurately",    (VectorOperation)Matrix::solveAccurately},
      {"solveSPD",           (VectorOperation)Matrix::solveSPD},
      {"solveSPDAccurately", (VectorOperation)Matrix::solveSPDAccurately},
      {"multiply",           (VectorOperation)Matrix::multiply}};

  static Stream<Arguments> invalidMatrixArguments() {
    final List<Arguments> result = new ArrayList<>();
    for (final Matrix matrix: matrices())
      for (final Object[] operation: MATRIX_OPERATIONS)
        for (final Object[] array: invalidArrays())
          result.add(Arguments.of(nameOf(matrix), operation[0], array[0], matrix, operation[1], array[1]));
    return result.stream();
  }

  static Stream<Arguments> invalidVectorArguments() {
    final List<Arguments> result = new ArrayList<>();
    final Number[][] vectors = {new Float[] {1f, 3f}, new Integer[] {1, 3}, new Number[] {1.0, 3},
                                new Number[] {1.0, new Quadruple(3)}, new Number[] {QuadValue.ONE, new Quadruple(3)}};
    final String[] names = {"Float[]", "Integer[]", "Number[] with Integer", "Double and Quadruple", "QuadValue and Quadruple"};
    for (final Matrix matrix: matrices())
      for (final Object[] operation: VECTOR_OPERATIONS)
        for (int i = 0; i < vectors.length; i++)
          result.add(Arguments.of(nameOf(matrix), operation[0], names[i], matrix, operation[1], vectors[i]));
    return result.stream();
  }

  static Stream<Arguments> validMatrixArguments() {
    final List<Arguments> result = new ArrayList<>();
    for (final Matrix matrix: matrices())
      for (final Object[] operation: MATRIX_OPERATIONS)
        for (final Object[] array: validArrays())
          result.add(Arguments.of(nameOf(matrix), operation[0], array[0], matrix, operation[1], array[1]));
    return result.stream();
  }

  static Stream<Arguments> invalidScalars() {
    final List<Arguments> result = new ArrayList<>();
    for (final Matrix matrix: matrices())
      for (final Number scalar: List.of(2f, 2, 2L, (short)2, new java.math.BigInteger("2")))
        result.add(Arguments.of(nameOf(matrix), scalar.getClass().getSimpleName(), matrix, scalar));
    return result.stream();
  }

  @ParameterizedTest(name = "new {0}({1})")
  @MethodSource("invalidConstructorArguments")
  @DisplayName("Constructors reject arrays of other types or of mixed types")
  void testConstructorRejectsInvalidTypes(String name, String description,
                                          Function<Number[][], Matrix> constructor, Number[][] argument) {
    assertThatThrownBy(() -> constructor.apply(argument))
        .isExactlyInstanceOf(IllegalArgumentException.class)
        .hasMessage("Can't create matrix: data must consist of values of the same type, " + TYPES);
  }

  @ParameterizedTest(name = "new {0}({1})")
  @MethodSource("validConstructorArguments")
  @DisplayName("Constructors accept arrays of type Number[][] whose elements are of the same allowed type")
  void testConstructorAcceptsValidTypes(String name, String description,
                                        Function<Number[][], Matrix> constructor, Number[][] argument) {
    assertThat(constructor.apply(argument).getDoubleData()).isEqualTo(SAMPLE_DATA);
  }

  @ParameterizedTest(name = "{0}.{1}({2})")
  @MethodSource("invalidMatrixArguments")
  @DisplayName("Operations with a matrix reject arrays of other types or of mixed types")
  void testMatrixOperationRejectsInvalidTypes(String name, String operationName, String description,
                                              Matrix matrix, MatrixOperation operation, Number[][] argument) {
    assertThatThrownBy(() -> operation.perform(matrix, argument))
        .isExactlyInstanceOf(IllegalArgumentException.class)
        .hasMessage("The matrix passed to " + operationName + "(Number[][]) must consist of values of the same type, " + TYPES);
  }

  @ParameterizedTest(name = "{0}.{1}({2})")
  @MethodSource("validMatrixArguments")
  @DisplayName("Operations with a matrix accept arrays of type Number[][] whose elements are of the same allowed type")
  void testMatrixOperationAcceptsValidTypes(String name, String operationName, String description,
                                            Matrix matrix, MatrixOperation operation, Number[][] argument) {
    final Object expected = result(operation.perform(matrix, SAMPLE_DATA_AS_DOUBLES));
    assertThat(result(operation.perform(matrix, argument))).isEqualTo(expected);
  }

  @ParameterizedTest(name = "{0}.{1}({2})")
  @MethodSource("invalidVectorArguments")
  @DisplayName("Operations with a vector reject arrays of other types or of mixed types")
  void testVectorOperationRejectsInvalidTypes(String name, String operationName, String description,
                                              Matrix matrix, VectorOperation operation, Number[] argument) {
    assertThatThrownBy(() -> operation.perform(matrix, argument))
        .isExactlyInstanceOf(IllegalArgumentException.class)
        .hasMessage("The vector passed to " + operationName + "(Number[]) must consist of values of the same type, " + TYPES);
  }

  @ParameterizedTest(name = "{0}.multiply({1})")
  @MethodSource("invalidScalars")
  @DisplayName("multiply(Number) rejects the types other than Double, BigDecimal, Quadruple and QuadValue")
  void testScalarOfInvalidType(String name, String type, Matrix matrix, Number scalar) {
    assertThatThrownBy(() -> matrix.multiply(scalar))
        .isExactlyInstanceOf(IllegalArgumentException.class)
        .hasMessage("The value passed to multiply(Number) must be " + TYPES);
  }

  @ParameterizedTest(name = "{0}")
  @MethodSource("matrixNames")
  @DisplayName("multiply(Number) with a Double gives the same result as multiply(double)")
  void testScalarDoubleAsNumber(String name, Matrix matrix) {
    assertThat(matrix.multiply((Number)0.1)).isEqualTo(matrix.multiply(0.1));
  }

  static Stream<Arguments> matrixNames() {
    return matrices().stream().map(m -> Arguments.of(nameOf(m), m));
  }

  /* ****************************************************************************** */

  private static final Number[][] SAMPLE_DATA_AS_DOUBLES = {new Double[] {2.0, 1.0}, new Double[] {1.0, 3.0}};

  /** The values of the resulting matrix, as strings, since equal BigDecimals may differ in scale (0 and 0.0) */
  private static Object result(Object value) {
    return Stream.of(((Matrix)value).getBigDecimalData())
        .map(row -> Stream.of(row).map(x -> x.stripTrailingZeros().toPlainString()).toList()).toList();
  }

  private static String nameOf(Object o) {
    if (o instanceof Matrix) return o.getClass().getSimpleName();
    return ((Matrix)((Function<Number[][], Matrix>)o).apply(new Double[][] {{1.0}})).getClass().getSimpleName();
  }

}
