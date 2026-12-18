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

import static org.assertj.core.api.Assertions.assertThatThrownBy;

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
 * All the constructors and methods that take arrays of {@code Number} must throw {@code IllegalArgumentException}
 * if the array contains NaN or Infinity, regardless of the type of its elements and of the type of the matrix.
 */
class NonFiniteArgumentsTests {

  private static final double[][] SAMPLE_DATA = {{2, 1}, {1, 3}};
  private static final double[] NON_FINITE_VALUES = {Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY};

  private interface MatrixOperation { Object perform(Matrix matrix, Number[][] argument); }
  private interface VectorOperation { Object perform(Matrix matrix, Number[] argument); }

  private static final List<Matrix> MATRICES = List.of(
      new DoubleMatrix(SAMPLE_DATA), new QuadrupleMatrix(SAMPLE_DATA), new BigDecimalMatrix(SAMPLE_DATA));

  static Stream<Arguments> constructors() {
    final List<Arguments> result = new ArrayList<>();
    addConstructor(result, "DoubleMatrix", DoubleMatrix::new);
    addConstructor(result, "QuadrupleMatrix", QuadrupleMatrix::new);
    addConstructor(result, "BigDecimalMatrix", BigDecimalMatrix::new);
    return result.stream();
  }

  private static void addConstructor(List<Arguments> result, String name, Function<Number[][], Matrix> constructor) {
    for (final double value: NON_FINITE_VALUES)
      for (final Number[][] argument: matricesWith(value))
        result.add(Arguments.of(name, typeOf(argument), value, constructor, argument));
  }

  static Stream<Arguments> matrixOperations() {
    final List<Arguments> result = new ArrayList<>();
    addMatrixOperation(result, "solve",           Matrix::solve);
    addMatrixOperation(result, "solveAccurately", Matrix::solveAccurately);
    addMatrixOperation(result, "multiply",        Matrix::multiply);
    addMatrixOperation(result, "add",             Matrix::add);
    addMatrixOperation(result, "subtract",        Matrix::subtract);
    return result.stream();
  }

  private static void addMatrixOperation(List<Arguments> result, String name, MatrixOperation operation) {
    for (final Matrix matrix: MATRICES)
      for (final double value: NON_FINITE_VALUES)
        for (final Number[][] argument: matricesWith(value))
          result.add(Arguments.of(matrix.getClass().getSimpleName(), name, typeOf(argument), value, matrix, operation, argument));
  }

  static Stream<Arguments> vectorOperations() {
    final List<Arguments> result = new ArrayList<>();
    addVectorOperation(result, "solve",              Matrix::solve);
    addVectorOperation(result, "solveAccurately",    Matrix::solveAccurately);
    addVectorOperation(result, "solveSPD",           Matrix::solveSPD);
    addVectorOperation(result, "solveSPDAccurately", Matrix::solveSPDAccurately);
    addVectorOperation(result, "multiply",           Matrix::multiply);
    return result.stream();
  }

  private static void addVectorOperation(List<Arguments> result, String name, VectorOperation operation) {
    for (final Matrix matrix: MATRICES)
      for (final double value: NON_FINITE_VALUES)
        for (final Number[][] argument: matricesWith(value))
          result.add(Arguments.of(matrix.getClass().getSimpleName(), name, typeOf(argument), value, matrix, operation, argument[1]));
  }

  static Stream<Arguments> scalars() {
    final List<Arguments> result = new ArrayList<>();
    for (final Matrix matrix: MATRICES)
      for (final double value: NON_FINITE_VALUES)
        for (final Number scalar: List.of(value, new Quadruple(value), new QuadValue(value)))
          result.add(Arguments.of(matrix.getClass().getSimpleName(), scalar.getClass().getSimpleName(), value, matrix, scalar));
    return result.stream();
  }

  /** Square matrices of different types whose last element is the given value */
  private static List<Number[][]> matricesWith(double value) {
    return List.of(
        new Double[][]    {{2.0, 1.0}, {1.0, value}},
        new Quadruple[][] {{new Quadruple(2), new Quadruple(1)}, {new Quadruple(1), new Quadruple(value)}},
        new QuadValue[][] {{QuadValue.TWO, QuadValue.ONE}, {QuadValue.ONE, new QuadValue(value)}});
  }

  private static String typeOf(Number[][] argument) {
    return argument.getClass().getSimpleName();
  }

  @ParameterizedTest(name = "new {0}({1}) with {2}")
  @MethodSource("constructors")
  @DisplayName("Constructors throw IllegalArgumentException if the array contains NaN or Infinity")
  void testConstructorThrowsException(String name, String type, double value,
                                      Function<Number[][], Matrix> constructor, Number[][] argument) {
    assertThatThrownBy(() -> constructor.apply(argument))
        .isExactlyInstanceOf(IllegalArgumentException.class)
        .hasMessage("Can't create matrix: data must not contain NaN or Infinity");
  }

  @ParameterizedTest(name = "{0}.{1}({2}) with {3}")
  @MethodSource("matrixOperations")
  @DisplayName("Operations with a matrix throw IllegalArgumentException if the argument contains NaN or Infinity")
  void testMatrixOperationThrowsException(String name, String operationName, String type, double value,
                                          Matrix matrix, MatrixOperation operation, Number[][] argument) {
    assertThatThrownBy(() -> operation.perform(matrix, argument))
        .isExactlyInstanceOf(IllegalArgumentException.class)
        .hasMessage("The matrix passed to " + operationName + "(Number[][]) must not contain NaN or Infinity");
  }

  @ParameterizedTest(name = "{0}.{1}({2}) with {3}")
  @MethodSource("vectorOperations")
  @DisplayName("Operations with a vector throw IllegalArgumentException if the argument contains NaN or Infinity")
  void testVectorOperationThrowsException(String name, String operationName, String type, double value,
                                          Matrix matrix, VectorOperation operation, Number[] argument) {
    assertThatThrownBy(() -> operation.perform(matrix, argument))
        .isExactlyInstanceOf(IllegalArgumentException.class)
        .hasMessage("The vector passed to " + operationName + "(Number[]) must not contain NaN or Infinity");
  }

  @ParameterizedTest(name = "{0}.multiply({1}) with {2}")
  @MethodSource("scalars")
  @DisplayName("multiply(Number) throws IllegalArgumentException if the argument is NaN or Infinity")
  void testScalarMultiplicationThrowsException(String name, String type, double value, Matrix matrix, Number scalar) {
    assertThatThrownBy(() -> matrix.multiply(scalar))
        .isExactlyInstanceOf(IllegalArgumentException.class)
        .hasMessage("The value passed to multiply(Number) must not be NaN or Infinity");
  }

}
