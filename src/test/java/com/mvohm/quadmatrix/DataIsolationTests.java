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

import static org.assertj.core.api.Assertions.*;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Random;
import java.util.Set;
import java.util.function.Supplier;

import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

import com.mvohm.quadruple.Quadruple;

/**
 * Tests that the matrices don't share mutable data with the arrays passed in and with the results returned.
 * {@code Quadruple} values are mutable, so a {@code QuadrupleMatrix} that keeps a reference to
 * a {@code Quadruple} instance it got or gave away, or uses the same instance in its data and in its decompositions,
 * may get spoiled or spoil something else. The matrices of the other types are tested in the same way, for uniformity.
 * <p>
 * All the operations are performed in turn on the same matrix (so that the later ones use the cached decompositions
 * and results of the earlier ones), with and without scaling. After each operation, the test checks that
 * the source array, the arguments, the data of the matrix and all the results obtained earlier are unchanged.
 * Then it negates all the {@code Quadruple} values of the results and checks that the matrix and its results
 * obtained anew are unchanged.
 */
public class DataIsolationTests {

  private static final int SIZE = 12;

  /** A function creating a matrix from the given data with the given scaling */
  private interface MatrixFactory {
    Matrix create(Number[][] data, boolean scaling);
  }

  static List<Arguments> types() {
    final List<Arguments> result = new ArrayList<>();
    for (final boolean scaling : new boolean[] {true, false}) {
      result.add(Arguments.of("DoubleMatrix", (MatrixFactory)DoubleMatrix::new, scaling));
      result.add(Arguments.of("QuadrupleMatrix", (MatrixFactory)QuadrupleMatrix::new, scaling));
      result.add(Arguments.of("BigDecimalMatrix", (MatrixFactory)BigDecimalMatrix::new, scaling));
    }
    return result;
  }

  /** A result of an operation, with a copy of its values made when it was obtained */
  private static final class Result {
    final String name;
    final Object value;               // What the operation returned
    final Quadruple[][] values;       // Its values at the moment it was returned

    Result(String name, Object value) {
      this.name = name;
      this.value = value;
      this.values = valuesOf(value);
    }

    void checkUnchanged(String after) {
      assertThat(Arrays.deepEquals(valuesOf(value), values)).
          withFailMessage("The result of %s changed after %s", name, after).isTrue();
    }
  }

  @ParameterizedTest(name = "{0}, scaling {2}")
  @MethodSource("types")
  @DisplayName("Matrices don't share mutable data with the passed arrays and the returned results")
  void testMatricesDontShareMutableData(String typeName, MatrixFactory factory, boolean scaling) {
    // The matrices returned by the operations use the default scaling
    final boolean savedScaling = getDefaultScaling(typeName);
    setDefaultScaling(typeName, scaling);
    try {
      checkIsolation(factory, scaling);
    } finally {
      setDefaultScaling(typeName, savedScaling);
    }
  }

  private static void checkIsolation(MatrixFactory factory, boolean scaling) {
    final Random random = new Random(12345);
    final Quadruple[][] source = spdData(random);
    final Quadruple[][] sourceCopy = deepCopyOf(source);
    final Matrix matrix = factory.create(source, scaling);
    final Quadruple[][] matrixData = valuesOf(matrix);

    final Quadruple[] vector = randomVector(random);
    final Quadruple[][] matrixB = randomMatrix(random);
    final Matrix matrixBAsMatrix = factory.create(deepCopyOf(matrixB), scaling);
    final Quadruple[] vectorCopy = vector.clone(), vectorValues = deepCopyOf(vector);
    final Quadruple[][] matrixBValues = deepCopyOf(matrixB), matrixBAsMatrixData = valuesOf(matrixBAsMatrix);

    final List<Result> results = new ArrayList<>();
    final Runnable checkAll = () -> {
      final String after = results.get(results.size() - 1).name;
      assertThat(Arrays.deepEquals(source, sourceCopy)).withFailMessage("The source array changed after %s", after).isTrue();
      assertThat(Arrays.deepEquals(valuesOf(matrix), matrixData)).
          withFailMessage("The matrix data changed after %s", after).isTrue();
      assertThat(Arrays.equals(vector, vectorCopy) && Arrays.equals(vector, vectorValues)).
          withFailMessage("The vector argument changed after %s", after).isTrue();
      assertThat(Arrays.deepEquals(matrixB, matrixBValues)).withFailMessage("The matrix argument changed after %s", after).isTrue();
      assertThat(Arrays.deepEquals(valuesOf(matrixBAsMatrix), matrixBAsMatrixData)).
          withFailMessage("The Matrix argument changed after %s", after).isTrue();
      for (final Result r : results)
        r.checkUnchanged(after);
    };
    final java.util.function.BiConsumer<String, Supplier<Object>> perform = (name, operation) -> {
      results.add(new Result(name, operation.get()));
      checkAll.run();
    };

    perform.accept("solve()",                 () -> matrix.solve(vector));
    perform.accept("getSolution()",           () -> matrix.getSolution());
    perform.accept("solveAccurately()",       () -> matrix.solveAccurately(vector));
    perform.accept("getQuadrupleSolution()",  () -> matrix.getQuadrupleSolution());
    perform.accept("solveSPD()",              () -> matrix.solveSPD(vector));
    perform.accept("solveSPDAccurately()",    () -> matrix.solveSPDAccurately(vector));
    perform.accept("solve(Number[][])",       () -> matrix.solve(matrixB));
    perform.accept("solve(Matrix)",           () -> matrix.solve(matrixBAsMatrix));
    perform.accept("getMatrixSolution()",     () -> matrix.getMatrixSolution());
    perform.accept("getQuadrupleMatrixSolution()", () -> matrix.getQuadrupleMatrixSolution());
    perform.accept("solveAccurately(Number[][])",  () -> matrix.solveAccurately(matrixB));
    perform.accept("solveAccurately(Matrix)", () -> matrix.solveAccurately(matrixBAsMatrix));
    perform.accept("getNumberMatrixSolution()", () -> matrix.getNumberMatrixSolution());
    perform.accept("inverse()",               () -> matrix.inverse());
    perform.accept("inverse() again",         () -> matrix.inverse());
    perform.accept("inverseAccurately()",     () -> matrix.inverseAccurately());
    perform.accept("determinant()",           () -> matrix.determinant());
    perform.accept("determinantAsQuadruple()", () -> matrix.determinantAsQuadruple());
    perform.accept("norm()",                  () -> matrix.norm());
    perform.accept("normAsQuadruple()",       () -> matrix.normAsQuadruple());
    perform.accept("cond()",                  () -> matrix.cond());
    perform.accept("getData()",               () -> matrix.getData());
    perform.accept("getQuadrupleData()",      () -> matrix.getQuadrupleData());
    perform.accept("transpose()",             () -> matrix.transpose());
    perform.accept("multiply(Number[])",      () -> matrix.multiply(vector));
    perform.accept("multiply(Number[][])",    () -> matrix.multiply(matrixB));
    perform.accept("multiply(Matrix)",        () -> matrix.multiply(matrixBAsMatrix));
    perform.accept("multiply(Number)",        () -> matrix.multiply(vector[0]));
    perform.accept("add(Number[][])",         () -> matrix.add(matrixB));
    perform.accept("subtract(Matrix)",        () -> matrix.subtract(matrixBAsMatrix));

    // The operations on the matrices returned by the operations must not affect this matrix and its results
    final Matrix inversion = matrix.inverse();
    perform.accept("inverse().solveAccurately()",   () -> inversion.solveAccurately(vector));
    perform.accept("inverse().solveAccurately(Number[][])", () -> inversion.solveAccurately(matrixB));
    perform.accept("inverse().inverseAccurately()", () -> inversion.inverseAccurately());
    perform.accept("inverse().inverse()",           () -> inversion.inverse());
    perform.accept("inverse().determinant()",       () -> inversion.determinant());
    final Matrix solution = matrix.getMatrixSolution();
    perform.accept("getMatrixSolution().inverseAccurately()", () -> solution.inverseAccurately());

    // Spoil the values returned (the earlier ones, and the current ones obtained anew)
    // and check that the matrix and the results obtained once more are unchanged
    final List<Result> resultsAnew = new ArrayList<>();
    resultsAnew.add(new Result("getSolution()", matrix.getSolution()));
    resultsAnew.add(new Result("getQuadrupleSolution()", matrix.getQuadrupleSolution()));
    resultsAnew.add(new Result("getNumberMatrixSolution()", matrix.getNumberMatrixSolution()));
    resultsAnew.add(new Result("getMatrixSolution()", matrix.getMatrixSolution()));
    resultsAnew.add(new Result("inverse()", matrix.inverse()));
    resultsAnew.add(new Result("determinant()", matrix.determinant()));
    resultsAnew.add(new Result("norm()", matrix.norm()));
    final Set<Quadruple> negated = Collections.newSetFromMap(new IdentityHashMap<>()); // Shared ones must be negated once
    for (final Result r : results)
      negateQuadruples(r.value, negated);
    for (final Result r : resultsAnew)
      negateQuadruples(r.value, negated);
    for (final Result r : resultsAnew) {
      assertThat(Arrays.deepEquals(valuesOf(resultOfName(matrix, r.name)), r.values)).
          withFailMessage("%s changed after the returned values were negated", r.name).isTrue();
    }
    assertThat(Arrays.deepEquals(valuesOf(matrix), matrixData)).
        withFailMessage("The matrix data changed after the returned values were negated").isTrue();
  }

  private static Object resultOfName(Matrix matrix, String name) {
    switch (name) {
      case "getSolution()":             return matrix.getSolution();
      case "getQuadrupleSolution()":    return matrix.getQuadrupleSolution();
      case "getNumberMatrixSolution()": return matrix.getNumberMatrixSolution();
      case "getMatrixSolution()":       return matrix.getMatrixSolution();
      case "inverse()":                 return matrix.inverse();
      case "determinant()":             return matrix.determinant();
      case "norm()":                    return matrix.norm();
      default: throw new IllegalArgumentException(name);
    }
  }

  /** The values of a result as a new array of new {@code Quadruple} instances, even if the getters share them */
  private static Quadruple[][] valuesOf(Object value) {
    if (value instanceof Matrix)
      return Util.convertToQuadruples((Number[][])((Matrix)value).getQuadrupleData());
    if (value instanceof Number[][])
      return Util.convertToQuadruples((Number[][])value);
    if (value instanceof Number[])
      return new Quadruple[][] {Util.convertToQuadruples((Number[])value)};
    if (value instanceof Double)
      return new Quadruple[][] {{new Quadruple((Double)value)}};
    if (value instanceof Number)
      return new Quadruple[][] {{Util.toQuadruple((Number)value)}};
    throw new IllegalArgumentException("Unexpected result type " + value.getClass());
  }

  private static void negateQuadruples(Object value, Set<Quadruple> negated) {
    if (value instanceof Quadruple) {
      if (negated.add((Quadruple)value))
        ((Quadruple)value).negate();
    } else if (value instanceof Object[])
      for (final Object element : (Object[])value)
        negateQuadruples(element, negated);
  }

  /** A symmetric positive definite matrix L * L^T with random L, so that all the operations are applicable */
  private static Quadruple[][] spdData(Random random) {
    final double[][] l = new double[SIZE][SIZE];
    for (int i = 0; i < SIZE; i++) {
      for (int j = 0; j < i; j++)
        l[i][j] = random.nextDouble() * 2 - 1;
      l[i][i] = 1 + random.nextDouble();
    }
    final Quadruple[][] result = new Quadruple[SIZE][SIZE];
    for (int i = 0; i < SIZE; i++)
      for (int j = 0; j < SIZE; j++) {
        double sum = 0;
        for (int k = 0; k < SIZE; k++)
          sum += l[i][k] * l[j][k];
        result[i][j] = new Quadruple(sum);
      }
    for (int i = 0; i < SIZE; i++)      // Exactly symmetric
      for (int j = 0; j < i; j++)
        result[i][j] = new Quadruple(result[j][i]);
    return result;
  }

  private static Quadruple[] randomVector(Random random) {
    final Quadruple[] result = new Quadruple[SIZE];
    for (int i = 0; i < SIZE; i++)
      result[i] = new Quadruple(random.nextDouble() * 2 - 1);
    return result;
  }

  private static Quadruple[][] randomMatrix(Random random) {
    final Quadruple[][] result = new Quadruple[SIZE][];
    for (int i = 0; i < SIZE; i++)
      result[i] = randomVector(random);
    return result;
  }

  private static Quadruple[] deepCopyOf(Quadruple[] source) {
    return Util.convertToQuadruples((Number[])source);
  }

  private static Quadruple[][] deepCopyOf(Quadruple[][] source) {
    return Util.convertToQuadruples((Number[][])source);
  }

  private static boolean getDefaultScaling(String typeName) {
    switch (typeName) {
      case "DoubleMatrix":    return DoubleMatrix.getDefaultScaling();
      case "QuadrupleMatrix": return QuadrupleMatrix.getDefaultScaling();
      default:                return BigDecimalMatrix.getDefaultScaling();
    }
  }

  private static void setDefaultScaling(String typeName, boolean scaling) {
    switch (typeName) {
      case "DoubleMatrix":    DoubleMatrix.setDefaultScaling(scaling); break;
      case "QuadrupleMatrix": QuadrupleMatrix.setDefaultScaling(scaling); break;
      default:                BigDecimalMatrix.setDefaultScaling(scaling); break;
    }
  }
}
