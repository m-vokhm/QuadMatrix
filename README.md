

# QuadMatrix
## A simple library for high-precision matrix calculations


**QuadMatrix** is a simple library for matrix calculations on square matrices of real numbers consisting of three matrix classes providing different levels of precision at the cost of significantly different performance. It includes the following public classes:

-   **Matrix**  -- a generic abstract class which defines the set of operations that all its subclasses must implement;
-   **DoubleMatrix**  -- a subclass of the Matrix that stores the matrix data and implements operations on them using standard Java primitive `double` type, which in most cases provides the precision usual for `double`s, about 14-15 decimal digits;
-   **BigDecimalMatrix**  -- a subclass of the Matrix that stores the matrix data and implements 
operations on them using the standard `BigDecimal`  class, which allows to gain (theoretically) unlimited precision;
-   **QuadrupleMatrix**  -- a subclass of the Matrix that stores the matrix data and implements 
operations on them using [`Quadruple`](https://m-vokhm.github.io/Quadruple/src/main/javadoc/com/mvohm/quadruple/Quadruple.html "class in com.mvohm.quadruple") class (see  the [Github repository](https://github.com/m-vokhm/Quadruple)), which allows to gain an accuracy of about 36 decimal places (*may vary depending on the matrix size, its data, and the nature of the performed operation*) while performing calculations much faster than  `BigDecimalMatrix`.

***The set of the operations*** which can be performed by the concrete public classes is defined by their common parent,
abstract class `Matrix`. They include:
- creating new instances with data provided as constructor arguments of different types
  (`double`, `Double`, `BigDecimal`, `Quadruple`, and `QuadValue`, its immutable counterpart); 
- solving system of linear equations of form  ***Ax = b***; 
- solving matrix equations of form  ***AX = B***; 
- inversion,
- transposition,
- multiplication by a matrix, by a vector and by a scalar,
- matrix addition and subtraction, 
- computing determinant, norm and condition number.

The arguments of the operations can be of the same types (all the elements of an argument must be of the same type),
and the results can be obtained as arrays of any of them.
 
For solving equations and inversion, there are additional methods with higher accuracy which use
iterative refinement of the solution, with the residuals computed with twice the precision of the type.
The most time-consuming operations on large matrices are performed in parallel, see [Parallel computations](#parallel-computations).

The current version is ***limited to square matrices*** and ***does not provide any optimization for sparse matrices***.
Although the classes are immutable in the sense that the user can not change their inner states after they are created,
in the current version they are ***not thread-safe***.

For more details, see the [documentation](https://m-vokhm.github.io/QuadMatrix/doc/com/mvohm/quadmatrix/package-summary.html).

#### Motivation

The main goal of the project was to provide an opportunity to solve matrix-dependent tasks with precision higher than can be provided by matrix libraries using `double` arithmetic and to do it not so slow as it is done by libraries using `BigDecimal`.

#### Getting started

The library requires Java 17 or later and [Quadruple](https://github.com/m-vokhm/Quadruple) 1.7.1. The jar files of both libraries
are attached to their releases on GitHub ([QuadMatrix](https://github.com/m-vokhm/QuadMatrix/releases),
[Quadruple](https://github.com/m-vokhm/Quadruple/releases)), they are not published in Maven Central.
To use them in a Maven project, install the jars to the local repository:

    mvn org.apache.maven.plugins:maven-install-plugin:3.1.1:install-file -Dfile=Quadruple-1.7.1.jar
    mvn org.apache.maven.plugins:maven-install-plugin:3.1.1:install-file -Dfile=QuadMatrix-1.2.1.jar

and add the dependency (Quadruple is added automatically):

```xml
<dependency>
  <groupId>com.mvohm.quadmatrix</groupId>
  <artifactId>QuadMatrix</artifactId>
  <version>1.2.1</version>
</dependency>
```

The following example solves a system of linear equations with an ill-conditioned matrix:

```java
import com.mvohm.quadmatrix.*;
import com.mvohm.quadruple.Quadruple;

public class Example {
  public static void main(String[] args) {
    // The Hilbert matrix, a classic example of an ill-conditioned one
    int size = 12;
    Quadruple[][] a = new Quadruple[size][size];
    for (int i = 0; i < size; i++)
      for (int j = 0; j < size; j++)
        a[i][j] = new Quadruple(1).divide(i + j + 1);

    Quadruple[] x = new Quadruple[size];        // The exact solution: 1, 2, 3 ... 12
    for (int i = 0; i < size; i++)
      x[i] = new Quadruple(i + 1);

    Matrix quadruple = new QuadrupleMatrix(a);
    Number[] b = quadruple.multiply(x);         // The right-hand side of A * x = b

    Number[] found = quadruple.solve(b);        // Quadruple values
    Number[] foundWithDouble = new DoubleMatrix(a).solve(b); // Double values

    System.out.println("QuadrupleMatrix: " + found[11]);
    System.out.println("DoubleMatrix:    " + foundWithDouble[11]);
  }
}
```

It prints the last element of the solution, which is exactly 12. `double` arithmetic leaves only two correct digits of it:

    QuadrupleMatrix: 1.199999999999999999999999933934318433371e+01
    DoubleMatrix:    11.823021981956495

The same can be done with the immutable `QuadValue` values: `new QuadrupleMatrix(QuadValue[][])`, `solve(QuadValue[])`, and so on,
and `getQuadValueSolution()` returns the solution as an array of `QuadValue`s.

#### Parallel computations

Since version 1.2.0, the matrices of size 50 x 50 and greater perform the most time-consuming operations in parallel,
using the common `ForkJoinPool`: the LU-decomposition and (since 1.2.1) the Cholesky decomposition (except `DoubleMatrix`,
for which they take too little time to gain from that), solving the equations `A * X = B` and the inversion,
both simple and accurate, and the multiplication by a matrix.
The results are exactly the same as in a single thread: each element of the result is computed by the same operations
in the same order. The threshold size can be changed, or the parallel computations can be turned off:

```java
Matrix.setParallelismThreshold(100);               // In parallel for matrices of size 100 x 100 and greater
Matrix.setParallelismThreshold(0);                 // The default threshold, 50
Matrix.setParallelismThreshold(Integer.MAX_VALUE); // Always in a single thread
```

#### Performance and accuracy

Average times of execution and values of computational errors for the most common operations on matrices of size 400 x 400
are shown in the diagrams and tables below. `BigDecimalMatrix (40)` and `BigDecimalMatrix (80)` stand for
`BigDecimalMatrix` with the precision set to 40 and 80 decimal digits, "accurate" means the methods with iterative refinement
of the solution, SPD means a symmetric positive-definite matrix, solved with Cholesky decomposition.
The results obtained with the classic [JAMA](https://math.nist.gov/javanumerics/jama/) matrix library are added for reference.

`QuadrupleMatrix` is 4 - 19 times faster than `BigDecimalMatrix` with 40 digits,
which is the closest to it in accuracy (the errors of the simple methods of `QuadrupleMatrix` are up to 14 times greater,
the accurate methods of both usually find the solutions to the last digit), and 5 - 24 times faster than `BigDecimalMatrix` with 80 digits.
The price of the accuracy in comparison with `DoubleMatrix` is calculations that take 9 - 142 times longer.

The diagram shows the times in parallel, as by default (see [Parallel computations](#parallel-computations)), on 16 hardware threads;
the table shows also the times in a single thread. In parallel, the operations with matrices (`AX = B`, the inversion and
the multiplication) are 1.5 - 3.0 times faster for `DoubleMatrix`, 6.1 - 6.9 times faster for `QuadrupleMatrix`,
6.1 - 6.6 and 6.4 - 6.9 times faster for `BigDecimalMatrix` with 40 and 80 digits.
The solutions of vector equations are 3.6 - 5.5 times faster for `QuadrupleMatrix` and `BigDecimalMatrix`:
their LU and Cholesky decompositions are performed in parallel, and the rest in a single thread.

![Time per operation](doc/readme-images/times.svg)

![Average error](doc/readme-images/errors.svg)

Time, ms, in a single thread / in parallel:

| Operation | JAMA | DoubleMatrix | QuadrupleMatrix | BigDecimalMatrix (40) | BigDecimalMatrix (80) |
|---|---:|---:|---:|---:|---:|
| Ax = b | 12.7 | 4.4 / 4.3 | 572 / 112 | 10,012 / 1,957 | 13,716 / 2,515 |
| Ax = b, accurate |  | 5.2 / 5.1 | 626 / 173 | 10,205 / 2,116 | 13,805 / 2,683 |
| Ax = b, SPD | 6.2 | 6.1 / 6.1 | 257 / 55.7 | 4,617 / 870 | 6,595 / 1,216 |
| Ax = b, SPD, accurate |  | 6.7 / 6.7 | 423 / 115 | 4,551 / 983 | 6,658 / 1,358 |
| AX = B | 38.6 | 34.4 / 22.5 | 2,341 / 337 | 41,587 / 6,332 | 55,952 / 8,180 |
| AX = B, accurate |  | 136 / 59.6 | 21,719 / 3,564 | 100,029 / 15,781 | 127,928 / 19,039 |
| Inversion | 39.3 | 32.9 / 20.0 | 1,984 / 298 | 31,536 / 5,177 | 43,300 / 6,468 |
| Inversion, accurate |  | 138 / 58.8 | 26,890 / 3,980 | 119,346 / 18,103 | 154,168 / 22,354 |
| Multiplication | 41.1 | 14.6 / 4.9 | 4,652 / 699 | 32,748 / 5,228 | 35,860 / 5,633 |

Errors, `sqrt(MSE)`, relative to the range of the values of the expected result:

| Operation | JAMA | DoubleMatrix | QuadrupleMatrix | BigDecimalMatrix (40) | BigDecimalMatrix (80) |
|---|---:|---:|---:|---:|---:|
| Ax = b | 1.5E-13 | 1.7E-13 | 5.4E-36 | 6.1E-37 | 1.6E-77 |
| Ax = b, accurate |  | 2.3E-15 | 0 | 1.8E-40 | 0 |
| Ax = b, SPD | 1.1E-13 | 1.2E-13 | 1.6E-36 | 2.7E-37 | 2.8E-77 |
| Ax = b, SPD, accurate |  | 1.2E-14 | 6.0E-41 | 1.1E-39 | 0 |
| AX = B | 1.1E-13 | 3.8E-14 | 7.2E-37 | 1.1E-36 | 1.3E-77 |
| AX = B, accurate |  | 1.8E-15 | 0 | 0 | 0 |
| Inversion | 7.3E-14 | 2.4E-14 | 6.4E-37 | 6.5E-37 | 4.2E-78 |
| Inversion, accurate |  | 6.0E-16 | 4.4E-38 | 1.7E-39 | 2.9E-80 |
| Multiplication | 1.3E-18 | 1.6E-19 | 1.1E-40 | 8.2E-42 | 7.9E-82 |

A zero error does not mean an infinitely accurate result: it means that the found values coincide with the expected ones,
i.e. the actual error does not exceed half a unit in the last place (ulp) — a smaller error can not be seen
because of the limited resolution of the floating-point representation of numbers. The accurate methods compute
the residuals with twice the precision of the type, so that their solutions are usually the exact ones, correctly rounded.
Here the expected solutions of `QuadrupleMatrix` and `BigDecimalMatrix` are random `double` values, therefore
the exact solutions are often representable, and the accurate methods find them exactly. The expected solutions
of `DoubleMatrix` and JAMA are the same, but the right-hand sides of their systems are rounded to `double`,
therefore the exact solutions of their systems differ from the expected ones.
The error of inversion is the deviation of the product of the matrix by the found inversion from the unity matrix,
it is not zero even for a correctly rounded inversion.

The errors of multiplication by `DoubleMatrix` and JAMA are the differences from the exact product rounded to `double`,
therefore they are less than the precision of `double`. The factors for `QuadrupleMatrix` multiplication are random values
that use all the 128 bits of the mantissa.

Measured with versions 1.2.1 (the SPD solutions) and 1.2.0 (the other operations, their code is the same)
and Quadruple 1.7.1 on AMD Ryzen 7 170, Ubuntu, BellSoft Liberica JDK 21.0.13,
each operation in a separate JVM.
The times depend on the hardware and on the version of Java.
The tool used for the measurements is a separate project, [QuadMatrixMeasurements](https://github.com/m-vokhm/QuadMatrixMeasurements).

#### Testing
For each non-abstract `Matrix` class, the tests are divided into four groups:
- tests for constructors and data getters (envelope tests);
- tests for vector solutions;
- tests for matrix solutions;
- tests for other operations (inversions, transposition, multiplications and others)  

The names of test classes are formed from the name of the tested class and the group of operations tested with this class, so that `DoubleMatrixEnvelopeTests.java` tests constructors and data getters of `DoubleMatrix`, and `QuadrupleMatrixMatrixSolutionsTests.java` tests matrix solutions performed by `QuadrupleMatrix.java`. The test classes are located in `/src/test/java/com/mvohm/quadmatrix/`. The complete execution of all tests takes about 4 minutes on a modern computer.

#### Changes

See [CHANGES.md](CHANGES.md).
