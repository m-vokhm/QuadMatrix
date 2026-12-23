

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
iterative refinement of the solution.

The current version is ***limited to square matrices*** and ***does not provide any optimization for sparse matrices***.
Although the classes are immutable in the sense that the user can not change their inner states after they are created,
in the current version they are ***not thread-safe***.

For more details, see the [documentation](https://m-vokhm.github.io/QuadMatrix/doc/com/mvohm/quadmatrix/package-summary.html).

#### Motivation

The main goal of the project was to provide an opportunity to solve matrix-dependent tasks with precision higher than can be provided by matrix libraries using `double` arithmetic and to do it not so slow as it is done by libraries using `BigDecimal`.

#### Getting started

The library requires Java 17 or later and [Quadruple](https://github.com/m-vokhm/Quadruple) 1.7.0. The jar files of both libraries
are attached to their releases on GitHub ([QuadMatrix](https://github.com/m-vokhm/QuadMatrix/releases),
[Quadruple](https://github.com/m-vokhm/Quadruple/releases)), they are not published in Maven Central.
To use them in a Maven project, install the jars to the local repository:

    mvn org.apache.maven.plugins:maven-install-plugin:3.1.1:install-file -Dfile=Quadruple-1.7.0.jar
    mvn org.apache.maven.plugins:maven-install-plugin:3.1.1:install-file -Dfile=QuadMatrix-1.1.1.jar

and add the dependency (Quadruple is added automatically):

```xml
<dependency>
  <groupId>com.mvohm.quadmatrix</groupId>
  <artifactId>QuadMatrix</artifactId>
  <version>1.1.1</version>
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

#### Performance and accuracy

Average times of execution and values of computational errors for the most common operations on matrices of size 400 x 400
are shown in the diagrams and tables below. `BigDecimalMatrix (40)` and `BigDecimalMatrix (80)` stand for
`BigDecimalMatrix` with the precision set to 40 and 80 decimal digits, "accurate" means the methods with iterative refinement
of the solution, SPD means a symmetric positive-definite matrix, solved with Cholesky decomposition.
The results obtained with the classic [JAMA](https://math.nist.gov/javanumerics/jama/) matrix library are added for reference.

`QuadrupleMatrix` is 7 - 18 times faster than `BigDecimalMatrix` with 40 digits,
which is the closest to it in accuracy (the errors of `QuadrupleMatrix` are 1.4 - 120 times greater), and 7 - 24 times faster than `BigDecimalMatrix` with 80 digits.
The price of the accuracy in comparison with `DoubleMatrix` is calculations that take 48 - 353 times longer.

![Time per operation](doc/readme-images/times.svg)

![Average error](doc/readme-images/errors.svg)

Time, ms:

| Operation | JAMA | DoubleMatrix | QuadrupleMatrix | BigDecimalMatrix (40) | BigDecimalMatrix (80) |
|---|---:|---:|---:|---:|---:|
| Ax = b | 11.6 | 4.1 | 535 | 9,583 | 13,076 |
| Ax = b, accurate |  | 9.5 | 695 | 11,061 | 14,690 |
| Ax = b, SPD | 5.8 | 5.7 | 392 | 4,046 | 5,961 |
| Ax = b, SPD, accurate |  | 10.9 | 524 | 5,108 | 7,439 |
| AX = B | 41.1 | 30.5 | 2,296 | 37,806 | 51,551 |
| AX = B, accurate |  | 474 | 81,547 | 543,896 | 905,572 |
| Inversion | 41.3 | 29.4 | 1,971 | 28,309 | 38,502 |
| Inversion, accurate |  | 448 | 65,645 | 536,101 | 720,220 |
| Multiplication | 38.0 | 12.7 | 4,477 | 30,055 | 32,449 |

Errors, `sqrt(MSE)`, relative to the range of the values of the expected result:

| Operation | JAMA | DoubleMatrix | QuadrupleMatrix | BigDecimalMatrix (40) | BigDecimalMatrix (80) |
|---|---:|---:|---:|---:|---:|
| Ax = b | 1.4E-13 | 1.6E-13 | 1.4E-36 | 7.4E-38 | 8.1E-77 |
| Ax = b, accurate |  | 2.0E-15 | 8.2E-39 | 1.9E-39 | 2.6E-79 |
| Ax = b, SPD | 1.1E-13 | 1.1E-13 | 1.6E-36 | 2.5E-37 | 2.5E-77 |
| Ax = b, SPD, accurate |  | 1.8E-14 | 1.7E-37 | 1.6E-38 | 1.6E-78 |
| AX = B | 6.3E-14 | 3.9E-14 | 1.0E-36 | 7.2E-37 | 6.5E-78 |
| AX = B, accurate |  | 6.3E-15 | 4.5E-39 | 5.0E-40 | 3.0E-80 |
| Inversion | 6.5E-14 | 3.7E-14 | 3.4E-37 | 3.5E-38 | 8.2E-78 |
| Inversion, accurate |  | 5.7E-16 | 5.2E-38 | 4.3E-40 | 1.3E-79 |
| Multiplication | 1.3E-18 | 1.6E-19 | 1.2E-40 | 8.0E-42 | 7.9E-82 |

The errors of multiplication by `DoubleMatrix` and JAMA are the differences from the exact product rounded to `double`,
therefore they are less than the precision of `double`. The factors for `QuadrupleMatrix` multiplication are random values
that use all the 128 bits of the mantissa.

Measured with version 1.0.1 and Quadruple 1.3.1 on AMD Ryzen 7 170, Ubuntu, BellSoft Liberica JDK 21.0.13.
The computations in versions 1.1.0 (with Quadruple 1.4.0) and 1.1.1 (with Quadruple 1.7.0) are the same.
Version 1.1.1 solves systems of equations on Java 21 5–10% faster than shown here, because of the faster arithmetic
of Quadruple 1.7.0; the inversion and the multiplication take the same time.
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
