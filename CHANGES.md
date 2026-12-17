# Changes

## 1.0.1 (2026-12)

The first release. The changes since the previous state of the repository (0.0.1-SNAPSHOT, with Quadruple 1.2.0):

- Quadruple is updated to 1.3.1. Together with the changes below, the operations of `QuadrupleMatrix` are
  about 2 - 3.5 times faster (measured on matrices of 400 x 400). Their results may differ
  in the last digits, since the arithmetic of Quadruple is correctly rounded since version 1.2.1.
- Multiplication of matrices no longer goes along the columns of the second factor, which caused a lot of cache misses.
  The results are the same bit for bit. For matrices of 400 x 400:
  - multiplication of `DoubleMatrix` is about 18 times faster, since it can now also be vectorized by the JIT compiler;
    `solveAccurately()` with a matrix argument and `inverseAccurately()`, which use it, are about 6 - 7 times faster;
  - multiplication of `BigDecimalMatrix` is faster by a few percent.
- The constructors throw `IllegalArgumentException`, not `NullPointerException`, if a row of the given array is `null`.
- The constructors and methods that take arrays of `Number` throw `IllegalArgumentException` if an array
  of `Double` or `Float` contains NaN or Infinity. Previously most of them accepted such values,
  and `BigDecimalMatrix` threw `NumberFormatException`; only arrays of `Quadruple` were checked.
- The library is compiled with `--release 17`, which guarantees that it uses only the API of Java 17.
- The release includes the jars with the sources and the documentation.
- The API documentation in `doc` is regenerated and contains only the public classes.
- README: new results of the measurements, an example, and a description of how to add the library to a project.
