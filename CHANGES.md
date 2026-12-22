# Changes

## 1.1.1 (2026-12)

- Quadruple is updated to 1.7.0. The computations and their results are the same. The jar of Quadruple 1.7.0 is
  a multi-release one: on Java 21 and later, its multiplication and division are 6-8% faster, which makes
  the operations of `QuadrupleMatrix` somewhat faster as well.

## 1.1.0 (2026-12)

Support for `QuadValue`, the immutable counterpart of `Quadruple` (Quadruple 1.4.0). The computations and their results are the same.

- Quadruple is updated to 1.4.0.
- The methods taking arrays of `Number` accept arrays of `QuadValue`, and `multiply(Number)` accepts a `QuadValue` scalar,
  with the same results as for the same values of `Quadruple`.
- New methods of `Matrix` return the results as `QuadValue`s: `getQuadValueData()`, `getQuadValueSolution()`,
  `getQuadValueMatrixSolution()`, `determinantAsQuadValue()`, `normAsQuadValue()`.
- **One rule for the arguments of types `Number[]` and `Number[][]`**, the same for all the three classes: all the elements
  must be of the same type, `Double`, `BigDecimal`, `Quadruple` or `QuadValue`; otherwise `IllegalArgumentException` is thrown.
  The type of the array itself no longer matters. Previously `QuadrupleMatrix` and `BigDecimalMatrix` checked the types
  of the rows, so that they accepted rows of different types, but rejected a row of type `Number[]` even if all its
  elements were `Double`s (`BigDecimalMatrix` with a `RuntimeException` and a misleading message), while `DoubleMatrix`
  accepted any `Number`s, also of different types. The scalar argument of `multiply(Number)` may be of the same types.
- `multiply(Number)` of `QuadrupleMatrix` and `BigDecimalMatrix` accepts finite `Quadruple` and `QuadValue` values beyond
  the range of `double` (about 1.8e308), which it used to reject as Infinity.
- `multiply(Number)` of `BigDecimalMatrix` converts a `Double` by `BigDecimal.valueOf()`, like the constructors and the other
  methods, so that its result is the same as that of `multiply(double)`. Previously it used `new BigDecimal(double)`,
  and e.g. 0.1 was taken as 0.1000000000000000055511151231257827.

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
