# Changes

## 1.2.3 (2026-12)

The API is the same as in 1.2.2.

- The accurate solutions of systems with vectors (`solveAccurately()`, `solveSPDAccurately()`) don't apply corrections
  that are not less than the solution. Such corrections occur only beyond the limits of the applicability
  of the iterative refinement (the condition number is greater than the reciprocal of the precision of the type),
  where they are noise: for some ill-conditioned matrices whose simple solutions were accurate,
  the accurate solutions were entirely wrong. Within the limits, the results are the same as in 1.2.2.
- The javadoc of `Matrix` describes the limits of the applicability of the accurate methods.

## 1.2.2 (2026-12)

Bug fix. The API is the same as in 1.2.1.

- Fixed: the accurate methods of `QuadrupleMatrix` without scaling (`setDefaultScaling(false)`, or the constructors
  with `needToScale = false`) returned wrong results: the LU-decomposition shared the `Quadruple` instances
  with the matrix and modified them, so the residuals were computed with a spoiled matrix. It affected
  `solveAccurately(Matrix)` and `inverseAccurately()` since 1.1.0, and also `solveAccurately()` of vectors since 1.1.2.
  `QuadrupleMatrix` with scaling (the default), `DoubleMatrix` and `BigDecimalMatrix` were not affected.
- New tests of the iterative refinement on systems with exactly known solutions.

## 1.2.1 (2026-12)

Parallel Cholesky decomposition. The API and the results are the same as in 1.2.0.

- `QuadrupleMatrix` and `BigDecimalMatrix` of size 50 x 50 and greater (see `Matrix.setParallelismThreshold()`) perform
  the Cholesky decomposition in parallel: it is computed column by column, and the elements of a column below
  the diagonal are computed in parallel, each by the same operations in the same order as in a single thread.
  The errors (an asymmetric or not positively defined matrix) are reported in the same order as before.
- On 16 hardware threads, 400 x 400: `solveSPD()` is 4.6 - 5.4 times faster for `QuadrupleMatrix` and `BigDecimalMatrix`
  (e.g. `QuadrupleMatrix` 257 -> 56 ms), `solveSPDAccurately()` 3.7 - 4.9 times faster (`QuadrupleMatrix` 423 -> 115 ms).
  In a single thread, the speed is the same as in 1.2.0.

## 1.2.0 (2026-12)

Parallel computations. The results are the same as in 1.1.2.

- The matrices of size 50 x 50 and greater perform the most time-consuming operations in parallel, using the common
  `ForkJoinPool`: the LU-decomposition (except `DoubleMatrix`), solving `A * X = B` and the inversion (simple and accurate),
  and the multiplication by a matrix. Each element of the result is computed by the same operations in the same order
  as in a single thread, so the results don't depend on the number of threads.
- New methods `Matrix.setParallelismThreshold(int)` and `Matrix.getParallelismThreshold()` set and return the size
  of the matrix to start the parallel computations from; `setParallelismThreshold(Integer.MAX_VALUE)` turns them off.
- `QuadrupleMatrix` creates fewer temporary objects in the inner loops.
- On 16 hardware threads, 400 x 400: the operations with matrices are 6 - 7 times faster for `QuadrupleMatrix`
  and `BigDecimalMatrix` (e.g. `QuadrupleMatrix` inversion 1.98 s -> 0.30 s, multiplication 4.65 s -> 0.70 s)
  and 1.5 - 3 times faster for `DoubleMatrix`; the solutions of vector equations are 3.6 - 5.5 times faster
  for `QuadrupleMatrix` and `BigDecimalMatrix` thanks to the parallel LU-decomposition.

## 1.1.2 (2026-12)

New iterative refinement in the accurate methods (`solveAccurately()`, `solveSPDAccurately()`, `inverseAccurately()`)
of all the three classes. The API is the same.

- The residuals are computed with twice the precision of the type: the rounding errors of the products are found
  with `Math.fma()` (`DoubleMatrix`) or `QuadMath.fma()` (`QuadrupleMatrix`) and accumulated together with the errors
  of the additions; `BigDecimalMatrix` multiplies exactly and adds with twice the precision. The refined solutions
  are usually the exact ones, correctly rounded, also for ill-conditioned matrices, where the previous versions
  could not improve the solution much.
- The iterations stop when the correction becomes negligible or decreases less than twice, instead of continuing
  until the residual stops decreasing. The solutions of matrix equations and the inversions are 2.4 - 7 times faster
  (`QuadrupleMatrix`, 400 x 400: `solveAccurately(Matrix)` 81.5 -> 23.1 s, `inverseAccurately()` 65.6 -> 26.8 s).
- Fixed: `solveAccurately(Matrix)` and `inverseAccurately()` returned the last solution found instead of the best one,
  because the best one was changed in place by the following correction.
- The accurate solutions of `BigDecimalMatrix` are accumulated with 10 extra digits and rounded to the precision set
  for the matrix; previously the vector solutions were returned with the 10 extra digits.
- Quadruple is updated to 1.7.1.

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
