package com.mvohm.quadmatrix;

import java.util.stream.IntStream;

/**
 * Performs loops over independent rows or columns of a matrix in parallel, using the common {@code ForkJoinPool},
 * if the size of the matrix is not less than the threshold set with {@link Matrix#setParallelismThreshold(int)}.
 * The range of the loop is divided into contiguous subranges, and each element of the result
 * is computed by the same operations in the same order as in a single thread, so the results don't depend
 * on the number of threads.
 */
final class Parallel {

  /** The default threshold, used after {@code setParallelismThreshold(n)} with {@code n <= 0} */
  static final int DEFAULT_THRESHOLD = 50;

  /** The least threshold allowed */
  static final int MIN_THRESHOLD = 20;

  /** Subranges per available processor; more of them make the inner loops shorter and slower */
  private static final int CHUNKS_PER_PROCESSOR = 1;

  private static volatile int threshold = DEFAULT_THRESHOLD;

  private Parallel() {}

  /** An action over a subrange of a loop */
  @FunctionalInterface
  interface RangeAction {
    /**
     * Performs the action
     * @param from the beginning of the subrange, inclusive
     * @param to the end of the subrange, exclusive
     */
    void run(int from, int to);
  }

  static void setThreshold(int newThreshold) {
    if (newThreshold <= 0)
      newThreshold = DEFAULT_THRESHOLD;
    else if (newThreshold < MIN_THRESHOLD)
      throw new IllegalArgumentException(String.format(
          "setParallelismThreshold(): the threshold must be not less than %d, or not greater than 0 for the default value (%d), but it's %d",
          MIN_THRESHOLD, DEFAULT_THRESHOLD, newThreshold));
    threshold = newThreshold;
  }

  static int getThreshold() {
    return threshold;
  }

  /**
   * Performs the action over the range {@code [from, to)}, divided into subranges that are processed in parallel,
   * if the size of the matrix is not less than the threshold and the range is long enough;
   * otherwise performs it over the entire range in the current thread.
   * The action must not modify the data that the actions over other subranges read or modify.
   * @param size the size of the matrix
   * @param from the beginning of the range, inclusive
   * @param to the end of the range, exclusive
   * @param action the action to perform over each subrange
   */
  static void forEachRange(int size, int from, int to, RangeAction action) {
    final int length = to - from;
    final int chunks = Math.min(length / 2, CHUNKS_PER_PROCESSOR * Runtime.getRuntime().availableProcessors());
    if (size < threshold || length < MIN_THRESHOLD / 2 || chunks < 2) {
      action.run(from, to);
      return;
    }
    IntStream.range(0, chunks).parallel().forEach(chunk ->
        action.run(from + (int)((long)length * chunk / chunks), from + (int)((long)length * (chunk + 1) / chunks)));
  }

}
