package com.mvohm.quadmatrix;

import java.math.BigDecimal;

import com.mvohm.quadruple.QuadValue;
import com.mvohm.quadruple.Quadruple;

class Util {

  /****************************************************************************************
   *** Array Conversions double[] to BigDecimal[] and Quadruple[] and vice versa
   ****************************************************************************************/

  public static Quadruple[] convertToQuadruples(double[] source) {
    if (source == null)
      return null;
    final Quadruple[] result = new Quadruple[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = new Quadruple(source[i]);
    return result;
  }

  public static Quadruple[][] convertToQuadruples(double[][] source) {
    if (source == null)
      return null;
    final Quadruple[][] result = new Quadruple[source.length][];
    for (int i = 0; i < source.length; i++) {
      result[i] = convertToQuadruples(source[i]);
    }
    return result;
  }

  public static Quadruple[] convertToQuadruples(Number[] source) {
    if (source == null)
      return null;
    final Quadruple[] result = new Quadruple[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = toQuadruple(source[i]);
    return result;
  }

  /**
   * Converts a value of one of the types allowed for the arguments (see {@link Matrix#isAllowedType(Number)})
   * to a new {@code Quadruple}
   */
  public static Quadruple toQuadruple(Number value) {
    if (value instanceof Double)
      return new Quadruple(value.doubleValue());
    if (value instanceof Quadruple)
      return new Quadruple((Quadruple)value);
    if (value instanceof QuadValue)
      return new Quadruple((QuadValue)value);
    if (value instanceof BigDecimal)
      return new Quadruple((BigDecimal)value);
    throw new IllegalArgumentException(INVALID_TYPE + value.getClass().getSimpleName());
  }

  public static Quadruple[][] convertToQuadruples(Number[][] source) {
    if (source == null)
      return null;
    final Quadruple[][] result = new Quadruple[source.length][];
    for (int i = 0; i < source.length; i++) {
      result[i] = convertToQuadruples(source[i]);
    }
    return result;
  }

  public static QuadValue[] convertToQuadValues(Quadruple[] source) {
    if (source == null)
      return null;
    final QuadValue[] result = new QuadValue[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = new QuadValue(source[i]);
    return result;
  }

  public static QuadValue[][] convertToQuadValues(Quadruple[][] source) {
    if (source == null)
      return null;
    final QuadValue[][] result = new QuadValue[source.length][];
    for (int i = 0; i < source.length; i++)
      result[i] = convertToQuadValues(source[i]);
    return result;
  }

  public static BigDecimal[] convertToBigDecimals(double[] source) {
    if (source == null)
      return null;
    final BigDecimal[] result = new BigDecimal[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = BigDecimal.valueOf(source[i]);
    return result;
  }

  public static BigDecimal[][] convertToBigDecimals(double[][] source) {
    if (source == null)
      return null;
    final BigDecimal[][] result = new BigDecimal[source.length][];
    for (int i = 0; i < source.length; i++) {
      result[i] = convertToBigDecimals(source[i]);
    }
    return result;
  }

  public static BigDecimal[] convertToBigDecimals(Number[] source) {
    if (source == null)
      return null;
    final BigDecimal[] result = new BigDecimal[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = toBigDecimal(source[i]);
    return result;
  }

  /**
   * Converts a value of one of the types allowed for the arguments (see {@link Matrix#isAllowedType(Number)})
   * to {@code BigDecimal}; a {@code Double} is converted by {@link BigDecimal#valueOf(double)}
   */
  public static BigDecimal toBigDecimal(Number value) {
    if (value instanceof Double)
      return BigDecimal.valueOf(value.doubleValue());
    if (value instanceof Quadruple)
      return ((Quadruple)value).bigDecimalValue();
    if (value instanceof QuadValue)
      return ((QuadValue)value).bigDecimalValue();
    if (value instanceof BigDecimal)
      return (BigDecimal)value;
    throw new IllegalArgumentException(INVALID_TYPE + value.getClass().getSimpleName());
  }

  private static final String INVALID_TYPE = "Only Double, BigDecimal, Quadruple and QuadValue values are allowed, got ";

  public static BigDecimal[][] convertToBigDecimals(Number[][] source) {
    if (source == null)
      return null;
    final BigDecimal[][] result = new BigDecimal[source.length][];
    for (int i = 0; i < source.length; i++) {
      result[i] = convertToBigDecimals(source[i]);
    }
    return result;
  }

  public static Number[] convertToDoublesAsNumbers(double[] source) {
    if (source == null)
      return null;
    final Number[] result = new Number[source.length];
    for (int i = 0; i < source.length; i++) {
      result[i] = Double.valueOf(source[i]);
    }
    return result;
  }

  public static Number[][] convertToDoublesAsNumbers(double[][] source) {
    if (source == null)
      return null;
    final Number[][] result = new Number[source.length][];
    for (int i = 0; i < source.length; i++) {
      result[i] = convertToDoublesAsNumbers(source[i]);
    }
    return result;
  }

  public static double[] convertToDoubles(Number[] source) {
    if (source == null)
      return null;
    final double[] result = new double[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = source[i].doubleValue();
    return result;
  }

  public static double[][] convertToDoubles(Number[][] source) {
    if (source == null)
      return null;
    final double[][] result = new double[source.length][];
    for (int i = 0; i < source.length; i++) {
      result[i] = convertToDoubles(source[i]);
    }
    return result;
  }

  public static double[][] deepCopyOf(double[][] source) {
    if (source == null)
      return null;
    final double[][] result = new double[source.length][];
    for (int i = 0; i < source.length; i++)
      result[i] = source[i].clone();
    return result;
  }

  public static Quadruple[] deepCopyOf(Quadruple[] source) {
    if (source == null)
      return null;
    final Quadruple[] result = new Quadruple[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = new Quadruple(source[i]);
    return result;
  }

  public static Quadruple[][] deepCopyOf(Quadruple[][] source) {
    if (source == null)
      return null;
    final Quadruple[][] result = new Quadruple[source.length][];
    for (int i = 0; i < source.length; i++)
      result[i] = deepCopyOf(source[i]);
    return result;
  }

  public static BigDecimal[] deepCopyOf(BigDecimal[] source) {
    if (source == null)
      return null;
    final BigDecimal[] result = new BigDecimal[source.length];
    for (int i = 0; i < source.length; i++)
      result[i] = source[i];
    return result;
  }

  public static BigDecimal[][] deepCopyOf(BigDecimal[][] source) {
    if (source == null)
      return null;
    final BigDecimal[][] result = new BigDecimal[source.length][];
    for (int i = 0; i < source.length; i++)
      result[i] = deepCopyOf(source[i]);
    return result;
  }

  /****************************************************************************************
   *** Output to the console **************************************************************
   ****************************************************************************************/
   // Was used for debugging, may still come in handy

   /** == System.out.println(); */
   public static void say()  { System.out.println(); }

   /** == System.out.println(Object o);
    * @param o {@code Object} to print */
   public static void say(Object o)  { System.out.println(o); }

   /** == System.out.print(Object o);
    * @param o {@code Object} to print */
   public static void say_(Object o)   { System.out.print(o); }

   /** == System.out.println(String.format(String format, Object... args)
    * @param format a format string to format the {@code args}
    * @param args arguments to format
    * @see String#format(String, Object...)
    */
   public static void say(String format, Object... args) { System.out.println(String.format(format, args)); }

   /** == System.out.print(String.format(String format, Object... args)
    * @param format a format string to format the {@code args}
    * @param args arguments to format
    * @see String#format(String, Object...)
    */
   public static void say_(String format, Object... args) { System.out.print(String.format(format, args)); }


}
