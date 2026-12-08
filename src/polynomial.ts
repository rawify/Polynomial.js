/**
 * @license Polynomial.js v2.1.0 12/8/2026
 * https://github.com/rawify/Polynomial.js
 *
 * Copyright (c) 2025-2026, Robert Eisele (https://raw.org/)
 * Licensed under the MIT license.
 */

import Complex from 'complex.js';
import Fraction from 'fraction.js';
import Quaternion from 'quaternion';

/* ------------------------------------------------------------------------ */
/* Public types                                                              */
/* ------------------------------------------------------------------------ */

export type BuiltInField = 'R' | 'Q' | 'C' | 'H' | `Z${number}`;

export interface PolynomialField<C> {
  add(left: C, right: unknown): C;
  sub(left: C, right: unknown): C;
  mul(left: C, right: unknown): C;
  div(left: C, right: unknown): C;
  parse(value: unknown): C;
  empty(value: C | undefined): boolean;
  pow(base: C, exponent: number): C;
  equals(left: C, right: unknown): boolean;
  readonly characteristic?: number;
  magnitude?(value: C): number;
  sqrt?(value: C): C | null;
}

export type CoefficientMap<C> = Readonly<Record<number, C>>;

export type PolynomialInput<C> =
  | Polynomial<C>
  | CoefficientMap<C>
  | readonly unknown[]
  | C
  | string
  | number
  | null
  | undefined;

export type PolynomialResidueInput<C> = PolynomialResidue<C> | PolynomialInput<C>;

export interface PolynomialQuotientRing<C> {
  readonly modulus: Polynomial<C>;
  create(input?: PolynomialResidueInput<C>): PolynomialResidue<C>;
  zero(): PolynomialResidue<C>;
  one(): PolynomialResidue<C>;
  evaluate(
    polynomial: PolynomialInput<C>,
    value: PolynomialResidueInput<C>,
  ): PolynomialResidue<C>;
  isRoot(
    polynomial: PolynomialInput<C>,
    value: PolynomialResidueInput<C>,
  ): boolean;
  order(): number;
  isField(): boolean;
  elements(maxElements?: number): PolynomialResidue<C>[];
  primitiveElements(maxElements?: number): PolynomialResidue<C>[];
  primitivePolynomials(maxElements?: number): Polynomial<C>[];
}

export interface PolynomialResidue<C> {
  readonly ring: PolynomialQuotientRing<C>;
  readonly value: Polynomial<C>;
  add(input: PolynomialResidueInput<C>): PolynomialResidue<C>;
  sub(input: PolynomialResidueInput<C>): PolynomialResidue<C>;
  mul(input: PolynomialResidueInput<C>): PolynomialResidue<C>;
  div(input: PolynomialResidueInput<C>): PolynomialResidue<C>;
  neg(): PolynomialResidue<C>;
  pow(exponent: number): PolynomialResidue<C>;
  inverse(): PolynomialResidue<C>;
  additiveOrder(): number;
  additiveSubgroup(maxElements?: number): PolynomialResidue<C>[];
  multiplicativeOrder(): number;
  multiplicativeSubgroup(maxElements?: number): PolynomialResidue<C>[];
  isPrimitive(): boolean;
  minimalPolynomial(): Polynomial<C>;
  equals(input: PolynomialResidueInput<C>): boolean;
  isZero(): boolean;
  toString(): string;
}

/* ------------------------------------------------------------------------ */
/* Internal types and constants                                              */
/* ------------------------------------------------------------------------ */

/**
 * Coefficients by exponent. Every map held by a polynomial is normalized:
 * it stores no empty (zero) coefficients, so the zero polynomial is {}.
 */
type MutableCoefficientMap<C> = Record<number, C>;

/** The terms of a coefficient map as parallel arrays, for tight loops. */
interface Terms<C> {
  exponents: number[];
  coefficients: C[];
}

type AlgebraicValue = {
  add(value: unknown): AlgebraicValue;
  sub(value: unknown): AlgebraicValue;
  mul(value: unknown): AlgebraicValue;
  div(value: unknown): AlgebraicValue;
  pow(value: unknown): AlgebraicValue;
  equals(value: unknown): boolean;
  sqrt?: () => AlgebraicValue;
  valueOf(): unknown;
  toString(): string;
  toLatex?: () => string;
};

type AlgebraicConstructor = new (value?: unknown) => AlgebraicValue;

type FractionValue = AlgebraicValue & { s: bigint; n: bigint; d: bigint };

const FractionClass = Fraction as unknown as AlgebraicConstructor;
const ComplexClass = Complex as unknown as AlgebraicConstructor;
const QuaternionClass = Quaternion as unknown as AlgebraicConstructor;

const DEFAULT_LIMIT = 1_000_000;

// Relative size below which a float remainder coefficient counts as zero in gcd().
const ROUNDING_TOLERANCE = 1e-10;

// Integer keys up to this value are array indices, which objects list in ascending order.
const MAX_ARRAY_INDEX = 4294967294;

const TERM_PATTERN = /([+-]?)(?:([^+x-]+)?(?:x(?:\^(\d+))?)|([^+x-]+))/g;

/* ------------------------------------------------------------------------ */
/* Coefficient maps                                                          */
/* ------------------------------------------------------------------------ */

function createCoefficientMap<C>(): MutableCoefficientMap<C> {
  return Object.create(null) as MutableCoefficientMap<C>;
}

function cloneCoefficientMap<C>(source: CoefficientMap<C>): MutableCoefficientMap<C> {
  const copy = createCoefficientMap<C>();

  // A plain loop: Object.assign() is several times slower on integer keys.
  for (const key of Object.keys(source)) {
    const exponent = Number(key);

    copy[exponent] = source[exponent] as C;
  }
  return copy;
}

/** Stores a coefficient, or removes the term when the coefficient is empty. */
function setTerm<C>(
  coefficients: MutableCoefficientMap<C>,
  exponent: number,
  value: C,
  field: PolynomialField<C>,
): void {
  if (field.empty(value)) {
    delete coefficients[exponent];
  } else {
    coefficients[exponent] = value;
  }
}

/** Highest exponent of a normalized map, -Infinity for the zero polynomial. */
function degreeOf<C>(coefficients: CoefficientMap<C>): number {
  const keys = Object.keys(coefficients);
  const last = Number(keys[keys.length - 1] ?? -Infinity);

  // Array-index keys are listed in ascending order, so the last one is the highest.
  if (last <= MAX_ARRAY_INDEX) {
    return last;
  }

  // Larger exponents are ordinary keys in insertion order.
  let degree = -Infinity;

  for (const key of keys) {
    degree = Math.max(degree, Number(key));
  }
  return degree;
}

function termsOf<C>(coefficients: CoefficientMap<C>): Terms<C> {
  const exponents: number[] = [];
  const values: C[] = [];

  for (const key of Object.keys(coefficients)) {
    const exponent = Number(key);

    exponents.push(exponent);
    values.push(coefficients[exponent] as C);
  }
  return { exponents, coefficients: values };
}

/** Exponents of a map, highest first. */
function descendingExponents<C>(coefficients: CoefficientMap<C>): number[] {
  const exponents = Object.keys(coefficients).map(Number);

  // Array-index keys already come in ascending order; only huge exponents need sorting.
  if ((exponents[exponents.length - 1] ?? 0) <= MAX_ARRAY_INDEX) {
    return exponents.reverse();
  }
  return exponents.sort((left, right) => right - left);
}

/** Floating-point fields, where exact cancellation cannot be relied on. */
function isInexact<C>(field: PolynomialField<C>): boolean {
  return field === (realField as unknown as PolynomialField<C>)
    || field === (algebraicFields.get(ComplexClass) as unknown as PolynomialField<C>);
}

/** Removes coefficients that are rounding noise relative to the dividend's coefficients. */
function dropRoundingResidue<C>(
  remainder: MutableCoefficientMap<C>,
  dividend: CoefficientMap<C>,
  field: PolynomialField<C>,
): void {
  const magnitude = field.magnitude as (value: C) => number;

  let scale = 0;

  for (const key of Object.keys(dividend)) {
    scale = Math.max(scale, magnitude(dividend[Number(key)] as C));
  }

  const tolerance = scale * ROUNDING_TOLERANCE;

  for (const key of Object.keys(remainder)) {
    const exponent = Number(key);

    if (magnitude(remainder[exponent] as C) <= tolerance) {
      delete remainder[exponent];
    }
  }
}

function makeMonic<C>(
  coefficients: MutableCoefficientMap<C>,
  field: PolynomialField<C>,
): MutableCoefficientMap<C> {
  const degree = degreeOf(coefficients);

  if (degree < 0) {
    return coefficients;
  }

  const leadingCoefficient = coefficients[degree] as C;

  for (const key of Object.keys(coefficients)) {
    const exponent = Number(key);

    setTerm(coefficients, exponent, field.div(coefficients[exponent] as C, leadingCoefficient), field);
  }
  return coefficients;
}

/* ------------------------------------------------------------------------ */
/* Integer arithmetic                                                        */
/* ------------------------------------------------------------------------ */

function modulo(value: number, modulus: number): number {
  return ((value % modulus) + modulus) % modulus;
}

/** (left * right) mod modulus, exact also when the product exceeds 2^53. */
function mulMod(left: number, right: number, modulus: number): number {
  const product = left * right;

  if (Number.isSafeInteger(product) || !Number.isInteger(product)) {
    return modulo(product, modulus);
  }
  return modulo(Number(BigInt(left) * BigInt(right) % BigInt(modulus)), modulus);
}

function powMod(base: number, exponent: number, modulus: number): number {
  let result = 1;
  let factor = modulo(base, modulus);
  let power = exponent;

  while (power > 0) {
    if (power % 2 === 1) {
      result = mulMod(result, factor, modulus);
    }
    factor = mulMod(factor, factor, modulus);
    power = Math.floor(power / 2);
  }
  return result;
}

function extendedGcd(left: number, right: number): [number, number, number] {
  let oldRemainder = left;
  let remainder = right;
  let oldCoefficient = 1;
  let coefficient = 0;
  let oldOtherCoefficient = 0;
  let otherCoefficient = 1;

  while (remainder !== 0) {
    const quotient = Math.trunc(oldRemainder / remainder);

    [oldRemainder, remainder] = [remainder, oldRemainder - quotient * remainder];
    [oldCoefficient, coefficient] = [coefficient, oldCoefficient - quotient * coefficient];
    [oldOtherCoefficient, otherCoefficient] = [
      otherCoefficient,
      oldOtherCoefficient - quotient * otherCoefficient,
    ];
  }

  return [Math.abs(oldRemainder), oldCoefficient, oldOtherCoefficient];
}

function modularInverse(value: number, modulus: number): number {
  const [divisor, coefficient] = extendedGcd(modulo(value, modulus), modulus);

  if (divisor !== 1) {
    throw new RangeError(`${value} has no multiplicative inverse modulo ${modulus}`);
  }
  return modulo(coefficient, modulus);
}

/** Square root modulo a prime (Tonelli-Shanks); the smaller of the two roots, or null. */
function modularSquareRoot(value: number, modulus: number): number | null {
  const normalized = modulo(value, modulus);

  if (normalized === 0 || modulus === 2) {
    return normalized;
  }

  if (modulus % 2 === 0) {
    return null;
  }

  // Euler's criterion: only quadratic residues have a root.
  if (powMod(normalized, (modulus - 1) / 2, modulus) !== 1) {
    return null;
  }

  if (modulus % 4 === 3) {
    const root = powMod(normalized, (modulus + 1) / 4, modulus);

    return Math.min(root, modulus - root);
  }

  // modulus - 1 = oddPart * 2^powerOfTwo
  let oddPart = modulus - 1;
  let powerOfTwo = 0;

  while (oddPart % 2 === 0) {
    oddPart /= 2;
    powerOfTwo += 1;
  }

  let nonResidue = 2;

  while (nonResidue < modulus && powMod(nonResidue, (modulus - 1) / 2, modulus) !== modulus - 1) {
    nonResidue += 1;
  }

  if (nonResidue === modulus) {
    return null;
  }

  let order = powerOfTwo;
  let factor = powMod(nonResidue, oddPart, modulus);
  let remainder = powMod(normalized, oddPart, modulus);
  let root = powMod(normalized, (oddPart + 1) / 2, modulus);

  while (remainder !== 1) {
    let index = 1;
    let square = mulMod(remainder, remainder, modulus);

    while (index < order && square !== 1) {
      square = mulMod(square, square, modulus);
      index += 1;
    }

    if (index === order) {
      return null;
    }

    const correction = powMod(factor, 2 ** (order - index - 1), modulus);

    root = mulMod(root, correction, modulus);
    factor = mulMod(correction, correction, modulus);
    remainder = mulMod(remainder, factor, modulus);
    order = index;
  }

  return Math.min(root, modulus - root);
}

const primality = new Map<number, boolean>();

/** Deterministic Miller-Rabin test for all safe integers, cached per value. */
function isPrime(value: number): boolean {
  let prime = primality.get(value);

  if (prime === undefined) {
    prime = millerRabin(value);
    primality.set(value, prime);
  }
  return prime;
}

function millerRabin(value: number): boolean {
  if (!Number.isSafeInteger(value) || value < 2) {
    return false;
  }

  const candidate = BigInt(value);

  for (const prime of [2n, 3n, 5n, 7n, 11n, 13n, 17n, 19n, 23n, 29n, 31n, 37n]) {
    if (candidate === prime) {
      return true;
    }

    if (candidate % prime === 0n) {
      return false;
    }
  }

  // candidate - 1 = oddPart * 2^powerOfTwo
  let oddPart = candidate - 1n;
  let powerOfTwo = 0;

  while (oddPart % 2n === 0n) {
    oddPart /= 2n;
    powerOfTwo += 1;
  }

  const power = (base: bigint, exponent: bigint): bigint => {
    let result = 1n;
    let factor = base % candidate;
    let remaining = exponent;

    while (remaining > 0n) {
      if (remaining % 2n === 1n) {
        result = result * factor % candidate;
      }
      factor = factor * factor % candidate;
      remaining /= 2n;
    }
    return result;
  };

  // These seven bases are deterministic for every n < 2^64.
  const bases = [2n, 325n, 9375n, 28178n, 450775n, 9780504n, 1795265022n];

  return bases.every(base => {
    if (base % candidate === 0n) {
      return true;
    }

    let witness = power(base, oddPart);

    if (witness === 1n || witness === candidate - 1n) {
      return true;
    }

    for (let index = 1; index < powerOfTwo; index += 1) {
      witness = witness * witness % candidate;

      if (witness === candidate - 1n) {
        return true;
      }
    }
    return false;
  });
}

function primeDivisors(value: number): number[] {
  const divisors: number[] = [];
  let remainder = value;

  for (let divisor = 2; divisor * divisor <= remainder; divisor += divisor === 2 ? 1 : 2) {
    if (remainder % divisor !== 0) {
      continue;
    }

    divisors.push(divisor);

    while (remainder % divisor === 0) {
      remainder /= divisor;
    }
  }

  if (remainder > 1) {
    divisors.push(remainder);
  }
  return divisors;
}

function bigintSquareRoot(value: bigint): bigint {
  if (value < 2n) {
    return value;
  }

  // Newton iteration from above, starting at a power of two >= sqrt(value)
  let estimate = 1n << (BigInt(value.toString(2).length) + 1n) / 2n;
  let next = (estimate + value / estimate) / 2n;

  while (next < estimate) {
    estimate = next;
    next = (estimate + value / estimate) / 2n;
  }
  return estimate;
}

/** |numerator / denominator| as a float, also for values beyond the float range of each part. */
function bigintRatioMagnitude(numerator: bigint, denominator: bigint): number {
  if (numerator === 0n) {
    return 0;
  }

  const precision = 16;
  const numeratorDigits = (numerator < 0n ? -numerator : numerator).toString();
  const denominatorDigits = (denominator < 0n ? -denominator : denominator).toString();
  const numeratorPrefix = numeratorDigits.slice(0, precision);
  const denominatorPrefix = denominatorDigits.slice(0, precision);
  const numeratorMantissa = Number(numeratorPrefix) / 10 ** (numeratorPrefix.length - 1);
  const denominatorMantissa = Number(denominatorPrefix) / 10 ** (denominatorPrefix.length - 1);

  return numeratorMantissa / denominatorMantissa * 10 ** (numeratorDigits.length - denominatorDigits.length);
}

function fractionToNumber(fraction: FractionValue): number {
  const numerator = Number(fraction.n);
  const denominator = Number(fraction.d);

  if (Number.isFinite(numerator) && Number.isFinite(denominator)) {
    return Number(fraction.s) * numerator / denominator;
  }
  return Number(fraction.s) * bigintRatioMagnitude(fraction.n, fraction.d);
}

function fallingFactorial(value: number, count: number): number {
  let result = 1;

  for (let index = 0; index < count; index += 1) {
    result *= value - index;
  }
  return result;
}

function risingFactorial(value: number, count: number): number {
  let result = 1;

  for (let index = 1; index <= count; index += 1) {
    result *= value + index;
  }
  return result;
}

/* ------------------------------------------------------------------------ */
/* Coefficient fields                                                        */
/* ------------------------------------------------------------------------ */

/** Parses a real number; malformed text throws instead of silently becoming NaN. */
function parseReal(value: unknown): number {
  if (typeof value === 'number') {
    return value;
  }

  const number = Number(value);

  if (Number.isNaN(number) || (typeof value === 'string' && value.trim() === '')) {
    throw new SyntaxError(`Invalid real coefficient: ${String(value)}`);
  }
  return number;
}

const realField: PolynomialField<number> = {
  add: (left, right) => left + Number(right),
  sub: (left, right) => left - Number(right),
  mul: (left, right) => left * Number(right),
  div: (left, right) => {
    const divisor = Number(right);

    if (divisor === 0) {
      throw new RangeError('Division by zero');
    }
    return left / divisor;
  },
  parse: parseReal,
  empty: value => value === undefined || value === 0,
  pow: (base, exponent) => base ** exponent,
  equals: (left, right) => left === Number(right),
  characteristic: 0,
  magnitude: value => Math.abs(value),
  sqrt: value => {
    const root = Math.sqrt(value);

    return Number.isNaN(root) ? null : root;
  },
};

function createModularField(modulus: number): PolynomialField<number> {
  if (!Number.isSafeInteger(modulus) || modulus <= 1) {
    throw new RangeError('A modular field requires an integer modulus greater than one');
  }

  const parse = (value: unknown): number => {
    const number = typeof value === 'number' ? value : Number(value);

    if (!Number.isInteger(number) || (typeof value === 'string' && value.trim() === '')) {
      throw new SyntaxError(`Invalid integer coefficient: ${String(value)}`);
    }
    return modulo(number, modulus);
  };

  return {
    add: (left, right) => modulo(left + Number(right), modulus),
    sub: (left, right) => modulo(left - Number(right), modulus),
    mul: (left, right) => mulMod(left, parse(right), modulus),
    div: (left, right) => mulMod(left, modularInverse(Number(right), modulus), modulus),
    parse,
    empty: value => value === undefined || value === 0,
    pow: (base, exponent) => powMod(base, exponent, modulus),
    equals: (left, right) => left === modulo(Number(right), modulus),
    characteristic: modulus,
    sqrt: value => modularSquareRoot(value, modulus),
  };
}

/** Zero test without allocating a zero of the coefficient type. */
function zeroTest(constructor: AlgebraicConstructor): (value: AlgebraicValue) => boolean {
  if (constructor === FractionClass) {
    return value => (value as FractionValue).n === 0n;
  }

  if (constructor === ComplexClass) {
    return value => (value as unknown as Complex).isZero();
  }

  if (constructor === QuaternionClass) {
    return value => {
      const quaternion = value as unknown as { w: number; x: number; y: number; z: number };

      return quaternion.w === 0 && quaternion.x === 0 && quaternion.y === 0 && quaternion.z === 0;
    };
  }
  return value => value.equals(0);
}

function createAlgebraicField(constructor: AlgebraicConstructor): PolynomialField<AlgebraicValue> {
  // Values are immutable, so instances of the coefficient type are used as they are.
  const from = (value: unknown): AlgebraicValue => (
    value instanceof constructor ? value : new constructor(value)
  );
  const isZero = zeroTest(constructor);

  const field: PolynomialField<AlgebraicValue> = {
    add: (left, right) => from(left).add(right),
    sub: (left, right) => from(left).sub(right),
    mul: (left, right) => from(left).mul(right),
    div: (left, right) => from(left).div(right),
    parse: from,
    empty: value => value === undefined || isZero(from(value)),
    pow: (base, exponent) => from(base).pow(exponent),
    equals: (left, right) => from(left).equals(right),
    characteristic: 0,
  };

  if (constructor === FractionClass) {
    field.magnitude = value => {
      const fraction = from(value) as FractionValue;

      return bigintRatioMagnitude(fraction.n, fraction.d);
    };

    field.sqrt = value => {
      const fraction = from(value) as FractionValue;

      if (fraction.s < 0n) {
        return null;
      }

      const numerator = bigintSquareRoot(fraction.n);
      const denominator = bigintSquareRoot(fraction.d);

      if (numerator * numerator !== fraction.n || denominator * denominator !== fraction.d) {
        return null;
      }
      return new constructor({ s: 1n, n: numerator, d: denominator });
    };
  } else if (constructor === ComplexClass) {
    field.magnitude = value => (from(value) as unknown as Complex).abs();
    field.sqrt = value => from(value).sqrt?.() ?? null;
  }

  return field;
}

const algebraicFields = new Map<AlgebraicConstructor, PolynomialField<AlgebraicValue>>();

/** One shared field per coefficient type, so polynomials of the same type share their field. */
function algebraicField(constructor: AlgebraicConstructor): PolynomialField<AlgebraicValue> {
  let field = algebraicFields.get(constructor);

  if (field === undefined) {
    field = createAlgebraicField(constructor);
    algebraicFields.set(constructor, field);
  }
  return field;
}

const modularFields = new Map<number, PolynomialField<number>>();

function modularField(modulus: number): PolynomialField<number> {
  let field = modularFields.get(modulus);

  if (field === undefined) {
    field = createModularField(modulus);
    modularFields.set(modulus, field);
  }
  return field;
}

let activeField: PolynomialField<unknown> = realField as PolynomialField<unknown>;

const FIELD_METHODS = ['add', 'sub', 'mul', 'div', 'parse', 'empty', 'pow', 'equals'] as const;

function assertField<C>(field: PolynomialField<C>): void {
  for (const method of FIELD_METHODS) {
    if (typeof field[method] !== 'function') {
      throw new TypeError(`Polynomial field is missing ${method}()`);
    }
  }
}

/* ------------------------------------------------------------------------ */
/* Parsing                                                                   */
/* ------------------------------------------------------------------------ */

/** Parses a coefficient such as "2*3/4", applying the sign to the first factor. */
function parseExpression<C>(sign: string, expression: string, field: PolynomialField<C>): C {
  const tokens = expression.match(/[^*/]+|[*/]/g);

  if (tokens === null || tokens.length === 0) {
    throw new SyntaxError('Invalid coefficient expression');
  }

  let result = field.parse(`${sign}${tokens[0]}`);

  for (let index = 1; index < tokens.length; index += 2) {
    const operator = tokens[index];
    const operand = field.parse(tokens[index + 1] ?? 1);

    if (operator === '*') {
      result = field.mul(result, operand);
    } else if (operator === '/') {
      result = field.div(result, operand);
    } else {
      throw new SyntaxError(`Invalid coefficient operator: ${operator}`);
    }
  }
  return result;
}

function isAlgebraicConstant(value: unknown): boolean {
  return value instanceof FractionClass
    || value instanceof ComplexClass
    || value instanceof QuaternionClass;
}

function parseString<C>(input: string, field: PolynomialField<C>): MutableCoefficientMap<C> {
  const coefficients = createCoefficientMap<C>();
  const source = input.replace(/\s+/g, '');

  TERM_PATTERN.lastIndex = 0;

  let cursor = 0;
  let match: RegExpExecArray | null;

  while ((match = TERM_PATTERN.exec(source)) !== null) {
    if (match.index !== cursor || match[0].length === 0) {
      throw new SyntaxError(`Invalid polynomial near "${source.slice(cursor)}"`);
    }

    if (cursor > 0 && match[1] === '') {
      throw new SyntaxError(`Missing operator near "${source.slice(cursor)}"`);
    }

    // [1] sign, [2] coefficient of an x term, [3] exponent, [4] constant term
    const constant = match[4];
    const expression = constant ?? match[2] ?? '1';
    const exponent = constant === undefined ? Number.parseInt(match[3] ?? '1', 10) : 0;
    const coefficient = parseExpression(match[1] ?? '', expression, field);
    const previous = coefficients[exponent];
    const sum = previous === undefined ? coefficient : field.add(previous, coefficient);

    setTerm(coefficients, exponent, sum, field);
    cursor = TERM_PATTERN.lastIndex;
  }

  if (cursor !== source.length) {
    throw new SyntaxError(`Invalid polynomial near "${source.slice(cursor)}"`);
  }
  return coefficients;
}

/** Parses any polynomial input into a fresh, normalized coefficient map. */
function parsePolynomial<C>(input: PolynomialInput<C>, field: PolynomialField<C>): MutableCoefficientMap<C> {
  const coefficients = createCoefficientMap<C>();

  if (input === null || input === undefined) {
    return coefficients;
  }

  if (typeof input === 'string') {
    return parseString(input, field);
  }

  if (typeof input === 'number' || isAlgebraicConstant(input)) {
    setTerm(coefficients, 0, field.parse(input), field);
    return coefficients;
  }

  if (typeof input === 'object') {
    const source = input instanceof Polynomial ? input.coeff : input;

    for (const [key, value] of Object.entries(source)) {
      const exponent = Number(key);

      if (!Number.isSafeInteger(exponent) || exponent < 0) {
        throw new RangeError(`Invalid polynomial exponent: ${key}`);
      }
      setTerm(coefficients, exponent, field.parse(value), field);
    }
    return coefficients;
  }

  throw new TypeError('Invalid polynomial input');
}

/** The coefficient field a polynomial was created with. */
function fieldOf<C>(polynomial: Polynomial<C>): PolynomialField<C> {
  return (polynomial as unknown as { field: PolynomialField<C> }).field;
}

/** Coefficients of an operand; a polynomial of the same field is used without copying. */
function operandOf<C>(input: PolynomialInput<C>, field: PolynomialField<C>): CoefficientMap<C> {
  if (input instanceof Polynomial && fieldOf(input) === field) {
    return input.coeff;
  }
  return parsePolynomial(input, field);
}

/** c·x^exponent */
function monomialOf<C>(exponent: number, coefficient: C, field: PolynomialField<C>): Polynomial<C> {
  const coefficients = createCoefficientMap<C>();

  setTerm(coefficients, exponent, coefficient, field);

  return wrap(coefficients, field);
}

/** Wraps a normalized coefficient map without validating or parsing it again. */
function wrap<C>(coefficients: MutableCoefficientMap<C>, field: PolynomialField<C>): Polynomial<C> {
  const polynomial = Object.create(Polynomial.prototype) as {
    field: PolynomialField<C>;
    coeff: MutableCoefficientMap<C>;
  };

  // Same property order as the constructor, so all instances share one shape.
  polynomial.field = field;
  polynomial.coeff = coefficients;

  return polynomial as unknown as Polynomial<C>;
}

/* ------------------------------------------------------------------------ */
/* Polynomial                                                                */
/* ------------------------------------------------------------------------ */

export class Polynomial<C = number> {
  static trace: boolean | Polynomial<unknown>[] | null = null;

  private readonly field: PolynomialField<C>;
  readonly coeff: MutableCoefficientMap<C>;

  constructor(
    input?: PolynomialInput<C>,
    field: PolynomialField<C> = activeField as PolynomialField<C>,
  ) {
    assertField(field);

    this.field = field;
    this.coeff = parsePolynomial(input, field);
  }

  /* ---------------------------------------------------------------------- */
  /* Arithmetic                                                              */
  /* ---------------------------------------------------------------------- */

  add(input: PolynomialInput<C>): Polynomial<C> {
    const field = this.field;
    const right = operandOf(input, field);
    const result = cloneCoefficientMap(this.coeff);

    for (const key of Object.keys(right)) {
      const exponent = Number(key);
      const coefficient = right[exponent] as C;
      const current = result[exponent];

      setTerm(result, exponent, current === undefined ? coefficient : field.add(current, coefficient), field);
    }
    return wrap(result, field);
  }

  sub(input: PolynomialInput<C>): Polynomial<C> {
    const field = this.field;
    const right = operandOf(input, field);
    const result = cloneCoefficientMap(this.coeff);

    for (const key of Object.keys(right)) {
      const exponent = Number(key);
      const coefficient = right[exponent] as C;
      const current = result[exponent];

      setTerm(
        result,
        exponent,
        current === undefined ? field.mul(coefficient, -1) : field.sub(current, coefficient),
        field,
      );
    }
    return wrap(result, field);
  }

  mul(input: PolynomialInput<C>): Polynomial<C> {
    const field = this.field;
    const left = termsOf(this.coeff);
    const right = termsOf(operandOf(input, field));
    const result = createCoefficientMap<C>();

    for (let i = 0; i < left.exponents.length; i += 1) {
      const leftExponent = left.exponents[i] as number;
      const leftCoefficient = left.coefficients[i] as C;

      for (let j = 0; j < right.exponents.length; j += 1) {
        const exponent = leftExponent + (right.exponents[j] as number);
        const product = field.mul(leftCoefficient, right.coefficients[j]);
        const current = result[exponent];

        result[exponent] = current === undefined ? product : field.add(current, product);
      }
    }

    // Products and sums may cancel; remove the empty terms once at the end.
    for (const key of Object.keys(result)) {
      const exponent = Number(key);

      if (field.empty(result[exponent])) {
        delete result[exponent];
      }
    }
    return wrap(result, field);
  }

  addmul(left: PolynomialInput<C>, right: PolynomialInput<C>): Polynomial<C> {
    return this.add(this.toPolynomial(left).mul(right));
  }

  neg(): Polynomial<C> {
    const field = this.field;
    const result = createCoefficientMap<C>();

    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);

      setTerm(result, exponent, field.mul(this.coeff[exponent] as C, -1), field);
    }
    return wrap(result, field);
  }

  pow(exponent: number): Polynomial<C> {
    if (!Number.isSafeInteger(exponent) || exponent < 0) {
      throw new RangeError('Polynomial exponent must be a non-negative safe integer');
    }

    // Square and multiply
    let result = this.constant(1);
    let factor: Polynomial<C> = this;
    let power = exponent;

    while (power > 0) {
      if (power % 2 === 1) {
        result = result.mul(factor);
      }

      power = Math.floor(power / 2);

      if (power > 0) {
        factor = factor.mul(factor);
      }
    }
    return result;
  }

  div(input: PolynomialInput<C>): Polynomial<C> {
    const remainder = cloneCoefficientMap(this.coeff);

    return wrap(this.divideCoefficients(remainder, operandOf(input, this.field)), this.field);
  }

  mod(input: PolynomialInput<C>): Polynomial<C> {
    const remainder = cloneCoefficientMap(this.coeff);

    this.divideCoefficients(remainder, operandOf(input, this.field));

    return wrap(remainder, this.field);
  }

  isDivisibleBy(input: PolynomialInput<C>): boolean {
    return this.mod(input).isZero();
  }

  /** Monic greatest common divisor (Euclid's algorithm with monic remainders). */
  gcd(input: PolynomialInput<C>): Polynomial<C> {
    const field = this.field;
    const inexact = isInexact(field);

    let left = makeMonic(cloneCoefficientMap(this.coeff), field);
    let right = makeMonic(cloneCoefficientMap(operandOf(input, field)), field);

    while (degreeOf(right) >= 0) {
      const remainder = cloneCoefficientMap(left);

      this.divideCoefficients(remainder, right);

      // Floats leave rounding residues where an exact remainder would vanish.
      if (inexact) {
        dropRoundingResidue(remainder, left, field);
      }

      left = right;
      right = makeMonic(remainder, field);
    }

    return wrap(left, field);
  }

  lcm(input: PolynomialInput<C>): Polynomial<C> {
    const right = this.toPolynomial(input);

    if (this.isZero() || right.isZero()) {
      return this.constant(0);
    }
    return this.mul(right).div(this.gcd(right)).monic();
  }

  monic(): Polynomial<C> {
    return wrap(makeMonic(cloneCoefficientMap(this.coeff), this.field), this.field);
  }

  reciprocal(): Polynomial<C> {
    const result = createCoefficientMap<C>();
    const degree = this.degree();

    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);

      result[degree - exponent] = this.coeff[exponent] as C;
    }
    return wrap(result, this.field);
  }

  /** A polynomial g with g² = this, using the principal root of the leading coefficient, or null. */
  sqrt(): Polynomial<C> | null {
    const field = this.field;
    const degree = this.degree();

    if (degree < 0) {
      return this.constant(0);
    }

    if (degree % 2 !== 0) {
      return null;
    }

    // Floats first try for an exact rational root.
    if (field === (realField as unknown as PolynomialField<C>)) {
      const exactRoot = this.toRational().sqrt();

      if (exactRoot !== null) {
        return this.fromRational(exactRoot);
      }
    }

    if (field.sqrt === undefined) {
      throw new TypeError('Polynomial square root requires a coefficient square root function');
    }

    // In characteristic 2, (a + b)² = a² + b²: take the root term by term.
    if (field.characteristic === 2) {
      const coefficients = createCoefficientMap<C>();

      for (const key of Object.keys(this.coeff)) {
        const exponent = Number(key);

        if (exponent % 2 !== 0) {
          return null;
        }

        const root = field.sqrt(this.coeff[exponent] as C);

        if (root === null) {
          return null;
        }
        setTerm(coefficients, exponent / 2, root, field);
      }

      const candidate = wrap(coefficients, field);

      return this.isSquareRoot(candidate) ? candidate : null;
    }

    const rootDegree = degree / 2;
    const leadingRoot = field.sqrt(this.lc() as C);

    if (leadingRoot === null || field.empty(leadingRoot)) {
      return null;
    }

    // Determine the root coefficients from the top down:
    // c[k] = (a[d + k] - sum of c[i] * c[d + k - i] for k < i < d) / (2 * c[d])
    const coefficients = createCoefficientMap<C>();
    const twiceLeadingRoot = field.mul(leadingRoot, 2);

    coefficients[rootDegree] = leadingRoot;

    for (let exponent = rootDegree - 1; exponent >= 0; exponent -= 1) {
      const sourceExponent = rootDegree + exponent;

      let remainder = this.coeff[sourceExponent] ?? field.parse(0);

      for (let leftExponent = exponent + 1; leftExponent < rootDegree; leftExponent += 1) {
        const left = coefficients[leftExponent];
        const right = coefficients[sourceExponent - leftExponent];

        if (left !== undefined && right !== undefined) {
          remainder = field.sub(remainder, field.mul(left, right));
        }
      }

      setTerm(coefficients, exponent, field.div(remainder, twiceLeadingRoot), field);
    }

    const candidate = wrap(coefficients, field);

    return this.isSquareRoot(candidate) ? candidate : null;
  }

  /* ---------------------------------------------------------------------- */
  /* Calculus and evaluation                                                 */
  /* ---------------------------------------------------------------------- */

  derive(): Polynomial<C>;
  derive(order: number): Polynomial<C> | null;
  derive(order = 1): Polynomial<C> | null {
    if (!Number.isSafeInteger(order) || order < 0) {
      return null;
    }

    const field = this.field;
    const result = createCoefficientMap<C>();

    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);

      if (exponent >= order) {
        const coefficient = field.mul(this.coeff[exponent] as C, fallingFactorial(exponent, order));

        setTerm(result, exponent - order, coefficient, field);
      }
    }
    return wrap(result, field);
  }

  integrate(): Polynomial<C>;
  integrate(order: number): Polynomial<C> | null;
  integrate(order = 1): Polynomial<C> | null {
    if (!Number.isSafeInteger(order) || order < 0) {
      return null;
    }

    const field = this.field;
    const result = createCoefficientMap<C>();

    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);
      const coefficient = field.div(this.coeff[exponent] as C, risingFactorial(exponent, order));

      setTerm(result, exponent + order, coefficient, field);
    }
    return wrap(result, field);
  }

  /** Evaluates the polynomial with Horner's method. */
  eval(value: unknown): C | number {
    const field = this.field;
    const degree = this.degree();

    if (degree < 0) {
      return 0;
    }

    let result = this.coeff[degree] as C;

    for (let exponent = degree - 1; exponent >= 0; exponent -= 1) {
      result = field.mul(result, value);

      const coefficient = this.coeff[exponent];

      if (coefficient !== undefined) {
        result = field.add(result, coefficient);
      }
    }
    return result;
  }

  /** @deprecated Use eval(). */
  result(value: unknown): C | number {
    return this.eval(value);
  }

  /** Substitutes a polynomial for x, using Horner's method. */
  compose(input: PolynomialInput<C>): Polynomial<C> {
    const inner = this.toPolynomial(input);

    let result = this.constant(0);

    for (let exponent = this.degree(); exponent >= 0; exponent -= 1) {
      result = result.mul(inner);

      const coefficient = this.coeff[exponent];

      if (coefficient !== undefined) {
        result = result.add(this.monomial(0, coefficient));
      }
    }
    return result;
  }

  /** The greatest integer k >= 0 with a non-constant gcd(p(x), p(x + k)). */
  dispersion(maxShift?: number): number {
    if (maxShift !== undefined && (!Number.isSafeInteger(maxShift) || maxShift < 0)) {
      throw new RangeError('Maximum dispersion shift must be a non-negative safe integer');
    }

    if (this.degree() <= 0) {
      return 0;
    }

    // Floats are converted to exact fractions, so a gcd is not lost to rounding.
    if (this.field === (realField as unknown as PolynomialField<C>)) {
      return this.toRational().dispersion(maxShift);
    }

    const upperBound = maxShift ?? this.dispersionBound();

    if (upperBound === Infinity) {
      return Infinity;
    }

    for (let shift = upperBound; shift > 0; shift -= 1) {
      if (this.gcd(this.shift(shift)).degree() > 0) {
        return shift;
      }
    }
    return 0;
  }

  /* ---------------------------------------------------------------------- */
  /* Inspection                                                              */
  /* ---------------------------------------------------------------------- */

  degree(): number {
    return degreeOf(this.coeff);
  }

  lc(): C | undefined {
    const degree = this.degree();

    return degree < 0 ? undefined : this.coeff[degree];
  }

  lm(): Polynomial<C> {
    const result = createCoefficientMap<C>();
    const degree = this.degree();

    if (degree >= 0) {
      result[degree] = this.coeff[degree] as C;
    }
    return wrap(result, this.field);
  }

  equals(input: PolynomialInput<C>): boolean {
    const field = this.field;
    const right = operandOf(input, field);
    const degree = Math.max(this.degree(), degreeOf(right));
    const zero = field.parse(0);

    for (let exponent = 0; exponent <= degree; exponent += 1) {
      if (!field.equals(this.coeff[exponent] ?? zero, right[exponent] ?? zero)) {
        return false;
      }
    }
    return true;
  }

  isZero(): boolean {
    return this.degree() < 0;
  }

  isMonic(): boolean {
    const leadingCoefficient = this.lc();

    return leadingCoefficient !== undefined && this.field.equals(leadingCoefficient, 1);
  }

  /** Coefficients in ascending exponent order, padded with zeros to the given width. */
  toArray(width?: number): C[] {
    if (width !== undefined && (!Number.isSafeInteger(width) || width < 0)) {
      throw new RangeError('Coefficient array width must be a non-negative safe integer');
    }

    const zero = this.field.parse(0);
    const length = Math.max(width ?? 0, this.degree() + 1);
    const result: C[] = [];

    for (let exponent = 0; exponent < length; exponent += 1) {
      result.push(this.coeff[exponent] ?? zero);
    }
    return result;
  }

  clone(): Polynomial<C> {
    return wrap(cloneCoefficientMap(this.coeff), this.field);
  }

  /* ---------------------------------------------------------------------- */
  /* Formatting                                                              */
  /* ---------------------------------------------------------------------- */

  toString(): string {
    return this.format('toString');
  }

  toLatex(): string {
    return this.format('toLatex');
  }

  /** Horner scheme, e.g. "((3x^3-9)x^2-4)x^2+12". */
  toHorner(): string {
    const exponents = descendingExponents(this.coeff).reverse();

    if (exponents.length === 0) {
      return '0';
    }

    const formatCoefficient = (coefficient: C, hasSign: boolean): string => {
      if (coefficient instanceof Complex) {
        return formatHornerComplex(coefficient, hasSign);
      }

      const text = String(coefficient);
      const numeric = realValue(coefficient);

      if (numeric === null) {
        return `${hasSign ? '+' : ''}(${text})`;
      }
      return `${numeric > 0 && hasSign ? '+' : ''}${text}`;
    };

    // Nest from the highest term inwards: every level adds the gap to the next lower exponent.
    const build = (position: number): string => {
      const index = exponents.length - position - 1;
      const exponent = exponents[index] as number;
      const previousExponent = exponents[index - 1] ?? 0;
      const gap = exponent - previousExponent;

      let factor = gap > 0 ? `x${gap > 1 ? `^${gap}` : ''}` : '';

      if (index > 0) {
        factor += formatCoefficient(this.coeff[previousExponent] as C, true);
      }

      if (position === 0) {
        return `${formatCoefficient(this.coeff[exponent] as C, false)}${factor}`;
      }

      const nested = build(position - 1);

      return `${exponent !== 0 ? `(${nested})` : nested}${factor}`;
    };

    return build(exponents.length - 1);
  }

  /* ---------------------------------------------------------------------- */
  /* Finite fields                                                           */
  /* ---------------------------------------------------------------------- */

  /** Compares in base-p coefficient order, the constant being the least significant digit. */
  compare(input: PolynomialInput<C>): -1 | 0 | 1 {
    this.primeCharacteristic();

    const right = this.toPolynomial(input);
    const degree = Math.max(this.degree(), right.degree());

    for (let exponent = degree; exponent >= 0; exponent -= 1) {
      const difference = this.coefficientDigit(exponent) - right.coefficientDigit(exponent);

      if (difference !== 0) {
        return difference < 0 ? -1 : 1;
      }
    }
    return 0;
  }

  /** The next polynomial in base-p coefficient order. */
  successor(): Polynomial<C> {
    this.primeCharacteristic();

    const field = this.field;
    const result = cloneCoefficientMap(this.coeff);

    // Increment the constant and carry while a digit wraps around to zero.
    for (let exponent = 0; ; exponent += 1) {
      const next = field.add(result[exponent] ?? field.parse(0), 1);

      setTerm(result, exponent, next, field);

      if (!field.empty(next)) {
        break;
      }
    }
    return wrap(result, field);
  }

  /** The leading unit followed by the monic irreducible factors, with multiplicity. */
  factor(): Polynomial<C>[] {
    this.primeCharacteristic();

    if (this.isZero()) {
      throw new RangeError('The zero polynomial does not have a finite factorization');
    }

    const leadingCoefficient = this.lc() as C;
    const factors = this.degree() > 0 ? this.factorMonic(this.monic()) : [];

    factors.sort((left, right) => (
      left.degree() - right.degree()
      || left.toString().localeCompare(right.toString())
    ));

    if (!this.field.equals(leadingCoefficient, 1)) {
      factors.unshift(this.monomial(0, leadingCoefficient));
    }
    return factors;
  }

  isIrreducible(): boolean {
    this.primeCharacteristic();

    if (this.degree() < 1) {
      return false;
    }

    const factors = this.factorMonic(this.monic());

    return factors.length === 1 && factors[0]?.degree() === this.degree();
  }

  /** The shifted basis g, xg, ..., x^(k-1)g of the cyclic code of the given length. */
  cyclicCodeBasis(length: number): Polynomial<C>[] {
    this.primeCharacteristic();

    if (!Number.isSafeInteger(length) || length <= 0) {
      throw new RangeError('Cyclic code length must be a positive safe integer');
    }

    if (this.isZero()) {
      throw new RangeError('Cyclic code generator must be non-zero');
    }

    const generator = this.monic();

    if (generator.degree() > length) {
      throw new RangeError('Cyclic code generator degree exceeds the code length');
    }

    if (!cyclicAmbient(length, this.field).isDivisibleBy(generator)) {
      throw new RangeError('Cyclic code generator must divide x^length-1');
    }

    const basis: Polynomial<C>[] = [];

    for (let shift = 0; shift < length - generator.degree(); shift += 1) {
      basis.push(generator.mul(this.monomial(shift, this.field.parse(1))));
    }
    return basis;
  }

  /* ---------------------------------------------------------------------- */
  /* Static constructors and configuration                                   */
  /* ---------------------------------------------------------------------- */

  /** The monic polynomial with the given roots. */
  static fromRoots<C = number>(
    roots: readonly unknown[],
    field: PolynomialField<C> = activeField as PolynomialField<C>,
  ): Polynomial<C> {
    if (!Array.isArray(roots)) {
      throw new TypeError('Polynomial.fromRoots expects an array');
    }

    assertField(field);

    const zero = field.parse(0);
    const one = field.parse(1);
    const nonZeroRoots = roots.filter(root => !field.equals(field.parse(root), zero));
    const zeroCount = roots.length - nonZeroRoots.length;

    // Multiply the linear factors (x - root) as a balanced tree, keeping operands similar in size.
    const product = (values: readonly unknown[]): Polynomial<C> => {
      if (values.length === 0) {
        return monomialOf(0, one, field);
      }

      if (values.length === 1) {
        const linear = createCoefficientMap<C>();

        setTerm(linear, 0, field.mul(field.parse(values[0]), -1), field);
        linear[1] = one;

        return wrap(linear, field);
      }

      const middle = Math.floor(values.length / 2);

      return product(values.slice(0, middle)).mul(product(values.slice(middle)));
    };

    // Every zero root contributes a factor x.
    const base = product(nonZeroRoots);
    const coefficients = createCoefficientMap<C>();

    for (const key of Object.keys(base.coeff)) {
      const exponent = Number(key);

      coefficients[exponent + zeroCount] = base.coeff[exponent] as C;
    }
    return wrap(coefficients, field);
  }

  /** The quotient ring K[x]/(modulus). */
  static quotient(
    modulus: PolynomialInput<number>,
  ): PolynomialQuotientRing<number>;
  static quotient<C>(
    modulus: Polynomial<C>,
  ): PolynomialQuotientRing<C>;
  static quotient<C>(
    modulus: PolynomialInput<C>,
    field: PolynomialField<C>,
  ): PolynomialQuotientRing<C>;
  static quotient<C = number>(
    modulus: PolynomialInput<C>,
    field?: PolynomialField<C>,
  ): PolynomialQuotientRing<C> {
    // A polynomial keeps its own field unless another one is requested.
    if (modulus instanceof Polynomial && field === undefined) {
      return new QuotientRing(modulus as Polynomial<C>, modulus.field as PolynomialField<C>);
    }

    const coefficientField = field ?? activeField as PolynomialField<C>;

    return new QuotientRing(new Polynomial<C>(modulus, coefficientField), coefficientField);
  }

  /** All polynomials of degree at most maxDegree over a prime field, in base-p coefficient order. */
  static enumerate(maxDegree: number, maxElements?: number): Polynomial<number>[];
  static enumerate<C>(
    maxDegree: number,
    field: PolynomialField<C>,
    maxElements?: number,
  ): Polynomial<C>[];
  static enumerate<C = number>(
    maxDegree: number,
    fieldOrLimit?: PolynomialField<C> | number,
    inputLimit?: number,
  ): Polynomial<C>[] {
    if (!Number.isSafeInteger(maxDegree) || maxDegree < 0) {
      throw new RangeError('Maximum polynomial degree must be a non-negative safe integer');
    }

    const field = typeof fieldOrLimit === 'object' ? fieldOrLimit : activeField as PolynomialField<C>;
    const maxElements = typeof fieldOrLimit === 'number' ? fieldOrLimit : inputLimit ?? DEFAULT_LIMIT;

    if (!Number.isSafeInteger(maxElements) || maxElements < 0) {
      throw new RangeError('Enumeration limit must be a non-negative safe integer');
    }

    let polynomial = new Polynomial<C>(0, field);

    const characteristic = polynomial.primeCharacteristic();
    const count = characteristic ** (maxDegree + 1);

    if (!Number.isSafeInteger(count)) {
      throw new RangeError('Polynomial enumeration size exceeds the safe integer range');
    }

    if (count > maxElements) {
      throw new RangeError(
        `Polynomial enumeration has ${count} elements, exceeding the limit ${maxElements}`,
      );
    }

    const polynomials: Polynomial<C>[] = [];

    for (let index = 0; index < count; index += 1) {
      polynomials.push(polynomial);
      polynomial = polynomial.successor();
    }
    return polynomials;
  }

  /** All monic divisors of x^length - 1 of degree length - dimension. */
  static cyclicCodeGenerators(
    length: number,
    dimension: number,
    maxGenerators?: number,
  ): Polynomial<number>[];
  static cyclicCodeGenerators<C>(
    length: number,
    dimension: number,
    field: PolynomialField<C>,
    maxGenerators?: number,
  ): Polynomial<C>[];
  static cyclicCodeGenerators<C = number>(
    length: number,
    dimension: number,
    fieldOrLimit?: PolynomialField<C> | number,
    inputLimit?: number,
  ): Polynomial<C>[] {
    if (!Number.isSafeInteger(length) || length <= 0) {
      throw new RangeError('Cyclic code length must be a positive safe integer');
    }

    if (!Number.isSafeInteger(dimension) || dimension < 0 || dimension > length) {
      throw new RangeError('Cyclic code dimension must be between zero and the code length');
    }

    const field = typeof fieldOrLimit === 'object' ? fieldOrLimit : activeField as PolynomialField<C>;
    const maxGenerators = typeof fieldOrLimit === 'number' ? fieldOrLimit : inputLimit ?? DEFAULT_LIMIT;

    if (!Number.isSafeInteger(maxGenerators) || maxGenerators < 0) {
      throw new RangeError('Generator limit must be a non-negative safe integer');
    }

    // Distinct irreducible factors of x^n - 1 with their multiplicities
    const groups: Array<{ factor: Polynomial<C>; multiplicity: number }> = [];

    for (const factor of cyclicAmbient(length, field).factor()) {
      const group = groups.find(candidate => candidate.factor.equals(factor));

      if (group === undefined) {
        groups.push({ factor, multiplicity: 1 });
      } else {
        group.multiplicity += 1;
      }
    }

    // Choose a power of every factor so that the degrees add up to the target.
    const generators: Polynomial<C>[] = [];
    const one = monomialOf(0, field.parse(1), field);

    const collect = (groupIndex: number, remainingDegree: number, product: Polynomial<C>): void => {
      const group = groups[groupIndex];

      if (group === undefined) {
        if (remainingDegree === 0) {
          if (generators.length >= maxGenerators) {
            throw new RangeError(`Cyclic code generator count exceeds the limit ${maxGenerators}`);
          }
          generators.push(product);
        }
        return;
      }

      const factorDegree = group.factor.degree();

      const maxExponent = Math.min(group.multiplicity, Math.floor(remainingDegree / factorDegree));

      let power = one;

      for (let exponent = 0; exponent <= maxExponent; exponent += 1) {
        collect(groupIndex + 1, remainingDegree - exponent * factorDegree, product.mul(power));
        power = power.mul(group.factor);
      }
    };

    collect(0, length - dimension, one);

    return generators.sort((left, right) => left.toString().localeCompare(right.toString()));
  }

  /** Selects the default field of new polynomials: 'R', 'Q', 'C', 'H', 'Zp' or a custom field. */
  static setField(field: BuiltInField | PolynomialField<unknown>): void {
    if (typeof field === 'object' && field !== null) {
      assertField(field);
      activeField = field;
      return;
    }

    switch (field) {
      case 'R':
        activeField = realField as PolynomialField<unknown>;
        return;
      case 'Q':
        activeField = algebraicField(FractionClass) as PolynomialField<unknown>;
        return;
      case 'C':
        activeField = algebraicField(ComplexClass) as PolynomialField<unknown>;
        return;
      case 'H':
        activeField = algebraicField(QuaternionClass) as PolynomialField<unknown>;
        return;
    }

    if (typeof field === 'string' && /^Z\d+$/.test(field)) {
      activeField = modularField(Number(field.slice(1))) as PolynomialField<unknown>;
      return;
    }
    throw new RangeError(`Unsupported polynomial field: ${String(field)}`);
  }

  /* ---------------------------------------------------------------------- */
  /* Internals                                                               */
  /* ---------------------------------------------------------------------- */

  /** An operand as a polynomial of this field. */
  private toPolynomial(input: PolynomialInput<C>): Polynomial<C> {
    if (input instanceof Polynomial && input.field === this.field) {
      return input;
    }
    return wrap(parsePolynomial(input, this.field), this.field);
  }

  private constant(value: number): Polynomial<C> {
    return monomialOf(0, this.field.parse(value), this.field);
  }

  private monomial(exponent: number, coefficient: C): Polynomial<C> {
    return monomialOf(exponent, coefficient, this.field);
  }

  /** The same polynomial over Q, with every float converted exactly. */
  private toRational(): Polynomial<AlgebraicValue> {
    const coefficients = createCoefficientMap<AlgebraicValue>();

    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);

      coefficients[exponent] = new FractionClass(String(this.coeff[exponent]));
    }
    return wrap(coefficients, algebraicField(FractionClass));
  }

  private fromRational(polynomial: Polynomial<AlgebraicValue>): Polynomial<C> {
    const coefficients = createCoefficientMap<C>();

    for (const key of Object.keys(polynomial.coeff)) {
      const exponent = Number(key);

      const fraction = polynomial.coeff[exponent] as FractionValue;

      coefficients[exponent] = this.field.parse(fractionToNumber(fraction));
    }
    return wrap(coefficients, this.field);
  }

  /**
   * Polynomial long division: reduces numerator to the remainder in place and returns the quotient.
   */
  private divideCoefficients(
    numerator: MutableCoefficientMap<C>,
    denominator: CoefficientMap<C>,
  ): MutableCoefficientMap<C> {
    const field = this.field;
    const divisor = termsOf(denominator);
    const divisorDegree = degreeOf(denominator);

    if (divisorDegree < 0) {
      throw new RangeError('Division by the zero polynomial');
    }

    const leadingCoefficient = denominator[divisorDegree] as C;
    const quotient = createCoefficientMap<C>();
    const tracing = Polynomial.trace !== null;
    const trace: Polynomial<C>[] = [];

    let degree = degreeOf(numerator);

    while (degree >= divisorDegree) {
      const shift = degree - divisorDegree;
      const factor = field.div(numerator[degree] as C, leadingCoefficient);
      const subtracted = createCoefficientMap<C>();

      setTerm(quotient, shift, factor, field);

      for (let index = 0; index < divisor.exponents.length; index += 1) {
        const exponent = (divisor.exponents[index] as number) + shift;
        const product = field.mul(divisor.coefficients[index] as C, factor);
        const current = numerator[exponent];
        const difference = current === undefined ? field.mul(product, -1) : field.sub(current, product);

        setTerm(numerator, exponent, difference, field);

        if (tracing) {
          subtracted[exponent] = product;
        }
      }

      // The leading term cancels by construction, even where floats leave a rounding residue.
      delete numerator[degree];

      if (tracing) {
        trace.push(wrap(subtracted, field));
      }

      degree = degreeOf(numerator);
    }

    if (tracing) {
      trace.push(wrap(cloneCoefficientMap(numerator), field));
      Polynomial.trace = trace as Polynomial<unknown>[];
    }
    return quotient;
  }

  /** p(x + offset), by the Taylor shift: repeated synthetic division, exact in every field. */
  private shift(offset: number): Polynomial<C> {
    const field = this.field;
    const step = field.parse(offset);
    const coefficients = this.toArray();
    const degree = coefficients.length - 1;

    for (let start = 0; start < degree; start += 1) {
      for (let index = degree - 1; index >= start; index -= 1) {
        coefficients[index] = field.add(
          coefficients[index] as C,
          field.mul(coefficients[index + 1] as C, step),
        );
      }
    }

    const result = createCoefficientMap<C>();

    for (let exponent = 0; exponent <= degree; exponent += 1) {
      setTerm(result, exponent, coefficients[exponent] as C, field);
    }
    return wrap(result, field);
  }

  /** A shift beyond which no two roots can differ, from the Cauchy bound on the roots. */
  private dispersionBound(): number {
    const field = this.field;

    if ((field.characteristic ?? 0) > 0) {
      return Infinity;
    }

    if (field.magnitude === undefined) {
      throw new TypeError('Automatic dispersion requires a coefficient magnitude function');
    }

    const degree = this.degree();
    const leadingCoefficient = this.lc() as C;

    let largestRatio = 0;

    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);

      if (exponent < degree) {
        const ratio = field.div(this.coeff[exponent] as C, leadingCoefficient);

        largestRatio = Math.max(largestRatio, field.magnitude(ratio));
      }
    }

    if (!Number.isFinite(largestRatio)) {
      throw new RangeError('Unable to determine a finite dispersion bound');
    }

    // Every root is below 1 + largestRatio in magnitude, so root differences are below twice that.
    const bound = Math.ceil(2 * (1 + largestRatio) * (1 + 1e-12)) + 1;

    if (!Number.isSafeInteger(bound)) {
      throw new RangeError('Dispersion bound exceeds the safe integer range');
    }
    return bound;
  }

  private isSquareRoot(candidate: Polynomial<C>): boolean {
    const field = this.field;
    const square = candidate.mul(candidate);
    const degree = Math.max(this.degree(), square.degree());
    const zero = field.parse(0);

    for (let exponent = 0; exponent <= degree; exponent += 1) {
      const expected = this.coeff[exponent] ?? zero;
      const actual = square.coeff[exponent] ?? zero;

      if (field.equals(actual, expected)) {
        continue;
      }

      // Inexact fields accept a rounding difference relative to the coefficients.
      if (field.characteristic !== 0 || field.magnitude === undefined) {
        return false;
      }

      const difference = field.magnitude(field.sub(actual, expected));
      const scale = Math.max(1, field.magnitude(actual), field.magnitude(expected));

      if (difference > Number.EPSILON * 32 * scale) {
        return false;
      }
    }
    return true;
  }

  /** The characteristic, which must be prime for the finite-field methods. */
  private primeCharacteristic(): number {
    const characteristic = this.field.characteristic;

    if (characteristic === undefined || !isPrime(characteristic)) {
      throw new TypeError('Polynomial factorization requires a prime coefficient field');
    }
    return characteristic;
  }

  /** The coefficient of an exponent as a digit 0..p-1. */
  private coefficientDigit(exponent: number): number {
    const characteristic = this.primeCharacteristic();
    const coefficient = this.coeff[exponent];

    if (coefficient === undefined) {
      return 0;
    }

    // Integer representations are the digit itself.
    if (
      typeof coefficient === 'number'
      && Number.isInteger(coefficient)
      && coefficient >= 0
      && coefficient < characteristic
    ) {
      return coefficient;
    }

    for (let digit = 0; digit < characteristic; digit += 1) {
      if (this.field.equals(coefficient, digit)) {
        return digit;
      }
    }
    throw new TypeError('Coefficient is not represented by the prime subfield');
  }

  /**
   * Factors a monic polynomial over a prime field:
   * square-free decomposition, Frobenius roots for p-th powers, and Berlekamp's algorithm.
   */
  private factorMonic(polynomial: Polynomial<C>): Polynomial<C>[] {
    if (polynomial.degree() <= 1) {
      return [polynomial.monic()];
    }

    const characteristic = this.primeCharacteristic();
    const derivative = polynomial.derive();

    // A zero derivative means p(x) = q(x^p) = q(x)^p over GF(p).
    if (derivative.isZero()) {
      const rootCoefficients = createCoefficientMap<C>();

      for (const key of Object.keys(polynomial.coeff)) {
        const exponent = Number(key);

        if (exponent % characteristic !== 0) {
          throw new Error('Unable to extract the Frobenius root');
        }
        rootCoefficients[exponent / characteristic] = polynomial.coeff[exponent] as C;
      }

      const rootFactors = this.factorMonic(wrap(rootCoefficients, this.field));

      return rootFactors.flatMap(factor => Array.from({ length: characteristic }, () => factor));
    }

    const repeatedPart = polynomial.gcd(derivative);
    const squareFreePart = polynomial.div(repeatedPart).monic();
    const factors = this.factorSquareFree(squareFreePart);

    if (repeatedPart.degree() > 0) {
      factors.push(...this.factorMonic(repeatedPart));
    }
    return factors;
  }

  private factorSquareFree(polynomial: Polynomial<C>): Polynomial<C>[] {
    if (polynomial.degree() <= 1) {
      return [polynomial.monic()];
    }

    const characteristic = this.primeCharacteristic();
    const basis = this.berlekampBasis(polynomial);

    // The dimension of the Berlekamp subalgebra is the number of irreducible factors.
    if (basis.length === 1) {
      return [polynomial.monic()];
    }

    for (const vector of basis) {
      const splitter = this.toPolynomial(vector);

      if (splitter.degree() <= 0) {
        continue;
      }

      for (let scalar = 0; scalar < characteristic; scalar += 1) {
        const divisor = polynomial.gcd(splitter.sub(scalar));

        if (divisor.degree() > 0 && divisor.degree() < polynomial.degree()) {
          return [
            ...this.factorSquareFree(divisor),
            ...this.factorSquareFree(polynomial.div(divisor).monic()),
          ];
        }
      }
    }

    throw new Error('Berlekamp factorization failed to split a reducible polynomial');
  }

  /** Null space of Q - I, where the columns of Q are x^(p·i) mod the polynomial. */
  private berlekampBasis(polynomial: Polynomial<C>): C[][] {
    const field = this.field;
    const characteristic = this.primeCharacteristic();
    const degree = polynomial.degree();
    const ring = Polynomial.quotient(polynomial);
    const frobenius = ring.create(this.monomial(1, field.parse(1))).pow(characteristic);
    const matrix: C[][] = [];

    for (let row = 0; row < degree; row += 1) {
      matrix.push([]);
    }

    let power = ring.one();

    for (let column = 0; column < degree; column += 1) {
      const coefficients = power.value.toArray(degree);

      for (let row = 0; row < degree; row += 1) {
        (matrix[row] as C[])[column] = field.sub(coefficients[row] as C, row === column ? 1 : 0);
      }
      power = power.mul(frobenius);
    }

    return this.nullspace(matrix);
  }

  /** Basis of the null space by Gauss-Jordan elimination. */
  private nullspace(matrix: C[][]): C[][] {
    const field = this.field;
    const rowCount = matrix.length;
    const columnCount = matrix[0]?.length ?? 0;
    const rows = matrix.map(row => [...row]);
    const pivotColumns: number[] = [];

    for (let column = 0; column < columnCount && pivotColumns.length < rowCount; column += 1) {
      const pivotIndex = pivotColumns.length;

      let selected = pivotIndex;

      while (selected < rowCount && field.empty((rows[selected] as C[])[column])) {
        selected += 1;
      }

      if (selected === rowCount) {
        continue;
      }

      [rows[pivotIndex], rows[selected]] = [rows[selected] as C[], rows[pivotIndex] as C[]];

      const pivotRow = rows[pivotIndex] as C[];
      const pivot = pivotRow[column] as C;

      for (let index = 0; index < columnCount; index += 1) {
        pivotRow[index] = field.div(pivotRow[index] as C, pivot);
      }

      for (let rowIndex = 0; rowIndex < rowCount; rowIndex += 1) {
        const row = rows[rowIndex] as C[];

        if (rowIndex === pivotIndex || field.empty(row[column])) {
          continue;
        }

        const factor = row[column] as C;

        for (let index = 0; index < columnCount; index += 1) {
          row[index] = field.sub(row[index] as C, field.mul(factor, pivotRow[index]));
        }
      }

      pivotColumns.push(column);
    }

    // One basis vector per free column: 1 in that column, the negated pivot entries elsewhere.
    const pivots = new Set(pivotColumns);
    const basis: C[][] = [];

    for (let freeColumn = 0; freeColumn < columnCount; freeColumn += 1) {
      if (pivots.has(freeColumn)) {
        continue;
      }

      const vector: C[] = [];

      for (let index = 0; index < columnCount; index += 1) {
        vector.push(field.parse(0));
      }

      vector[freeColumn] = field.parse(1);

      for (let row = 0; row < pivotColumns.length; row += 1) {
        vector[pivotColumns[row] as number] = field.mul((rows[row] as C[])[freeColumn] as C, -1);
      }
      basis.push(vector);
    }
    return basis;
  }

  private format(method: 'toString' | 'toLatex'): string {
    let result = '';

    for (const exponent of descendingExponents(this.coeff)) {
      const coefficient = this.coeff[exponent] as C;

      if (coefficient instanceof Complex) {
        result += formatComplexTerm(coefficient, exponent, result.length > 0);
        continue;
      }

      const value = realValue(coefficient);

      // Non-real coefficients, such as quaternions, are put in parentheses.
      if (value === null) {
        const sign = result.length > 0 ? '+' : '';

        result += `${sign}(${formatValue(coefficient, method)})${formatVariable(exponent)}`;
        continue;
      }

      if (value === 0) {
        continue;
      }

      if (result.length > 0 && value > 0) {
        result += '+';
      }

      if (value === -1 && exponent !== 0) {
        result += '-';
      } else if (value !== 1 || exponent === 0) {
        result += formatValue(coefficient, method);
      }
      result += formatVariable(exponent);
    }
    return result || '0';
  }

}

/* ------------------------------------------------------------------------ */
/* Formatting helpers                                                        */
/* ------------------------------------------------------------------------ */

/** The real value of a coefficient, or null if it has none (e.g. a quaternion with imaginary parts). */
function realValue(coefficient: unknown): number | null {
  if (typeof coefficient === 'number') {
    return coefficient;
  }

  const value = (coefficient as { valueOf?: () => unknown }).valueOf?.();

  if (typeof value === 'number') {
    return value;
  }

  // Types without a numeric valueOf() print a plain number when they are real.
  const number = Number(String(coefficient));

  return Number.isNaN(number) ? null : number;
}

/** A coefficient as text, using its toLatex() for LaTeX output where available. */
function formatValue(coefficient: unknown, method: 'toString' | 'toLatex'): string {
  if (typeof coefficient === 'number') {
    return String(coefficient);
  }

  const formatter = (coefficient as Record<string, unknown>)[method];

  return typeof formatter === 'function' ? String(formatter.call(coefficient)) : String(coefficient);
}

function formatVariable(exponent: number): string {
  if (exponent === 0) {
    return '';
  }

  if (exponent === 1) {
    return 'x';
  }
  return `x^${exponent}`;
}

/** A complex term as real and imaginary part, e.g. "+3x^2-ix^2". */
function formatComplexTerm(value: Complex, exponent: number, hasPrevious: boolean): string {
  let result = '';
  let previous = hasPrevious;

  if (value.re !== 0) {
    if (previous && value.re > 0) {
      result += '+';
    }

    if (value.re === -1 && exponent !== 0) {
      result += '-';
    } else if (value.re !== 1 || exponent === 0) {
      result += String(value.re);
    }

    result += formatVariable(exponent);
    previous = true;
  }

  if (value.im !== 0) {
    if (previous && value.im > 0) {
      result += '+';
    }

    if (value.im === -1) {
      result += '-';
    } else if (value.im !== 1) {
      result += String(value.im);
    }

    result += `i${formatVariable(exponent)}`;
  }
  return result;
}

function formatHornerComplex(value: Complex, hasSign: boolean): string {
  if (value.im === 0) {
    return `${value.re > 0 && hasSign ? '+' : ''}${value.re}`;
  }

  if (value.re !== 0) {
    return `${hasSign ? '+' : ''}(${value.toString()})`;
  }

  if (value.im === -1) {
    return '-i';
  }

  if (value.im === 1) {
    return `${hasSign ? '+' : ''}i`;
  }
  return `${value.im > 0 && hasSign ? '+' : ''}${value.im}i`;
}

/** x^length - 1 */
function cyclicAmbient<C>(length: number, field: PolynomialField<C>): Polynomial<C> {
  const one = field.parse(1);

  return new Polynomial<C>({ 0: field.mul(one, -1), [length]: one }, field);
}

/* ------------------------------------------------------------------------ */
/* Quotient rings                                                            */
/* ------------------------------------------------------------------------ */

class QuotientRing<C> implements PolynomialQuotientRing<C> {
  readonly modulus: Polynomial<C>;
  readonly field: PolynomialField<C>;
  private fieldStatus?: boolean;

  constructor(modulus: Polynomial<C>, field: PolynomialField<C>) {
    if (modulus.degree() < 1) {
      throw new RangeError('Quotient ring modulus must have positive degree');
    }

    this.field = field;
    this.modulus = modulus.monic();
  }

  create(input?: PolynomialResidueInput<C>): PolynomialResidue<C> {
    return new Residue(this, this.operand(input));
  }

  zero(): PolynomialResidue<C> {
    return this.create(0);
  }

  one(): PolynomialResidue<C> {
    return this.create(1);
  }

  /** Evaluates a polynomial at a residue class, using Horner's method. */
  evaluate(
    input: PolynomialInput<C>,
    value: PolynomialResidueInput<C>,
  ): PolynomialResidue<C> {
    const polynomial = this.polynomial(input);
    const element = this.create(value);

    let result = this.zero();

    for (let exponent = polynomial.degree(); exponent >= 0; exponent -= 1) {
      result = result.mul(element);

      const coefficient = polynomial.coeff[exponent];

      if (coefficient !== undefined) {
        result = result.add({ 0: coefficient });
      }
    }
    return result;
  }

  isRoot(
    polynomial: PolynomialInput<C>,
    value: PolynomialResidueInput<C>,
  ): boolean {
    return this.evaluate(polynomial, value).isZero();
  }

  order(): number {
    const characteristic = this.primeCharacteristic();
    const order = characteristic ** this.modulus.degree();

    if (!Number.isSafeInteger(order)) {
      throw new RangeError('Quotient ring order exceeds the safe integer range');
    }
    return order;
  }

  isField(): boolean {
    this.primeCharacteristic();
    this.fieldStatus ??= this.modulus.isIrreducible();

    return this.fieldStatus;
  }

  elements(maxElements = DEFAULT_LIMIT): PolynomialResidue<C>[] {
    const order = this.order();

    assertLimit('Enumeration', 'Quotient ring', maxElements, order);

    const characteristic = this.primeCharacteristic();
    const degree = this.modulus.degree();
    const elements: PolynomialResidue<C>[] = [];

    // The base-p digits of the index are the coefficients.
    for (let index = 0; index < order; index += 1) {
      const coefficients = createCoefficientMap<C>();

      let encoded = index;

      for (let exponent = 0; exponent < degree; exponent += 1) {
        const digit = encoded % characteristic;

        if (digit !== 0) {
          coefficients[exponent] = this.field.parse(digit);
        }
        encoded = Math.floor(encoded / characteristic);
      }
      elements.push(new Residue(this, wrap(coefficients, this.field)));
    }
    return elements;
  }

  primitiveElements(maxElements = DEFAULT_LIMIT): PolynomialResidue<C>[] {
    this.assertFiniteField();

    return this.elements(maxElements).filter(element => element.isPrimitive());
  }

  primitivePolynomials(maxElements = DEFAULT_LIMIT): Polynomial<C>[] {
    const polynomials: Polynomial<C>[] = [];

    for (const element of this.primitiveElements(maxElements)) {
      const minimalPolynomial = element.minimalPolynomial();

      if (!polynomials.some(polynomial => polynomial.equals(minimalPolynomial))) {
        polynomials.push(minimalPolynomial);
      }
    }
    return polynomials.sort((left, right) => left.compare(right));
  }

  /** An input as a polynomial over the ring's field. */
  polynomial(input?: PolynomialInput<C>): Polynomial<C> {
    if (input instanceof Polynomial && fieldOf(input) === this.field) {
      return input;
    }
    return new Polynomial<C>(input, this.field);
  }

  /** The representative of an input, checking that residues belong to this ring. */
  operand(input?: PolynomialResidueInput<C>): Polynomial<C> {
    if (input instanceof Residue) {
      if (input.ring !== this) {
        throw new RangeError('Cannot combine residue classes from different quotient rings');
      }
      return input.value;
    }
    return this.polynomial(input as PolynomialInput<C>);
  }

  assertFiniteField(): void {
    if (!this.isField()) {
      throw new RangeError('Operation requires an irreducible quotient-ring modulus');
    }
  }

  primeCharacteristic(): number {
    const characteristic = this.field.characteristic;

    if (characteristic === undefined || !isPrime(characteristic)) {
      throw new TypeError('Operation requires a finite prime coefficient field');
    }
    return characteristic;
  }
}

class Residue<C> implements PolynomialResidue<C> {
  readonly ring: QuotientRing<C>;
  readonly value: Polynomial<C>;

  constructor(ring: QuotientRing<C>, value: Polynomial<C>) {
    this.ring = ring;
    this.value = value.degree() < ring.modulus.degree() ? value : value.mod(ring.modulus);
  }

  add(input: PolynomialResidueInput<C>): PolynomialResidue<C> {
    return new Residue(this.ring, this.value.add(this.ring.operand(input)));
  }

  sub(input: PolynomialResidueInput<C>): PolynomialResidue<C> {
    return new Residue(this.ring, this.value.sub(this.ring.operand(input)));
  }

  mul(input: PolynomialResidueInput<C>): PolynomialResidue<C> {
    return new Residue(this.ring, this.value.mul(this.ring.operand(input)));
  }

  div(input: PolynomialResidueInput<C>): PolynomialResidue<C> {
    return this.mul(this.ring.create(input).inverse());
  }

  neg(): PolynomialResidue<C> {
    return new Residue(this.ring, this.value.neg());
  }

  pow(exponent: number): PolynomialResidue<C> {
    if (!Number.isSafeInteger(exponent) || exponent < 0) {
      throw new RangeError('Residue exponent must be a non-negative safe integer');
    }

    // Square and multiply
    let result = this.ring.one();
    let factor: PolynomialResidue<C> = this;
    let power = exponent;

    while (power > 0) {
      if (power % 2 === 1) {
        result = result.mul(factor);
      }

      power = Math.floor(power / 2);

      if (power > 0) {
        factor = factor.mul(factor);
      }
    }
    return result;
  }

  /** The inverse by the extended Euclidean algorithm. */
  inverse(): PolynomialResidue<C> {
    if (this.isZero()) {
      throw new RangeError('Zero residue class is not invertible');
    }

    let oldRemainder = this.ring.modulus;
    let remainder = this.value;
    let oldCoefficient = this.ring.polynomial(0);
    let coefficient = this.ring.polynomial(1);

    while (!remainder.isZero()) {
      const quotient = oldRemainder.div(remainder);

      [oldRemainder, remainder] = [remainder, oldRemainder.sub(quotient.mul(remainder))];
      [oldCoefficient, coefficient] = [coefficient, oldCoefficient.sub(quotient.mul(coefficient))];
    }

    if (oldRemainder.degree() !== 0) {
      throw new RangeError('Residue class is not invertible');
    }
    return this.ring.create(oldCoefficient.div(oldRemainder.lc() as C));
  }

  additiveOrder(): number {
    const characteristic = this.ring.field.characteristic;

    if (characteristic === undefined || !isPrime(characteristic)) {
      throw new TypeError('Additive order requires a finite prime coefficient field');
    }
    return this.isZero() ? 1 : characteristic;
  }

  additiveSubgroup(maxElements = DEFAULT_LIMIT): PolynomialResidue<C>[] {
    const order = this.additiveOrder();

    assertLimit('Subgroup', 'Subgroup', maxElements, order);

    const subgroup: PolynomialResidue<C>[] = [this.ring.zero()];

    let element = this.ring.zero();

    for (let index = 1; index < order; index += 1) {
      element = element.add(this);
      subgroup.push(element);
    }
    return subgroup;
  }

  multiplicativeOrder(): number {
    this.ring.assertFiniteField();

    if (this.isZero()) {
      throw new RangeError('Zero has no multiplicative order');
    }

    // Start from the group order and divide out every prime as long as the power stays one.
    let order = this.ring.order() - 1;

    for (const divisor of primeDivisors(order)) {
      while (order % divisor === 0 && this.pow(order / divisor).equals(1)) {
        order /= divisor;
      }
    }
    return order;
  }

  multiplicativeSubgroup(maxElements = DEFAULT_LIMIT): PolynomialResidue<C>[] {
    const order = this.multiplicativeOrder();

    assertLimit('Subgroup', 'Subgroup', maxElements, order);

    const subgroup: PolynomialResidue<C>[] = [this.ring.one()];

    let element = this.ring.one();

    for (let exponent = 1; exponent < order; exponent += 1) {
      element = element.mul(this);
      subgroup.push(element);
    }
    return subgroup;
  }

  isPrimitive(): boolean {
    this.ring.assertFiniteField();

    return !this.isZero() && this.multiplicativeOrder() === this.ring.order() - 1;
  }

  /** The product of (x - c) over the Frobenius conjugates c, c^p, c^(p²), ... */
  minimalPolynomial(): Polynomial<C> {
    this.ring.assertFiniteField();

    const field = this.ring.field;
    const characteristic = field.characteristic as number;
    const conjugates: PolynomialResidue<C>[] = [];

    let conjugate: PolynomialResidue<C> = this;

    do {
      conjugates.push(conjugate);
      conjugate = conjugate.pow(characteristic);

      if (conjugates.length > this.ring.modulus.degree()) {
        throw new Error('Frobenius orbit exceeds the extension degree');
      }
    } while (!conjugate.equals(this));

    // Coefficients of the product, lowest first, multiplied out one linear factor at a time
    let coefficients: PolynomialResidue<C>[] = [this.ring.one()];

    for (const root of conjugates) {
      const next: PolynomialResidue<C>[] = [];

      for (let index = 0; index <= coefficients.length; index += 1) {
        next.push(this.ring.zero());
      }

      for (let exponent = 0; exponent < coefficients.length; exponent += 1) {
        const coefficient = coefficients[exponent] as PolynomialResidue<C>;

        next[exponent] = (next[exponent] as PolynomialResidue<C>).sub(coefficient.mul(root));
        next[exponent + 1] = (next[exponent + 1] as PolynomialResidue<C>).add(coefficient);
      }
      coefficients = next;
    }

    const result = createCoefficientMap<C>();

    for (let exponent = 0; exponent < coefficients.length; exponent += 1) {
      const representative = (coefficients[exponent] as PolynomialResidue<C>).value;

      if (representative.degree() > 0) {
        throw new Error('Minimal polynomial coefficient is not in the base field');
      }

      const coefficient = representative.coeff[0];

      if (coefficient !== undefined) {
        result[exponent] = coefficient;
      }
    }
    return wrap(result, field);
  }

  equals(input: PolynomialResidueInput<C>): boolean {
    return this.value.equals(this.ring.operand(input));
  }

  isZero(): boolean {
    return this.value.isZero();
  }

  toString(): string {
    return this.value.toString();
  }
}

function assertLimit(limitName: string, setName: string, maxElements: number, order: number): void {
  if (!Number.isSafeInteger(maxElements) || maxElements < 0) {
    throw new RangeError(`${limitName} limit must be a non-negative safe integer`);
  }

  if (order > maxElements) {
    throw new RangeError(`${setName} has ${order} elements, exceeding the limit ${maxElements}`);
  }
}

export default Polynomial;
