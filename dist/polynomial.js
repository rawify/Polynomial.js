"use strict";
var __create = Object.create;
var __defProp = Object.defineProperty;
var __getOwnPropDesc = Object.getOwnPropertyDescriptor;
var __getOwnPropNames = Object.getOwnPropertyNames;
var __getProtoOf = Object.getPrototypeOf;
var __hasOwnProp = Object.prototype.hasOwnProperty;
var __export = (target, all) => {
  for (var name in all)
    __defProp(target, name, { get: all[name], enumerable: true });
};
var __copyProps = (to, from, except, desc) => {
  if (from && typeof from === "object" || typeof from === "function") {
    for (let key of __getOwnPropNames(from))
      if (!__hasOwnProp.call(to, key) && key !== except)
        __defProp(to, key, { get: () => from[key], enumerable: !(desc = __getOwnPropDesc(from, key)) || desc.enumerable });
  }
  return to;
};
var __toESM = (mod, isNodeMode, target) => (target = mod != null ? __create(__getProtoOf(mod)) : {}, __copyProps(
  // If the importer is in node compatibility mode or this is not an ESM
  // file that has been converted to a CommonJS file using a Babel-
  // compatible transform (i.e. "__esModule" has not been set), then set
  // "default" to the CommonJS "module.exports" for node compatibility.
  isNodeMode || !mod || !mod.__esModule ? __defProp(target, "default", { value: mod, enumerable: true }) : target,
  mod
));
var __toCommonJS = (mod) => __copyProps(__defProp({}, "__esModule", { value: true }), mod);

// src/polynomial.ts
var polynomial_exports = {};
__export(polynomial_exports, {
  Polynomial: () => Polynomial,
  default: () => polynomial_default
});
module.exports = __toCommonJS(polynomial_exports);
var import_complex = __toESM(require("complex.js"));
var import_fraction = __toESM(require("fraction.js"));
var import_quaternion = __toESM(require("quaternion"));
/**
 * @license Polynomial.js v2.1.0 12/8/2026
 * https://github.com/rawify/Polynomial.js
 *
 * Copyright (c) 2025-2026, Robert Eisele (https://raw.org/)
 * Licensed under the MIT license.
 */
var FractionClass = import_fraction.default;
var ComplexClass = import_complex.default;
var QuaternionClass = import_quaternion.default;
var DEFAULT_LIMIT = 1e6;
var ROUNDING_TOLERANCE = 1e-10;
var MAX_ARRAY_INDEX = 4294967294;
var TERM_PATTERN = /([+-]?)(?:([^+x-]+)?(?:x(?:\^(\d+))?)|([^+x-]+))/g;
function createCoefficientMap() {
  return /* @__PURE__ */ Object.create(null);
}
function cloneCoefficientMap(source) {
  const copy = createCoefficientMap();
  for (const key of Object.keys(source)) {
    const exponent = Number(key);
    copy[exponent] = source[exponent];
  }
  return copy;
}
function setTerm(coefficients, exponent, value, field) {
  if (field.empty(value)) {
    delete coefficients[exponent];
  } else {
    coefficients[exponent] = value;
  }
}
function degreeOf(coefficients) {
  const keys = Object.keys(coefficients);
  const last = Number(keys[keys.length - 1] ?? -Infinity);
  if (last <= MAX_ARRAY_INDEX) {
    return last;
  }
  let degree = -Infinity;
  for (const key of keys) {
    degree = Math.max(degree, Number(key));
  }
  return degree;
}
function termsOf(coefficients) {
  const exponents = [];
  const values = [];
  for (const key of Object.keys(coefficients)) {
    const exponent = Number(key);
    exponents.push(exponent);
    values.push(coefficients[exponent]);
  }
  return { exponents, coefficients: values };
}
function descendingExponents(coefficients) {
  const exponents = Object.keys(coefficients).map(Number);
  if ((exponents[exponents.length - 1] ?? 0) <= MAX_ARRAY_INDEX) {
    return exponents.reverse();
  }
  return exponents.sort((left, right) => right - left);
}
function isInexact(field) {
  return field === realField || field === algebraicFields.get(ComplexClass);
}
function dropRoundingResidue(remainder, dividend, field) {
  const magnitude = field.magnitude;
  let scale = 0;
  for (const key of Object.keys(dividend)) {
    scale = Math.max(scale, magnitude(dividend[Number(key)]));
  }
  const tolerance = scale * ROUNDING_TOLERANCE;
  for (const key of Object.keys(remainder)) {
    const exponent = Number(key);
    if (magnitude(remainder[exponent]) <= tolerance) {
      delete remainder[exponent];
    }
  }
}
function makeMonic(coefficients, field) {
  const degree = degreeOf(coefficients);
  if (degree < 0) {
    return coefficients;
  }
  const leadingCoefficient = coefficients[degree];
  for (const key of Object.keys(coefficients)) {
    const exponent = Number(key);
    setTerm(coefficients, exponent, field.div(coefficients[exponent], leadingCoefficient), field);
  }
  return coefficients;
}
function modulo(value, modulus) {
  return (value % modulus + modulus) % modulus;
}
function mulMod(left, right, modulus) {
  const product = left * right;
  if (Number.isSafeInteger(product) || !Number.isInteger(product)) {
    return modulo(product, modulus);
  }
  return modulo(Number(BigInt(left) * BigInt(right) % BigInt(modulus)), modulus);
}
function powMod(base, exponent, modulus) {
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
function extendedGcd(left, right) {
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
      oldOtherCoefficient - quotient * otherCoefficient
    ];
  }
  return [Math.abs(oldRemainder), oldCoefficient, oldOtherCoefficient];
}
function modularInverse(value, modulus) {
  const [divisor, coefficient] = extendedGcd(modulo(value, modulus), modulus);
  if (divisor !== 1) {
    throw new RangeError(`${value} has no multiplicative inverse modulo ${modulus}`);
  }
  return modulo(coefficient, modulus);
}
function modularSquareRoot(value, modulus) {
  const normalized = modulo(value, modulus);
  if (normalized === 0 || modulus === 2) {
    return normalized;
  }
  if (modulus % 2 === 0) {
    return null;
  }
  if (powMod(normalized, (modulus - 1) / 2, modulus) !== 1) {
    return null;
  }
  if (modulus % 4 === 3) {
    const root2 = powMod(normalized, (modulus + 1) / 4, modulus);
    return Math.min(root2, modulus - root2);
  }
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
var primality = /* @__PURE__ */ new Map();
function isPrime(value) {
  let prime = primality.get(value);
  if (prime === void 0) {
    prime = millerRabin(value);
    primality.set(value, prime);
  }
  return prime;
}
function millerRabin(value) {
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
  let oddPart = candidate - 1n;
  let powerOfTwo = 0;
  while (oddPart % 2n === 0n) {
    oddPart /= 2n;
    powerOfTwo += 1;
  }
  const power = (base, exponent) => {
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
  const bases = [2n, 325n, 9375n, 28178n, 450775n, 9780504n, 1795265022n];
  return bases.every((base) => {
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
function primeDivisors(value) {
  const divisors = [];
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
function bigintSquareRoot(value) {
  if (value < 2n) {
    return value;
  }
  let estimate = 1n << (BigInt(value.toString(2).length) + 1n) / 2n;
  let next = (estimate + value / estimate) / 2n;
  while (next < estimate) {
    estimate = next;
    next = (estimate + value / estimate) / 2n;
  }
  return estimate;
}
function bigintRatioMagnitude(numerator, denominator) {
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
function fractionToNumber(fraction) {
  const numerator = Number(fraction.n);
  const denominator = Number(fraction.d);
  if (Number.isFinite(numerator) && Number.isFinite(denominator)) {
    return Number(fraction.s) * numerator / denominator;
  }
  return Number(fraction.s) * bigintRatioMagnitude(fraction.n, fraction.d);
}
function fallingFactorial(value, count) {
  let result = 1;
  for (let index = 0; index < count; index += 1) {
    result *= value - index;
  }
  return result;
}
function risingFactorial(value, count) {
  let result = 1;
  for (let index = 1; index <= count; index += 1) {
    result *= value + index;
  }
  return result;
}
function parseReal(value) {
  if (typeof value === "number") {
    return value;
  }
  const number = Number(value);
  if (Number.isNaN(number) || typeof value === "string" && value.trim() === "") {
    throw new SyntaxError(`Invalid real coefficient: ${String(value)}`);
  }
  return number;
}
var realField = {
  add: (left, right) => left + Number(right),
  sub: (left, right) => left - Number(right),
  mul: (left, right) => left * Number(right),
  div: (left, right) => {
    const divisor = Number(right);
    if (divisor === 0) {
      throw new RangeError("Division by zero");
    }
    return left / divisor;
  },
  parse: parseReal,
  empty: (value) => value === void 0 || value === 0,
  pow: (base, exponent) => base ** exponent,
  equals: (left, right) => left === Number(right),
  characteristic: 0,
  magnitude: (value) => Math.abs(value),
  sqrt: (value) => {
    const root = Math.sqrt(value);
    return Number.isNaN(root) ? null : root;
  }
};
function createModularField(modulus) {
  if (!Number.isSafeInteger(modulus) || modulus <= 1) {
    throw new RangeError("A modular field requires an integer modulus greater than one");
  }
  const parse = (value) => {
    const number = typeof value === "number" ? value : Number(value);
    if (!Number.isInteger(number) || typeof value === "string" && value.trim() === "") {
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
    empty: (value) => value === void 0 || value === 0,
    pow: (base, exponent) => powMod(base, exponent, modulus),
    equals: (left, right) => left === modulo(Number(right), modulus),
    characteristic: modulus,
    sqrt: (value) => modularSquareRoot(value, modulus)
  };
}
function zeroTest(constructor) {
  if (constructor === FractionClass) {
    return (value) => value.n === 0n;
  }
  if (constructor === ComplexClass) {
    return (value) => value.isZero();
  }
  if (constructor === QuaternionClass) {
    return (value) => {
      const quaternion = value;
      return quaternion.w === 0 && quaternion.x === 0 && quaternion.y === 0 && quaternion.z === 0;
    };
  }
  return (value) => value.equals(0);
}
function createAlgebraicField(constructor) {
  const from = (value) => value instanceof constructor ? value : new constructor(value);
  const isZero = zeroTest(constructor);
  const field = {
    add: (left, right) => from(left).add(right),
    sub: (left, right) => from(left).sub(right),
    mul: (left, right) => from(left).mul(right),
    div: (left, right) => from(left).div(right),
    parse: from,
    empty: (value) => value === void 0 || isZero(from(value)),
    pow: (base, exponent) => from(base).pow(exponent),
    equals: (left, right) => from(left).equals(right),
    characteristic: 0
  };
  if (constructor === FractionClass) {
    field.magnitude = (value) => {
      const fraction = from(value);
      return bigintRatioMagnitude(fraction.n, fraction.d);
    };
    field.sqrt = (value) => {
      const fraction = from(value);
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
    field.magnitude = (value) => from(value).abs();
    field.sqrt = (value) => from(value).sqrt?.() ?? null;
  }
  return field;
}
var algebraicFields = /* @__PURE__ */ new Map();
function algebraicField(constructor) {
  let field = algebraicFields.get(constructor);
  if (field === void 0) {
    field = createAlgebraicField(constructor);
    algebraicFields.set(constructor, field);
  }
  return field;
}
var modularFields = /* @__PURE__ */ new Map();
function modularField(modulus) {
  let field = modularFields.get(modulus);
  if (field === void 0) {
    field = createModularField(modulus);
    modularFields.set(modulus, field);
  }
  return field;
}
var activeField = realField;
var FIELD_METHODS = ["add", "sub", "mul", "div", "parse", "empty", "pow", "equals"];
function assertField(field) {
  for (const method of FIELD_METHODS) {
    if (typeof field[method] !== "function") {
      throw new TypeError(`Polynomial field is missing ${method}()`);
    }
  }
}
function parseExpression(sign, expression, field) {
  const tokens = expression.match(/[^*/]+|[*/]/g);
  if (tokens === null || tokens.length === 0) {
    throw new SyntaxError("Invalid coefficient expression");
  }
  let result = field.parse(`${sign}${tokens[0]}`);
  for (let index = 1; index < tokens.length; index += 2) {
    const operator = tokens[index];
    const operand = field.parse(tokens[index + 1] ?? 1);
    if (operator === "*") {
      result = field.mul(result, operand);
    } else if (operator === "/") {
      result = field.div(result, operand);
    } else {
      throw new SyntaxError(`Invalid coefficient operator: ${operator}`);
    }
  }
  return result;
}
function isAlgebraicConstant(value) {
  return value instanceof FractionClass || value instanceof ComplexClass || value instanceof QuaternionClass;
}
function parseString(input, field) {
  const coefficients = createCoefficientMap();
  const source = input.replace(/\s+/g, "");
  TERM_PATTERN.lastIndex = 0;
  let cursor = 0;
  let match;
  while ((match = TERM_PATTERN.exec(source)) !== null) {
    if (match.index !== cursor || match[0].length === 0) {
      throw new SyntaxError(`Invalid polynomial near "${source.slice(cursor)}"`);
    }
    if (cursor > 0 && match[1] === "") {
      throw new SyntaxError(`Missing operator near "${source.slice(cursor)}"`);
    }
    const constant = match[4];
    const expression = constant ?? match[2] ?? "1";
    const exponent = constant === void 0 ? Number.parseInt(match[3] ?? "1", 10) : 0;
    const coefficient = parseExpression(match[1] ?? "", expression, field);
    const previous = coefficients[exponent];
    const sum = previous === void 0 ? coefficient : field.add(previous, coefficient);
    setTerm(coefficients, exponent, sum, field);
    cursor = TERM_PATTERN.lastIndex;
  }
  if (cursor !== source.length) {
    throw new SyntaxError(`Invalid polynomial near "${source.slice(cursor)}"`);
  }
  return coefficients;
}
function parsePolynomial(input, field) {
  const coefficients = createCoefficientMap();
  if (input === null || input === void 0) {
    return coefficients;
  }
  if (typeof input === "string") {
    return parseString(input, field);
  }
  if (typeof input === "number" || isAlgebraicConstant(input)) {
    setTerm(coefficients, 0, field.parse(input), field);
    return coefficients;
  }
  if (typeof input === "object") {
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
  throw new TypeError("Invalid polynomial input");
}
function fieldOf(polynomial) {
  return polynomial.field;
}
function operandOf(input, field) {
  if (input instanceof Polynomial && fieldOf(input) === field) {
    return input.coeff;
  }
  return parsePolynomial(input, field);
}
function monomialOf(exponent, coefficient, field) {
  const coefficients = createCoefficientMap();
  setTerm(coefficients, exponent, coefficient, field);
  return wrap(coefficients, field);
}
function wrap(coefficients, field) {
  const polynomial = Object.create(Polynomial.prototype);
  polynomial.field = field;
  polynomial.coeff = coefficients;
  return polynomial;
}
var _Polynomial = class _Polynomial {
  constructor(input, field = activeField) {
    assertField(field);
    this.field = field;
    this.coeff = parsePolynomial(input, field);
  }
  /* ---------------------------------------------------------------------- */
  /* Arithmetic                                                              */
  /* ---------------------------------------------------------------------- */
  add(input) {
    const field = this.field;
    const right = operandOf(input, field);
    const result = cloneCoefficientMap(this.coeff);
    for (const key of Object.keys(right)) {
      const exponent = Number(key);
      const coefficient = right[exponent];
      const current = result[exponent];
      setTerm(result, exponent, current === void 0 ? coefficient : field.add(current, coefficient), field);
    }
    return wrap(result, field);
  }
  sub(input) {
    const field = this.field;
    const right = operandOf(input, field);
    const result = cloneCoefficientMap(this.coeff);
    for (const key of Object.keys(right)) {
      const exponent = Number(key);
      const coefficient = right[exponent];
      const current = result[exponent];
      setTerm(
        result,
        exponent,
        current === void 0 ? field.mul(coefficient, -1) : field.sub(current, coefficient),
        field
      );
    }
    return wrap(result, field);
  }
  mul(input) {
    const field = this.field;
    const left = termsOf(this.coeff);
    const right = termsOf(operandOf(input, field));
    const result = createCoefficientMap();
    for (let i = 0; i < left.exponents.length; i += 1) {
      const leftExponent = left.exponents[i];
      const leftCoefficient = left.coefficients[i];
      for (let j = 0; j < right.exponents.length; j += 1) {
        const exponent = leftExponent + right.exponents[j];
        const product = field.mul(leftCoefficient, right.coefficients[j]);
        const current = result[exponent];
        result[exponent] = current === void 0 ? product : field.add(current, product);
      }
    }
    for (const key of Object.keys(result)) {
      const exponent = Number(key);
      if (field.empty(result[exponent])) {
        delete result[exponent];
      }
    }
    return wrap(result, field);
  }
  addmul(left, right) {
    return this.add(this.toPolynomial(left).mul(right));
  }
  neg() {
    const field = this.field;
    const result = createCoefficientMap();
    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);
      setTerm(result, exponent, field.mul(this.coeff[exponent], -1), field);
    }
    return wrap(result, field);
  }
  pow(exponent) {
    if (!Number.isSafeInteger(exponent) || exponent < 0) {
      throw new RangeError("Polynomial exponent must be a non-negative safe integer");
    }
    let result = this.constant(1);
    let factor = this;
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
  div(input) {
    const remainder = cloneCoefficientMap(this.coeff);
    return wrap(this.divideCoefficients(remainder, operandOf(input, this.field)), this.field);
  }
  mod(input) {
    const remainder = cloneCoefficientMap(this.coeff);
    this.divideCoefficients(remainder, operandOf(input, this.field));
    return wrap(remainder, this.field);
  }
  isDivisibleBy(input) {
    return this.mod(input).isZero();
  }
  /** Monic greatest common divisor (Euclid's algorithm with monic remainders). */
  gcd(input) {
    const field = this.field;
    const inexact = isInexact(field);
    let left = makeMonic(cloneCoefficientMap(this.coeff), field);
    let right = makeMonic(cloneCoefficientMap(operandOf(input, field)), field);
    while (degreeOf(right) >= 0) {
      const remainder = cloneCoefficientMap(left);
      this.divideCoefficients(remainder, right);
      if (inexact) {
        dropRoundingResidue(remainder, left, field);
      }
      left = right;
      right = makeMonic(remainder, field);
    }
    return wrap(left, field);
  }
  lcm(input) {
    const right = this.toPolynomial(input);
    if (this.isZero() || right.isZero()) {
      return this.constant(0);
    }
    return this.mul(right).div(this.gcd(right)).monic();
  }
  monic() {
    return wrap(makeMonic(cloneCoefficientMap(this.coeff), this.field), this.field);
  }
  reciprocal() {
    const result = createCoefficientMap();
    const degree = this.degree();
    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);
      result[degree - exponent] = this.coeff[exponent];
    }
    return wrap(result, this.field);
  }
  /** A polynomial g with g² = this, using the principal root of the leading coefficient, or null. */
  sqrt() {
    const field = this.field;
    const degree = this.degree();
    if (degree < 0) {
      return this.constant(0);
    }
    if (degree % 2 !== 0) {
      return null;
    }
    if (field === realField) {
      const exactRoot = this.toRational().sqrt();
      if (exactRoot !== null) {
        return this.fromRational(exactRoot);
      }
    }
    if (field.sqrt === void 0) {
      throw new TypeError("Polynomial square root requires a coefficient square root function");
    }
    if (field.characteristic === 2) {
      const coefficients2 = createCoefficientMap();
      for (const key of Object.keys(this.coeff)) {
        const exponent = Number(key);
        if (exponent % 2 !== 0) {
          return null;
        }
        const root = field.sqrt(this.coeff[exponent]);
        if (root === null) {
          return null;
        }
        setTerm(coefficients2, exponent / 2, root, field);
      }
      const candidate2 = wrap(coefficients2, field);
      return this.isSquareRoot(candidate2) ? candidate2 : null;
    }
    const rootDegree = degree / 2;
    const leadingRoot = field.sqrt(this.lc());
    if (leadingRoot === null || field.empty(leadingRoot)) {
      return null;
    }
    const coefficients = createCoefficientMap();
    const twiceLeadingRoot = field.mul(leadingRoot, 2);
    coefficients[rootDegree] = leadingRoot;
    for (let exponent = rootDegree - 1; exponent >= 0; exponent -= 1) {
      const sourceExponent = rootDegree + exponent;
      let remainder = this.coeff[sourceExponent] ?? field.parse(0);
      for (let leftExponent = exponent + 1; leftExponent < rootDegree; leftExponent += 1) {
        const left = coefficients[leftExponent];
        const right = coefficients[sourceExponent - leftExponent];
        if (left !== void 0 && right !== void 0) {
          remainder = field.sub(remainder, field.mul(left, right));
        }
      }
      setTerm(coefficients, exponent, field.div(remainder, twiceLeadingRoot), field);
    }
    const candidate = wrap(coefficients, field);
    return this.isSquareRoot(candidate) ? candidate : null;
  }
  derive(order = 1) {
    if (!Number.isSafeInteger(order) || order < 0) {
      return null;
    }
    const field = this.field;
    const result = createCoefficientMap();
    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);
      if (exponent >= order) {
        const coefficient = field.mul(this.coeff[exponent], fallingFactorial(exponent, order));
        setTerm(result, exponent - order, coefficient, field);
      }
    }
    return wrap(result, field);
  }
  integrate(order = 1) {
    if (!Number.isSafeInteger(order) || order < 0) {
      return null;
    }
    const field = this.field;
    const result = createCoefficientMap();
    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);
      const coefficient = field.div(this.coeff[exponent], risingFactorial(exponent, order));
      setTerm(result, exponent + order, coefficient, field);
    }
    return wrap(result, field);
  }
  /** Evaluates the polynomial with Horner's method. */
  eval(value) {
    const field = this.field;
    const degree = this.degree();
    if (degree < 0) {
      return 0;
    }
    let result = this.coeff[degree];
    for (let exponent = degree - 1; exponent >= 0; exponent -= 1) {
      result = field.mul(result, value);
      const coefficient = this.coeff[exponent];
      if (coefficient !== void 0) {
        result = field.add(result, coefficient);
      }
    }
    return result;
  }
  /** @deprecated Use eval(). */
  result(value) {
    return this.eval(value);
  }
  /** Substitutes a polynomial for x, using Horner's method. */
  compose(input) {
    const inner = this.toPolynomial(input);
    let result = this.constant(0);
    for (let exponent = this.degree(); exponent >= 0; exponent -= 1) {
      result = result.mul(inner);
      const coefficient = this.coeff[exponent];
      if (coefficient !== void 0) {
        result = result.add(this.monomial(0, coefficient));
      }
    }
    return result;
  }
  /** The greatest integer k >= 0 with a non-constant gcd(p(x), p(x + k)). */
  dispersion(maxShift) {
    if (maxShift !== void 0 && (!Number.isSafeInteger(maxShift) || maxShift < 0)) {
      throw new RangeError("Maximum dispersion shift must be a non-negative safe integer");
    }
    if (this.degree() <= 0) {
      return 0;
    }
    if (this.field === realField) {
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
  degree() {
    return degreeOf(this.coeff);
  }
  lc() {
    const degree = this.degree();
    return degree < 0 ? void 0 : this.coeff[degree];
  }
  lm() {
    const result = createCoefficientMap();
    const degree = this.degree();
    if (degree >= 0) {
      result[degree] = this.coeff[degree];
    }
    return wrap(result, this.field);
  }
  equals(input) {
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
  isZero() {
    return this.degree() < 0;
  }
  isMonic() {
    const leadingCoefficient = this.lc();
    return leadingCoefficient !== void 0 && this.field.equals(leadingCoefficient, 1);
  }
  /** Coefficients in ascending exponent order, padded with zeros to the given width. */
  toArray(width) {
    if (width !== void 0 && (!Number.isSafeInteger(width) || width < 0)) {
      throw new RangeError("Coefficient array width must be a non-negative safe integer");
    }
    const zero = this.field.parse(0);
    const length = Math.max(width ?? 0, this.degree() + 1);
    const result = [];
    for (let exponent = 0; exponent < length; exponent += 1) {
      result.push(this.coeff[exponent] ?? zero);
    }
    return result;
  }
  clone() {
    return wrap(cloneCoefficientMap(this.coeff), this.field);
  }
  /* ---------------------------------------------------------------------- */
  /* Formatting                                                              */
  /* ---------------------------------------------------------------------- */
  toString() {
    return this.format("toString");
  }
  toLatex() {
    return this.format("toLatex");
  }
  /** Horner scheme, e.g. "((3x^3-9)x^2-4)x^2+12". */
  toHorner() {
    const exponents = descendingExponents(this.coeff).reverse();
    if (exponents.length === 0) {
      return "0";
    }
    const formatCoefficient = (coefficient, hasSign) => {
      if (coefficient instanceof import_complex.default) {
        return formatHornerComplex(coefficient, hasSign);
      }
      const text = String(coefficient);
      const numeric = realValue(coefficient);
      if (numeric === null) {
        return `${hasSign ? "+" : ""}(${text})`;
      }
      return `${numeric > 0 && hasSign ? "+" : ""}${text}`;
    };
    const build = (position) => {
      const index = exponents.length - position - 1;
      const exponent = exponents[index];
      const previousExponent = exponents[index - 1] ?? 0;
      const gap = exponent - previousExponent;
      let factor = gap > 0 ? `x${gap > 1 ? `^${gap}` : ""}` : "";
      if (index > 0) {
        factor += formatCoefficient(this.coeff[previousExponent], true);
      }
      if (position === 0) {
        return `${formatCoefficient(this.coeff[exponent], false)}${factor}`;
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
  compare(input) {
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
  successor() {
    this.primeCharacteristic();
    const field = this.field;
    const result = cloneCoefficientMap(this.coeff);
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
  factor() {
    this.primeCharacteristic();
    if (this.isZero()) {
      throw new RangeError("The zero polynomial does not have a finite factorization");
    }
    const leadingCoefficient = this.lc();
    const factors = this.degree() > 0 ? this.factorMonic(this.monic()) : [];
    factors.sort((left, right) => left.degree() - right.degree() || left.toString().localeCompare(right.toString()));
    if (!this.field.equals(leadingCoefficient, 1)) {
      factors.unshift(this.monomial(0, leadingCoefficient));
    }
    return factors;
  }
  isIrreducible() {
    this.primeCharacteristic();
    if (this.degree() < 1) {
      return false;
    }
    const factors = this.factorMonic(this.monic());
    return factors.length === 1 && factors[0]?.degree() === this.degree();
  }
  /** The shifted basis g, xg, ..., x^(k-1)g of the cyclic code of the given length. */
  cyclicCodeBasis(length) {
    this.primeCharacteristic();
    if (!Number.isSafeInteger(length) || length <= 0) {
      throw new RangeError("Cyclic code length must be a positive safe integer");
    }
    if (this.isZero()) {
      throw new RangeError("Cyclic code generator must be non-zero");
    }
    const generator = this.monic();
    if (generator.degree() > length) {
      throw new RangeError("Cyclic code generator degree exceeds the code length");
    }
    if (!cyclicAmbient(length, this.field).isDivisibleBy(generator)) {
      throw new RangeError("Cyclic code generator must divide x^length-1");
    }
    const basis = [];
    for (let shift = 0; shift < length - generator.degree(); shift += 1) {
      basis.push(generator.mul(this.monomial(shift, this.field.parse(1))));
    }
    return basis;
  }
  /* ---------------------------------------------------------------------- */
  /* Static constructors and configuration                                   */
  /* ---------------------------------------------------------------------- */
  /** The monic polynomial with the given roots. */
  static fromRoots(roots, field = activeField) {
    if (!Array.isArray(roots)) {
      throw new TypeError("Polynomial.fromRoots expects an array");
    }
    assertField(field);
    const zero = field.parse(0);
    const one = field.parse(1);
    const nonZeroRoots = roots.filter((root) => !field.equals(field.parse(root), zero));
    const zeroCount = roots.length - nonZeroRoots.length;
    const product = (values) => {
      if (values.length === 0) {
        return monomialOf(0, one, field);
      }
      if (values.length === 1) {
        const linear = createCoefficientMap();
        setTerm(linear, 0, field.mul(field.parse(values[0]), -1), field);
        linear[1] = one;
        return wrap(linear, field);
      }
      const middle = Math.floor(values.length / 2);
      return product(values.slice(0, middle)).mul(product(values.slice(middle)));
    };
    const base = product(nonZeroRoots);
    const coefficients = createCoefficientMap();
    for (const key of Object.keys(base.coeff)) {
      const exponent = Number(key);
      coefficients[exponent + zeroCount] = base.coeff[exponent];
    }
    return wrap(coefficients, field);
  }
  static quotient(modulus, field) {
    if (modulus instanceof _Polynomial && field === void 0) {
      return new QuotientRing(modulus, modulus.field);
    }
    const coefficientField = field ?? activeField;
    return new QuotientRing(new _Polynomial(modulus, coefficientField), coefficientField);
  }
  static enumerate(maxDegree, fieldOrLimit, inputLimit) {
    if (!Number.isSafeInteger(maxDegree) || maxDegree < 0) {
      throw new RangeError("Maximum polynomial degree must be a non-negative safe integer");
    }
    const field = typeof fieldOrLimit === "object" ? fieldOrLimit : activeField;
    const maxElements = typeof fieldOrLimit === "number" ? fieldOrLimit : inputLimit ?? DEFAULT_LIMIT;
    if (!Number.isSafeInteger(maxElements) || maxElements < 0) {
      throw new RangeError("Enumeration limit must be a non-negative safe integer");
    }
    let polynomial = new _Polynomial(0, field);
    const characteristic = polynomial.primeCharacteristic();
    const count = characteristic ** (maxDegree + 1);
    if (!Number.isSafeInteger(count)) {
      throw new RangeError("Polynomial enumeration size exceeds the safe integer range");
    }
    if (count > maxElements) {
      throw new RangeError(
        `Polynomial enumeration has ${count} elements, exceeding the limit ${maxElements}`
      );
    }
    const polynomials = [];
    for (let index = 0; index < count; index += 1) {
      polynomials.push(polynomial);
      polynomial = polynomial.successor();
    }
    return polynomials;
  }
  static cyclicCodeGenerators(length, dimension, fieldOrLimit, inputLimit) {
    if (!Number.isSafeInteger(length) || length <= 0) {
      throw new RangeError("Cyclic code length must be a positive safe integer");
    }
    if (!Number.isSafeInteger(dimension) || dimension < 0 || dimension > length) {
      throw new RangeError("Cyclic code dimension must be between zero and the code length");
    }
    const field = typeof fieldOrLimit === "object" ? fieldOrLimit : activeField;
    const maxGenerators = typeof fieldOrLimit === "number" ? fieldOrLimit : inputLimit ?? DEFAULT_LIMIT;
    if (!Number.isSafeInteger(maxGenerators) || maxGenerators < 0) {
      throw new RangeError("Generator limit must be a non-negative safe integer");
    }
    const groups = [];
    for (const factor of cyclicAmbient(length, field).factor()) {
      const group = groups.find((candidate) => candidate.factor.equals(factor));
      if (group === void 0) {
        groups.push({ factor, multiplicity: 1 });
      } else {
        group.multiplicity += 1;
      }
    }
    const generators = [];
    const one = monomialOf(0, field.parse(1), field);
    const collect = (groupIndex, remainingDegree, product) => {
      const group = groups[groupIndex];
      if (group === void 0) {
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
  static setField(field) {
    if (typeof field === "object" && field !== null) {
      assertField(field);
      activeField = field;
      return;
    }
    switch (field) {
      case "R":
        activeField = realField;
        return;
      case "Q":
        activeField = algebraicField(FractionClass);
        return;
      case "C":
        activeField = algebraicField(ComplexClass);
        return;
      case "H":
        activeField = algebraicField(QuaternionClass);
        return;
    }
    if (typeof field === "string" && /^Z\d+$/.test(field)) {
      activeField = modularField(Number(field.slice(1)));
      return;
    }
    throw new RangeError(`Unsupported polynomial field: ${String(field)}`);
  }
  /* ---------------------------------------------------------------------- */
  /* Internals                                                               */
  /* ---------------------------------------------------------------------- */
  /** An operand as a polynomial of this field. */
  toPolynomial(input) {
    if (input instanceof _Polynomial && input.field === this.field) {
      return input;
    }
    return wrap(parsePolynomial(input, this.field), this.field);
  }
  constant(value) {
    return monomialOf(0, this.field.parse(value), this.field);
  }
  monomial(exponent, coefficient) {
    return monomialOf(exponent, coefficient, this.field);
  }
  /** The same polynomial over Q, with every float converted exactly. */
  toRational() {
    const coefficients = createCoefficientMap();
    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);
      coefficients[exponent] = new FractionClass(String(this.coeff[exponent]));
    }
    return wrap(coefficients, algebraicField(FractionClass));
  }
  fromRational(polynomial) {
    const coefficients = createCoefficientMap();
    for (const key of Object.keys(polynomial.coeff)) {
      const exponent = Number(key);
      const fraction = polynomial.coeff[exponent];
      coefficients[exponent] = this.field.parse(fractionToNumber(fraction));
    }
    return wrap(coefficients, this.field);
  }
  /**
   * Polynomial long division: reduces numerator to the remainder in place and returns the quotient.
   */
  divideCoefficients(numerator, denominator) {
    const field = this.field;
    const divisor = termsOf(denominator);
    const divisorDegree = degreeOf(denominator);
    if (divisorDegree < 0) {
      throw new RangeError("Division by the zero polynomial");
    }
    const leadingCoefficient = denominator[divisorDegree];
    const quotient = createCoefficientMap();
    const tracing = _Polynomial.trace !== null;
    const trace = [];
    let degree = degreeOf(numerator);
    while (degree >= divisorDegree) {
      const shift = degree - divisorDegree;
      const factor = field.div(numerator[degree], leadingCoefficient);
      const subtracted = createCoefficientMap();
      setTerm(quotient, shift, factor, field);
      for (let index = 0; index < divisor.exponents.length; index += 1) {
        const exponent = divisor.exponents[index] + shift;
        const product = field.mul(divisor.coefficients[index], factor);
        const current = numerator[exponent];
        const difference = current === void 0 ? field.mul(product, -1) : field.sub(current, product);
        setTerm(numerator, exponent, difference, field);
        if (tracing) {
          subtracted[exponent] = product;
        }
      }
      delete numerator[degree];
      if (tracing) {
        trace.push(wrap(subtracted, field));
      }
      degree = degreeOf(numerator);
    }
    if (tracing) {
      trace.push(wrap(cloneCoefficientMap(numerator), field));
      _Polynomial.trace = trace;
    }
    return quotient;
  }
  /** p(x + offset), by the Taylor shift: repeated synthetic division, exact in every field. */
  shift(offset) {
    const field = this.field;
    const step = field.parse(offset);
    const coefficients = this.toArray();
    const degree = coefficients.length - 1;
    for (let start = 0; start < degree; start += 1) {
      for (let index = degree - 1; index >= start; index -= 1) {
        coefficients[index] = field.add(
          coefficients[index],
          field.mul(coefficients[index + 1], step)
        );
      }
    }
    const result = createCoefficientMap();
    for (let exponent = 0; exponent <= degree; exponent += 1) {
      setTerm(result, exponent, coefficients[exponent], field);
    }
    return wrap(result, field);
  }
  /** A shift beyond which no two roots can differ, from the Cauchy bound on the roots. */
  dispersionBound() {
    const field = this.field;
    if ((field.characteristic ?? 0) > 0) {
      return Infinity;
    }
    if (field.magnitude === void 0) {
      throw new TypeError("Automatic dispersion requires a coefficient magnitude function");
    }
    const degree = this.degree();
    const leadingCoefficient = this.lc();
    let largestRatio = 0;
    for (const key of Object.keys(this.coeff)) {
      const exponent = Number(key);
      if (exponent < degree) {
        const ratio = field.div(this.coeff[exponent], leadingCoefficient);
        largestRatio = Math.max(largestRatio, field.magnitude(ratio));
      }
    }
    if (!Number.isFinite(largestRatio)) {
      throw new RangeError("Unable to determine a finite dispersion bound");
    }
    const bound = Math.ceil(2 * (1 + largestRatio) * (1 + 1e-12)) + 1;
    if (!Number.isSafeInteger(bound)) {
      throw new RangeError("Dispersion bound exceeds the safe integer range");
    }
    return bound;
  }
  isSquareRoot(candidate) {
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
      if (field.characteristic !== 0 || field.magnitude === void 0) {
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
  primeCharacteristic() {
    const characteristic = this.field.characteristic;
    if (characteristic === void 0 || !isPrime(characteristic)) {
      throw new TypeError("Polynomial factorization requires a prime coefficient field");
    }
    return characteristic;
  }
  /** The coefficient of an exponent as a digit 0..p-1. */
  coefficientDigit(exponent) {
    const characteristic = this.primeCharacteristic();
    const coefficient = this.coeff[exponent];
    if (coefficient === void 0) {
      return 0;
    }
    if (typeof coefficient === "number" && Number.isInteger(coefficient) && coefficient >= 0 && coefficient < characteristic) {
      return coefficient;
    }
    for (let digit = 0; digit < characteristic; digit += 1) {
      if (this.field.equals(coefficient, digit)) {
        return digit;
      }
    }
    throw new TypeError("Coefficient is not represented by the prime subfield");
  }
  /**
   * Factors a monic polynomial over a prime field:
   * square-free decomposition, Frobenius roots for p-th powers, and Berlekamp's algorithm.
   */
  factorMonic(polynomial) {
    if (polynomial.degree() <= 1) {
      return [polynomial.monic()];
    }
    const characteristic = this.primeCharacteristic();
    const derivative = polynomial.derive();
    if (derivative.isZero()) {
      const rootCoefficients = createCoefficientMap();
      for (const key of Object.keys(polynomial.coeff)) {
        const exponent = Number(key);
        if (exponent % characteristic !== 0) {
          throw new Error("Unable to extract the Frobenius root");
        }
        rootCoefficients[exponent / characteristic] = polynomial.coeff[exponent];
      }
      const rootFactors = this.factorMonic(wrap(rootCoefficients, this.field));
      return rootFactors.flatMap((factor) => Array.from({ length: characteristic }, () => factor));
    }
    const repeatedPart = polynomial.gcd(derivative);
    const squareFreePart = polynomial.div(repeatedPart).monic();
    const factors = this.factorSquareFree(squareFreePart);
    if (repeatedPart.degree() > 0) {
      factors.push(...this.factorMonic(repeatedPart));
    }
    return factors;
  }
  factorSquareFree(polynomial) {
    if (polynomial.degree() <= 1) {
      return [polynomial.monic()];
    }
    const characteristic = this.primeCharacteristic();
    const basis = this.berlekampBasis(polynomial);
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
            ...this.factorSquareFree(polynomial.div(divisor).monic())
          ];
        }
      }
    }
    throw new Error("Berlekamp factorization failed to split a reducible polynomial");
  }
  /** Null space of Q - I, where the columns of Q are x^(p·i) mod the polynomial. */
  berlekampBasis(polynomial) {
    const field = this.field;
    const characteristic = this.primeCharacteristic();
    const degree = polynomial.degree();
    const ring = _Polynomial.quotient(polynomial);
    const frobenius = ring.create(this.monomial(1, field.parse(1))).pow(characteristic);
    const matrix = [];
    for (let row = 0; row < degree; row += 1) {
      matrix.push([]);
    }
    let power = ring.one();
    for (let column = 0; column < degree; column += 1) {
      const coefficients = power.value.toArray(degree);
      for (let row = 0; row < degree; row += 1) {
        matrix[row][column] = field.sub(coefficients[row], row === column ? 1 : 0);
      }
      power = power.mul(frobenius);
    }
    return this.nullspace(matrix);
  }
  /** Basis of the null space by Gauss-Jordan elimination. */
  nullspace(matrix) {
    const field = this.field;
    const rowCount = matrix.length;
    const columnCount = matrix[0]?.length ?? 0;
    const rows = matrix.map((row) => [...row]);
    const pivotColumns = [];
    for (let column = 0; column < columnCount && pivotColumns.length < rowCount; column += 1) {
      const pivotIndex = pivotColumns.length;
      let selected = pivotIndex;
      while (selected < rowCount && field.empty(rows[selected][column])) {
        selected += 1;
      }
      if (selected === rowCount) {
        continue;
      }
      [rows[pivotIndex], rows[selected]] = [rows[selected], rows[pivotIndex]];
      const pivotRow = rows[pivotIndex];
      const pivot = pivotRow[column];
      for (let index = 0; index < columnCount; index += 1) {
        pivotRow[index] = field.div(pivotRow[index], pivot);
      }
      for (let rowIndex = 0; rowIndex < rowCount; rowIndex += 1) {
        const row = rows[rowIndex];
        if (rowIndex === pivotIndex || field.empty(row[column])) {
          continue;
        }
        const factor = row[column];
        for (let index = 0; index < columnCount; index += 1) {
          row[index] = field.sub(row[index], field.mul(factor, pivotRow[index]));
        }
      }
      pivotColumns.push(column);
    }
    const pivots = new Set(pivotColumns);
    const basis = [];
    for (let freeColumn = 0; freeColumn < columnCount; freeColumn += 1) {
      if (pivots.has(freeColumn)) {
        continue;
      }
      const vector = [];
      for (let index = 0; index < columnCount; index += 1) {
        vector.push(field.parse(0));
      }
      vector[freeColumn] = field.parse(1);
      for (let row = 0; row < pivotColumns.length; row += 1) {
        vector[pivotColumns[row]] = field.mul(rows[row][freeColumn], -1);
      }
      basis.push(vector);
    }
    return basis;
  }
  format(method) {
    let result = "";
    for (const exponent of descendingExponents(this.coeff)) {
      const coefficient = this.coeff[exponent];
      if (coefficient instanceof import_complex.default) {
        result += formatComplexTerm(coefficient, exponent, result.length > 0);
        continue;
      }
      const value = realValue(coefficient);
      if (value === null) {
        const sign = result.length > 0 ? "+" : "";
        result += `${sign}(${formatValue(coefficient, method)})${formatVariable(exponent)}`;
        continue;
      }
      if (value === 0) {
        continue;
      }
      if (result.length > 0 && value > 0) {
        result += "+";
      }
      if (value === -1 && exponent !== 0) {
        result += "-";
      } else if (value !== 1 || exponent === 0) {
        result += formatValue(coefficient, method);
      }
      result += formatVariable(exponent);
    }
    return result || "0";
  }
};
_Polynomial.trace = null;
var Polynomial = _Polynomial;
function realValue(coefficient) {
  if (typeof coefficient === "number") {
    return coefficient;
  }
  const value = coefficient.valueOf?.();
  if (typeof value === "number") {
    return value;
  }
  const number = Number(String(coefficient));
  return Number.isNaN(number) ? null : number;
}
function formatValue(coefficient, method) {
  if (typeof coefficient === "number") {
    return String(coefficient);
  }
  const formatter = coefficient[method];
  return typeof formatter === "function" ? String(formatter.call(coefficient)) : String(coefficient);
}
function formatVariable(exponent) {
  if (exponent === 0) {
    return "";
  }
  if (exponent === 1) {
    return "x";
  }
  return `x^${exponent}`;
}
function formatComplexTerm(value, exponent, hasPrevious) {
  let result = "";
  let previous = hasPrevious;
  if (value.re !== 0) {
    if (previous && value.re > 0) {
      result += "+";
    }
    if (value.re === -1 && exponent !== 0) {
      result += "-";
    } else if (value.re !== 1 || exponent === 0) {
      result += String(value.re);
    }
    result += formatVariable(exponent);
    previous = true;
  }
  if (value.im !== 0) {
    if (previous && value.im > 0) {
      result += "+";
    }
    if (value.im === -1) {
      result += "-";
    } else if (value.im !== 1) {
      result += String(value.im);
    }
    result += `i${formatVariable(exponent)}`;
  }
  return result;
}
function formatHornerComplex(value, hasSign) {
  if (value.im === 0) {
    return `${value.re > 0 && hasSign ? "+" : ""}${value.re}`;
  }
  if (value.re !== 0) {
    return `${hasSign ? "+" : ""}(${value.toString()})`;
  }
  if (value.im === -1) {
    return "-i";
  }
  if (value.im === 1) {
    return `${hasSign ? "+" : ""}i`;
  }
  return `${value.im > 0 && hasSign ? "+" : ""}${value.im}i`;
}
function cyclicAmbient(length, field) {
  const one = field.parse(1);
  return new Polynomial({ 0: field.mul(one, -1), [length]: one }, field);
}
var QuotientRing = class {
  constructor(modulus, field) {
    if (modulus.degree() < 1) {
      throw new RangeError("Quotient ring modulus must have positive degree");
    }
    this.field = field;
    this.modulus = modulus.monic();
  }
  create(input) {
    return new Residue(this, this.operand(input));
  }
  zero() {
    return this.create(0);
  }
  one() {
    return this.create(1);
  }
  /** Evaluates a polynomial at a residue class, using Horner's method. */
  evaluate(input, value) {
    const polynomial = this.polynomial(input);
    const element = this.create(value);
    let result = this.zero();
    for (let exponent = polynomial.degree(); exponent >= 0; exponent -= 1) {
      result = result.mul(element);
      const coefficient = polynomial.coeff[exponent];
      if (coefficient !== void 0) {
        result = result.add({ 0: coefficient });
      }
    }
    return result;
  }
  isRoot(polynomial, value) {
    return this.evaluate(polynomial, value).isZero();
  }
  order() {
    const characteristic = this.primeCharacteristic();
    const order = characteristic ** this.modulus.degree();
    if (!Number.isSafeInteger(order)) {
      throw new RangeError("Quotient ring order exceeds the safe integer range");
    }
    return order;
  }
  isField() {
    this.primeCharacteristic();
    this.fieldStatus ?? (this.fieldStatus = this.modulus.isIrreducible());
    return this.fieldStatus;
  }
  elements(maxElements = DEFAULT_LIMIT) {
    const order = this.order();
    assertLimit("Enumeration", "Quotient ring", maxElements, order);
    const characteristic = this.primeCharacteristic();
    const degree = this.modulus.degree();
    const elements = [];
    for (let index = 0; index < order; index += 1) {
      const coefficients = createCoefficientMap();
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
  primitiveElements(maxElements = DEFAULT_LIMIT) {
    this.assertFiniteField();
    return this.elements(maxElements).filter((element) => element.isPrimitive());
  }
  primitivePolynomials(maxElements = DEFAULT_LIMIT) {
    const polynomials = [];
    for (const element of this.primitiveElements(maxElements)) {
      const minimalPolynomial = element.minimalPolynomial();
      if (!polynomials.some((polynomial) => polynomial.equals(minimalPolynomial))) {
        polynomials.push(minimalPolynomial);
      }
    }
    return polynomials.sort((left, right) => left.compare(right));
  }
  /** An input as a polynomial over the ring's field. */
  polynomial(input) {
    if (input instanceof Polynomial && fieldOf(input) === this.field) {
      return input;
    }
    return new Polynomial(input, this.field);
  }
  /** The representative of an input, checking that residues belong to this ring. */
  operand(input) {
    if (input instanceof Residue) {
      if (input.ring !== this) {
        throw new RangeError("Cannot combine residue classes from different quotient rings");
      }
      return input.value;
    }
    return this.polynomial(input);
  }
  assertFiniteField() {
    if (!this.isField()) {
      throw new RangeError("Operation requires an irreducible quotient-ring modulus");
    }
  }
  primeCharacteristic() {
    const characteristic = this.field.characteristic;
    if (characteristic === void 0 || !isPrime(characteristic)) {
      throw new TypeError("Operation requires a finite prime coefficient field");
    }
    return characteristic;
  }
};
var Residue = class _Residue {
  constructor(ring, value) {
    this.ring = ring;
    this.value = value.degree() < ring.modulus.degree() ? value : value.mod(ring.modulus);
  }
  add(input) {
    return new _Residue(this.ring, this.value.add(this.ring.operand(input)));
  }
  sub(input) {
    return new _Residue(this.ring, this.value.sub(this.ring.operand(input)));
  }
  mul(input) {
    return new _Residue(this.ring, this.value.mul(this.ring.operand(input)));
  }
  div(input) {
    return this.mul(this.ring.create(input).inverse());
  }
  neg() {
    return new _Residue(this.ring, this.value.neg());
  }
  pow(exponent) {
    if (!Number.isSafeInteger(exponent) || exponent < 0) {
      throw new RangeError("Residue exponent must be a non-negative safe integer");
    }
    let result = this.ring.one();
    let factor = this;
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
  inverse() {
    if (this.isZero()) {
      throw new RangeError("Zero residue class is not invertible");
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
      throw new RangeError("Residue class is not invertible");
    }
    return this.ring.create(oldCoefficient.div(oldRemainder.lc()));
  }
  additiveOrder() {
    const characteristic = this.ring.field.characteristic;
    if (characteristic === void 0 || !isPrime(characteristic)) {
      throw new TypeError("Additive order requires a finite prime coefficient field");
    }
    return this.isZero() ? 1 : characteristic;
  }
  additiveSubgroup(maxElements = DEFAULT_LIMIT) {
    const order = this.additiveOrder();
    assertLimit("Subgroup", "Subgroup", maxElements, order);
    const subgroup = [this.ring.zero()];
    let element = this.ring.zero();
    for (let index = 1; index < order; index += 1) {
      element = element.add(this);
      subgroup.push(element);
    }
    return subgroup;
  }
  multiplicativeOrder() {
    this.ring.assertFiniteField();
    if (this.isZero()) {
      throw new RangeError("Zero has no multiplicative order");
    }
    let order = this.ring.order() - 1;
    for (const divisor of primeDivisors(order)) {
      while (order % divisor === 0 && this.pow(order / divisor).equals(1)) {
        order /= divisor;
      }
    }
    return order;
  }
  multiplicativeSubgroup(maxElements = DEFAULT_LIMIT) {
    const order = this.multiplicativeOrder();
    assertLimit("Subgroup", "Subgroup", maxElements, order);
    const subgroup = [this.ring.one()];
    let element = this.ring.one();
    for (let exponent = 1; exponent < order; exponent += 1) {
      element = element.mul(this);
      subgroup.push(element);
    }
    return subgroup;
  }
  isPrimitive() {
    this.ring.assertFiniteField();
    return !this.isZero() && this.multiplicativeOrder() === this.ring.order() - 1;
  }
  /** The product of (x - c) over the Frobenius conjugates c, c^p, c^(p²), ... */
  minimalPolynomial() {
    this.ring.assertFiniteField();
    const field = this.ring.field;
    const characteristic = field.characteristic;
    const conjugates = [];
    let conjugate = this;
    do {
      conjugates.push(conjugate);
      conjugate = conjugate.pow(characteristic);
      if (conjugates.length > this.ring.modulus.degree()) {
        throw new Error("Frobenius orbit exceeds the extension degree");
      }
    } while (!conjugate.equals(this));
    let coefficients = [this.ring.one()];
    for (const root of conjugates) {
      const next = [];
      for (let index = 0; index <= coefficients.length; index += 1) {
        next.push(this.ring.zero());
      }
      for (let exponent = 0; exponent < coefficients.length; exponent += 1) {
        const coefficient = coefficients[exponent];
        next[exponent] = next[exponent].sub(coefficient.mul(root));
        next[exponent + 1] = next[exponent + 1].add(coefficient);
      }
      coefficients = next;
    }
    const result = createCoefficientMap();
    for (let exponent = 0; exponent < coefficients.length; exponent += 1) {
      const representative = coefficients[exponent].value;
      if (representative.degree() > 0) {
        throw new Error("Minimal polynomial coefficient is not in the base field");
      }
      const coefficient = representative.coeff[0];
      if (coefficient !== void 0) {
        result[exponent] = coefficient;
      }
    }
    return wrap(result, field);
  }
  equals(input) {
    return this.value.equals(this.ring.operand(input));
  }
  isZero() {
    return this.value.isZero();
  }
  toString() {
    return this.value.toString();
  }
};
function assertLimit(limitName, setName, maxElements, order) {
  if (!Number.isSafeInteger(maxElements) || maxElements < 0) {
    throw new RangeError(`${limitName} limit must be a non-negative safe integer`);
  }
  if (order > maxElements) {
    throw new RangeError(`${setName} has ${order} elements, exceeding the limit ${maxElements}`);
  }
}
var polynomial_default = Polynomial;
// Annotate the CommonJS export names for ESM import in node:
0 && (module.exports = {
  Polynomial
});
const PolynomialExport = module.exports.default;
Object.defineProperty(PolynomialExport, "__esModule", { value: true });
PolynomialExport.default = PolynomialExport;
PolynomialExport.Polynomial = PolynomialExport;
module.exports = PolynomialExport;
//# sourceMappingURL=polynomial.js.map
