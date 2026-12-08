/**
 * @license Polynomial.js v2.1.0 12/8/2026
 * https://github.com/rawify/Polynomial.js
 *
 * Copyright (c) 2025-2026, Robert Eisele (https://raw.org/)
 * Licensed under the MIT license.
 */
type BuiltInFieldRoot = 'R' | 'Q' | 'C' | 'H' | `Z${number}`;
interface PolynomialFieldRoot<C> {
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
type CoefficientMapRoot<C> = Readonly<Record<number, C>>;
type PolynomialInputRoot<C> = Polynomial<C> | CoefficientMapRoot<C> | readonly unknown[] | C | string | number | null | undefined;
type PolynomialResidueInputRoot<C> = PolynomialResidueRoot<C> | PolynomialInputRoot<C>;
interface PolynomialQuotientRingRoot<C> {
    readonly modulus: Polynomial<C>;
    create(input?: PolynomialResidueInputRoot<C>): PolynomialResidueRoot<C>;
    zero(): PolynomialResidueRoot<C>;
    one(): PolynomialResidueRoot<C>;
    evaluate(polynomial: PolynomialInputRoot<C>, value: PolynomialResidueInputRoot<C>): PolynomialResidueRoot<C>;
    isRoot(polynomial: PolynomialInputRoot<C>, value: PolynomialResidueInputRoot<C>): boolean;
    order(): number;
    isField(): boolean;
    elements(maxElements?: number): PolynomialResidueRoot<C>[];
    primitiveElements(maxElements?: number): PolynomialResidueRoot<C>[];
    primitivePolynomials(maxElements?: number): Polynomial<C>[];
}
interface PolynomialResidueRoot<C> {
    readonly ring: PolynomialQuotientRingRoot<C>;
    readonly value: Polynomial<C>;
    add(input: PolynomialResidueInputRoot<C>): PolynomialResidueRoot<C>;
    sub(input: PolynomialResidueInputRoot<C>): PolynomialResidueRoot<C>;
    mul(input: PolynomialResidueInputRoot<C>): PolynomialResidueRoot<C>;
    div(input: PolynomialResidueInputRoot<C>): PolynomialResidueRoot<C>;
    neg(): PolynomialResidueRoot<C>;
    pow(exponent: number): PolynomialResidueRoot<C>;
    inverse(): PolynomialResidueRoot<C>;
    additiveOrder(): number;
    additiveSubgroup(maxElements?: number): PolynomialResidueRoot<C>[];
    multiplicativeOrder(): number;
    multiplicativeSubgroup(maxElements?: number): PolynomialResidueRoot<C>[];
    isPrimitive(): boolean;
    minimalPolynomial(): Polynomial<C>;
    equals(input: PolynomialResidueInputRoot<C>): boolean;
    isZero(): boolean;
    toString(): string;
}
/**
 * Coefficients by exponent. Every map held by a polynomial is normalized:
 * it stores no empty (zero) coefficients, so the zero polynomial is {}.
 */
type MutableCoefficientMapRoot<C> = Record<number, C>;
declare class Polynomial<C = number> {
    static trace: boolean | Polynomial<unknown>[] | null;
    private readonly field;
    readonly coeff: MutableCoefficientMapRoot<C>;
    constructor(input?: PolynomialInputRoot<C>, field?: PolynomialFieldRoot<C>);
    add(input: PolynomialInputRoot<C>): Polynomial<C>;
    sub(input: PolynomialInputRoot<C>): Polynomial<C>;
    mul(input: PolynomialInputRoot<C>): Polynomial<C>;
    addmul(left: PolynomialInputRoot<C>, right: PolynomialInputRoot<C>): Polynomial<C>;
    neg(): Polynomial<C>;
    pow(exponent: number): Polynomial<C>;
    div(input: PolynomialInputRoot<C>): Polynomial<C>;
    mod(input: PolynomialInputRoot<C>): Polynomial<C>;
    isDivisibleBy(input: PolynomialInputRoot<C>): boolean;
    /** Monic greatest common divisor (Euclid's algorithm with monic remainders). */
    gcd(input: PolynomialInputRoot<C>): Polynomial<C>;
    lcm(input: PolynomialInputRoot<C>): Polynomial<C>;
    monic(): Polynomial<C>;
    reciprocal(): Polynomial<C>;
    /** A polynomial g with g² = this, using the principal root of the leading coefficient, or null. */
    sqrt(): Polynomial<C> | null;
    derive(): Polynomial<C>;
    derive(order: number): Polynomial<C> | null;
    integrate(): Polynomial<C>;
    integrate(order: number): Polynomial<C> | null;
    /** Evaluates the polynomial with Horner's method. */
    eval(value: unknown): C | number;
    /** @deprecated Use eval(). */
    result(value: unknown): C | number;
    /** Substitutes a polynomial for x, using Horner's method. */
    compose(input: PolynomialInputRoot<C>): Polynomial<C>;
    /** The greatest integer k >= 0 with a non-constant gcd(p(x), p(x + k)). */
    dispersion(maxShift?: number): number;
    degree(): number;
    lc(): C | undefined;
    lm(): Polynomial<C>;
    equals(input: PolynomialInputRoot<C>): boolean;
    isZero(): boolean;
    isMonic(): boolean;
    /** Coefficients in ascending exponent order, padded with zeros to the given width. */
    toArray(width?: number): C[];
    clone(): Polynomial<C>;
    toString(): string;
    toLatex(): string;
    /** Horner scheme, e.g. "((3x^3-9)x^2-4)x^2+12". */
    toHorner(): string;
    /** Compares in base-p coefficient order, the constant being the least significant digit. */
    compare(input: PolynomialInputRoot<C>): -1 | 0 | 1;
    /** The next polynomial in base-p coefficient order. */
    successor(): Polynomial<C>;
    /** The leading unit followed by the monic irreducible factors, with multiplicity. */
    factor(): Polynomial<C>[];
    isIrreducible(): boolean;
    /** The shifted basis g, xg, ..., x^(k-1)g of the cyclic code of the given length. */
    cyclicCodeBasis(length: number): Polynomial<C>[];
    /** The monic polynomial with the given roots. */
    static fromRoots<C = number>(roots: readonly unknown[], field?: PolynomialFieldRoot<C>): Polynomial<C>;
    /** The quotient ring K[x]/(modulus). */
    static quotient(modulus: PolynomialInputRoot<number>): PolynomialQuotientRingRoot<number>;
    static quotient<C>(modulus: Polynomial<C>): PolynomialQuotientRingRoot<C>;
    static quotient<C>(modulus: PolynomialInputRoot<C>, field: PolynomialFieldRoot<C>): PolynomialQuotientRingRoot<C>;
    /** All polynomials of degree at most maxDegree over a prime field, in base-p coefficient order. */
    static enumerate(maxDegree: number, maxElements?: number): Polynomial<number>[];
    static enumerate<C>(maxDegree: number, field: PolynomialFieldRoot<C>, maxElements?: number): Polynomial<C>[];
    /** All monic divisors of x^length - 1 of degree length - dimension. */
    static cyclicCodeGenerators(length: number, dimension: number, maxGenerators?: number): Polynomial<number>[];
    static cyclicCodeGenerators<C>(length: number, dimension: number, field: PolynomialFieldRoot<C>, maxGenerators?: number): Polynomial<C>[];
    /** Selects the default field of new polynomials: 'R', 'Q', 'C', 'H', 'Zp' or a custom field. */
    static setField(field: BuiltInFieldRoot | PolynomialFieldRoot<unknown>): void;
    /** An operand as a polynomial of this field. */
    private toPolynomial;
    private constant;
    private monomial;
    /** The same polynomial over Q, with every float converted exactly. */
    private toRational;
    private fromRational;
    /**
     * Polynomial long division: reduces numerator to the remainder in place and returns the quotient.
     */
    private divideCoefficients;
    /** p(x + offset), by the Taylor shift: repeated synthetic division, exact in every field. */
    private shift;
    /** A shift beyond which no two roots can differ, from the Cauchy bound on the roots. */
    private dispersionBound;
    private isSquareRoot;
    /** The characteristic, which must be prime for the finite-field methods. */
    private primeCharacteristic;
    /** The coefficient of an exponent as a digit 0..p-1. */
    private coefficientDigit;
    /**
     * Factors a monic polynomial over a prime field:
     * square-free decomposition, Frobenius roots for p-th powers, and Berlekamp's algorithm.
     */
    private factorMonic;
    private factorSquareFree;
    /** Null space of Q - I, where the columns of Q are x^(p·i) mod the polynomial. */
    private berlekampBasis;
    /** Basis of the null space by Gauss-Jordan elimination. */
    private nullspace;
    private format;
}
declare namespace Polynomial {
  type FieldName = BuiltInFieldRoot;
  type Field<C> = PolynomialFieldRoot<C>;
  type Coefficients<C> = CoefficientMapRoot<C>;
  type Input<C> = PolynomialInputRoot<C>;
  type QuotientRing<C> = PolynomialQuotientRingRoot<C>;
  type Residue<C> = PolynomialResidueRoot<C>;
  type ResidueInput<C> = PolynomialResidueInputRoot<C>;
}
export = Polynomial;
