'use strict';

const assert = require('node:assert/strict');
const { afterEach, describe, it } = require('node:test');

const Quaternion = require('quaternion');
const Poly = require('../dist/polynomial.js');

afterEach(function () {
  Poly.trace = null;
  Poly.setField('R');
});

describe('coefficient fields', function () {

  it('multiplies exactly modulo primes beyond 2^26.5', function () {
    Poly.setField('Z1000000007');

    const product = new Poly({ 0: 999999999, 1: 123456789 }).mul(987654321);
    const modulus = 1000000007n;

    assert.equal(BigInt(product.coeff[0]), 999999999n * 987654321n % modulus);
    assert.equal(BigInt(product.coeff[1]), 123456789n * 987654321n % modulus);
  });

  it('rejects malformed real coefficients instead of producing NaN', function () {
    assert.throws(() => new Poly('abc'), SyntaxError);
    assert.throws(() => new Poly('2..5x'), SyntaxError);
    assert.throws(() => new Poly({ 1: 'x' }), SyntaxError);
  });

  it('rejects non-integer coefficients in modular fields', function () {
    Poly.setField('Z7');

    assert.throws(() => new Poly('2.5x'), SyntaxError);
    assert.equal(new Poly('3/2x').toString(), '5x');
  });

  it('formats non-real quaternion coefficients in parentheses', function () {
    Poly.setField('H');

    const polynomial = new Poly({
      2: new Quaternion(1),
      1: new Quaternion(0, 1, 0, 0),
      0: new Quaternion(-2, 0, 1, 0),
    });

    assert.equal(polynomial.toString(), 'x^2+(i)x+(-2 + j)');
  });
});

describe('division', function () {

  it('removes the leading term even when floats do not cancel exactly', function () {
    // 1 / 49 * 49 is 0.9999999999999999 in floating point.
    assert.equal(new Poly('x').div('49x').toString(), String(1 / 49));
    assert.equal(new Poly('x').mod('49x').toString(), '0');
    assert.equal(new Poly('x^2+1').div('49x+7').degree(), 1);
  });

  it('finds common factors over the reals despite rounding residues', function () {
    const left = new Poly('4+4x-3x^2-3x^3');
    const right = new Poly('-3-3x+x^2-x^4');
    const divisor = left.gcd(right);

    assert.equal(divisor.degree(), 1);
    assert.ok(Math.abs(divisor.coeff[0] - 1) < 1e-12);
  });

  it('does not modify its operands', function () {
    Poly.setField('Q');

    const left = new Poly('x^2-1');
    const right = new Poly('2x-2');

    assert.equal(left.gcd(right).toString(), 'x-1');
    assert.equal(left.lcm(right).toString(), 'x^2-1');
    assert.equal(right.toString(), '2x-2');
    assert.equal(left.toString(), 'x^2-1');
  });
});

describe('dispersion', function () {

  it('shifts high-degree polynomials exactly', function () {
    // The binomial coefficients of (x + 5)^61 exceed 2^53.
    Poly.setField('Q');

    assert.equal(new Poly('x^61-5x^60').dispersion(5), 5);
  });

  it('matches the shift found by composing with x + k', function () {
    Poly.setField('Q');

    const polynomial = Poly.fromRoots([-3, 1, 4]);

    assert.equal(polynomial.dispersion(), 7);
    assert.equal(polynomial.gcd(polynomial.compose('x+7')).degree(), 1);
  });
});

describe('quotient rings', function () {

  it('reuses reduced representatives across residue operations', function () {
    Poly.setField('Z2');

    const ring = Poly.quotient('x^8+x^4+x^3+x+1');
    const generator = ring.create('x+1');

    assert.equal(generator.pow(255).toString(), '1');
    assert.equal(generator.multiplicativeOrder(), 255);
  });
});
