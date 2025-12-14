# Computational Algebra Algorithms

This repository contains Python implementations of fundamental algorithms used in **Computational Algebra** and **Number Theory**. These scripts were developed as part of a university course to demonstrate efficient arithmetic operations, integer factorization techniques, and finite field manipulations.

## Project Structure

The project is divided into three main modules:

### 1. Finite Fields (`cuerpos_finitos.py`)
Implements arithmetic operations within Finite Fields (Galois Fields), specifically $\mathbb{Z}_p[x] / \langle f(x) \rangle$.
* **Polynomial Arithmetic:** Addition and multiplication of polynomials over $\mathbb{Z}_p$.
* **Field Operations:** Handling elements within a constructed finite field.
* **Irreducibility Checks:** Validating polynomial properties required for field construction.
  
### 2. Integer Factorization & Primality (`factorizacion.py`)
A suite of algorithms designed to decompose integers into prime factors and test for primality.
* **Primality Testing:**
    * **Miller-Rabin:** Probabilistic primality test.
* **Factorization Methods:**
    * **Trial Division:** Basic brute-force factorization.
    * **Fermat's Factorization:** Efficient for odd integers that are a product of two close primes.
    * **Pollard's Rho:** Probabilistic algorithm for finding small factors.
    * **Pollard's p-1:** Effective when a prime factor $p$ has a smooth $p-1$.

### 3. Fast Arithmetic & Modular Arithmetic (`algoritmos_rapidos.py`)
Implements efficient algorithms for basic arithmetic operations and modular congruences.
* **Karatsuba Algorithm:** Fast multiplication for large integers.
* **Modular Exponentiation:** Efficiently computes $a^b \pmod n$ (Binary exponentiation).
* **Extended Euclidean Algorithm:** Computes the greatest common divisor (GCD) and Bezout coefficients.
* **Modular Inverse:** Finds the multiplicative inverse in $\mathbb{Z}_n$.
* **Chinese Remainder Theorem (CRT):** Solves systems of simultaneous congruences.

## Usage

These scripts are self-contained. You can run them directly or import them as modules into your own Python projects.
