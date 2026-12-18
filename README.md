# Crack 128 Big Numbers (Fastest Python)

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/xt1999124/crack-128-factor/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/xt1999124/crack-128-factor/reward.svg)

A fast Python factorizer for the make.fun challenge: given 128 big integers, print each one's prime factorization. The solver strips small factors with a precomputed prime table, splits remaining composites with Pollard's rho (batched gcd), and confirms primality with deterministic Miller-Rabin bases for 64-bit inputs, so the hard cases finish quickly while easy numbers cost almost nothing.

Entry for the make.fun competition: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

## Run

`python3 main.py` reads the challenge input and writes the factorizations.
