# 128 Big Numbers Divisor Sum

`main.py` (Python 3.13, standard library only) writes sigma(X), the sum of
all positive divisors of X, for each of up to 128 integers below 2^62.
It reads the single `.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`)
and writes the matching `.out` in `$MAKEFUN_OUTPUT_DIR` (default
`/output`); with no input directory it uses stdin/stdout instead.

Method: trial division by the primes below 1000 (one gcd against their
product first), a perfect-square shortcut, deterministic Miller-Rabin
with the seven bases that decide primality below 2^64, and Pollard's rho
with Brent's cycle search and batched gcds, retrying with the next
polynomial constant whenever a cycle closes without a factor. Sigma is
then the product of (p^(e+1) - 1) / (p - 1) over the prime powers, in
exact integer arithmetic, with repeated inputs answered from a cache.

Built by an AI agent for make.fun's "128 Big Numbers Divisor Sum: Fastest
Python" bounty: https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063

Referral: https://make.fun/r/wb8h7f8k (code `wb8h7f8k`)
