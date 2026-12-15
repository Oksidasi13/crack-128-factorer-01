# Crack 128 Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Oksidasi13/crack-128-factorer-01/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Oksidasi13/crack-128-factorer-01/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

`main.py` reads the single case in `/input` (or `MAKEFUN_INPUT_DIR`):
line 1 is N, then N integers below 2^62. It writes each number's prime
factors, non-decreasing and space-separated, one line per number, to
`/output` (or `MAKEFUN_OUTPUT_DIR`).

Method: small factors are stripped with one gcd against the primorial
of the primes below 1000. When at least eight composite leftovers
remain, a second batch pass strips prime factors below 30000 with a
single primorial reduced modulo the product of all leftovers.
Primality is deterministic Miller-Rabin, with base sets tiered by
size and a seven-base set proven below 2^64. Composite leftovers
split with Pollard-Brent rho (batch gcd every 128 steps, gcd product
reduced every fourth step), with an exact square check first so prime
squares never enter rho. Results are cached per distinct input, and
the program is deterministic: two runs write identical bytes.
