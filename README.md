# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Barrywxt/crack-128-factorer/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Barrywxt/crack-128-factorer/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)

Bounty: https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

`main.py` factors batches of up to 128 integers (each below 2^62) into
primes, in non-decreasing order, one line per input. It reads
`/input/<id>.in` and writes `/output/<id>.out`; with no input file it
falls back to stdin -> stdout so the public sample can be piped.

Approach, pure Python standard library only:

- one gcd against the primorial of the primes below 1000 (in C via
  `math.gcd`) instead of 168 Python trial divisions per number; the
  squarefree gcd names every small prime factor, each divided out with
  its full multiplicity, and a leftover below 1000^2 is prime outright;
- perfect-square and prime-cube shortcuts for prime powers;
- deterministic Miller-Rabin with size-gated proven base sets —
  (2, 7, 61) below 4,759,123,141, (2, 3, 5, 7, 11) below
  2,152,302,898,747, and Sinclair's seven bases proven for n < 2^64
  above that — so strong pseudoprimes are judged exactly;
- Pollard's rho with Brent's cycle search, gcd-batched in blocks of
  128 with the difference product reduced every eight steps, and a
  fixed polynomial sequence so repeated runs write identical bytes;
- a per-batch cache for repeated inputs.

Sample:

```text
$ printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
2 2 2 3 3 5
999999937
1000000007 1000000009
```
