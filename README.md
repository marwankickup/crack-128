# Crack 128

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/marwankickup/crack-128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/marwankickup/crack-128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

An entry for the [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) bounty on make.fun: factor up to 128 integers below 2^62 into their prime factors, as fast as possible, in pure Python.

The solver combines trial division by small primes, a deterministic Miller-Rabin test valid for every integer below 2^64, a perfect-square shortcut, and Pollard's rho with Brent's cycle search and batched gcd. Repeated inputs are answered from a cache, and the output is deterministic.

## How to run

Requires Python 3.13. No dependencies; pure standard library.

```sh
python3 -P -s main.py
```

This reads the single case file in `/input` (`<id>.in`) and writes the answers to `/output/<id>.out`, one line per input number, prime factors in non-decreasing order separated by single spaces. To use other directories, set `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR`:

```sh
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 -P -s main.py
```
