# 128 Big Numbers Divisor Sum: Fastest Python

[![make.fun · u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063) [![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/Mulyana01/divisor128-entry/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063) [![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/Mulyana01/divisor128-entry/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Fastest-Python entry for the make.fun bounty
[128 Big Numbers Divisor Sum: Fastest Python](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063):
given N (1..128) and N integers X (2..4611686018427387903, below 2^62),
print sigma(X), the sum of all positive divisors of X, one per line.

`main.py` (Python 3.13, standard library only) reads the case from the
single file in `/input/<id>.in` and writes answers to `/output/<id>.out`
(the directories can be overridden with `MAKEFUN_INPUT_DIR` /
`MAKEFUN_OUTPUT_DIR`), falling back to stdin/stdout when no input file
is present.

## How it works

- Small factors are stripped with batched-gcd trial division: primes up
  to 997 are grouped into chunks whose product stays below 2^62, so one
  gcd tests a whole chunk.
- Primality is decided by deterministic Miller-Rabin for < 2^64
  (Sinclair's seven-base set), so strong pseudoprimes and Carmichael
  numbers are handled exactly.
- Perfect squares and cubes are split directly instead of going to rho.
- Hard composite leftovers (large semiprimes) are factored with
  Pollard's rho using Brent's cycle search: differences against
  doubling-interval checkpoints are multiplied into one accumulator,
  so a single gcd per batch of 128 steps reveals a factor. A batch
  that overshoots is replayed step by step, and a walk that closes
  without a factor is retried with the next polynomial constant.
- Sigma is the multiplicative product over prime powers, computed in
  exact integer arithmetic (answers can exceed 2^64). Duplicate inputs
  are answered from a cache.

## License

MIT — see [LICENSE](LICENSE).
