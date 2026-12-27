[![Exact Set Cover Benchmark (Python)](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![Rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/musefireflyy/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![Reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/musefireflyy/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

# Exact Set Cover Benchmark

Entry for [Exact Set Cover Benchmark (Python)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918) on make.fun.

Exact minimum set cover for batches of instances (universe up to 40
elements, up to 64 subsets), standard library only. Subsets are
deduped, dominated ones dropped, and forced subsets taken; elements
are relabeled rarest-first and iterative-deepening DFS proves the
minimum from a lower bound combining fractional packing weights, a
packing bound, and a size bound, with failed uncovered masks memoised
and greedy covers bounding the search from above. Impossible
instances answer -1.

Run it:

```sh
python3 main.py
```

It reads the only `.in` file in `/input` (override with
`MAKEFUN_INPUT_DIR`) and writes the matching `.out` in `/output`
(override with `MAKEFUN_OUTPUT_DIR`).
