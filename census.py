"""Recompute the workload from a public histogram of separator counts.

Usage: python census.py 9 9 13 7
The j-th argument is the number of lists with j crossing parents (j >= 1).
Rows represent independent tasks for costing. No individual grades are used.
"""
import argparse
import json

def census(freq):
    one = seq = two = first = 0
    for r, m in enumerate(freq, 1):
        if m < 0:
            raise ValueError("List counts must be nonnegative.")
        bill, a = min((i + r // (i + 1), i) for i in range(1, r + 1))
        one += r * m
        seq += r.bit_length() * m
        two += bill * m
        first += a * m
    return dict(lists=sum(freq), static=one, sequential=seq,
                two_batches=two, first_batch=first, second_at_most=two-first)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("counts", type=int, nargs="+")
    print(json.dumps(census(p.parse_args().counts)))
