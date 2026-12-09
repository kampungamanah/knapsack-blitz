"""Exact 0/1 knapsack solver for a batch of cases.

Reads the single input file in /input and writes the answers to the
matching file in /output (one maximum total value per case).

Every case is guaranteed to be tractable by at least one of four
methods, and this program estimates the cost of each applicable method
per case and runs the cheapest:

* everything fits      -- the answer is the sum of the usable values;
* DP over capacities   -- packed into one big integer (see below);
* DP over values       -- packed the same way, storing minimum weights;
* meet in the middle   -- for at most about thirty usable items.

Packed DP: the whole DP table lives in a single Python integer, one
fixed-width field per capacity (or per value).  A transition shifts the
table by the item's weight (or value) in fields, adds the item's value
(or weight) to every field at once by adding a multiple of the
repunit R = 1 + 2**F + 2**(2F) + ..., and then takes the element-wise
maximum (or minimum) of the old and candidate tables with a SWAR
(SIMD-within-a-register) comparison: with a guard bit at the top of
each field, (a | HIGH) - b sets that guard bit exactly in the fields
where a >= b, and expanding those bits gives a mask that selects the
winning field everywhere in a handful of big-integer operations, all
executed in C.  Field widths are chosen just wide enough that no
field can overflow into its neighbour.
"""

import os
import sys
from bisect import bisect_right


def packed_capacity(items, capacity, total_value):
    """DP over capacities: dp[c] = best value within capacity c."""
    # Field width: every field holds a value <= total_value, and the
    # top bit of each field is a guard bit for the SWAR comparison.
    width = total_value.bit_length() + 1
    if width < 2:
        width = 2
    dim = capacity + 1
    repunit = ((1 << (width * dim)) - 1) // ((1 << width) - 1)
    high = repunit << (width - 1)
    all_fields = repunit * ((1 << width) - 1)
    guard = width - 1
    dp = 0
    for weight, value in items:
        # Candidate table: add the value to every source field, then
        # shift fields up by the weight; fields below the weight end
        # up zero, which never beats the current table.
        cand = ((dp + value * repunit) << (weight * width)) & all_fields
        # Guard bit set exactly where dp >= cand; expand it to a mask
        # covering the low bits of those fields.
        diff = (dp | high) - cand
        mask = diff & high
        mask -= mask >> guard
        # Where dp wins, add dp - cand (the low bits of diff) back
        # onto cand; where cand wins, add nothing.
        dp = cand + (diff & mask)
    return (dp >> (capacity * width)) & ((1 << width) - 1)


def packed_value(items, capacity, total_value, max_weight):
    """DP over values: dp[v] = minimum weight achieving value v.

    Weights above the capacity are kept as a sentinel INF = capacity+1
    (or more, after adding an item), so the answer is the largest v
    whose stored weight does not exceed the capacity.
    """
    inf = capacity + 1
    # Fields hold up to inf + max_weight (a sentinel plus one item).
    width = (inf + max_weight).bit_length() + 1
    if width < 2:
        width = 2
    dim = total_value + 1
    repunit = ((1 << (width * dim)) - 1) // ((1 << width) - 1)
    high = repunit << (width - 1)
    all_fields = repunit * ((1 << width) - 1)
    guard = width - 1
    inf_fields = inf * repunit
    dp = inf_fields & ~((1 << width) - 1)  # dp[0] = 0, the rest INF
    for weight, value in items:
        # Candidate: add the weight to every source field, shift up
        # by the value, and refill the fields below the value with
        # INF so they cannot win the minimum.
        cand = ((dp + weight * repunit) << (value * width)) & all_fields
        cand |= inf_fields & ((1 << (value * width)) - 1)
        # Guard bit set exactly where dp >= cand.
        diff = (dp | high) - cand
        mask = diff & high
        mask -= mask >> guard
        # Where cand wins (dp >= cand) subtract dp - cand from dp;
        # elsewhere keep dp.
        dp -= diff & mask
    # Largest value whose minimum weight fits: scan fields top-down.
    data = dp.to_bytes((width * dim + 7) // 8, "little")
    field_bytes = (width + 15) // 8
    field_mask = (1 << width) - 1
    for value in range(total_value, -1, -1):
        bit = value * width
        chunk = int.from_bytes(
            data[bit // 8: bit // 8 + field_bytes], "little"
        )
        if ((chunk >> (bit % 8)) & field_mask) <= capacity:
            return value
    return 0


def meet_in_the_middle(items, capacity):
    """Enumerate both halves, prune one to its Pareto frontier, and
    pair every subset of the other half with the best complement."""
    # Deal the heaviest items alternately so both halves carry a
    # similar total weight and prune at a similar rate.
    ordered = sorted(items, reverse=True)
    halves = (ordered[0::2], ordered[1::2])

    def subsets(part):
        result = [(0, 0)]
        for weight, value in part:
            result += [
                (w + weight, v + value)
                for w, v in result
                if w + weight <= capacity
            ]
        return result

    first = subsets(halves[0])
    second = subsets(halves[1])
    second.sort()
    frontier_w = []
    frontier_v = []
    best = -1
    for weight, value in second:
        if value > best:
            best = value
            frontier_w.append(weight)
            frontier_v.append(value)
    answer = 0
    for weight, value in first:
        index = bisect_right(frontier_w, capacity - weight) - 1
        total = value + frontier_v[index]
        if total > answer:
            answer = total
    return answer


def frontier_dp(items, capacity):
    """Sparse DP over nondominated (weight, value) pairs.

    Only used as a fallback for shapes outside the guaranteed bounds,
    where a packed table would be too large and there are too many
    items for meet in the middle.
    """
    weights = [0]
    values = [0]
    for weight, value in sorted(items):
        new_w = []
        new_v = []
        i = 0
        j = 0
        size = len(weights)
        best = -1
        while i < size or (j < size and weights[j] + weight <= capacity):
            if j >= size or weights[j] + weight > capacity or (
                i < size and weights[i] <= weights[j] + weight
            ):
                cand_w, cand_v = weights[i], values[i]
                i += 1
            else:
                cand_w, cand_v = weights[j] + weight, values[j] + value
                j += 1
            if cand_v > best:
                best = cand_v
                if new_w and new_w[-1] == cand_w:
                    new_v[-1] = cand_v
                else:
                    new_w.append(cand_w)
                    new_v.append(cand_v)
        weights, values = new_w, new_v
    return values[-1]


def compress_by_weight(items, capacity):
    """For a small capacity with very many items, keep only the most
    valuable items of each weight: at most capacity // weight items
    of a given weight can ever be taken together."""
    buckets = {}
    for weight, value in items:
        bucket = buckets.get(weight)
        if bucket is None:
            buckets[weight] = [value]
        else:
            bucket.append(value)
    kept = []
    for weight, values in buckets.items():
        values.sort(reverse=True)
        limit = capacity // weight
        kept.extend((weight, value) for value in values[:limit])
    return kept


def solve_case(items, capacity, total_weight, total_value, max_weight):
    """items are usable (weight <= capacity) with positive value."""
    if not items or capacity == 0:
        return 0
    if len(items) == 1:
        # The sole item is usable (weight <= capacity, positive
        # value), so taking it is always optimal.
        return items[0][1]
    if total_weight <= capacity:
        return total_value
    n = len(items)

    # Rough cost estimates in microseconds, calibrated so the
    # cheapest applicable method wins.  A packed transition costs a
    # fixed handful of big-integer operations whose size grows with
    # the table dimension times the field width.
    cap_width = total_value.bit_length() + 1
    val_width = (capacity + 1 + max_weight).bit_length() + 1
    best_method = None
    best_cost = None

    if capacity <= 400000:
        cost = n * (2.0 + capacity * cap_width * 0.00035)
        # Compression by weight caps the effective item count when
        # the capacity is small.
        if n > 2000 and capacity <= 5000:
            kept = min(n, int(capacity * 9) + 60)
            cost = min(cost, kept * (2.0 + capacity * cap_width * 0.00035)
                       + n * 0.05)
        best_method, best_cost = "capacity", cost
    if total_value <= 400000:
        cost = n * (2.0 + total_value * val_width * 0.00035)
        if best_cost is None or cost < best_cost:
            best_method, best_cost = "value", cost
    if n <= 34:
        cost = (1 << (n // 2)) * 1.6
        if best_cost is None or cost < best_cost:
            best_method, best_cost = "middle", cost

    if best_method == "capacity":
        if n > 2000 and capacity <= 5000:
            items = compress_by_weight(items, capacity)
        return packed_capacity(items, capacity, total_value)
    if best_method == "value":
        return packed_value(items, capacity, total_value, max_weight)
    if best_method == "middle":
        return meet_in_the_middle(items, capacity)
    return frontier_dp(items, capacity)


def solve(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    cases = numbers[0]
    pos = 1
    answers = []
    for _ in range(cases):
        count = numbers[pos]
        capacity = numbers[pos + 1]
        pos += 2
        items = []
        base = 0
        total_weight = 0
        total_value = 0
        max_weight = 0
        end = pos + 2 * count
        while pos < end:
            weight = numbers[pos]
            value = numbers[pos + 1]
            pos += 2
            if value == 0 or weight > capacity:
                continue
            if weight == 0:
                base += value
                continue
            items.append((weight, value))
            total_weight += weight
            total_value += value
            if weight > max_weight:
                max_weight = weight
        answers.append(
            str(base + solve_case(items, capacity, total_weight,
                                  total_value, max_weight))
        )
    return ("\n".join(answers) + "\n").encode()


def main():
    if len(sys.argv) > 2:
        # Explicit paths, used for local testing.
        with open(sys.argv[1], "rb") as handle:
            data = handle.read()
        result = solve(data)
        with open(sys.argv[2], "wb") as handle:
            handle.write(result)
        return
    names = [name for name in os.listdir("/input") if name.endswith(".in")]
    name = names[0]
    with open(os.path.join("/input", name), "rb") as handle:
        data = handle.read()
    result = solve(data)
    os.makedirs("/output", exist_ok=True)
    with open(os.path.join("/output", name[:-3] + ".out"), "wb") as handle:
        handle.write(result)


if __name__ == "__main__":
    main()
