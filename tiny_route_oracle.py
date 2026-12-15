"""Exhaustive reference for tiny public MDRP subsets, independent of path fragments."""
import csv
from itertools import permutations
from math import isqrt
from pathlib import Path

DEFAULT_COURIERS = (11, 15, 18, 33, 39, 45, 49, 51, 57)


def solve(instance, order_ids, courier_ids=DEFAULT_COURIERS, penalty=10000):
    # Time is in half minutes and payment in 60ths of a dollar, both integer.
    instance = Path(instance)

    def rows(name):
        with (instance / (name + '.txt')).open() as f:
            return list(csv.reader(f, delimiter='\t'))[1:]

    speed, pickup, dropoff, _, deadline, per_order, per_hour = map(int, rows('instance_parameters')[0])
    restaurants = {code: (int(x), int(y)) for code, x, y in rows('restaurants')}
    by_id = {int(code[1:]): ((int(x), int(y)), int(t), r, int(ready))
             for code, x, y, t, r, ready in rows('orders')}
    all_couriers = {int(code[1:]): ((int(x), int(y)), int(on), int(off))
                    for code, x, y, on, off in rows('couriers')}
    order_ids = tuple(order_ids)
    courier_ids = tuple(courier_ids)
    if len(order_ids) > 10 or len(set(order_ids)) != len(order_ids):
        raise ValueError('oracle requires at most ten distinct orders')
    if len(set(courier_ids)) != len(courier_ids):
        raise ValueError('couriers must be distinct')
    orders = [by_id[o] for o in order_ids]

    def leg(src, dst):
        d2 = sum((x-y)**2 for x, y in zip(src, dst))
        t = isqrt(d2) // speed
        return 2*(t + (d2 > (t*speed)**2))

    batches = {}
    for k in (1, 2):
        for seq in permutations(range(len(orders)), k):
            if len({orders[i][2] for i in seq}) != 1:
                continue
            rest = restaurants[orders[seq[0]][2]]
            ready = 2*max(orders[i][3] for i in seq)
            x, t, latest = rest, pickup, float('inf')
            for i in seq:
                dst, placed, _, _ = orders[i]
                t += leg(x, dst) + dropoff
                latest = min(latest, 2*(placed + deadline) - t)
                x, t = dst, t + dropoff
            mask = sum(1 << i for i in seq)
            batches[seq] = (mask, rest, ready, latest, x, t)

    def options(start, on, off):
        # Earliest finish dominates other ways to reach the same mask and location.
        states = {(0, start): (2*on, ())}
        feasible = {0: ()}
        for _ in orders:
            nxt = {}
            for (mask, x), (t, route) in states.items():
                for seq, (bits, rest, ready, latest, dst, duration) in batches.items():
                    if mask & bits:
                        continue
                    begin = max(t + leg(x, rest) + pickup, ready)
                    if begin > min(latest, 2*off):
                        continue
                    state = mask | bits, dst
                    finish = begin + duration
                    if state not in nxt or finish < nxt[state][0]:
                        ext = route + (tuple(order_ids[i] for i in seq),)
                        nxt[state] = finish, ext
                        feasible[state[0]] = ext
            states = nxt
        return feasible

    # For fixed disjoint covered sets, choose the cheapest assignment to couriers.
    opt = {0: (0, ())}
    for cid in courier_ids:
        start, on, off = all_couriers[cid]
        nxt = {}
        routes_for_courier = options(start, on, off)
        for m1, (cost, routes) in opt.items():
            for m2, route in routes_for_courier.items():
                if m1 & m2:
                    continue
                state = m1 | m2
                score = cost + max((off - on)*per_hour, m2.bit_count()*60*per_order)
                if state not in nxt or score < nxt[state][0]:
                    nxt[state] = score, routes + ((cid, route),)
        opt = nxt
    _, (cost, routes) = min(opt.items(),
        key=lambda pair: pair[1][0] + (len(orders)-pair[0].bit_count())*60*penalty)
    served = {o for _, r in routes for b in r for o in b}
    return cost + (len(orders)-len(served))*60*penalty, routes, sorted(set(order_ids)-served)
