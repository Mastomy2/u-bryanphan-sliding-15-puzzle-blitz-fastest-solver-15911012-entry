import os
import sys
import zlib
import binascii
import struct

# Exact solver for the 4x4 sliding puzzle.
# Heuristic: max over four readings of an additive pattern-database bound.
# Two partitions of the 15 tiles into three groups of five; each partition
# is read as-is and under transposition of the board (the transposed
# partition reuses the same tables).  For a group, the table stores, for
# every placement of its five tiles, half the excess of the group's
# pattern-database value (minimised over the blank position) over the
# group's Manhattan distance.  A reading's bound is the total Manhattan
# distance plus twice the summed excesses, which never overestimates the
# number of moves still needed: every move slides one tile, that tile's
# group is charged for it, and the table value for a group is a lower
# bound on the moves of that group's tiles.  Search is A* over buckets
# indexed by f = g + h, deepest first within a bucket (stack order), with
# a best-g table so a state reached more cheaply is searched again.
# The search ends only when the solved board is taken from the bucket
# with the smallest f, so the returned g is proven minimal.

PARTITIONS = (
    ((1, 2, 3, 6, 7), (4, 8, 11, 12, 15), (5, 9, 10, 13, 14)),
    ((1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)),
)
GOAL = sum(t << (4 * (t - 1)) for t in range(1, 16))
UNPACK12 = struct.Struct('12I').unpack


def load_tables():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "table.txt"), "rb") as fh:
        return zlib.decompress(binascii.a2b_base64(fh.read()), -15)


_blob = load_tables()
TABLES = tuple(_blob[i << 20:(i + 1) << 20] for i in range(6))
del _blob

# Transposition of cells and of tiles (tile whose goal cell is the
# transposed goal cell).  Transposition fixes the blank's goal cell.
TRANSP = tuple((p % 4) * 4 + p // 4 for p in range(16))
TRANSP_TILE = tuple([0] + [TRANSP[t - 1] + 1 for t in range(1, 16)])

# Manhattan distance of each tile from each cell.
MD = tuple(
    tuple(abs((t - 1) // 4 - p // 4) + abs((t - 1) % 4 - p % 4)
          for p in range(16))
    for t in range(16)
)

# For each reading (partition, transposed?) and each tile, which group of
# the partition the tile's pre-image belongs to and its digit place.
READINGS = []
for pi, part in enumerate(PARTITIONS):
    for transposed in (False, True):
        tile_slot = [None] * 16
        for gi, group in enumerate(part):
            for i, t in enumerate(group):
                tile_slot[t] = (gi, 1 << (4 * i))
        READINGS.append((pi, transposed, tile_slot))

# Neighbour moves with precomputed constants.  For a blank at b moving to
# q and sliding tile x, the constants give the packed-index delta (all
# twelve group indices packed in 32-bit fields of one integer), the
# Manhattan delta, and per reading the field slot, index delta and table
# of the one group whose placement changes.
MOVES = []
for b in range(16):
    r, c = b // 4, b % 4
    lst = []
    for q in (b - 4 if r > 0 else -1, b + 4 if r < 3 else -1,
              b - 1 if c > 0 else -1, b + 1 if c < 3 else -1):
        if q < 0:
            continue
        consts = [None] * 16
        for x in range(1, 16):
            delta_packed = 0
            per = []
            for ri, (pi, transposed, tile_slot) in enumerate(READINGS):
                t = TRANSP_TILE[x] if transposed else x
                gi, place = tile_slot[t]
                if transposed:
                    d = (TRANSP[b] - TRANSP[q]) * place
                else:
                    d = (b - q) * place
                slot = ri * 3 + gi
                delta_packed += d << (32 * slot)
                per.append((slot, d, TABLES[pi * 3 + gi]))
            consts[x] = (delta_packed, MD[x][b] - MD[x][q],
                         per[0][0], per[0][1], per[0][2],
                         per[1][0], per[1][1], per[1][2],
                         per[2][0], per[2][1], per[2][2],
                         per[3][0], per[3][1], per[3][2])
        lst.append((q, 4 * q, (1 << (4 * q)) | (1 << (4 * b)), consts))
    # Indexed by previous blank cell (16 = none) so the move straight
    # back is never generated.
    MOVES.append(tuple(
        tuple(entry for entry in lst if entry[0] != prev)
        for prev in range(17)))



def solve(board):
    pos = [0] * 16
    state = 0
    for p, t in enumerate(board):
        pos[t] = p
        state |= t << (4 * p)
    blank = pos[0]
    manh = 0
    for t in range(1, 16):
        manh += MD[t][pos[t]]
    packed = 0
    exc = [0, 0, 0, 0]
    for ri, (pi, transposed, tile_slot) in enumerate(READINGS):
        total = 0
        for gi, group in enumerate(PARTITIONS[pi]):
            idx = 0
            for i, t in enumerate(group):
                tt = TRANSP_TILE[t] if transposed else t
                pp = TRANSP[pos[tt]] if transposed else pos[tt]
                idx += pp << (4 * i)
            packed |= idx << (32 * (ri * 3 + gi))
            total += TABLES[pi * 3 + gi][idx]
        exc[ri] = total
    h = manh + 2 * max(exc)
    # Buckets by f, each a list of stacks by h; smallest h (deepest node)
    # in the smallest f is opened first.
    buckets = [None] * 512
    min_h = [999] * 512
    root_bucket = [[] for _ in range(160)]
    root_bucket[h].append((state, blank, 16, 0, manh, packed,
                           exc[0], exc[1], exc[2], exc[3]))
    buckets[h] = root_bucket
    min_h[h] = h
    best = {state: 0}
    best_get = best.get
    moves = MOVES
    cur_f = h
    while True:
        while True:
            bucket = buckets[cur_f]
            if bucket is not None:
                mh = min_h[cur_f]
                while mh < 160 and not bucket[mh]:
                    mh += 1
                min_h[cur_f] = mh
                if mh < 160:
                    break
            cur_f += 1
        state, blank, prev, g, manh, packed, e0, e1, e2, e3 = \
            bucket[mh].pop()
        if best_get(state, 999) < g:
            continue
        if state == GOAL:
            return g
        idxs = UNPACK12(packed.to_bytes(48, 'little'))
        ng = g + 1
        for q, shift_q, xor_factor, consts in moves[blank][prev]:
            tile = (state >> shift_q) & 15
            ns = state ^ tile * xor_factor
            if best_get(ns, 999) <= ng:
                continue
            (delta_packed, manh_delta,
             s0, d0, o0, s1, d1, o1, s2, d2, o2, s3, d3, o3) = consts[tile]
            i0 = idxs[s0]
            ne0 = e0 - o0[i0] + o0[i0 + d0]
            i1 = idxs[s1]
            ne1 = e1 - o1[i1] + o1[i1 + d1]
            i2 = idxs[s2]
            ne2 = e2 - o2[i2] + o2[i2 + d2]
            i3 = idxs[s3]
            ne3 = e3 - o3[i3] + o3[i3 + d3]
            nmanh = manh + manh_delta
            emax = ne0
            if ne1 > emax:
                emax = ne1
            if ne2 > emax:
                emax = ne2
            if ne3 > emax:
                emax = ne3
            nh = nmanh + 2 * emax
            f = ng + nh
            best[ns] = ng
            bucket_f = buckets[f]
            if bucket_f is None:
                bucket_f = [[] for _ in range(160)]
                buckets[f] = bucket_f
            bucket_f[nh].append((ns, q, blank, ng, nmanh,
                                 packed + delta_packed,
                                 ne0, ne1, ne2, ne3))
            if nh < min_h[f]:
                min_h[f] = nh
            if f < cur_f:
                cur_f = f


def main():
    if os.path.isdir("/input"):
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
        names.sort()
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        nums = list(map(int, data.split()))
        answers = [str(solve(nums[i:i + 16]))
                   for i in range(0, len(nums), 16)]
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "w") as fh:
            fh.write("\n".join(answers) + "\n")
    else:
        nums = list(map(int, sys.stdin.buffer.read().split()))
        answers = [str(solve(nums[i:i + 16]))
                   for i in range(0, len(nums), 16)]
        sys.stdout.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
