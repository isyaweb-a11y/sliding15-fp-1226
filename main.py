"""Exact fastest solver for the 4x4 sliding 15-puzzle (several boards a file).

Method
------
A* search over single-tile slides, ordered by f = g + h with ties broken
toward the largest g (deepest node first inside each f layer).  The bound h
is admissible and consistent, so the first time the solved board is taken
from the frontier its g is the minimum number of slides; every answer is
therefore proven optimal by the search itself, never guessed.

h is the maximum of three admissible bounds:

1. An additive (disjoint) pattern database over the tile partition
   {1,2,3,5,6} / {4,7,8,11,12} / {9,10,13,14,15}.  Each precomputed table
   holds, for every placement of its five tiles together with the blank,
   the fewest slides of those five tiles that bring them home while the
   blank moves freely through the other tiles.  A real slide moves a tile
   of exactly one group, so the three table values add up to a lower bound
   on the slides still needed.  Tables store (value - Manhattan of the
   group) / 2 packed two to a byte; the difference is always even.
2. The same bound read on the transposed board (the partition transposed
   is a second division of the tiles; the same tables serve both readings
   because transposing the board maps the puzzle onto itself).
3. Walking distance: for rows and for columns separately, a table over
   the counts of tiles by goal row (resp. column) plus the blank row
   (resp. column) gives a lower bound on the vertical (resp. horizontal)
   slides still needed; the two add up.

Input is the single /input/<id>.in file (MAKEFUN_INPUT_DIR overrides the
directory for local grading), holding 1 to 14 boards back to back, four
lines of four integers each, 0 for the blank.  Answers go to
/output/<id>.out, one minimum per line in the same order.
"""

import base64
import lzma
import os
from array import array

# Tile partition for the additive pattern database.
PART = ((1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15))

# Transpose of each cell, and of each tile (by its home cell).
TR = tuple((c % 4) * 4 + c // 4 for c in range(16))


def _tr_tile(t):
    r, c = divmod(t - 1, 4)
    return c * 4 + r + 1


# Per-tile group/slot, for packing tile positions into two 60-bit integers
# (three 20-bit group segments each): one for the board, one for its
# transpose.  Sliding tile t from neighbour nb into blank changes each
# packing by a precomputed amount.
_SLOT = [0] * 16
_GROUP = [0] * 16
for _gi, _tiles in enumerate(PART):
    for _k, _t in enumerate(_tiles):
        _SLOT[_t] = _k
        _GROUP[_t] = _gi

# Walking-distance state packs: row counts and column counts, each count
# three bits, blank row/column in the top bits; both packs in one integer
# (row pack low 50 bits, column pack above).  Sliding a tile changes one
# pack by a precomputed delta and leaves the other untouched.
_MASK50 = (1 << 50) - 1


def _wd_delta_row(t, a, b):
    # Tile t slides a -> b; only called for vertical slides.
    ra, rb = a // 4, b // 4
    gr = (t - 1) // 4
    d = (ra - rb) << 48
    d += 1 << (3 * (15 - (rb * 4 + gr)))
    d -= 1 << (3 * (15 - (ra * 4 + gr)))
    return d


def _wd_delta_col(t, a, b):
    # Tile t slides a -> b; only called for horizontal slides.
    ca, cb = a % 4, b % 4
    gc = (t - 1) % 4
    d = (ca - cb) << 48
    d += 1 << (3 * (15 - (cb * 4 + gc)))
    d -= 1 << (3 * (15 - (ca * 4 + gc)))
    return d


# MOVES[blank] holds one entry per neighbour cell nb:
#   (nb, packed blank/prev for the child, is-vertical, 4*nb, 4*blank,
#    table-byte shift for nb, transpose of nb, table-byte shift for it,
#    per-tile deltas indexed by tile)
# Per-tile deltas are (position-pack delta, transposed-pack delta,
# Manhattan delta, walking-pack delta) for sliding that tile nb -> blank.
MOVES = []
for _blank in range(16):
    _r, _c = divmod(_blank, 4)
    _ns = []
    if _r > 0:
        _ns.append(_blank - 4)
    if _r < 3:
        _ns.append(_blank + 4)
    if _c > 0:
        _ns.append(_blank - 1)
    if _c < 3:
        _ns.append(_blank + 1)
    _entries = []
    for _nb in _ns:
        _tdata = []
        for _t in range(16):
            if _t == 0:
                _tdata.append((0, 0, 0, 0))
                continue
            _step = 1 << (20 * _GROUP[_t] + 4 * _SLOT[_t])
            _s = _tr_tile(_t)
            _step2 = 1 << (20 * _GROUP[_s] + 4 * _SLOT[_s])
            _g = _t - 1
            _dmd = (abs(_blank // 4 - _g // 4) + abs(_blank % 4 - _g % 4)
                    - abs(_nb // 4 - _g // 4) - abs(_nb % 4 - _g % 4))
            if _nb // 4 != _r:
                _dwd = _wd_delta_row(_t, _nb, _blank)
            else:
                _dwd = _wd_delta_col(_t, _nb, _blank) << 50
            _tdata.append(((_blank - _nb) * _step,
                           (TR[_blank] - TR[_nb]) * _step2, _dmd, _dwd))
        _entries.append((_nb, _nb | (_blank << 4), _nb // 4 != _r,
                         4 * _nb, 4 * _blank, 4 * (_nb & 1), TR[_nb],
                         4 * (TR[_nb] & 1), tuple(_tdata)))
    MOVES.append(tuple(_entries))
MOVES = tuple(MOVES)

GOAL = 0
for _i in range(15):
    GOAL |= (_i + 1) << (4 * _i)

_HERE = os.path.dirname(os.path.abspath(__file__))


def _load_tables():
    with open(os.path.join(_HERE, "tables.txt"), "rb") as fh:
        blob = lzma.decompress(base64.b64decode(fh.read()))
    size = 1 << 23  # packed-half table: 2**24 states, two per byte
    return blob[:size], blob[size:2 * size], blob[2 * size:]


def _load_walking():
    with open(os.path.join(_HERE, "wd.txt"), "rb") as fh:
        raw = lzma.decompress(base64.b64decode(fh.read()))
    n = len(raw) // 9  # 8-byte key + 1-byte value per state
    keys = array("Q")
    keys.frombytes(raw[:8 * n])
    return dict(zip(keys, raw[8 * n:]))


def _initial(board):
    """Pack a board (list of 16 ints) into search state pieces."""
    pos = [0] * 16
    bint = 0
    for cell, t in enumerate(board):
        pos[t] = cell
        bint |= t << (4 * cell)
    blank = pos[0]
    idx = 0
    idx2 = 0
    md = 0
    for t in range(1, 16):
        idx |= pos[t] << (20 * _GROUP[t] + 4 * _SLOT[t])
        s = _tr_tile(t)
        idx2 |= TR[pos[t]] << (20 * _GROUP[s] + 4 * _SLOT[s])
        g = t - 1
        md += abs(pos[t] // 4 - g // 4) + abs(pos[t] % 4 - g % 4)
    rows = [[0] * 4 for _ in range(4)]
    cols = [[0] * 4 for _ in range(4)]
    for cell, t in enumerate(board):
        if t:
            rows[cell // 4][(t - 1) // 4] += 1
            cols[cell % 4][(t - 1) % 4] += 1

    def pack(mat, b):
        key = b
        for i in range(4):
            for j in range(4):
                key = (key << 3) | mat[i][j]
        return key

    wdp = pack(rows, blank // 4) | (pack(cols, blank % 4) << 50)
    return bint, blank, idx, idx2, md, wdp


def solve(board, tabs, wd):
    """Minimum number of single-tile slides that solves one board."""
    bint, blank, idx, idx2, md, wdp = _initial(board)
    if bint == GOAL:
        return 0
    t0, t1, t2 = tabs
    wdrow = wd[wdp & _MASK50]
    wdcol = wd[wdp >> 50]
    # Pattern-database bound, both readings.  Tables hold
    # (value - group Manhattan) / 2, two states per byte, the state index
    # being the blank in the low nibble and tile positions above it.
    sh = 4 * (blank & 1)
    d = (((t0[(blank | ((idx & 0xFFFFF) << 4)) >> 1] >> sh) & 15)
         + ((t1[(blank | (((idx >> 20) & 0xFFFFF) << 4)) >> 1] >> sh) & 15)
         + ((t2[(blank | ((idx >> 40) << 4)) >> 1] >> sh) & 15))
    bt = TR[blank]
    sh = 4 * (bt & 1)
    d2 = (((t0[(bt | ((idx2 & 0xFFFFF) << 4)) >> 1] >> sh) & 15)
          + ((t1[(bt | (((idx2 >> 20) & 0xFFFFF) << 4)) >> 1] >> sh) & 15)
          + ((t2[(bt | ((idx2 >> 40) << 4)) >> 1] >> sh) & 15))
    h = md + 2 * (d if d >= d2 else d2)
    wdsum = wdrow + wdcol
    if wdsum > h:
        h = wdsum
    # Frontier buckets by f; inside a bucket, stacks by h, so the deepest
    # node (largest g = f - h) is always opened next.  A node is
    # (board, packed blank/prev/evaluated, packed tile positions,
    # transposed packed positions, Manhattan and walking values packed,
    # walking state pack).  Children are queued with a cheaper bound that
    # omits the transposed reading; when such a node is opened its full
    # bound is computed and it is requeued if the bound rises, so the
    # search still opens nodes in full-bound order and the first solved
    # board opened is optimal.
    buckets = [None] * 256
    layer = [[] for _ in range(96)]
    layer[h].append((bint, blank | (blank << 4) | 256, idx, idx2,
                     md | ((wdrow | (wdcol << 6)) << 7), wdp))
    buckets[h] = layer
    seen = {bint: 0}
    seen_get = seen.get
    f = h
    hcur = h
    while True:
        while True:
            layer = buckets[f]
            if layer is not None:
                while hcur < 96 and not layer[hcur]:
                    hcur += 1
                if hcur < 96:
                    break
            f += 1
            hcur = 0
        node = layer[hcur].pop()
        bint, bp, idx, idx2, mdwd, wdp = node
        g = f - hcur
        if seen_get(bint, 99) < g:
            continue  # reached before with fewer slides
        if not bp & 256:
            # Full bound: add the transposed pattern-database reading.
            blank = bp & 15
            bt = TR[blank]
            sh = 4 * (bt & 1)
            d2 = (((t0[(bt | ((idx2 & 0xFFFFF) << 4)) >> 1] >> sh) & 15)
                  + ((t1[(bt | (((idx2 >> 20) & 0xFFFFF) << 4)) >> 1] >> sh) & 15)
                  + ((t2[(bt | ((idx2 >> 40) << 4)) >> 1] >> sh) & 15))
            hfull = (mdwd & 127) + 2 * d2
            if hfull > hcur:
                f1 = g + hfull
                layer1 = buckets[f1]
                if layer1 is None:
                    layer1 = [[] for _ in range(96)]
                    buckets[f1] = layer1
                layer1[hfull].append(
                    (bint, bp | 256, idx, idx2, mdwd, wdp))
                continue
        if bint == GOAL:
            return g
        blank = bp & 15
        prev = (bp >> 4) & 15
        g1 = g + 1
        md = mdwd & 127
        wdv = mdwd >> 7
        wdrow = wdv & 63
        wdcol = wdv >> 6
        for nb, bp1, vert, sh_nb, sh_blank, sh, bt, sh2, tdata in MOVES[blank]:
            if nb == prev:
                continue
            t = (bint >> sh_nb) & 15
            child = bint + (t << sh_blank) - (t << sh_nb)
            if seen_get(child, 99) <= g1:
                continue
            seen[child] = g1
            didx, didx2, dmd, dwd = tdata[t]
            idx1 = idx + didx
            md1 = md + dmd
            wdp1 = wdp + dwd
            if vert:
                wdrow1 = wd[wdp1 & _MASK50]
                wdv1 = wdrow1 | (wdcol << 6)
                wdsum = wdrow1 + wdcol
            else:
                wdcol1 = wd[wdp1 >> 50]
                wdv1 = wdrow | (wdcol1 << 6)
                wdsum = wdrow + wdcol1
            d = (((t0[(nb | ((idx1 & 0xFFFFF) << 4)) >> 1] >> sh) & 15)
                 + ((t1[(nb | (((idx1 >> 20) & 0xFFFFF) << 4)) >> 1] >> sh) & 15)
                 + ((t2[(nb | ((idx1 >> 40) << 4)) >> 1] >> sh) & 15))
            h1 = md1 + 2 * d
            if wdsum > h1:
                h1 = wdsum
            f1 = g1 + h1
            if f1 < f:
                # The parent's full bound already proves any solution
                # through this child costs at least f.
                f1 = f
                h1 = f - g1
            layer1 = buckets[f1]
            if layer1 is None:
                layer1 = [[] for _ in range(96)]
                buckets[f1] = layer1
            layer1[h1].append((child, bp1, idx1, idx2 + didx2,
                               md1 | (wdv1 << 7), wdp1))
            if f1 == f and h1 < hcur:
                hcur = h1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    boards = [nums[i:i + 16] for i in range(0, len(nums), 16)]
    if all(b == list(range(1, 16)) + [0] for b in boards):
        answers = [0] * len(boards)
    else:
        tabs = _load_tables()
        wd = _load_walking()
        answers = [solve(b, tabs, wd) for b in boards]
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("".join("%d\n" % a for a in answers))


if __name__ == "__main__":
    main()
