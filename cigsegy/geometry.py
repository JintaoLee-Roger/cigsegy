# Copyright (c) 2024 Jintao Li.
# Computational and Interpretation Group (CIG),
# University of Science and Technology of China (USTC).
# All rights reserved.
"""
Finds the inline and crossline numbers in the trace headers. Everything that
needs the shape of a file calls `scan` here, `inspect` tells what it sees.
"""

import warnings
from typing import List

import numpy as np

from .cpp._CXX_SEGY import Pysegy

# Where the number of the line and the number of the trace in the line can be.
# Crossline sorted files have them the other way around.
_ILINE_LOCS = [189, 5, 9, 221, 13, 17, 41, 21, 193]
_XLINE_LOCS = [193, 17, 21, 13, 45, 25]
_OFFSET_LOCS = [37, 25]
# Other places for the number of the trace in a line. They are used only when
# there is nothing else, and all lines have the same numbers
_LAST_XLINE_LOCS = [1, 37]
_STANDARD_LOCS = [(189, 193), (193, 189)]
# A grid with fewer traces than this is no volume
_MIN_FILL = 0.1


class _LineKeys:
    """Trace header values of a SEG-Y file, and the lines that they make up"""

    def __init__(self, segy):
        self.segy = segy
        self.tried = {}  # why a place was not taken: {(iline, xline): text}
        self.why = ''
        self.n = int(segy.ntrace)
        self.n = self._without_padding()

    def _without_padding(self):
        """The number of traces without those at the end that are empty"""
        locs = [5, 9, 21, 181, 185, 189, 193, 221]

        def empty(i):
            idx = np.array([i], dtype=np.int32)
            return not np.any(self.segy.get_trace_keys(locs, [4] * len(locs), idx))

        n = self.n
        if (n < 4 or not empty(n - 1) or not empty(n - 2) or empty(0)
                or empty(n // 2)):
            return n
        low, high, step = n // 2, n - 2, 1  # low has values, high is empty
        while high - step > low and empty(high - step):
            high, step = high - step, step * 2
        low = max(low, high - step)
        while high - low > 1:
            mid = (low + high) // 2
            low, high = (low, mid) if empty(mid) else (mid, high)
        return high

    def __call__(self, loc, idx):
        idx = np.atleast_1d(np.asarray(idx, dtype=np.int32))
        keys = self.segy.get_trace_keys([int(loc)], [4], idx)
        return np.asarray(keys, dtype=np.int64).reshape(-1)

    def one(self, loc, it):
        return int(self.segy.keyi4(int(it), int(loc)))

    def line_end(self, loc, it):
        """
        The first trace after `it` that is in another line: it jumps ahead with
        growing steps, then looks between the last two
        """
        value, last = self.one(loc, it), self.n - 1

        def same(i):  # one damaged header does not end a line
            return (self.one(loc, i) == value
                    or (i < last and self.one(loc, i + 1) == value))

        low, step = it, 32
        while True:
            high = min(low + step, last)
            if not same(high):
                break
            if high == last:
                return self.n
            low, step = high, step * 4
        while high - low > 1:
            mid = (low + high) // 2
            low, high = (mid, high) if same(mid) else (low, mid)
        return high + 1 if self.one(loc, low) != value else high

    def samples(self, loc, count=12):
        """
        Traces spread over the file and their values. Values that no neighbor
        has are left out, unless it is so everywhere: they can be damaged
        """
        idx = np.unique(np.linspace(0, self.n - 1, count).astype(np.int64))
        near = [self(loc, np.clip(idx + d, 0, self.n - 1)) for d in (-1, 0, 1)]
        shared = (((near[0] == near[1]) & (idx > 0)) |
                  ((near[2] == near[1]) & (idx < self.n - 1)))
        # the first and the last trace: take the next one instead
        for i, d in ((0, 1), (-1, -1)):
            if not shared[i] and self.n > 2:
                v = self(loc, [idx[i] + d, idx[i] + 2 * d])
                if v[0] == v[1]:
                    near[1][i], shared[i] = v[0], True
        if shared.mean() > 0.5:
            idx, near[1] = idx[shared], near[1][shared]
        return idx, near[1]


def _eval_step(parts):
    """
    The step of a number that goes up or down in each of the parts. Single
    wrong values are ignored, and gaps are allowed.
    """
    dif = np.concatenate([np.diff(p) for p in parts]) if parts else np.empty(0)
    dif = dif[dif != 0].astype(np.int64)
    if dif.size == 0:
        return 0
    size, count = np.unique(np.abs(dif), return_counts=True)
    step = int(size[np.argmax(count)])
    # lines need not begin at the same number
    rest, count = np.unique(np.concatenate(parts) % step, return_counts=True)
    rest = rest[count >= max(2, 0.02 * count.sum())]
    if rest.size > 1:
        step = int(np.gcd.reduce(np.r_[step, np.diff(rest)]))
    return step if (dif > 0).sum() * 2 >= dif.size else -step


def _is_ordered(parts, step, strict=False):
    """Whether the number goes in the direction of step in nearly all parts"""
    good = total = 0
    for p in parts:
        dif = np.diff(p)
        if not strict:
            dif = dif[dif != 0]
        # each line may have its own direction
        good += max((dif > 0).sum(), (dif < 0).sum()) if not strict else (
            dif * step > 0).sum()
        total += dif.size
    return total > 0 and good >= 0.9 * total


def _is_within(parts):
    """
    Whether the numbers in the middle of the lines are between those at their
    ends. It is not so when they begin again within a line, for each cable
    """
    good = total = 0
    for head, rest in parts:
        low, high = sorted((np.median(head[:3]), np.median(rest[-3:])))
        good += ((rest >= low - 3) & (rest <= high + 3)).sum()
        total += rest.size
    return good >= 0.8 * total


def _value_range(parts, step):
    """The range of the numbers without those that are far from all others"""
    values = np.unique(np.concatenate(parts))
    if values.size > 4:
        low, high = np.percentile(np.concatenate(parts), [10, 90])
        margin = max(high - low, 10 * abs(step))
        values = values[(values >= low - margin) & (values <= high + margin)]
    return int(values[0]), int(values[-1])


def _is_line_number(values):
    """Whether they can be line numbers, and not the bits of a float"""
    values = np.asarray(values)
    return np.all(np.abs(values) < 1e8) or not np.any(values % 65536)


def _two_bytes(lines, loc, step, values):
    """
    Some files have the number in the first 2 of the 4 bytes. If there is
    nothing in the 2 bytes before them, begin there: then it has its true value
    """
    if step == 0 or step % 65536 or loc < 3 or np.any(values % 65536):
        return loc, step
    idx = np.unique(np.linspace(0, lines.n - 1, 50).astype(np.int64))
    if np.array_equal(lines(loc - 2, idx) * 65536, lines(loc, idx)):
        return loc - 2, step // 65536
    return loc, step


def _find_lines(lines, loc, given=False):
    """
    See whether the traces are sorted by the number at loc. Returns the first
    and the last number, the step, and some lines as (begin, end)
    """
    idx, values = lines.samples(loc)
    first, last = int(values[0]), int(values[-1])
    lines.why = ('the same number everywhere' if (values == first).all() else
                 'the numbers go up and down, the traces are not sorted by them')
    if first == last:
        return None
    if not given and not _is_line_number([first, last]):
        lines.why = 'no line numbers'
        return None
    sign = 1 if last > first else -1
    inside = (values - first) * sign
    if not given and ((inside < 0) | (inside > (last - first) * sign)).any():
        return None
    if not given and (np.diff(values) * sign < 0).any():
        return None

    # complete lines: at the beginning, and two after 1/3 and 2/3
    runs, seen = [], {first, last}
    for start in (0, lines.n // 3, lines.n // 3 * 2):
        begin = 0
        if start:
            begin = lines.line_end(loc, start)
        for _ in range(2):
            if begin >= lines.n or any(begin == r[0] for r in runs):
                break
            end = lines.line_end(loc, begin)
            runs.append((begin, end))
            begin = end
    if not runs:
        return None
    middle = np.array([lines.one(loc, (b + e - 1) // 2) for b, e in runs])
    good = ((middle - first) * sign >= 0) & ((last - middle) * sign >= 0)
    if good.mean() < 0.5:
        return None
    seen = np.unique(np.r_[values, middle[good]])
    step = int(np.gcd.reduce(np.diff(seen))) * sign
    return dict(first=first, last=last, step=step, runs=runs, values=seen,
                size=(last - first) // step + 1)


def _parts_of(lines, loc, run):
    """Values at the beginning (contiguous) and all over a line"""
    begin, end = run
    head = lines(loc, np.arange(begin, min(end, begin + 200)))
    if end - begin <= 200:
        return head, head
    rest = np.unique(np.r_[np.linspace(begin, end - 1, 50).astype(np.int64),
                           np.arange(max(begin, end - 50), end)])
    return head, lines(loc, rest)


def _find_traces(lines, line, xline, offsets, given=False):
    """See whether the number at xline is the number of the trace in a line"""
    parts = [_parts_of(lines, xline, run) for run in line['runs']]
    both = [p for part in parts for p in part]
    step = _eval_step(both)
    lines.why = 'the same number in the whole line'
    if step == 0:
        return None
    if not given:
        if not (_is_ordered(both, step) and _is_within(parts)):
            lines.why = 'the numbers are not in order within a line'
            return None
        # all the same but for the first trace: not a number of the trace
        if np.median([np.unique(np.concatenate(p)).size
                      for p in parts]) < 3 < lines.n / line['size']:
            return None
    low, high = _value_range(both, step)
    size = (high - low) // abs(step) + 1
    if not given and (size > 100000 or not _is_line_number([low, high])):
        lines.why = 'no trace numbers'
        return None

    out = dict(xline=xline, xstep=step, is4d=False, ostep=1, offset=offsets[0],
               nx=size, no=1,
               fill=lines.n / (line['size'] * size), values=np.r_[low, high])

    # several traces at the same position?
    heads = [part[0] for part in parts]
    changes = [np.flatnonzero(np.diff(h)) + 1 for h in heads]
    count = sum(len(h) for h in heads)
    if count / sum(len(c) + 1 for c in changes) < 1.5 or count < 4:
        if out['fill'] > 1.2:  # the numbers begin again within a line
            out['is4d'] = None
        return out
    out['is4d'] = None
    for offset in offsets:
        groups = []
        for run, c in zip(line['runs'], changes):
            begin, end = run
            values = lines(offset, np.arange(begin, min(end, begin + 200)))
            groups += [g for g in np.split(values, c) if len(g) > 1]
        ostep = _eval_step(groups)
        if ostep == 0 or not _is_ordered(groups, ostep, strict=True):
            continue
        low, high = _value_range(groups, ostep)
        size = (high - low) // abs(ostep) + 1
        if np.mean([len(g) for g in groups]) < 0.1 * size and not given:
            continue
        out.update(is4d=True, ostep=ostep, offset=offset, no=size,
                   fill=out['fill'] / size)
        break
    return out


def _neighbors_overlap(lines, line, xline):
    """
    In a 2D line numbers go on from group to group. In a volume they begin
    again in each line
    """
    ranges = [
        np.sort(lines(xline, [b, (b + e - 1) // 2, e - 1]))
        for b, e in line['runs']
    ]
    both = [(a[0] <= b[2] and b[0] <= a[2])
            for a, b, r, s in zip(ranges, ranges[1:], line['runs'],
                                  line['runs'][1:]) if r[1] == s[0]]
    return not both or np.mean(both) >= 0.5


def _find_full_grid(lines, ilines, given, offsets):
    """Such as shot gathers, with the same channels in each shot"""
    for i in ilines:
        line = _find_lines(lines, i, given)
        if line is None:
            continue
        runs = line['runs']
        size = runs[0][1] - runs[0][0]
        if size < 10 or size * line['size'] != lines.n or any(
                e - b != size for b, e in runs):
            continue
        for x in _LAST_XLINE_LOCS:
            g = _find_traces(lines, line, x, offsets)
            if g is None or g['is4d'] is not False or g['fill'] != 1:
                continue
            ends = np.array([lines(x, [b, e - 1]) for b, e in runs])
            if (ends == ends[0]).all():
                g.update(iline=i, istep=line['step'], line=line, loc=(i, x))
                return g
    return None


class NoGrid(RuntimeError):
    """There is no regular grid at these places"""


def _find_grid(lines, iline=None, xline=None, offset=None):
    ilines = _ILINE_LOCS if iline is None else [int(iline)]
    xlines = _XLINE_LOCS if xline is None else [int(xline)]
    offsets = _OFFSET_LOCS if offset is None else [int(offset)]

    best = None
    for i in ilines:
        given = iline is not None
        if lines.n < 4 and not given:
            lines.tried[(None, None)] = f'only {lines.n} traces'
            break
        line = _find_lines(lines, i, given)
        if line is None:
            lines.tried[(i, None)] = lines.why
            continue
        candidates = xlines
        if xline is None and i == 193:
            candidates = [189]
        elif xline is None and i == 21:
            candidates = [25]
        found = []
        for x in candidates:
            standard = (i, x) in _STANDARD_LOCS
            if x == i:
                continue
            # lines have more than a few traces: else it is something else
            if not given and lines.n / line['size'] < (2 if standard else 10):
                lines.tried[(i, None)] = 'only a few traces have the same number'
                continue
            g = _find_traces(lines, line, x, offsets, xline is not None)
            if g is None:
                lines.tried[(i, x)] = lines.why
                continue
            g.update(iline=i, istep=line['step'], line=line, loc=(i, x))
            both = given and xline is not None
            sure = both or (standard and (g['is4d'] is not False
                                          or g['fill'] >= _MIN_FILL))
            # a volume that is nearly empty is something else, too
            if not (sure or standard or xline is not None) and (
                    g['is4d'] is None or g['fill'] < 0.02
                    or not _neighbors_overlap(lines, line, x)):
                lines.tried[(i, x)] = 'the numbers do not begin again in each line'
                continue
            if g['fill'] < _MIN_FILL and g['is4d'] is False:
                lines.tried[(i, x)] = f"only {g['fill']:.1%} of the grid has a trace"
            found.append(g)
            if sure:
                best = g
                break
            if g['fill'] >= 0.5:
                break
        if best is not None and best in found:
            break
        if found:
            g = max(found, key=lambda g: g['fill'])
            if best is None or g['fill'] > best['fill']:
                best = g
            if best['fill'] >= 0.3:
                break

    if xline is None and (best is None or best['fill'] < _MIN_FILL):
        full = _find_full_grid(lines, ilines, iline is not None, offsets)
        best = full or best
    if best is None:
        raise NoGrid(_tried_text(lines))
    lines.tried.pop(best['loc'], None)
    if iline is None:
        best['iline'], best['istep'] = _two_bytes(
            lines, best['iline'], best['istep'], best['line']['values'])
    if xline is None:
        best['xline'], best['xstep'] = _two_bytes(
            lines, best['xline'], best['xstep'], best['values'])
    best['shape'] = tuple(
        int(n) for n in ([best['line']['size'], best['nx']] +
                         ([best['no']] if best['is4d'] else []) +
                         [lines.segy.nt]))
    return best


def _tried_text(lines):
    """Such as `9/21: the same number everywhere`, same reasons together"""
    reasons = {}
    for (i, x), why in lines.tried.items():
        if i is not None:
            why = f"{i if x is None else f'{i}/{x}'}|{why}"
        place, _, why = why.rpartition('|')
        reasons.setdefault(why, []).append(place)
    return '; '.join((f"{', '.join(p)}: " if p[0] else '') + why
                     for why, p in reasons.items())


def _what_is_it(lines, grid):
    """'volume', 'prestack' or 'empty', and the reason"""
    if grid['is4d']:
        return 'prestack', (f"several traces at the same place, with the offset "
                            f"at {grid['offset']}")
    if grid['is4d'] is None:
        return 'prestack', 'several traces at the same place, without a regular offset'
    if grid['fill'] < _MIN_FILL:
        return 'empty', f"{100 - 100 * grid['fill']:.0f}% of the grid has no trace"
    # one trace for each channel of a shot, or for each trace of a CDP
    if grid['loc'][1] in (13, 25, 1, 37):
        begin, end = grid['line']['runs'][0]
        offsets = lines(37, np.arange(begin, min(end, begin + 200)))
        if np.unique(offsets).size > 2:
            return 'prestack', 'gathers, the offset is different from trace to trace'
    return 'volume', ''


# (inline, crossline) of volumes whose traces may be in any order
_UNSORTED_LOCS = [(189, 193), (9, 21), (5, 17), (221, 21), (9, 17), (17, 21)]


def _find_unsorted(lines, iline=None, xline=None):
    """
    Numbers that make up a volume, whatever the order of the traces is, from
    some traces all over the file. Returns None if there are none
    """
    pairs = _UNSORTED_LOCS
    if iline is not None and xline is not None:
        pairs = [(int(iline), int(xline))]
    elif iline is not None:
        pairs = [(int(iline), x) for x in _XLINE_LOCS if x != iline]
    elif xline is not None:
        pairs = [(i, int(xline)) for i in _ILINE_LOCS if i != xline]

    idx = np.arange(lines.n)
    if lines.n > 5000:
        begin = np.linspace(0, lines.n - 64, 60).astype(np.int64)
        idx = (begin[:, None] + np.arange(64)).ravel()
    read, folded = {}, None
    for pair in pairs:
        size, values = [], []
        for loc in pair:
            if loc not in read:
                read[loc] = lines(loc, idx)
            v = read[loc]
            values.append(v)
            if np.unique(v).size < 2 or not _is_line_number(v):
                break
            low, high = _value_range([v], 1)
            steps = np.diff(np.unique(v[(v >= low) & (v <= high)]))
            if steps.size == 0:
                break
            size.append((high - low) // int(np.gcd.reduce(steps)) + 1)
        if len(size) < 2 or max(size) > 100000:
            continue
        fill = lines.n / (size[0] * size[1])
        found = dict(iline=pair[0], xline=pair[1], fill=fill, shape=(
            int(size[0]), int(size[1]), int(lines.segy.nt)))
        same = 1 - len(set(zip(*map(np.ndarray.tolist, values)))) / idx.size
        if _MIN_FILL <= fill < 1.3 and same < 0.1:
            return found
        if folded is None and fill >= 1.3:
            folded = found
        if fill < _MIN_FILL and same < 0.1:
            lines.tried[pair] = (f"a volume of about {found['shape']} in any order, "
                                 f"only {fill:.1%} of it has a trace")
    return folded if iline is not None or xline is not None else None


_NAMES = ('iline', 'xline', 'offset', 'istep', 'xstep', 'ostep', 'xloc', 'yloc')


def read_keylocs(keylocs=None, **given):
    """All names with what is given in keylocs, a dict or a list, or by name"""
    out = {name: given.get(name) for name in _NAMES}
    if keylocs is None:
        return out
    if not isinstance(keylocs, dict):
        keylocs = list(np.atleast_1d(keylocs).tolist()) if isinstance(
            keylocs, np.ndarray) else list(keylocs)
        if len(keylocs) > len(_NAMES):
            raise ValueError(f"keylocs has at most {len(_NAMES)} items: {', '.join(_NAMES)}")
        keylocs = dict(zip(_NAMES, keylocs))
    for name, value in keylocs.items():
        if name not in _NAMES:
            raise ValueError(f"keylocs has no {name!r}, the names are {', '.join(_NAMES)}")
        if value is None:
            continue
        if out[name] is not None and out[name] != value:
            raise ValueError(f"{name} is given twice: {out[name]} and {value}")
        out[name] = value
    return out


def _unsorted_hint(lines, iline=None, xline=None):
    found = _find_unsorted(lines, iline, xline)
    if found is None or found['fill'] >= 1.3:
        return ''
    return (f" The numbers at {found['iline']}/{found['xline']} are those of a "
            f"volume of about {found['shape']}, but the traces are not sorted "
            f"by them: pass keylocs=dict(iline={found['iline']}, "
            f"xline={found['xline']}), as_unsorted=True to SegyNP.")


def _locate(lines, given):
    """The grid with the steps that are given, and what to warn about"""
    grid = _find_grid(lines, given['iline'], given['xline'], given['offset'])
    told = []
    for name in ('istep', 'xstep', 'ostep'):
        if given[name] is None or (name == 'ostep' and not grid['is4d']):
            continue
        if given[name] != grid[name]:
            told.append(f"You set {name}={given[name]}, but the numbers in the "
                        f"file have a step of {grid[name]}")
        grid[name] = int(given[name])
    if (grid['iline'], grid['xline']) == (193, 189) and given['iline'] is None:
        told.append("This file is sorted by crossline: the first dimension "
                    "is the crossline, the second one is the inline.")
    xloc, yloc = given['xloc'], given['yloc']
    if xloc is None or yloc is None:
        xloc, yloc = _guess_xy_locations(lines.segy)
    grid.update(xloc=xloc, yloc=yloc)
    return grid, told


_ONE_OF_THEM = ("There are several traces at the same inline/crossline, only "
                "one of them is in the volume.")


def guess(segy_name: str,
          iline=None,
          xline=None,
          offset=None,
          istep=None,
          xstep=None,
          ostep=None,
          xloc=None,
          yloc=None) -> List:
    """
    guess the locations and steps of inline and crossline

    It reads the headers of a few lines only. What is given is used as it is.
    """
    segy = segy_name if isinstance(segy_name, Pysegy) else Pysegy(str(segy_name))
    try:
        given = read_keylocs(iline=iline, xline=xline, offset=offset,
                             istep=istep, xstep=xstep, ostep=ostep,
                             xloc=xloc, yloc=yloc)
        grid, told = _locate(_LineKeys(segy), given)
        for text in told + ([_ONE_OF_THEM] if grid['is4d'] is None else []):
            warnings.warn(text)
        return (*(grid[name] for name in _NAMES), bool(grid['is4d']))
    finally:
        if segy is not segy_name:
            segy.close()


def scan(segy: Pysegy, keylocs=None, ndim: int = None, or_traces=False, **given):
    """
    Find the inline and crossline numbers and scan the lines.

    What is given is followed, or it is an error. If nothing is given and
    `or_traces` is True, only a poststack volume is scanned. Then all others,
    which are prestack data and files without such numbers, are left as single
    traces: it tells why and returns False.
    """
    given = read_keylocs(keylocs, **given)
    asked = ndim is not None or any(given[k] is not None for k in _NAMES[:3])
    traces = or_traces and not asked
    lines = _LineKeys(segy)
    try:
        grid, told = _locate(lines, given)
    except NoGrid as exc:
        hint = _unsorted_hint(lines, given['iline'], given['xline'])
        if traces:
            hint = hint or f" Trace header bytes tried: {_tried_text(lines) or exc}."
            warnings.warn(f"No inline and crossline numbers of a volume found, so it is "
                          f"opened as {segy.ntrace} traces.{hint}")
            return False
        raise RuntimeError(f"Cannot find the inline and crossline numbers of a regular "
                           f"volume. Trace header bytes tried: {_tried_text(lines)}.{hint}") from None

    kind, why = _what_is_it(lines, grid)
    place = f"{grid['iline']}/{grid['xline']}"
    if traces and kind != 'volume':
        n = 4 if grid['is4d'] else 3
        warnings.warn(
            f"This {'is prestack data' if kind == 'prestack' else 'is not a volume'} "
            f"(numbers at {place}: {why}), so it is opened as {segy.ntrace} traces. "
            f"Use `headers()` to choose among them, or pass ndim={n} for a regular "
            f"grid of about {grid['shape']}.")
        return False

    is4d = grid['is4d']
    want4d = ndim == 4 or (ndim is None and given['offset'] is not None)
    if ndim == 4 and is4d is False and given['offset'] is None:
        raise RuntimeError(f"No 4D grid: there is only one trace at each place "
                           f"(numbers at {place}), pass ndim=3")
    if want4d and is4d is None and given['ostep'] is None:
        raise RuntimeError(
            f"No 4D grid: there are {why} (numbers at {place}). Open it with "
            "ndim=2 and choose the traces with `headers()`, pass ndim=3 for one "
            "trace at each place, or pass keys= with the position of each trace.")
    if ndim is not None:
        if ndim == 3 and is4d:
            is4d = None
        else:
            is4d = is4d if ndim == 3 else True
    if is4d is None:
        told.append(_ONE_OF_THEM)
    for text in told:
        warnings.warn(text)

    segy.setLocations(int(grid['iline']), int(grid['xline']), int(grid['offset']))
    segy.setSteps(int(grid['istep']), int(grid['xstep']), int(grid['ostep']))
    segy.setXYLocations(int(grid['xloc']), int(grid['yloc']))
    segy.set_segy_type(4 if is4d else 3)
    try:
        segy.scan()
    except RuntimeError as exc:
        why = str(exc).replace('Error when scan this file. ', '').replace(
            ' Maybe this file is unsorted.', '').rstrip('.')
        hint = '' if given['istep'] or given['xstep'] else _unsorted_hint(
            lines, given['iline'], given['xline'])
        text = f"The traces do not make up a regular volume, numbers at {place}: {why}.{hint}"
        if traces:
            warnings.warn(f"{text} So it is opened as {segy.ntrace} traces.")
            return False
        raise RuntimeError(text) from exc
    return True


def find_unsorted(segy: Pysegy, given: dict):
    """The places of the numbers for `as_unsorted`: those given, or found"""
    if given['iline'] is not None and given['xline'] is not None:
        return given['iline'], given['xline']
    lines = _LineKeys(segy)
    found = _find_unsorted(lines, given['iline'], given['xline'])
    if found is None:
        tried = lines.tried.copy()
        try:  # sorted, but the user wants it this way
            found = _find_grid(lines, given['iline'], given['xline'], given['offset'])
        except NoGrid:
            lines.tried.update(tried)
            raise RuntimeError(
                "Cannot find the inline and crossline numbers, pass them such as "
                "keylocs=dict(iline=189, xline=193), or pass keys= with the "
                f"position of each trace. Trace header bytes tried: {_tried_text(lines)}") from None
    return found['iline'], found['xline']


class Layout:
    """
    What `inspect` found, print it to read it

    Attributes
    ----------
    kind : str
        'volume' (poststack), 'prestack', 'unsorted' (a volume whose traces are
        in another order) or 'traces' (no inline and crossline numbers)
    shape : tuple
        about the shape of the regular grid, or None
    keylocs : dict
        where the numbers are, with their steps, or None
    fill : float
        which part of the grid has a trace
    tried : str
        the places that were not taken, and why
    advice : str
        how to open it
    """

    def __init__(self, name, ntrace, nt):
        self.name, self.ntrace, self.nt = name, ntrace, nt
        self.kind, self.shape, self.keylocs, self.fill = 'traces', None, None, None
        self.tried = self.reason = self.advice = ''

    def __repr__(self):
        what = dict(volume='a poststack volume', prestack='prestack data',
                    unsorted='a volume, its traces are in another order',
                    traces='single traces')[self.kind]
        out = [f"{self.name}: {what}", f"  {self.ntrace} traces of {self.nt} samples"]
        if self.keylocs:
            k = self.keylocs
            steps = f", steps {k['istep']} and {k['xstep']}" if 'istep' in k else ''
            out.append(f"  inline at {k['iline']}, crossline at {k['xline']}{steps}")
            out.append(f"  grid of about {self.shape}, {min(self.fill, 1):.0%} of it has a trace")
        if self.reason:
            out.append(f"  {self.reason}")
        if self.tried:
            out.append("  not taken: " + self.tried.replace('; ', '\n             '))
        out.append("  open it with: " + self.advice.replace('\n', '\n                '))
        return '\n'.join(out)


def inspect(segy_name: str, keylocs=None) -> Layout:
    """
    Tell what a SEG-Y file is and how to open it, without reading all of it

    It looks at the trace headers of some lines. Print what it returns:

    >>> print(cigsegy.inspect('input.sgy'))

    Parameters
    ----------
    segy_name : str
        the input segy file
    keylocs : dict or list
        look at these places only, such as dict(iline=9, xline=21)

    Returns
    -------
    Layout
    """
    given = read_keylocs(keylocs)
    segy = segy_name if isinstance(segy_name, Pysegy) else Pysegy(str(segy_name))
    try:
        name = 'file' if segy is segy_name else repr(str(segy_name))
        out = Layout('SEG-Y file' if segy is segy_name else str(segy_name),
                     int(segy.ntrace), int(segy.nt))
        lines = _LineKeys(segy)
        grid = None
        try:
            grid, _ = _locate(lines, given)
        except NoGrid:
            found = _find_unsorted(lines, given['iline'], given['xline'])
        if grid is not None:
            kind, out.reason = _what_is_it(lines, grid)
            out.kind = 'traces' if kind == 'empty' else kind
            out.shape, out.fill = grid['shape'], float(grid['fill'])
            out.keylocs = {k: int(grid[k]) for k in _NAMES}
            extra = '' if keylocs is None else (
                f", keylocs=dict(iline={grid['iline']}, xline={grid['xline']})")
            if kind == 'volume':
                out.advice = f"SegyNP({name}{extra})"
            else:
                n = 4 if grid['is4d'] else 3
                out.advice = (f"SegyNP({name}, ndim=2), then choose traces with headers()\n"
                              f"SegyNP({name}{extra}, ndim={n}) for the regular grid" + (
                                  ", with one trace at each place" if grid['is4d'] is None else ''))
        elif found is not None and found['fill'] < 1.3:
            out.kind, out.shape, out.fill = 'unsorted', found['shape'], float(found['fill'])
            out.keylocs = dict(iline=int(found['iline']), xline=int(found['xline']))
            out.advice = (f"SegyNP({name}, keylocs=dict(iline={found['iline']}, "
                          f"xline={found['xline']}), as_unsorted=True)")
        else:
            out.advice = f"SegyNP({name}, ndim=2), then look at the numbers with headers()"
        out.tried = _tried_text(lines)
        return out
    finally:
        if segy is not segy_name:
            segy.close()


def _get_keys4(segy: Pysegy, keyloc, beg=-1, end=0):
    if beg < 0:
        beg = 0
        end = segy.ntrace
    if end < 0:
        end = segy.ntrace
    if end == 0:
        end = beg + 1

    if isinstance(keyloc, (int, np.integer)):
        keyloc = [keyloc]
    d = segy.get_trace_keys(keyloc, [4] * len(keyloc), beg, end).squeeze()
    if d.size == 1 and d.ndim == 0:
        return int(d)
    elif d.size == 1 and d.ndim == 1:
        return int(d[0])
    else:
        return d


def _guess_xy_locations(segy: Pysegy):
    # a few traces at four places: those of one gather can have the same position
    places = np.linspace(0, max(segy.ntrace - 25, 0), 4).astype(int)
    traces = np.unique((places[:, None] + np.arange(25)).clip(max=segy.ntrace - 1))
    xys = segy.get_trace_keys([181, 185, 73, 77], [4] * 4, traces.astype(np.int32))
    xys = np.asarray(xys, dtype=np.float64)  # squares can be large
    if xys.ndim == 1:
        xys = xys.reshape(1, -1)

    if len(np.unique(xys[:, 2])) == 1 and len(np.unique(xys[:, 3])) == 1:
        return 181, 185
    if len(np.unique(xys[:, 0])) == 1 and len(np.unique(xys[:, 1])) == 1:
        return 73, 77

    scalar = segy.keyi2(0, 71)
    if scalar < -1000 or scalar > 1000:
        scalar = 1
    scalar = 1 if scalar == 0 else scalar
    scalar = -1 / scalar if scalar < 0 else scalar
    xys = xys * scalar
    d1 = ((xys[-1, 0] - xys[0, 0])**2 + (xys[-1, 1] - xys[0, 1])**2)**0.5
    d2 = ((xys[-1, 2] - xys[0, 2])**2 + (xys[-1, 3] - xys[0, 3])**2)**0.5
    if d1 < 3 and d2 > 3:
        return 73, 77
    return 181, 185


