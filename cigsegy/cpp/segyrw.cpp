/*********************************************************************
** Copyright (c) 2024 Jintao Li.
** Computational and Interpretation Group (CIG),
** University of Science and Technology of China (USTC).
** All rights reserved.
*********************************************************************/

#include "segyrw.h"
#include "utils.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// #include <chrono>

namespace segy {

bool g_show_progress = true;

std::function<void()> g_check_signals_callback = []() {};
std::function<void(int, int)> g_progress_callback = default_progress_callback;

// modify header keys function, for cut, create_by_sharing_header
inline static void set_bkeyi2(char *bheader, size_t loc, int16_t val) {
  *reinterpret_cast<int16_t *>(bheader + loc - 1) = swap_endian<int16_t>(val);
}
inline static void set_keyi2(char *theader, size_t loc, int16_t val) {
  *reinterpret_cast<int16_t *>(theader + loc - 1) = swap_endian<int16_t>(val);
}
inline static void set_keyi4(char *theader, size_t loc, int32_t val) {
  *reinterpret_cast<int32_t *>(theader + loc - 1) = swap_endian<int32_t>(val);
}

inline static void sync_and_unmap(mio::mmap_sink &mmap,
                                  const std::string &file_name) {
  std::error_code error;
  mmap.sync(error);
  if (error) {
    mmap.unmap();
    throw std::runtime_error("failed to sync mmap output: " + file_name +
                             ", message: " + error.message());
  }
  mmap.unmap();
}

// Split traces [beg, end), sorted by a line number, into the traces of each
// line. It jumps from line to line, so it reads few headers. Single traces with
// damaged line numbers stay in the line in which they are.
template <typename Key>
std::vector<LineRun> SegyRW::split_runs(size_t beg, size_t end, int64_t step,
                                        const char *name, Key key) {
  size_t n = end - beg;
  int64_t first = key(beg), last = key(end - 1);
  if (n >= 3) { // the header of the first or of the last trace can be damaged
    auto alone = [&](int64_t v, int64_t nb, int64_t next, int64_t other,
                     int64_t dir) {
      int64_t gap = (nb - v) * dir, rest = (other - nb) * dir;
      return v != nb && nb == next && (gap < 0 || gap > MMAX(rest, dir * dir) * 2);
    };
    int64_t f1 = key(beg + 1), l1 = key(end - 2);
    if (alone(first, f1, key(beg + 2), l1, step)) {
      first = f1;
      m_nmisfit++;
    }
    if (alone(last, l1, key(end - 3), first, -step)) {
      last = l1;
      m_nmisfit++;
    }
  }

  int64_t count = (last - first) / step + 1;
  if ((last - first) / step < 0 || count > (int64_t)kMaxSizeOneDimemsion) {
    std::ostringstream oss;
    oss << "Error when scan this file. The number of " << name
        << "s is wrong: " << name << " " << first << " to " << last
        << ", step " << step << ". Maybe the location or the step is wrong.";
    throw std::runtime_error(oss.str());
  }

  // which line it is, -1: none
  auto rank = [&](int64_t v) -> int64_t {
    int64_t d = v - first;
    if (d % step != 0 || d / step < 0 || d / step >= count) {
      return -1;
    }
    return d / step;
  };

  // key(a) == value, key(b) != value: where it changes
  auto boundary = [&](size_t a, size_t b, int64_t value) {
    while (b - a > 1) {
      size_t m = a + (b - a) / 2;
      (key(m) == value ? a : b) = m;
    }
    return b;
  };
  // key(a) == value: the first trace behind it with another number
  auto line_end = [&](size_t a, int64_t value) {
    for (size_t s = 1; a + 1 < end; s *= 2) {
      size_t b = MMIN(a + s, end - 1);
      if (key(b) != value) {
        return boundary(a, b, value);
      }
      a = b;
    }
    return end;
  };

  std::vector<LineRun> runs;
  size_t misfit = 0, most = MMAX((size_t)16, n / 100);
  size_t jump = MMAX((size_t)1, n / (size_t)count);
  size_t p = beg;
  int64_t value = first, r = 0;
  while (true) {
    check_signals_periodically(runs.size());
    // the end of this line: e is the first trace of another line. It is where
    // the last line suggests, or near to it
    size_t e = MMIN(p + jump, end - 1);
    if (key(e) == value) {
      e = line_end(e, value);
    } else {
      size_t bad = e;
      for (size_t s = 1;; s *= 2) {
        size_t i = bad - p > s ? bad - s : p;
        if (i == p || key(i) == value) {
          e = boundary(i, bad, value);
          break;
        }
        bad = i;
      }
    }

    // is it really another line, or only a damaged header?
    int64_t rnext = -1;
    while (e < end) {
      int64_t v = key(e);
      if (v == value) {
        e = line_end(e, value);
        continue;
      }
      rnext = rank(v);
      if (rnext > r) {
        if (e + 1 == end) {
          break;
        }
        int64_t w = key(e + 1);
        if (w == v || rank(w) > rnext) {
          break;
        }
      }
      e++;
      if (++misfit > most) {
        std::ostringstream oss;
        oss << "Error when scan this file. The " << name
            << " numbers do not follow each other: " << v << " at trace "
            << e - 1 << ", after " << value << " (step " << step
            << "). Maybe this file is unsorted.";
        throw std::runtime_error(oss.str());
      }
    }
    runs.push_back({value, p, e});
    if (e >= end) {
      break;
    }
    jump = e - p;
    p = e;
    value = key(e);
    r = rnext;
  }
  m_nmisfit += misfit;
  return runs;
}

// Take the first and the last trace of a line whose numbers are near to those of
// the others, and count from them to the ends
template <typename Key>
void SegyRW::repair_ends(LineInfo &linfo, int64_t step, Key key) {
  int64_t n = linfo.itend - linfo.itstart + 1, nv = MMIN(n, (int64_t)15);
  std::vector<int64_t> v(nv), sorted, far_from(nv);
  for (int64_t i = 0; i < nv; i++) {
    v[i] = key(linfo.itstart + (n - 1) * i / (nv - 1));
  }
  sorted = v;
  std::sort(sorted.begin(), sorted.end());
  int64_t middle = sorted[nv / 2];
  for (int64_t i = 0; i < nv; i++) {
    far_from[i] = std::abs(v[i] - middle);
  }
  std::sort(far_from.begin(), far_from.end());
  int64_t limit = MMAX(far_from[nv / 2] * 4, n * std::abs(step));
  auto good = [&](int64_t value) { return std::abs(value - middle) <= limit; };

  // some lines go in the other direction
  int64_t up = 0, before = middle;
  bool any = false;
  for (int64_t value : v) {
    if (good(value)) {
      if (any && value != before) {
        up += (value - before) / step > 0 ? 1 : -1;
      }
      before = value;
      any = true;
    }
  }

  const int64_t most = MMIN(n / 2, (int64_t)32);
  int64_t b = 0, e = 0;
  // near to the others, and in order with the next one
  auto fits = [&](int64_t outer, int64_t inner, int64_t dir) {
    return good(outer) &&
           (up < 0 || !good(inner) || (inner - outer) / dir >= 0);
  };
  while (b < most && !fits(key(linfo.itstart + b), key(linfo.itstart + b + 1),
                           step)) {
    b++;
  }
  while (e < most &&
         !fits(key(linfo.itend - e), key(linfo.itend - e - 1), -step)) {
    e++;
  }
  if (b >= most || e >= most) {
    return;
  }
  linfo.lstart = key(linfo.itstart + b);
  linfo.lend = key(linfo.itend - e);
  if (up >= 0) {
    linfo.lstart -= b * step;
    linfo.lend += e * step;
    linfo.guessed_start = b;
    linfo.guessed_end = e;
  }
  m_nmisfit += b + e;
}

// Find where a line begins and ends (line numbers), and whether it is complete
void SegyRW::set_ends(LineInfo &linfo) {
  auto key = [&](size_t it) -> int64_t {
    return linfo.isline ? xline(it) : offset(it);
  };
  int64_t step = linfo.isline ? m_keys.xstep : m_keys.ostep;
  int64_t n = linfo.itend - linfo.itstart + 1;
  linfo.lstart = key(linfo.itstart);
  linfo.lend = key(linfo.itend);
  auto complete = [&]() {
    int64_t d = linfo.lend - linfo.lstart;
    return d / step >= 0 && d / step + 1 == n;
  };

  if (!complete() && n >= 3) {
    // Something is missing, or a header at one of the ends is damaged: then it
    // is far from the others
    int64_t b = key(linfo.itstart + 1), e = key(linfo.itend - 1);
    int64_t rest = MMAX((e - b) / step, n);
    int64_t db = (b - linfo.lstart) / step, de = (linfo.lend - e) / step;
    if ((e - b) / step < 0 || db < 0 || db > rest || de < 0 || de > rest) {
      repair_ends(linfo, step, key);
    }
  }
  linfo.count = complete() ? n : kInvalid;
  if ((linfo.lend - linfo.lstart) / step < 0) {
    std::swap(linfo.lstart, linfo.lend);
    linfo.reversed = true;
  }
}

// The number of traces without those at the end that have empty headers: some
// files are filled up with them. A single one can be the line 0, trace 0.
size_t SegyRW::count_not_empty() {
  size_t n = m_meta.ntrace;
  auto empty = [&](size_t it) {
    for (size_t loc : {5, 9, 21, 181, 185, 189, 193, 221}) {
      if (keyi4(it, loc) != 0) {
        return false;
      }
    }
    return iline(it) == 0 && xline(it) == 0;
  };
  if (n < 4 || !empty(n - 1) || !empty(n - 2) || empty(0) || empty(n / 2)) {
    return n;
  }
  // low has a header, high is empty
  size_t low = n / 2, high = n - 2;
  for (size_t s = 1; high - low > s; s *= 2) {
    if (!empty(high - s)) {
      low = high - s;
      break;
    }
    high -= s;
  }
  while (high - low > 1) {
    size_t mid = low + (high - low) / 2;
    (empty(mid) ? high : low) = mid;
  }
  return high;
}

void SegyRW::scan() {
  size_t locs[] = {m_keys.iline, m_keys.xline, m_keys.offset, m_keys.xloc,
                   m_keys.yloc};
  for (size_t loc : locs) {
    if (loc < 1 || loc > kTraceHeaderSize - 3) {
      throw std::runtime_error("The location of a key must be 1 to 237, but got " +
                               std::to_string(loc));
    }
  }
  int istep = m_keys.istep;
  int xstep = m_keys.xstep;
  int ostep = m_keys.ostep;
  if (istep == 0 || xstep == 0) {
    throw std::runtime_error("istep and xstep must not be 0");
  }

  // is a 4D pretack SEG-Y?
  bool is4D = true;
  if (m_ndim == 2) {
    is4D = isPreStack(); // NOTE: isPreStack() is very simple, maybe wrong
  } else if (m_ndim == 3) {
    is4D = false;
  }
  if (is4D && ostep == 0) {
    throw std::runtime_error("ostep must not be 0");
  }

  isScan = false;
  m_nmisfit = 0;
  size_t ntrace = count_not_empty();
  m_nmisfit = m_meta.ntrace - ntrace;
  auto runs = split_runs(0, ntrace, istep, "iline",
                         [&](size_t it) -> int64_t { return iline(it); });
  int64_t is = runs.front().value, ie = runs.back().value;
  size_t ni = (ie - is) / istep + 1;

  m_iinfos.assign(ni, LineInfo(true));
  for (size_t ii = 0; ii < ni; ii++) {
    m_iinfos[ii].line = is + (int64_t)ii * istep;
  }

  // the range of the volume in the other directions
  bool begun = false, obegun = false;
  int64_t xs = 0, xe = 0, os = 0, oe = 0;
  auto extend = [](bool &begun, int64_t &s, int64_t &e, const LineInfo &l,
                   int step) {
    // only with what is in the headers
    int64_t ls = l.lstart + l.guessed_start * (int64_t)step;
    int64_t le = l.lend - l.guessed_end * (int64_t)step;
    if (!begun) {
      s = ls;
      e = le;
      begun = true;
    } else {
      s = step > 0 ? MMIN(s, ls) : MMAX(s, ls);
      e = step > 0 ? MMAX(e, le) : MMIN(e, le);
    }
  };

  for (size_t i = 0; i < runs.size(); i++) {
    check_signals_periodically(i);
    const LineRun &run = runs[i];
    LineInfo &linfo = m_iinfos[(run.value - is) / istep];
    linfo.itstart = run.beg;
    linfo.itend = run.end - 1;
    if (!is4D) {
      set_ends(linfo);
      extend(begun, xs, xe, linfo, xstep);
      continue;
    }

    auto xruns = split_runs(run.beg, run.end, xstep, "xline",
                            [&](size_t it) -> int64_t { return xline(it); });
    linfo.lstart = xruns.front().value;
    linfo.lend = xruns.back().value;
    linfo.count = run.end - run.beg;
    extend(begun, xs, xe, linfo, xstep);

    linfo.set_xinfos((linfo.lend - linfo.lstart) / xstep + 1);
    for (size_t ix = 0; ix < linfo.xinfos.size(); ix++) {
      linfo.xinfos[ix].line = linfo.lstart + (int64_t)ix * xstep;
    }
    for (const LineRun &xrun : xruns) {
      LineInfo &xinfo = linfo.xinfos[(xrun.value - linfo.lstart) / xstep];
      xinfo.itstart = xrun.beg;
      xinfo.itend = xrun.end - 1;
      set_ends(xinfo);
      extend(obegun, os, oe, xinfo, ostep);
    }
  }

  auto size_of = [](int64_t s, int64_t e, int step, const char *name) {
    int64_t n = (e - s) / step + 1;
    if (n < 1 || n > (int64_t)kMaxSizeOneDimemsion) {
      std::ostringstream oss;
      oss << "Error when scan this file. The number of " << name
          << "s is wrong: " << n << " (" << name << " " << s << " to " << e
          << ", step " << step << "). Maybe the location or the step is wrong.";
      throw std::runtime_error(oss.str());
    }
    return static_cast<size_t>(n);
  };
  size_t nx = size_of(xs, xe, xstep, "xline");
  size_t no = is4D ? size_of(os, oe, ostep, "offset") : 1;

  m_meta.start_iline = is;
  m_meta.end_iline = ie;
  m_meta.ni = ni;
  m_meta.start_xline = xs;
  m_meta.end_xline = xe;
  m_meta.nx = nx;
  m_meta.start_offset = os;
  m_meta.end_offset = oe;
  m_meta.no = no;

  if (!is4D) {
    // Lines with gaps: is their middle between their ends? If not, the numbers
    // begin again within the lines, and most of the traces have no place
    size_t odd = 0, wrong = 0;
    for (LineInfo &linfo : m_iinfos) {
      if (linfo.count == kInvalid && linfo.itend - linfo.itstart >= 4) {
        size_t it = linfo.itstart + (linfo.itend - linfo.itstart) / 2;
        int64_t v = xline(it);
        odd++;
        wrong += (v < MMIN(linfo.lstart, linfo.lend) ||
                  v > MMAX(linfo.lstart, linfo.lend));
      }
    }
    if (wrong > 2 && wrong * 5 > odd) {
      throw std::runtime_error(
          "Error when scan this file. The xline numbers begin again within the "
          "ilines. Maybe the location of the xline is wrong.");
    }
  }

  // Now that the size is known, look again at the ends of lines that seemed to
  // be damaged. prev: the line before
  LineInfo *prev = nullptr;
  auto recheck = [&](LineInfo &linfo) {
    if (linfo.missing()) {
      return;
    }
    int64_t step = linfo.isline ? xstep : ostep;
    auto key = [&](size_t it) -> int64_t {
      return linfo.isline ? xline(it) : offset(it);
    };
    auto complete = [&](LineInfo &l) {
      size_t n = l.itend - l.itstart + 1;
      l.count = (l.lend - l.lstart) / step + 1 == (int64_t)n ? n : kInvalid;
    };
    size_t itstart = linfo.itstart, itend = linfo.itend;
    bool changed = false;
    if (linfo.guessed_start > 0) {
      int64_t v = key(itstart);
      if (rank_of(linfo, itstart) != kInvalid && (linfo.lstart - v) / step > 0) {
        linfo.lstart = v; // it is only far away from the others
        m_nmisfit--;
        changed = true;
      }
      while (linfo.guessed_start > 0 && rank_first(linfo) == kInvalid) {
        linfo.lstart += step; // there is no place for it
        linfo.itstart++;
        linfo.guessed_start--;
        changed = true;
      }
    }
    if (linfo.guessed_end > 0) {
      int64_t v = key(itend);
      if (rank_of(linfo, itend) != kInvalid && (v - linfo.lend) / step > 0) {
        linfo.lend = v;
        m_nmisfit--;
        changed = true;
      }
      while (linfo.guessed_end > 0 && rank_last(linfo) == kInvalid) {
        linfo.lend -= step;
        linfo.itend--;
        linfo.guessed_end--;
        linfo.dropped_end = true;
        changed = true;
      }
    }
    if (changed) {
      complete(linfo);
    }
    // The last trace of the line before was in the wrong line?
    if (prev != nullptr && prev->dropped_end && !linfo.reversed &&
        linfo.itstart == prev->itend + 2 &&
        key(linfo.itstart - 1) == linfo.lstart - step) {
      linfo.itstart--;
      linfo.lstart -= step;
      complete(linfo);
    }
    prev = &linfo;
  };
  for (LineInfo &linfo : m_iinfos) {
    if (!is4D) {
      recheck(linfo);
    }
    for (LineInfo &xinfo : linfo.xinfos) {
      recheck(xinfo);
    }
  }

  { /********** calculate interval **********/

    // find a line with more than 5 traces, in the middle if possible
    size_t s = m_meta.ni / 8;
    auto enough = [&](size_t i) {
      return !m_iinfos[i].missing() &&
             m_iinfos[i].itend - m_iinfos[i].itstart >= 5;
    };
    while (s < ni && !enough(s)) {
      s++;
    }
    s = s < ni ? s : 0; // the first line and the last one are not missing

    // Y_interval = ((x2-x1)^2 + (y2-y1)^2)^0.5 / abs(xline2 - xline1) * xstep
    auto dist2 = [&](size_t a, size_t b) {
      return std::pow((double)coordx(a) - coordx(b), 2) +
             std::pow((double)coordy(a) - coordy(b), 2);
    };
    auto xsteps = [&](size_t a, size_t b) {
      return std::abs(((double)xline(a) - xline(b)) / xstep);
    };
    size_t ts = m_iinfos[s].itstart, te = m_iinfos[s].itend;
    double nxs = xsteps(te, ts);
    m_meta.dx = nxs > 0 ? std::sqrt(dist2(te, ts)) / nxs : 0;

    // S1 = ((x2-x1)^2 + (y2-y1)^2)^0.5
    // S2 = abs(xline2 - xline1) / xstep * Y_interval
    // (S1^2 - S2^2)^0.5 = S3
    // Z_interval = S3 / abs(iline2-iline1) / istep
    te = m_iinfos[ni - 1].itstart;
    double S2 = xsteps(te, ts) * m_meta.dx;
    double nis = (double)(ni - 1) - (double)s;
    m_meta.di =
        nis > 0 ? std::sqrt(MMAX(dist2(te, ts) - S2 * S2, 0.0)) / nis : 0;
  }

  isScan = true;
  m_ndim = is4D ? 4 : 3;
}

void SegyRW::read4d(float *dst, size_t is, size_t ie, size_t xs, size_t xe,
                    size_t os, size_t oe, size_t ts, size_t te) {
  if (!isScan || m_ndim != 4) {
    throw std::runtime_error("Not scan or is not a 4d pretrack SEG-Y");
  }

  size_t nx = xe - xs;
  size_t no = oe - os;
  size_t nt = te - ts;
  uint64_t sizeOT = no * nt;
  uint64_t sizeXOT = nx * sizeOT;

  int step = cal_progress_steps(ie - is, show_progress_, 50, 50);
  for (size_t ii = is; ii < ie; ii++) {
    check_signals_periodically(ii - is);
    if (step && (ii - is) % step == 0) {
      g_progress_callback(ii - is, ie - is);
    }

    LineInfo &linfo = m_iinfos[ii];
    float *dstiline = dst + (ii - is) * sizeXOT;
    _read4d_xo(dstiline, linfo, xs, xe, os, oe, ts, te);
  }
  if (step) {
    g_progress_callback(-1, ie - is);
  }
}

void SegyRW::read3d(float *dst, size_t is, size_t ie, size_t xs, size_t xe,
                    size_t ts, size_t te) {
  if (!isScan || m_ndim != 3) {
    throw std::runtime_error("Not scan or is not a 3d SEG-Y");
  }

  size_t nx = xe - xs;
  size_t nt = te - ts;
  uint64_t sizeXT = nx * nt;

  int step = cal_progress_steps(ie - is, show_progress_, 50, 50);
  for (size_t ii = is; ii < ie; ii++) {
    check_signals_periodically(ii - is);
    if (step && (ii - is) % step == 0) {
      g_progress_callback(ii - is, ie - is);
    }

    LineInfo &linfo = m_iinfos[ii];
    float *dstiline = dst + (ii - is) * sizeXT;
    _read_inner(dstiline, linfo, xs, xe, ts, te);
  }
  if (step) {
    g_progress_callback(-1, ie - is);
  }
}

// This function is for accelerated reading a time slice of a 3D SEG-Y.
// We set setpi and setpx to read a part of the data.
void SegyRW::read_tslice(float *dst, size_t t, size_t stepi, size_t stepx) {
  if (!isScan || m_ndim != 3) {
    throw std::runtime_error("Not scan or is not a 3d SEG-Y");
  }
  if (t >= m_meta.nt) {
    throw std::runtime_error("t >= nt");
  }
  uint64_t sizeXT = (m_meta.nx + stepx - 1) / stepx;

  for (size_t ii = 0; ii < m_meta.ni; ii += stepi) {
    check_signals_periodically(ii / stepi);

    LineInfo &linfo = m_iinfos[ii];
    float *dstl = dst + ii / stepi * sizeXT;
    std::fill(dstl, dstl + sizeXT, m_meta.fillNoValue);
    if (linfo.missing()) {
      continue;
    }

    if (linfo.count != kInvalid) {
      size_t beg = rank_first(linfo), end = beg + linfo.count;
      for (size_t ix = (beg + stepx - 1) / stepx * stepx; ix < end;
           ix += stepx) {
        dstl[ix / stepx] =
            m_readfuncone(trDataStart(linfo.itstart + (ix - beg), t));
      }
    } else {
      each_trace(linfo, 0, m_meta.nx, t, [&](size_t ix, size_t it) {
        if (ix % stepx == 0) {
          dstl[ix / stepx] = m_readfuncone(trDataStart(it, t));
        }
      });
    }
  }
}

void SegyRW::read(float *dst) {
  if (m_ndim == 2) {
    collect(dst, (size_t)0, m_meta.ntrace, 0, m_meta.nt);
  } else if (m_ndim == 3) {
    read3d(dst, 0, m_meta.ni, 0, m_meta.nx, 0, m_meta.nt);
  } else if (m_ndim == 4) {
    read4d(dst, 0, m_meta.ni, 0, m_meta.nx, 0, m_meta.no, 0, m_meta.nt);
  }
}

void SegyRW::write(const float *data) {
  check_write(m_w);
  if (m_ndim == 2) {
    write_traces(data, (size_t)0, m_meta.ntrace, 0, m_meta.nt);
  } else if (m_ndim == 3) {
    write3d(data, 0, m_meta.ni, 0, m_meta.nx, 0, m_meta.nt);
  } else if (m_ndim == 4) {
    write4d(data, 0, m_meta.ni, 0, m_meta.nx, 0, m_meta.no, 0, m_meta.nt);
  }
}

void SegyRW::write3d(const float *data, size_t is, size_t ie, size_t xs,
                     size_t xe, size_t ts, size_t te) {
  check_write(m_w);
  if (!isScan || m_ndim != 3) {
    throw std::runtime_error("Not scan or is not a 3d SEG-Y");
  }

  size_t nx = xe - xs;
  size_t nt = te - ts;
  uint64_t sizeXT = nx * nt;

  int step = cal_progress_steps(ie - is, show_progress_, 50, 50);
  for (size_t ii = is; ii < ie; ii++) {
    check_signals_periodically(ii - is);
    if (step && (ii - is) % step == 0) {
      g_progress_callback(ii - is, ie - is);
    }

    LineInfo &linfo = m_iinfos[ii];
    const float *srcline = data + (ii - is) * sizeXT;
    _write_inner(srcline, linfo, xs, xe, ts, te);
  }
  if (step) {
    g_progress_callback(-1, ie - is);
  }
}

void SegyRW::write4d(const float *data, size_t is, size_t ie, size_t xs,
                     size_t xe, size_t os, size_t oe, size_t ts, size_t te) {
  check_write(m_w);
  if (!isScan || m_ndim != 4) {
    throw std::runtime_error("Not scan or is not a 4d pretrack SEG-Y");
  }

  size_t nx = xe - xs;
  size_t no = oe - os;
  size_t nt = te - ts;
  uint64_t sizeOT = no * nt;
  uint64_t sizeXOT = nx * sizeOT;

  int step = cal_progress_steps(ie - is, show_progress_, 50, 50);
  for (size_t ii = is; ii < ie; ii++) {
    check_signals_periodically(ii - is);
    if (step && (ii - is) % step == 0) {
      g_progress_callback(ii - is, ie - is);
    }

    LineInfo &linfo = m_iinfos[ii];
    const float *srcline = data + (ii - is) * sizeXOT;
    _write4d_xo(srcline, linfo, xs, xe, os, oe, ts, te);
  }
  if (step) {
    g_progress_callback(-1, ie - is);
  }
}

void SegyRW::tofile(const std::string &binary_out_name, bool is2d,
                    uint64_t offset) {
  if (!is2d && m_ndim == 2) {
    throw std::runtime_error("ndim == 2, maybe you need set is2d=true");
  }
  if (!isScan && !is2d) {
    scan();
  }

  uint64_t need_size = 0;
  if (!is2d) {
    need_size = _need_size_b(m_ndim);
  } else {
    need_size = _need_size_b(2);
  }

  if (offset == 0) {
    create_file(binary_out_name, need_size);
  }

  std::error_code error;
  mio::mmap_sink rw_mmap = mio::make_mmap_sink(binary_out_name, error);
  if (error) {
    throw std::runtime_error("mmap fail in 'rw' mode: " + binary_out_name);
  }
  if (rw_mmap.size() < offset + need_size) {
    throw std::runtime_error("output file is smaller than offset + data size");
  }

  float *dst = reinterpret_cast<float *>(rw_mmap.data() + offset);

  // or need split into serveral chunks?
  if (!is2d) {
    read(dst);
  } else {
    collect(dst, (size_t)0, m_meta.ntrace, 0, m_meta.nt);
  }

  sync_and_unmap(rw_mmap, binary_out_name);
}

/*   priviate functions: which traces belong to a part of a line */

// Read all headers of a line that cannot be searched
void SegyRW::fill_idx(LineInfo &linfo) {
  if (!linfo.idx.empty()) {
    return;
  }
  linfo.idx.assign(linfo.isline ? m_meta.nx : m_meta.no, kInvalid);
  for (size_t it = linfo.itstart; it <= linfo.itend; it++) {
    size_t k = rank_of(linfo, it);
    if (k != kInvalid) {
      linfo.idx[k] = it;
    }
  }
}

// The last trace whose position is not after k, itstart - 1 if there is none.
// If the line turns out not to be sorted, it fills idx: look there instead.
size_t SegyRW::last_upto(LineInfo &linfo, size_t k) {
  size_t first = rank_first(linfo), last = rank_last(linfo);
  if (k < first) {
    return linfo.itstart - 1;
  }
  if (k >= last) {
    return linfo.itend;
  }

  // Counted from the first and from the last trace: when no trace is repeated,
  // it is between the two. Else look in the whole line.
  int64_t its = linfo.itstart, ite = linfo.itend;
  int64_t head = its + (int64_t)(k - first), tail = ite - (int64_t)(last - k);
  for (int attempt = 0; attempt < 2; attempt++) {
    int64_t lo = its, hi = ite;
    if (attempt == 0) {
      lo = MMIN(MMAX(MMIN(head, tail), its), ite);
      hi = MMIN(MMAX(MMAX(head, tail), its), ite);
    }
    while (lo < hi) {
      int64_t mid = (lo + hi + 1) / 2, m = mid;
      size_t r = rank_of(linfo, m);
      while (r == kInvalid && m > lo + 1) { // a damaged header
        r = rank_of(linfo, --m);
      }
      if (r != kInvalid && r > k) {
        hi = m - 1;
      } else {
        lo = mid;
      }
    }

    // is it so? The traces around it must be in order
    size_t r[4];
    for (int i = 0; i < 4; i++) {
      int64_t it = lo - 1 + i;
      r[i] = it >= its && it <= ite ? rank_of(linfo, it) : kInvalid;
    }
    if (r[1] != kInvalid && r[1] <= k && (r[0] == kInvalid || r[0] <= r[1]) &&
        (lo == ite || (r[2] != kInvalid && r[2] > k)) &&
        (lo + 2 > ite || (r[3] != kInvalid && r[3] >= r[2]))) {
      return lo;
    }
  }
  fill_idx(linfo);
  return kInvalid;
}

// The trace at position k, kInvalid if there is none
size_t SegyRW::locate(LineInfo &linfo, size_t k) {
  if (linfo.missing()) {
    return kInvalid;
  }
  if (linfo.count != kInvalid) {
    size_t first = rank_first(linfo);
    return k >= first && k - first < linfo.count ? linfo.itstart + (k - first)
                                                 : kInvalid;
  }
  if (linfo.reversed) {
    fill_idx(linfo);
  }
  if (linfo.idx.empty()) {
    size_t it = last_upto(linfo, k);
    if (linfo.idx.empty()) {
      return it >= linfo.itstart && it <= linfo.itend && rank_of(linfo, it) == k
                 ? it
                 : kInvalid;
    }
  }
  return linfo.idx[k];
}

// A line can have as many traces as positions, and still have one that is
// missing and another one twice. The traces between them are then shifted.
// Single headers that do not fit are damaged: the trace is where it should be.
bool SegyRW::in_order(const LineInfo &linfo, size_t beg, size_t end, size_t k) {
  int wrong = 0;
  for (size_t it = beg; it < end; it++, k++) {
    size_t r = rank_of(linfo, it);
    if (r != kInvalid && r != k) {
      if (++wrong == 2) {
        return false;
      }
    } else {
      wrong = 0;
    }
  }
  return true;
}

// Call func(position, trace) for all traces of a line from position ks to ke.
// ts: the first sample that is wanted; the headers are checked when they are
// on the same page of the file, so this reads nothing more.
template <typename Func>
void SegyRW::each_trace(LineInfo &linfo, size_t ks, size_t ke, size_t ts,
                        Func func) {
  if (linfo.missing() || ks >= ke) {
    return;
  }

  if (linfo.count != kInvalid) {
    size_t first = rank_first(linfo);
    size_t beg = MMAX(ks, first), end = MMIN(ke, first + linfo.count);
    if (beg >= end) {
      return;
    }
    size_t it = linfo.itstart + (beg - first);
    // Look at the headers a few traces ahead only, so that the file is read
    // once from begin to end. This matters on a slow disk
    bool check = ts * m_meta.esize < 4096;
    size_t part = MMAX((size_t)1, 65536 / m_meta.tracesize);
    size_t k = beg;
    while (k < end) {
      size_t stop = MMIN(k + part, end);
      if (check && !in_order(linfo, it, it + (MMIN(stop + 1, end) - k), k)) {
        break;
      }
      for (; k < stop; k++) {
        func(k, it++);
      }
    }
    if (k == end) {
      return;
    }

    // The rest is not in order: look at each header. If nothing was in order,
    // the traces may also be before this place
    linfo.count = kInvalid;
    for (it = k == beg ? linfo.itstart : it; it <= linfo.itend; it++) {
      k = rank_of(linfo, it);
      if (k != kInvalid && k >= ks && k < ke) {
        func(k, it);
      }
    }
    return;
  }

  if (ke - ks < 5 || !linfo.idx.empty()) {
    for (size_t k = ks; k < ke; k++) {
      size_t it = locate(linfo, k);
      if (it != kInvalid) {
        func(k, it);
      }
    }
    return;
  }

  size_t beg = linfo.itstart, end = linfo.itend + 1;
  if (!linfo.reversed && ks > rank_first(linfo)) {
    size_t it = last_upto(linfo, ks - 1);
    beg = linfo.idx.empty() ? it + 1 : beg;
  }
  if (!linfo.reversed && linfo.idx.empty() && ke <= rank_last(linfo)) {
    size_t it = last_upto(linfo, ke - 1);
    end = linfo.idx.empty() ? it + 1 : end;
  }
  for (size_t it = beg; it < end; it++) {
    size_t k = rank_of(linfo, it);
    if (k != kInvalid && k >= ks && k < ke) {
      func(k, it);
    }
  }
}

// Call func(position, xinfo) for the xlines of a 4D line from xs to xe
template <typename Func>
void SegyRW::each_xline(LineInfo &linfo, size_t xs, size_t xe, Func func) {
  if (linfo.missing()) {
    return;
  }
  size_t first = rank_first(linfo);
  size_t end = MMIN(xe, first + linfo.xinfos.size());
  for (size_t ix = MMAX(xs, first); ix < end; ix++) {
    func(ix, linfo.xinfos[ix - first]);
  }
}

// How many traces can be copied from this part
size_t SegyRW::count_traces(size_t is, size_t ie, size_t xs, size_t xe,
                            size_t os, size_t oe) {
  size_t n = 0;
  auto add = [&](LineInfo &linfo, size_t ks, size_t ke, size_t size) {
    if (linfo.missing()) {
      return;
    }
    size_t all = linfo.itend - linfo.itstart + 1;
    if (linfo.count != kInvalid) {
      n += MMIN(all, ke - ks);
    } else if (ks == 0 && ke == size) {
      n += all;
    } else {
      each_trace(linfo, ks, ke, 0, [&](size_t, size_t) { n++; });
    }
  };
  for (size_t ii = is; ii < ie; ii++) {
    check_signals_periodically(ii - is);
    if (m_ndim == 3) {
      add(m_iinfos[ii], xs, xe, m_meta.nx);
    } else {
      each_xline(m_iinfos[ii], xs, xe, [&](size_t, LineInfo &xinfo) {
        add(xinfo, os, oe, m_meta.no);
      });
    }
  }
  return n;
}

void SegyRW::find_traces(int32_t *dst, const int64_t *ii, const int64_t *ix,
                         const int64_t *io, size_t n) {
  if (!isScan || m_ndim != (io ? 4 : 3)) {
    throw std::runtime_error("Not scan, or the number of dimensions is wrong");
  }
  for (size_t i = 0; i < n; i++) {
    check_signals_periodically(i);
    if (ii[i] < 0 || ii[i] >= (int64_t)m_meta.ni || ix[i] < 0 ||
        ix[i] >= (int64_t)m_meta.nx ||
        (io && (io[i] < 0 || io[i] >= (int64_t)m_meta.no))) {
      throw std::out_of_range("Index out of bound.");
    }
    LineInfo &linfo = m_iinfos[ii[i]];
    size_t it = kInvalid;
    if (!io) {
      it = locate(linfo, ix[i]);
    } else {
      each_xline(linfo, ix[i], ix[i] + 1, [&](size_t, LineInfo &xinfo) {
        it = locate(xinfo, io[i]);
      });
    }
    dst[i] = it == kInvalid ? -1 : static_cast<int32_t>(it);
  }
}

/*   priviate functions for reading, writing and copying */
void SegyRW::_read_inner(float *dst, LineInfo &linfo, size_t ks, size_t ke,
                         size_t ts, size_t te) {
  size_t nt = te - ts;
  size_t next = ks; // everything before it is filled
  each_trace(linfo, ks, ke, ts, [&](size_t k, size_t it) {
    if (k > next) {
      std::fill(dst + (next - ks) * nt, dst + (k - ks) * nt,
                m_meta.fillNoValue);
    }
    m_readfunc(dst + (k - ks) * nt, trDataStart(it, ts), nt);
    next = MMAX(next, k + 1);
  });
  std::fill(dst + (next - ks) * nt, dst + (ke - ks) * nt, m_meta.fillNoValue);
}

void SegyRW::_read4d_xo(float *dst, LineInfo &linfo, size_t xs, size_t xe,
                        size_t os, size_t oe, size_t ts, size_t te) {
  uint64_t sizeOT = (uint64_t)(te - ts) * (oe - os);
  size_t next = xs;
  each_xline(linfo, xs, xe, [&](size_t ix, LineInfo &xinfo) {
    std::fill(dst + (next - xs) * sizeOT, dst + (ix - xs) * sizeOT,
              m_meta.fillNoValue);
    _read_inner(dst + (ix - xs) * sizeOT, xinfo, os, oe, ts, te);
    next = ix + 1;
  });
  std::fill(dst + (next - xs) * sizeOT, dst + (xe - xs) * sizeOT,
            m_meta.fillNoValue);
}

void SegyRW::_write_inner(const float *src, LineInfo &linfo, size_t ks,
                          size_t ke, size_t ts, size_t te) {
  size_t nt = te - ts;
  each_trace(linfo, ks, ke, ts, [&](size_t k, size_t it) {
    m_wfunc(twDataStart(it, ts), src + (k - ks) * nt, nt);
  });
}

void SegyRW::_write4d_xo(const float *src, LineInfo &linfo, size_t xs,
                         size_t xe, size_t os, size_t oe, size_t ts,
                         size_t te) {
  uint64_t sizeOT = (uint64_t)(te - ts) * (oe - os);
  each_xline(linfo, xs, xe, [&](size_t ix, LineInfo &xinfo) {
    _write_inner(src + (ix - xs) * sizeOT, xinfo, os, oe, ts, te);
  });
}

uint64_t SegyRW::_copy_inner(char *dst, const float *src, LineInfo &linfo,
                             size_t ks, size_t ke, size_t ts, size_t te,
                             bool fromsrc, size_t dt, size_t start_time) {
  char *odst = dst;
  size_t nt = te - ts;
  bool ntchanged = nt != m_meta.nt;
  bool stchanged = start_time != m_meta.start_time;
  // as in count_traces: a complete line has one trace for each position
  size_t left = linfo.count == kInvalid ? kInvalid : ke - ks;

  each_trace(linfo, ks, ke, 0, [&](size_t k, size_t it) {
    if (left-- == 0) {
      left = 0;
      return;
    }
    // copy trace header
    memcpy(dst, trheader(it), kTraceHeaderSize);
    if (ntchanged) {
      segy::set_keyi2(dst, kTSampleCountField, nt);
    }
    if (stchanged) {
      segy::set_keyi2(dst, kTStartTimeField, start_time);
      segy::set_keyi2(dst, kTDelayTimeField, start_time);
    }
    if (dt > 0) {
      segy::set_keyi2(dst, kTSampleIntervalField, dt);
    }
    dst += kTraceHeaderSize;

    // copy trace
    if (fromsrc) {
      // copy from src, i.e., cut
      memcpy(dst, trDataStart(it, ts), nt * m_meta.esize);
    } else {
      // copy from data, i.e., create_by_sharing_header
      m_wfunc(dst, src + (k - ks) * nt, nt);
    }
    dst += nt * m_meta.esize;
  });
  return dst - odst;
}

uint64_t SegyRW::_copy4d_xo(char *dst, const float *src, LineInfo &linfo,
                            size_t xs, size_t xe, size_t os, size_t oe,
                            size_t ts, size_t te, bool fromsrc, size_t dt,
                            size_t start_time) {
  char *odst = dst;
  uint64_t sizeOT = (uint64_t)(te - ts) * (oe - os);
  each_xline(linfo, xs, xe, [&](size_t ix, LineInfo &xinfo) {
    dst += _copy_inner(dst, fromsrc ? nullptr : src + (ix - xs) * sizeOT, xinfo,
                       os, oe, ts, te, fromsrc, dt, start_time);
  });
  return dst - odst;
}

void SegyRW::scanBinaryHeader() {
  const size_t size = m_w ? m_sink.size() : m_src.size();
  if (size < kTraceHeaderStart + kTraceHeaderSize) {
    throw std::runtime_error("Not a SEG-Y file: it has only " +
                             std::to_string(size) + " bytes");
  }

  int dformat = bkeyi2(kBSampleFormatField);
  auto it = kElementSize.find(dformat);
  if (it == kElementSize.end()) {
    std::string hint;
    int swapped = swap_endian<int16_t>((int16_t)dformat);
    if (kElementSize.find(swapped) != kElementSize.end()) {
      hint = ". It seems to be little-endian, which is not supported";
    }
    throw std::runtime_error("Unknown data format: " + std::to_string(dformat) +
                             hint);
  }
  m_meta.esize = it->second;
  m_meta.dformat = dformat;

  // Extended textual headers are before the traces
  m_meta.trace_start = kTraceHeaderStart;
  int extended = bkeyi2(kBExtendedHeadersField);
  size_t start = kTraceHeaderStart + kTextualHeaderSize * MMAX(extended, 0);
  bool has_extended = extended > 0 && start + kTraceHeaderSize < size;

  // The number of samples, where there is one: in the binary header, in the
  // trace header, or for long traces in 4 bytes. Take the one with which the
  // size of the file is a whole number of traces. It can be above 32767.
  auto fits = [&](size_t nt, size_t beg) {
    return nt > 0 && beg < size &&
           (size - beg) % (kTraceHeaderSize + nt * m_meta.esize) == 0;
  };
  size_t nt = 0;
  bool use_bheader = true;
  for (int extra = has_extended ? 1 : 0; extra >= 0 && nt == 0; extra--) {
    size_t beg = extra ? start : kTraceHeaderStart;
    m_meta.trace_start = beg;
    size_t nt1 = static_cast<uint16_t>(bkeyi2(kBSampleCountField));
    size_t nt2 = static_cast<uint16_t>(
        swap_endian<int16_t>(m_data_ptr + beg + kTSampleCountField - 1));
    int32_t nt3 = bkeyi4(kBLongSampleCountField);
    if (fits(nt1, beg)) {
      nt = nt1;
    } else if (fits(nt2, beg)) {
      nt = nt2;
      use_bheader = false;
      if (nt1 > 0) {
        std::cout
            << "The sample count (nt) in the binary header is not compatible "
               "with the data size. Using sample count (nt) from trace header."
            << std::endl;
      }
    } else if (nt3 > 0 && fits(nt3, beg)) {
      nt = nt3;
    } else if (extra == 0) {
      // the file is cut off or has something behind the traces
      if (nt1 == 0 && nt2 == 0) {
        throw std::runtime_error("Invalid sample count (nt) in both binary and "
                                 "trace headers (both are 0).");
      }
      if (nt1 > 0 && nt2 > 0 && nt1 != nt2) {
        throw std::runtime_error("Error: Data size is not compatible with sample "
                                 "count (nt) in both binary and trace headers.");
      }
      nt = nt1 > 0 ? nt1 : nt2;
      use_bheader = nt1 > 0;
    }
  }
  m_meta.nt = nt;
  m_meta.tracesize = kTraceHeaderSize + m_meta.nt * m_meta.esize;
  m_meta.ntrace = (size - m_meta.trace_start) / m_meta.tracesize;
  if (m_meta.ntrace == 0) {
    throw std::runtime_error(
        "There is not a single whole trace in this file, a trace has " +
        std::to_string(nt) + " samples");
  }

  // check sample interval in binary header and trace header. 0: unknown
  size_t dt = static_cast<uint16_t>(bkeyi2(kBSampleIntervalField));
  size_t dt2 = static_cast<uint16_t>(keyi2(0, kTSampleIntervalField));
  m_meta.dt = (dt > 0 && (use_bheader || dt2 == 0)) ? dt : dt2;

  m_meta.trace_sorting_code = bkeyi2(kBTraceSortingCodeField);

  m_meta.scalar = keyi2(0, kTScalarField);
  if (m_meta.scalar == 0) {
    m_meta.scalar = 1;
  }

  int start_time = keyi2(0, kTStartTimeField);
  if (start_time < 0) {
    int start_time2 = keyi2(0, kTDelayTimeField);
    if (start_time2 < 0) {
      m_meta.start_time = 0;
    } else {
      m_meta.start_time = start_time2;
    }
  } else {
    m_meta.start_time = start_time;
  }

  setRWFunc(m_meta.dformat);
}

void SegyRW::_create_from_segy(const std::string &outname, const float *src,
                               const std::vector<size_t> &ranges, bool is2d,
                               const std::string &textual, bool fromsrc,
                               uint64_t check_size, size_t dt,
                               size_t start_time) {
  size_t rsize = ranges.size();
  if (rsize < 4) {
    throw std::runtime_error(
        "Error ranges size, ranges.size() must >= 4, but got " +
        std::to_string(rsize));
  }
  size_t ts = ranges[rsize - 2], te = ranges[rsize - 1];
  if (ts > te || (fromsrc && te > m_meta.nt)) {
    throw std::runtime_error("ts and te index out of range");
  }
  size_t limit[3] = {m_meta.ni, m_meta.nx, m_meta.no};
  if (is2d || m_ndim == 2) {
    limit[0] = m_meta.ntrace;
  }
  for (size_t i = 0; i + 2 < rsize && i < 6; i += 2) {
    if (ranges[i] > ranges[i + 1] || ranges[i + 1] > limit[i / 2]) {
      throw std::runtime_error("ranges are outside of the SEG-Y file");
    }
  }

  size_t tstart = 0, tend = 0, is = 0, ie = 0, xs = 0, xe = 0, os = 0, oe = 0;
  uint64_t maxsize = 0, tracesize = 0;
  if (is2d || m_ndim == 2) {
    if (ranges.size() != 4) {
      throw std::runtime_error("Error ranges. you set (is2d || ndim==2), but "
                               "ranges.size() != 4, ranges.size() = " +
                               std::to_string(ranges.size()));
    }
    tstart = ranges[0];
    tend = ranges[1];
    if (check_size > 0 &&
        check_size != (uint64_t)(tend - tstart) * (te - ts) * sizeof(float)) {
      throw std::runtime_error("file size don't match the ranges");
    }
    tracesize = kTraceHeaderSize + (uint64_t)(te - ts) * m_meta.esize;
    maxsize = kTraceHeaderStart + tracesize * (tend - tstart);

  } else {
    is = ranges[0];
    ie = ranges[1];
    xs = ranges[2];
    xe = ranges[3];

    if (m_ndim == 3) {
      if (ranges.size() != 6) {
        throw std::runtime_error("Error ranges. ndim == 3, but ranges.size() "
                                 "!= 6, ranges.size() = " +
                                 std::to_string(ranges.size()));
      }
      if (check_size > 0 && check_size != (uint64_t)(ie - is) * (xe - xs) *
                                              (te - ts) * sizeof(float)) {
        throw std::runtime_error("file size don't match the ranges");
      }
      tracesize = kTraceHeaderSize + (uint64_t)(te - ts) * m_meta.esize;
      maxsize = kTraceHeaderStart +
                tracesize * count_traces(is, ie, xs, xe, 0, 1);
    } else {
      if (ranges.size() != 8) {
        throw std::runtime_error("Error ranges. ndim == 4, but ranges.size() "
                                 "!= 8, ranges.size() = " +
                                 std::to_string(ranges.size()));
      }
      os = ranges[4];
      oe = ranges[5];
      if (check_size > 0 && check_size != (uint64_t)(ie - is) * (xe - xs) *
                                              (oe - os) * (te - ts) *
                                              sizeof(float)) {
        throw std::runtime_error("file size don't match the ranges");
      }
      tracesize = kTraceHeaderSize + (uint64_t)(te - ts) * m_meta.esize;
      maxsize = kTraceHeaderStart +
                tracesize * count_traces(is, ie, xs, xe, os, oe);
    }
  }

  // set dimension
  size_t nt = te - ts;

  bool ntchanged = nt == m_meta.nt ? false : true;
  bool stchanged = start_time == m_meta.start_time ? false : true;

  // We first create a file that is large enough (we know the exact number of
  // traces only when they are copied)
  // to store all data, and then mmap it to
  create_file(outname, maxsize);

  std::error_code error;
  mio::mmap_sink rw_mmap = mio::make_mmap_sink(outname, error);
  if (error) {
    throw std::runtime_error("mmap fail in 'rw' mode: " + outname);
  }

  char *outptr = rw_mmap.data();

  // copy textual header
  if (textual.size() == 0) {
    memcpy(outptr, m_data_ptr, kTextualHeaderSize);
  } else if (textual.size() == kTextualHeaderSize) {
    memcpy(outptr, textual.data(), kTextualHeaderSize);
  } else {
    throw std::runtime_error("textual header size not match, textual.size() "
                             "must be 0 or 3200, but got " +
                             std::to_string(textual.size()));
  }
  outptr += kTextualHeaderSize;

  // copy binary header
  memcpy(outptr, brheader(), kBinaryHeaderSize);
  if (ntchanged) {
    segy::set_bkeyi2(outptr, kBSampleCountField, te - ts);
    if (bkeyi4(kBLongSampleCountField) > 0) {
      segy::set_keyi4(outptr, kBLongSampleCountField, te - ts);
    }
  }
  if (dt > 0) {
    segy::set_bkeyi2(outptr, kBSampleIntervalField, dt);
  }
  segy::set_bkeyi2(outptr, kBExtendedHeadersField, 0); // they are not copied
  outptr += kBinaryHeaderSize;

  // copy trace
  if (is2d || m_ndim == 2) {
    WriteFunc wfunc;
    if (!fromsrc) {
      setWFunc(wfunc, m_meta.dformat);
    }
    int step = cal_progress_steps(tend - tstart, show_progress_, 10000, 50);
    for (size_t it = tstart; it < tend; it++) {
      check_signals_periodically(it - tstart);
      if (step && (it - tstart) % step == 0) {
        g_progress_callback(it - tstart, tend - tstart);
      }
      memcpy(outptr, trheader(it), kTraceHeaderSize);
      if (ntchanged) {
        segy::set_keyi2(outptr, kTSampleCountField, nt);
      }
      if (stchanged) {
        segy::set_keyi2(outptr, kTStartTimeField, start_time);
        segy::set_keyi2(outptr, kTDelayTimeField, start_time);
      }
      if (dt > 0) {
        segy::set_keyi2(outptr, kTSampleIntervalField, dt);
      }
      outptr += kTraceHeaderSize;
      if (fromsrc) {
        memcpy(outptr, trDataStart(it, ts), nt * m_meta.esize);
      } else {
        wfunc(outptr, src, nt);
        src += nt;
      }
      outptr += nt * m_meta.esize;
    }
    if (step) {
      g_progress_callback(-1, tend - tstart);
    }
  } else {
    uint64_t jump = 0;
    int step = cal_progress_steps(ie - is, show_progress_, 10000, 50);
    for (size_t ii = is; ii < ie; ii++) {
      check_signals_periodically(ii - is);
      if (step && (ii - is) % step == 0) {
        g_progress_callback(ii - is, ie - is);
      }
      LineInfo &linfo = m_iinfos[ii];
      if (m_ndim == 3) {
        jump = _copy_inner(outptr, src, linfo, xs, xe, ts, te, fromsrc, dt,
                           start_time);
        outptr += jump;
        if (!fromsrc) {
          src += (xe - xs) * nt;
        }
      } else {
        jump = _copy4d_xo(outptr, src, linfo, xs, xe, os, oe, ts, te, fromsrc,
                          dt, start_time);
        outptr += jump;
        if (!fromsrc) {
          src += (xe - xs) * (oe - os) * nt;
        }
      }
    }
    if (step) {
      g_progress_callback(-1, ie - is);
    }
  }

  int64_t to_remove = maxsize - (outptr - rw_mmap.data());
  sync_and_unmap(rw_mmap, outname);
  if (to_remove > 0) {
    truncate_file(outname, to_remove);
  }
}

void SegyRW::cut(const std::string &segy_name,
                 const std::vector<size_t> &ranges, bool is2d,
                 const std::string &textual) {
  _create_from_segy(segy_name, nullptr, ranges, is2d, textual, true, 0, 0,
                    m_meta.start_time);
}

void SegyRW::create_by_sharing_header(const std::string &segy_name,
                                      const float *src,
                                      const std::vector<size_t> &shape,
                                      const std::vector<size_t> &start,
                                      bool is2d, const std::string &textual,
                                      bool strict, bool start_time_from_zero,
                                      size_t dt_new) {
  // start_time_from_zero and dt_new are not used if strict is true
  size_t nd = is2d ? 2 : m_ndim;

  if (shape.size() != start.size() || shape.size() != nd) {
    throw std::runtime_error("shape's size must be equal to the start's size, "
                             "and shape's size must be equal to ndim");
  }
  std::vector<size_t> ranges(nd * 2);
  for (size_t i = 0; i < nd; ++i) {
    ranges[i * 2] = start[i];
    ranges[i * 2 + 1] = start[i] + shape[i];
  }

  size_t start_time = 0;
  if (strict) {
    size_t ts = ranges[(nd - 1) * 2], te = ranges[(nd - 1) * 2 + 1];
    if (ts > te || te > m_meta.nt) {
      throw std::runtime_error("ts and te index out of range");
    }
    start_time = m_meta.start_time + ts * m_meta.dt / 1000;
    dt_new = 0;
  } else {
    if (start_time_from_zero) {
      start_time = start[nd - 1];
    } else {
      start_time = m_meta.start_time + start[nd - 1] * m_meta.dt / 1000;
    }
  }

  _create_from_segy(segy_name, src, ranges, is2d, textual, false, 0, dt_new,
                    start_time);
}

void SegyRW::create_by_sharing_header(const std::string &segy_name,
                                      const std::string &src_name,
                                      const std::vector<size_t> &shape,
                                      const std::vector<size_t> &start,
                                      bool is2d, const std::string &textual,
                                      bool strict, bool start_time_from_zero,
                                      size_t dt_new) {
  std::error_code error;
  mio::mmap_source float_file;
  float_file.map(src_name, error);
  if (error) {
    throw std::runtime_error("Cannot mmap binary file in 'r' mode: " +
                             src_name);
  }

  size_t nd = is2d ? 2 : m_ndim;
  if (shape.size() != start.size() || shape.size() != nd) {
    throw std::runtime_error("shape's size must be equal to the start's size, "
                             "and shape's size must be equal to ndim");
  }
  std::vector<size_t> ranges(nd * 2);
  for (size_t i = 0; i < nd; ++i) {
    ranges[i * 2] = start[i];
    ranges[i * 2 + 1] = start[i] + shape[i];
  }

  size_t start_time = 0;
  if (strict) {
    size_t ts = ranges[(nd - 1) * 2], te = ranges[(nd - 1) * 2 + 1];
    if (ts > te || te > m_meta.nt) {
      throw std::runtime_error("ts and te index out of range");
    }
    start_time = m_meta.start_time + ts * m_meta.dt / 1000;
    dt_new = 0;
  } else {
    if (start_time_from_zero) {
      start_time = start[nd - 1];
    } else {
      start_time = m_meta.start_time + start[nd - 1] * m_meta.dt / 1000;
    }
  }

  const float *src = reinterpret_cast<const float *>(float_file.data());
  _create_from_segy(segy_name, src, ranges, is2d, textual, false,
                    float_file.size(), dt_new, start_time);
}

inline static void modify_keys(char *dst, const int32_t *keys, size_t keysize) {
  set_keyi4(dst, 5, keys[0]);
  set_keyi4(dst, 9, keys[0]);
  set_keyi4(dst, 189, keys[0]);
  set_keyi4(dst, 17, keys[1]);
  set_keyi4(dst, 21, keys[1]);
  set_keyi4(dst, 193, keys[1]);
  if (keysize == 4) {
    set_keyi4(dst, 73, keys[2]);
    set_keyi4(dst, 77, keys[3]);
    set_keyi4(dst, 181, keys[2]);
    set_keyi4(dst, 185, keys[3]);
  } else if (keysize == 5) {
    set_keyi4(dst, 37, keys[2]);
    set_keyi4(dst, 73, keys[3]);
    set_keyi4(dst, 77, keys[4]);
    set_keyi4(dst, 181, keys[3]);
    set_keyi4(dst, 185, keys[4]);
  }
}

void create_segy(const std::string &segyname, const float *src,
                 const int32_t *keys, const std::vector<size_t> &shape,
                 const std::string &textual, const uchar *bheader,
                 const uchar *theader, size_t keysize) {
  size_t ndim = shape.size();
  size_t ni, nx, no;
  uint64_t nt;
  uint64_t ntrace;
  if (ndim == 2) {
    ntrace = shape[0];
    nt = shape[1];
  } else if (ndim == 3) {
    ni = shape[0];
    nx = shape[1];
    nt = shape[2];
    ntrace = ni * nx;
  } else if (ndim == 4) {
    ni = shape[0];
    nx = shape[1];
    no = shape[2];
    nt = shape[3];
    ntrace = ni * nx * no;
  } else {
    throw std::runtime_error("shape's size must be 2, 3 or 4, but got " +
                             std::to_string(ndim));
  }
  uint64_t needsize = kTraceHeaderStart + ntrace * (nt * 4 + kTraceHeaderSize);
  create_file(segyname, needsize);

  std::error_code error;
  mio::mmap_sink rw_mmap = mio::make_mmap_sink(segyname, error);
  if (error) {
    throw std::runtime_error("mmap fail in 'rw' mode: " + segyname);
  }
  char *dst = rw_mmap.data();
  int dformat = swap_endian<int16_t>(bheader + kBSampleFormatField - 1);
  size_t esize = 0;

  auto it = kElementSize.find(dformat);
  if (it != kElementSize.end()) {
    esize = it->second;
  } else {
    throw std::runtime_error("Unknown data format: " + std::to_string(dformat));
  }

  WriteFunc wfunc;
  setWFunc(wfunc, dformat);

  memcpy(dst, textual.data(), kTextualHeaderSize);
  dst += kTextualHeaderSize;

  memcpy(dst, bheader, kBinaryHeaderSize);
  dst += kBinaryHeaderSize;

  int step = cal_progress_steps(ntrace, true, 10000, 50);
  for (size_t i = 0; i < ntrace; i++) {
    check_signals_periodically(i);
    if (step && i % step == 0) {
      g_progress_callback(i, ntrace);
    }
    memcpy(dst, theader, kTraceHeaderSize);
    modify_keys(dst, keys + i * (uint64_t)keysize, keysize);
    dst += kTraceHeaderSize;
    wfunc(dst, src + i * nt, nt);
    dst += nt * esize;
  }
  if (step) {
    g_progress_callback(-1, ntrace);
  }

  assert(dst - rw_mmap.data() == needsize);
  sync_and_unmap(rw_mmap, segyname);
}

} // namespace segy
