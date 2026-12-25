/*********************************************************************
** Copyright (c) 2024 Jintao Li.
** Computational and Interpretation Group (CIG),
** University of Science and Technology of China (USTC).
** All rights reserved.
*********************************************************************/

/*
NOTE:
Be careful when using this class, we don't check the boundary of the input
parameters. Because we check it in wraping file or in python code.
So, if you want to use this class in other place, you should check the boundary.
*/

#ifndef CIG_SEGY_RW_H
#define CIG_SEGY_RW_H

#include "mio.hpp"
#include "segybase.hpp"
#include "utils.hpp"
#include <array>
#include <stdexcept>
#include <vector>

#define MMAX(a, b) ((a) > (b) ? (a) : (b))
#define MMIN(a, b) ((a) < (b) ? (a) : (b))

namespace segy {

struct LineInfo {

  /*
  count == 0: this line is missing
  count == kInvalid: some traces are missing or repeated, or have damaged
                     headers: where a trace belongs has to be read from its header
  count > 0: the traces follow each other without gaps
  */

  bool isline;
  int64_t line = -1;   // iline/xline number for this line
  size_t itstart;      // for this line, start trace index
  size_t itend;        // for this line, end trace index
  bool reversed = false; // from lend to lstart
  int64_t guessed_start = 0;  // so many headers at the start are damaged
  int64_t guessed_end = 0;    // so many headers at the end are damaged
  bool dropped_end = false;   // there was one more trace at the end
  size_t count;        // the number of traces for this line
  int64_t lstart = -1; // the start xline/offset
  int64_t lend = -1;   // the end xline/offset

  // the trace of each position. Only for lines that cannot be searched, and
  // only filled when it is needed: it reads all headers of the line
  std::vector<size_t> idx;

  std::vector<LineInfo> xinfos; // XLineInfos for Line

  LineInfo(bool t)
      : isline(t), itstart(kInvalid), itend(kInvalid), count(0) {}

  bool missing() const { return count == 0; }
  void set_xinfos(size_t size) { xinfos.resize(size, LineInfo(false)); }
};

// Traces that follow each other and have the same line number
struct LineRun {
  int64_t value;
  size_t beg;
  size_t end;
};

class SegyRW : public SegyBase {
public:
  SegyRW(const std::string &segyname, bool write = false) : SegyBase() {
    this->m_w = write;
    std::error_code error;

    if (write) {
      this->m_sink.map(segyname, error);
      if (error) {
        throw std::runtime_error("Cannot mmap the file as RW mode: " +
                                 segyname + ", message: " + error.message());
      }
      m_data_ptr = this->m_sink.data();
    } else {
      this->m_src.map(segyname, error);
      if (error) {
        throw std::runtime_error("Cannot mmap the file as R mode: " + segyname +
                                 ", message: " + error.message());
      }
      m_data_ptr = this->m_src.data();
    }

    scanBinaryHeader();
  }

  void set_segy_type(size_t ndim);
  void scan();
  std::vector<size_t> shape() const;
  inline size_t ndim() const { return m_ndim; }
  inline bool is_scanned() const { return isScan; }

  // R mode
  void read4d(float *dst, size_t ib, size_t ie, size_t xb, size_t xe, size_t ob,
              size_t oe, size_t tb, size_t te);
  void read3d(float *dst, size_t ib, size_t ie, size_t xb, size_t xe, size_t tb,
              size_t te);
  void read(float *dst);
  void read_tslice(float *dst, size_t it, size_t stepi = 1, size_t stepx = 1);
  void tofile(const std::string &binary_out_name, bool is2d = false,
              uint64_t offset = 0);
  void cut(const std::string &outname, const std::vector<size_t> &ranges,
           bool is2d = false, const std::string &textual = "");
  void create_by_sharing_header(
      const std::string &segy_name, const float *src,
      const std::vector<size_t> &shape, const std::vector<size_t> &start,
      bool is2d = false, const std::string &textual = "", bool strict = true,
      bool start_time_from_zero = false, size_t dt_new = 0);
  void create_by_sharing_header(
      const std::string &segy_name, const std::string &src_name,
      const std::vector<size_t> &shape, const std::vector<size_t> &start,
      bool is2d = false, const std::string &textual = "", bool strict = true,
      bool start_time_from_zero = false, size_t dt_new = 0);

  // write mode
  void write(const float *data);
  void write3d(const float *data, size_t ib, size_t ie, size_t xb, size_t xe,
               size_t tb, size_t te);
  void write4d(const float *data, size_t ib, size_t ie, size_t xb, size_t xe,
               size_t ob, size_t oe, size_t tb, size_t te);

  // The trace of each position (iline, xline[, offset], from 0), -1: none
  void find_traces(int32_t *dst, const int64_t *ii, const int64_t *ix,
                   const int64_t *io, size_t n);
  // Traces whose line numbers do not fit in, as far as the scan has seen them
  size_t nmisfit() const { return m_nmisfit; }

protected:
  std::vector<LineInfo> m_iinfos;

private:
  size_t m_ndim = 2;
  bool isScan = false;

  size_t m_nmisfit = 0;

  bool isPreStack();

protected:
  // Which position a line number is, kInvalid if it is outside of the volume
  static size_t to_index(int64_t value, int64_t start, int64_t step,
                         size_t size) {
    int64_t d = value - start;
    if (step < 0) {
      d = -d;
      step = -step;
    }
    if (d < 0 || static_cast<uint64_t>(d / step) >= size) {
      return kInvalid;
    }
    return static_cast<size_t>(d / step);
  }
  size_t xl2ix(int64_t xl) const {
    return to_index(xl, m_meta.start_xline, m_keys.xstep, m_meta.nx);
  }
  size_t of2io(int64_t of) const {
    return to_index(of, m_meta.start_offset, m_keys.ostep, m_meta.no);
  }
  size_t rank_of(const LineInfo &linfo, size_t it) {
    return linfo.isline ? xl2ix(xline(it)) : of2io(offset(it));
  }
  size_t rank_first(const LineInfo &linfo) const {
    return linfo.isline ? xl2ix(linfo.lstart) : of2io(linfo.lstart);
  }
  size_t rank_last(const LineInfo &linfo) const {
    return linfo.isline ? xl2ix(linfo.lend) : of2io(linfo.lend);
  }

private:
  size_t count_not_empty();
  template <typename Key>
  std::vector<LineRun> split_runs(size_t beg, size_t end, int64_t step,
                                  const char *name, Key key);
  template <typename Key>
  void repair_ends(LineInfo &linfo, int64_t step, Key key);
  void set_ends(LineInfo &linfo);
  void fill_idx(LineInfo &linfo);
  size_t last_upto(LineInfo &linfo, size_t k);
  size_t locate(LineInfo &linfo, size_t k);
  bool in_order(const LineInfo &linfo, size_t beg, size_t end, size_t k);
  template <typename Func>
  void each_trace(LineInfo &linfo, size_t ks, size_t ke, size_t ts, Func func);
  template <typename Func>
  void each_xline(LineInfo &linfo, size_t xs, size_t xe, Func func);
  size_t count_traces(size_t is, size_t ie, size_t xs, size_t xe, size_t os,
                      size_t oe);

  void _read_inner(float *dst, LineInfo &linfo, size_t ks, size_t ke, size_t ts,
                   size_t te);
  void _read4d_xo(float *dst, LineInfo &linfo, size_t xs, size_t xe, size_t os,
                  size_t oe, size_t ts, size_t te);
  uint64_t _copy_inner(char *dst, const float *src, LineInfo &linfo, size_t ks,
                       size_t ke, size_t ts, size_t te, bool fromsrc,
                       size_t dt = 0, size_t start_time = 0);
  uint64_t _copy4d_xo(char *dst, const float *src, LineInfo &linfo, size_t xs,
                      size_t xe, size_t os, size_t oe, size_t ts, size_t te,
                      bool fromsrc, size_t dt = 0, size_t start_time = 0);
  void _create_from_segy(const std::string &outname, const float *src,
                         const std::vector<size_t> &ranges, bool is2d,
                         const std::string &textual, bool fromsrc,
                         uint64_t check_size = 0, size_t dt = 0,
                         size_t start_time = 0);

  void _write_inner(const float *src, LineInfo &linfo, size_t ks, size_t ke,
                    size_t ts, size_t te);
  void _write4d_xo(const float *src, LineInfo &linfo, size_t xs, size_t xe,
                   size_t os, size_t oe, size_t ts, size_t te);

  uint64_t _need_size_b(size_t ndim = kInvalid);
  void scanBinaryHeader();
};

inline void SegyRW::set_segy_type(size_t ndim) {
  if (ndim < 2 || ndim > 4) {
    throw std::runtime_error("Error SEG-Y type, 2 for 2D, 3 for poststack, 4 for "
                       "prestack. But now is " +
                       std::to_string(ndim));
  }
  m_ndim = ndim;
}

inline std::vector<size_t> SegyRW::shape() const {
  if (m_ndim == 2) {
    return {static_cast<size_t>(m_meta.ntrace), m_meta.nt};
  } else if (m_ndim == 3) {
    return {m_meta.ni, m_meta.nx, m_meta.nt};
  } else {
    return {m_meta.ni, m_meta.nx, m_meta.no, m_meta.nt};
  }
}

// This function is too simple, so we recommend to
// set dim by `set_segy_type` function
inline bool SegyRW::isPreStack() {
  int o0 = offset(0);
  size_t n = m_meta.ntrace < 500 ? m_meta.ntrace : 500;
  for (size_t i = 1; i < n; i++) {
    if (o0 != offset(i)) {
      return true;
    }
  }
  return false;
}

inline uint64_t SegyRW::_need_size_b(size_t ndim) {
  uint64_t need_size = 0;
  if (ndim > 4) {
    ndim = m_ndim;
  }

  // priviate function, so we don't check the ndim
  if (ndim == 2) {
    need_size = m_meta.ntrace * m_meta.nt;
  } else if (ndim > 2) {
    need_size = static_cast<uint64_t>(m_meta.ni) * m_meta.nx * m_meta.nt;
  }

  if (ndim == 4) {
    need_size = need_size * m_meta.no;
  }

  return need_size * sizeof(float);
}

void create_segy(const std::string &segyname, const float *src,
                 const int32_t *keys, const std::vector<size_t> &shape,
                 const std::string &textual, const uchar *bheader,
                 const uchar *theader, size_t keysize);

} // namespace segy
#endif
