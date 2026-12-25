# Copyright (c) 2024 Jintao Li.
# Computational and Interpretation Group (CIG),
# University of Science and Technology of China (USTC).
# All rights reserved.

from typing import Dict, List, Tuple
import numpy as np
from cigsegy.cpp._CXX_SEGY import Pysegy
from cigsegy import utils, geometry
import warnings


def read_header(fname: str, type, n=0, printstr=True):
    """
    Read binary or trace header

    Parameters
    ----------
    segy : str
        input segy file
    type: str
        can be one of ['bh', 'th'],
            'bt' means binary header, 'th' means trace header,
    n : int
        trace number when type is 'th'
    printstr : bool
        print header information, if False, return a dict of header's infomation

    Returns
    -------
    Dict or None
    """
    if type == 'bh':
        try:
            segy = Pysegy(fname)
            arr = segy.get_binary_header()
        except Exception:
            warnings.warn("The SEG-Y file is broken, try to read binary header by numpy")
            arr = np.fromfile(fname, dtype=np.uint8, count=400, offset=3200)

        out, hstring = utils.parse_bheader(arr)
    elif type == 'th':
        try:
            segy = Pysegy(fname)
            arr = segy.get_trace_header(n)
        except Exception:
            if n == 0:
                warnings.warn("The SEG-Y file is broken, try to read trace header by numpy")
                arr = np.fromfile(fname, dtype=np.uint8, count=240, offset=3600)
            else:
                raise RuntimeError("The SEG-Y file is broken, only support read the first trace header (`n=0`)")
        out, hstring = utils.parse_theader(arr)
    else:
        raise ValueError("type must be one of ['bh', 'th']")

    if printstr:
        print('\n'.join(hstring))
        return
    return out


def get_metaInfo(
    segyname: str,
    iline: int = None,
    xline: int = None,
    offset: int = None,
    istep: int = None,
    xstep: int = None,
    ostep: int = None,
    xloc: int = None,
    yloc: int = None,
    *,
    is4d: bool = None,
    apply_scalar: bool = False,
    keylocs=None,
) -> Dict:
    """
    get metainfo dict of `segyname` file

    Parameters
    ----------
    segyname : str
        input segy file
    iline : int
        iline location in trace header
    iline : int
        iline location in trace header
    istep : int
        iline step, 2 means iline is like 100, 102, 104, ...
    xstep : int
        xline step
    xloc : int
        x (real world) value location in trace header
    yloc : int
        y (real world) value location in trace header
    is4d : bool
        True for the regular grid of prestack data. If nothing is given, only
        the traces of prestack data are counted, as `SegyNP` opens it
    apply_scalar : bool
        apply scalar to 'i-interval' and 'x-interval'
    keylocs : dict or list
        the locations and steps together, as for `SegyNP`

    Returns
    -------
    Dict
        Dict of meta information 
    """
    if isinstance(segyname, Pysegy):
        segy = segyname
        need_close = False
    else:
        segy = Pysegy(str(segyname))
        need_close = True

    try:
        ndim = None if is4d is None else 4 if is4d else 3
        if not geometry.scan(segy, keylocs, ndim, or_traces=True, iline=iline,
                             xline=xline, offset=offset, istep=istep,
                             xstep=xstep, ostep=ostep, xloc=xloc, yloc=yloc):
            return utils.make_2d_meta(segy, xloc, yloc)
        meta = {**segy.get_keylocs(), **segy.get_metainfo()}
        return utils.post_process_meta(segy, meta, apply_scalar)
    finally:
        if need_close:
            segy.close()


def get_lineInfo(
    fname: str,
    iline: int = None,
    xline: int = None,
    offset: int = None,
    istep: int = None,
    xstep: int = None,
    ostep: int = None,
    xloc: int = None,
    yloc: int = None,
    mode: str = 'raw',
    *,
    keylocs=None,
):
    """
    mode can be one of ['raw', 'geom']

    keylocs has the locations and steps together, as for `SegyNP`
    """
    if isinstance(fname, Pysegy):
        segy = fname
    else:
        segy = Pysegy(str(fname))

    given = geometry.read_keylocs(keylocs, iline=iline, xline=xline,
                                  offset=offset, istep=istep, xstep=xstep,
                                  ostep=ostep, xloc=xloc, yloc=yloc)
    # an open file that is scanned stays as it is
    if not segy.is_scanned or any(v is not None for v in given.values()):
        geometry.scan(segy, given)
    xloc, yloc = (segy.get_keylocs()[k] for k in ('xloc', 'yloc'))
    lineinfo = segy.get_lineInfo()
    ndim = segy.ndim

    out = None
    if mode == 'raw':
        out = lineinfo
    elif mode == 'geom':
        if ndim == 4:
            raise NotImplementedError("4D geometry is not supported yet")
        lineinfo = lineinfo[~np.any(lineinfo == -1, axis=1)]
        N = lineinfo.shape[0]
        out = np.zeros((N * 2 + 1, 4), dtype=np.int32)
        out[:N, :2] = lineinfo[:, :2]
        first_indices = np.asarray(lineinfo[:, 3], dtype=np.int32)
        out[:N, 2:] = segy.get_trace_keys([xloc, yloc], [4, 4], first_indices)

        lineinfo = lineinfo[::-1, ...]
        out[N:2 * N, :2] = lineinfo[:, [0, 2]]
        second_indices = np.asarray(lineinfo[:, 4], dtype=np.int32)
        out[N:2 * N, 2:] = segy.get_trace_keys([xloc, yloc], [4, 4],
                                               second_indices)

        out[-1] = out[0]
    else:
        raise ValueError("`mode` only support 'raw' and 'geom'")

    if not isinstance(fname, Pysegy):
        segy.close()

    # HACK: add more mode
    return out


def ntrace(fname: str) -> int:
    """
    Count the total numbers of a segy file

    Parameters
    ----------
    segy: str
        input segy file

    Returns
    -------
    int
        The total numbers of a segy file
    """
    if isinstance(fname, Pysegy):
        return fname.ntrace
    segy = Pysegy(str(fname))
    count = segy.ntrace
    segy.close()
    return count


def full_scan(fname: str,
              iline: int = None,
              xline: int = None,
              offset: int = 37,
              keys: np.ndarray = None,
              is4d: bool = None) -> dict:
    """
    Scan all keys of the SEG-Y file. This is useful for unsorted SEG-Y file.
    """
    if isinstance(fname, Pysegy):
        segy = fname
        need_close = False
    else:
        segy = Pysegy(str(fname))
        need_close = True

    try:
        if keys is None:
            if iline is None or xline is None:
                raise ValueError("keys is None, so iline and xline must be inputed, but got None")
            keys = segy.get_trace_keys([iline, xline, offset], [4] * 3, 0, segy.ntrace)
        else:
            keys = np.asarray(keys).copy()
            assert keys.ndim == 2
            if keys.shape[1] == 2:
                is4d = False
            elif keys.shape[1] == 3:
                is4d = True
            else:
                raise ValueError("keys' shape must be (N, 2) or (N, 3)")

        ib = keys[:, 0].min()
        ie = keys[:, 0].max()
        diff = np.diff(np.sort(keys[:, 0]))
        diff = diff[diff != 0]
        istep = diff.min()
        if (ie - ib) % istep != 0:
            raise RuntimeError("can not create geomtry (error when determine iline/istep)") # yapf: disable

        xb = keys[:, 1].min()
        xe = keys[:, 1].max()
        diff = np.diff(np.sort(keys[:, 1]))
        diff = diff[diff != 0]
        xstep = diff.min()
        if (xe - xb) % xstep != 0:
            raise RuntimeError("can not create geomtry (error when determine xline/xstep)") # yapf: disable

        if is4d is None:
            # one trace for each position: the offset is no dimension
            line = (keys[:, 0].astype(np.int64) << 32) + keys[:, 1]
            if np.unique(line).size > 0.9 * len(line):
                is4d = False
        if is4d is None or is4d == True:
            is4d = True
            ob = keys[:, 2].min()
            oe = keys[:, 2].max()
            if oe == ob:
                is4d = False
            elif np.unique(keys[:, 2]).size > 500:
                is4d = False
            else:
                try:
                    diff = np.diff(np.sort(keys[:, 2]))
                    diff = diff[diff != 0]
                    ostep = diff.min()
                    if (oe - ob) % ostep != 0:
                        raise RuntimeError("can not create geomtry (error when determine xline/xstep)") # yapf: disable

                    no = int((oe - ob) // ostep + 1)
                except Exception:
                    is4d = False

        ni = int((ie - ib) // istep + 1)
        nx = int((xe - xb) // xstep + 1)
        size = ni * nx * (no if is4d else 1)
        if size > max(10**8, 100 * len(keys)):
            raise RuntimeError(
                f"The numbers go from {ib} to {ie} (step {istep}) and from {xb} to {xe} "
                f"(step {xstep}), this is far more than {len(keys)} traces: these are no "
                "inline and crossline numbers, or some headers are damaged")
        nt = segy.nt
        location = [iline, xline, offset] if is4d else [iline, xline]
        shape = [ni, nx, no, nt] if is4d else [ni, nx, nt]
        ir = dict(min_iline=ib, max_iline=ie, istep=istep)
        xr = dict(min_xline=xb, max_xline=xe, xstep=xstep)

        keys[:, 0] = (keys[:, 0] - ib) / istep
        keys[:, 1] = (keys[:, 1] - xb) / xstep
        if is4d:
            keys[:, 2] = (keys[:, 2] - ob) / ostep
        keys = np.round(keys).astype(np.int32)

        geom = np.full(shape[:-1], -1, np.int32)
        if is4d:
            geom[keys[:, 0], keys[:, 1], keys[:, 2]] = np.arange(segy.ntrace)
        else:
            geom[keys[:, 0], keys[:, 1]] = np.arange(segy.ntrace)

        geominfo = {
            'location': location,
            'shape': shape,
            'iline': ir,
            'xline': xr,
        }
        if is4d:
            geominfo['offset'] = dict(min_offset=ob, max_offset=oe, ostep=ostep)

        geominfo['geom'] = geom

        return geominfo
    finally:
        if need_close:
            segy.close()


def load_by_geom(
    fname,
    geominfo: dict,
    *,
    ib: int = 0,
    ie: int = -1,
    xb: int = 0,
    xe: int = -1,
    ob: int = 0,
    oe: int = -1,
    tb: int = 0,
    te: int = -1,
) -> np.ndarray:
    """
    Using the given geom, extract data without scanning. This is useful for unsorted SEG-Y file.
    
    `geominfo` must contain the key locations, shape, and ranges. For example:
    
    geominfo = {
        'location': [189, 193],
        'shape': [650, 781, 951],
        'iline': dict(min_iline=2201, max_iline=2850, istep=1),
        'xline': dict(min_xline=5650, max_xline=7210, xstep=2),
        'geom': geom, # geom is a (ni, nx) array for 3D or (ni, nx, no) for 4D}
    """
    is4d = False
    shape = geominfo['shape']
    if 'offset' in geominfo:
        is4d = True
        assert len(shape) == 4
    else:
        assert len(shape) == 3

    ie = shape[0] if ie == -1 else ie
    xe = shape[1] if xe == -1 else xe
    te = shape[-1] if te == -1 else te
    if is4d:
        oe = shape[2] if oe == -1 else oe

    # check bound
    assert ib >= 0 and ib < ie and ie <= shape[0]
    assert xb >= 0 and xb < xe and xe <= shape[1]
    assert tb >= 0 and tb < te and te <= shape[-1]
    if is4d:
        assert ob >= 0 and ob < oe and oe <= shape[2]

    if isinstance(fname, Pysegy):
        segy = fname
        need_close = False
    else:
        segy = Pysegy(str(fname))
        need_close = True

    try:
        if not is4d:
            x, y = np.meshgrid(np.arange(ib, ie), np.arange(xb, xe), indexing='ij')
            shape = x.shape
            index = geominfo['geom'][x.flatten(), y.flatten()]
            d = _collect_with_valid_indices(segy, index, shape, tb, te)
        else:
            x, y, z = np.meshgrid(np.arange(ib, ie),
                                  np.arange(xb, xe),
                                  np.arange(ob, oe),
                                  indexing='ij')
            shape = x.shape
            index = geominfo['geom'][x.flatten(), y.flatten(), z.flatten()]
            d = _collect_with_valid_indices(segy, index, shape, tb, te)

        return d
    finally:
        if need_close:
            segy.close()


def _collect_with_valid_indices(segy: Pysegy, index: np.ndarray, shape,
                                tb: int, te: int) -> np.ndarray:
    index = np.asarray(index, dtype=np.int32)
    ns = te - tb
    out = np.zeros((index.size, ns), dtype=np.float32)
    valid = index >= 0
    if np.any(valid):
        out[valid] = segy.collect(index[valid], tb, te)
    return out.reshape(*shape, ns)


################# atomic operation ####################

def set_keyi2(header: np.ndarray, loc: int, value: int, endian: str = '>'):
    loc = loc - 1
    header[loc:loc + 2] = np.array([value], dtype=f'{endian}i2').view(np.uint8)
    return header

def set_keyi4(header: np.ndarray, loc: int, value: int, endian: str = '>'):
    loc = loc - 1
    header[loc:loc + 4] = np.array([value], dtype=f'{endian}i4').view(np.uint8)
    return header

def get_keyi2(header: np.array, loc: int, endian: str = '>'):
    loc = loc - 1
    return np.frombuffer(header[loc:loc + 2], dtype=f'{endian}i2')[0]

def get_keyi4(header: np.array, loc: int, endian: str = '>'):
    loc = loc - 1
    return np.frombuffer(header[loc:loc + 4], dtype=f'{endian}i4')[0]

def trace_count(fname: str) -> int:
    """
    Count the total numbers of a segy file

    Parameters
    ----------
    segy: str
        input segy file

    Returns
    -------
    int
        The total numbers of a segy file
    """
    warnings.warn("`trace_count` is deprecated and will be removed. Please use `ntrace` instead.")
    return ntrace(fname)


############### Deprecated functions ####################


def fromfile_by_guess(*args, **kwargs):
    raise RuntimeError(
        "`fromfile_by_guess` is deprecated and removed. Please use `fromfile` instead."
    )


def tofile_by_guess(*args, **kwargs):
    raise RuntimeError(
        "`tofile_by_guess` is deprecated and removed. Please use `tofile` instead."
    )


def scan_prestack(*args, **kwargs):
    raise RuntimeError(
        "`scan_prestack` is deprecated and removed. Please use `metaInfo` instead."
    )


def load_prestack3D(*args, **kwargs):
    raise RuntimeError(
        "`load_prestack3D` is deprecated and removed. Please use `fromfile` instead."
    )


def create_by_sharing_header_guess(*args, **kwargs):
    raise RuntimeError(
        "`create_by_sharing_header_guess` is deprecated and removed. Please use `create_by_sharing_header` instead."
    )


def scan_unsorted3D(*args, **kwargs):
    """
    Scan an unsored 3D SEG-Y file and get the geometry
    """
    raise RuntimeError(
        "`scan_unsorted3D` is deprecated and removed. Please use `full_scan` instead."
    )


def load_unsorted3D(*args, **kwargs):
    """
    using fromfile_without_scan to load unsorted 3D segy file
    """
    raise RuntimeError(
        "`load_unsorted3D` is deprecated and removed. Please use `load_by_geom` instead."
    )
