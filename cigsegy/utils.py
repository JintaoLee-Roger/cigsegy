# Copyright (c) 2024 Jintao Li.
# Computational and Interpretation Group (CIG),
# University of Science and Technology of China (USTC).
# All rights reserved.

import numpy as np
# from cigsegy import get_trace_keys
from cigsegy.cpp._CXX_SEGY import Pysegy
from .constinfo import *
from .geometry import guess, _guess_xy_locations


# Names for `SegyNP.headers`
kHeaderNames = {
    'shot': 9,
    'channel': 13,
    'source': 17,
    'cdp': 21,
    'cdp_trace': 25,
    'sx': 73,
    'sy': 77,
    'rx': 81,
    'ry': 85,
    'cdpx': 181,
    'cdpy': 185,
    'scalar': 71,
}


def ebcdic_to_ascii(ebcdic_str: bytes) -> str:
    """Convert EBCDIC encoded string to ASCII."""
    return ''.join(kEBCDICtoASCIImap.get(byte, '?') for byte in ebcdic_str)


def ascii_to_ebcdic(ascii_str: str) -> bytes:
    """Convert ASCII encoded string to EBCDIC."""
    return bytes(kASCIItoEBCDICmap.get(char, 0) for char in ascii_str)


def parse_bheader(bheader: np.ndarray):
    """
    Parse binary header.
    """
    assert bheader.size == 400, "Binary header size must be 400 bytes."
    out, hstring = _parse_header(bheader, kBinaryHeaderHelp)

    return out, hstring


def parse_theader(theader: np.ndarray):
    """
    Parse trace header.
    """
    assert theader.size == 240, "Trace header size must be 240 bytes."
    out, hstring = _parse_header(theader, kTraceHeaderHelp)

    return out, hstring


def parse_metainfo(meta: dict):
    out = ""

    # shape information
    shapeinfo = "shape: "
    if meta['ndim'] == 2:
        shapeinfo += f"(n-trace, n-time) = ({meta['ntrace']}, {meta['nt']})"
    elif meta['ndim'] == 3:
        shapeinfo += f"(n-inline, n-crossline, n-time) = ({meta['ni']}, {meta['nx']}, {meta['nt']})"
    else:
        shapeinfo += f"(n-inline, n-crossline, n-offset, n-time) = ({meta['ni']}, {meta['nx']}, {meta['no']}, {meta['nt']})"

    out += shapeinfo + "\n"
    out += f"N traces: {meta['ntrace']}\n"

    # interval
    intervalinfo = "interval: "
    if meta['ndim'] == 2:
        intervalinfo += f"dt = {meta['dt']//1000} ms"
    else:
        intervalinfo += f"di(iline) = {meta['di']:.2f} {meta['unit']}, dx(xline) = {meta['dx']:.2f} {meta['unit']}, dt = {meta['dt']//1000} ms"
    out += intervalinfo + "\n"

    # range
    rangeinfo = "range: "
    end_time = meta['start_time'] + (meta['nt'] - 1) * meta['dt'] / 1000
    timer = f"t: {meta['start_time']} - {end_time} ms"
    if meta['ndim'] > 2:
        rangeinfo += f"inline: {meta['start_iline']} - {meta['end_iline']}, crossline: {meta['start_xline']} - {meta['end_xline']}, "
    if meta['ndim'] == 4:
        rangeinfo += f"offset: {meta['start_offset']} - {meta['end_offset']}, "
    rangeinfo += timer
    out += rangeinfo + "\n"

    tracesort = "trace sorting code: " + kTraceSortingHelp.get(
        meta.get('trace_sorting_code', 0), "Unknown"
    )
    out += tracesort + "\n"

    dformat = f"scalar: {meta.get('scalar', 1)}, data format: " + kDataSampleFormatHelp.get(  # yapf: disable
        meta.get('dformat', 5), "Unknown"
    )
    out += dformat + "\n"

    kinfo = "(key info) "
    stepinfo = "           "
    if meta['ndim'] > 2 and meta['iline'] is None:
        kinfo += "positions of the traces: your keys"
    elif meta['ndim'] == 3:
        kinfo += f"iline: {meta['iline']:3}, xline: {meta['xline']:3}"
        stepinfo += f"istep: {meta['istep']:3}, xstep: {meta['xstep']:3}"
    elif meta['ndim'] == 4:
        kinfo += f"iline: {meta['iline']:3}, xline: {meta['xline']:3}, offset: {meta['offset']:3}"
        stepinfo += f"istep: {meta['istep']:3}, xstep: {meta['xstep']:3}, ostep: {meta['ostep']:3}"
    elif meta['ndim'] == 2:
        kinfo += f"xloc: {meta.get('xloc', 181):3}, yloc: {meta.get('yloc', 185):3}"
    if meta['ndim'] > 2:
        kinfo += f", xloc: {meta['xloc']:3}, yloc: {meta['yloc']:3}"
    kinfo += "\n"
    out += kinfo
    out += stepinfo + "\n"

    return out


def post_process_meta(segy: Pysegy, meta: dict, apply_scalar=True):
    unit = segy.bkeyi2(55)
    if apply_scalar and 'di' in meta and 'dx' in meta:
        if meta['scalar'] == 0:
            meta['scalar'] = 1
        scalar = -1 / meta['scalar'] if meta['scalar'] < 0 else meta['scalar']
        meta['di'] *= scalar
        meta['dx'] *= scalar
    if unit == 2:
        meta['unit'] = 'ft'
    else:
        meta['unit'] = 'm'
    return meta


def make_2d_meta(segy: Pysegy, xloc: int = None, yloc: int = None):
    if xloc is None or yloc is None:
        xloc, yloc = _guess_xy_locations(segy)

    dt = segy.bkeyi2(17)
    if dt <= 0:
        dt = segy.keyi2(0, 117)
    scalar = segy.keyi2(0, 71)
    if scalar == 0:
        scalar = 1

    meta = {
        'ndim': 2,
        'ntrace': segy.ntrace,
        'nt': segy.nt,
        'dt': dt,
        'start_time': segy.keyi2(0, 105),
        'trace_sorting_code': segy.bkeyi2(29),
        'dformat': segy.bkeyi2(25),
        'scalar': scalar,
        'xloc': xloc,
        'yloc': yloc,
    }
    return post_process_meta(segy, meta, False)


############# Internal functions #############


def _to_number(d, loc, ksize, dtype):
    return np.frombuffer(d[loc - 1:loc + ksize - 1].tobytes(), dtype=dtype)[0]


def _parse_header(header: np.ndarray, help_dict: dict) -> dict:
    """
    Parse binary header.
    """
    out = {}
    hstring = []
    for key, (disc, ksize) in help_dict.items():
        if ksize == 1:
            out[key] = header[key - 1]
        elif ksize == 2:
            out[key] = _to_number(header, key, ksize, '>i2')
        elif ksize == 4:
            out[key] = _to_number(header, key, ksize, '>i4')
        elif ksize == 8:
            out[key] = _to_number(header, key, ksize, '>i8')
        else:
            out[key] = 0
        hstring.append(f"{key:^3} - {key+ksize-1:^3}: {out[key]:<8} - {disc}")

    return out, hstring
