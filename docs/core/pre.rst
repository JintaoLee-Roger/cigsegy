Pre-Stack and 4D Data
#####################

Pre-stack files are rarely regular: the number of traces differs from gather to
gather, offsets have no fixed step, and there are several cables or nodes.  So
``cigsegy`` does not put them into a grid by itself.  It opens the file as single
traces, gives you the trace headers as NumPy arrays, and reads the traces that
you choose, in the order you want.


Look at the File
================

.. code-block:: python

   import cigsegy

   print(cigsegy.inspect("gather.sgy"))

It tells what the file is, where the numbers are, and how to open it, without
reading all of it.


Choose Traces
=============

.. code-block:: python

   import numpy as np

   d = cigsegy.SegyNP("gather.sgy", ndim=2)  # (n_trace, n_sample), opens at once
   h = d.headers("iline", "xline", "offset")

   # one CMP gather, sorted by offset
   idx = np.flatnonzero((h["iline"] == 1200) & (h["xline"] == 2300))
   idx = idx[np.argsort(h["offset"][idx])]
   gather = d[idx]
   offsets = h["offset"][idx]

A shot gather and a common offset section are read in the same way:

.. code-block:: python

   h = d.headers("shot", "channel", "offset", "sx", "sy", "rx", "ry")

   shot = d[h["shot"] == 501]
   near = d[np.abs(h["offset"]) < 200]
   window = d[h["shot"] == 501, 500:900]

``headers`` takes names, or bytes such as ``d.headers(9, 13, (233, 2))``.
Coordinates are as they are in the file, without their scalar (``"scalar"``).
All headers of a file have to be read once, which takes time for a large file on
a hard disk, so keep the arrays, for example with ``np.savez``.


Regular Grid
============

If the data is regular, or if zeros in place of missing traces are fine, ask for
the grid ``(n_inline, n_xline, n_offset, n_sample)``:

.. code-block:: python

   gathers = cigsegy.SegyNP("gather.sgy", ndim=4)
   gathers = cigsegy.SegyNP("gather.sgy", keylocs=[189, 193, 37])

   one_cmp = gathers[20, 30, :, :]
   near = gathers[:, :, :8, :]

   data = cigsegy.fromfile("gather.sgy", is4d=True)
   cigsegy.metaInfo("gather.sgy", is4d=True)

Shot gathers with the same channels in each shot make up a 3D grid
``(n_shot, n_channel, n_sample)``:

.. code-block:: python

   shots = cigsegy.SegyNP("shots.sgy", ndim=3)

It is an error if there is no such grid, for example without a regular offset.


Your Own Grid
=============

Pass ``keys`` with the position of each trace, in the order of the file.  Here
the third dimension is the number of the trace in its gather:

.. code-block:: python

   d = cigsegy.SegyNP("gather.sgy", ndim=2)
   h = d.headers("iline", "xline", "offset")

   order = np.lexsort((h["offset"], h["xline"], h["iline"]))
   il, xl = h["iline"][order], h["xline"][order]
   first = np.r_[True, (np.diff(il) != 0) | (np.diff(xl) != 0)]
   number = np.empty(d.ntrace, int)
   number[order] = np.arange(d.ntrace) - np.flatnonzero(first)[np.cumsum(first) - 1]

   keys = np.c_[h["iline"], h["xline"], number]
   gathers = cigsegy.SegyNP("gather.sgy", keys=keys)


Unsorted Pre-Stack Files
========================

If trace order is not regular, request an unsorted geometry map:

.. code-block:: python

   gathers = cigsegy.SegyNP(
       "unsorted_gather.sgy",
       keylocs={"iline": 189, "xline": 193, "offset": 37},
       as_unsorted=True,
   )

This is slower to open because all trace headers must be scanned, but later
array indexing uses the geometry map.


Write 4D Data
=============

Use ``SegyWriter.from_template`` when output traces correspond to existing
template traces:

.. code-block:: python

   b = cigsegy.SegyWriter.from_template("gather.sgy", "processed.sgy")
   b.as_4d().overwrite(True)

   with b.open() as w:
       w.write(processed)

Use ``SegyWriter.create(...).as_4d()`` when generating a regular 4D SEG-Y from
scratch:

.. code-block:: python

   b = cigsegy.SegyWriter.create(
       "created_gather.sgy",
       shape=(120, 200, 48, 1500),
       sample_interval_us=2000,
       overwrite=True,
   )
   b.as_4d().grid(iline_start=1000, xline_start=2000, offset_start=100)

   with b.open() as w:
       w.write(gathers)
