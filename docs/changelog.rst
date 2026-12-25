
Changelog
#########


v1.2.1
--------

- Added a parameters ``indices`` to ``get_trace_keys`` and ``collect`` functions to support the user-defined trace indices.
- Damaged trace headers no longer crash Python or put traces in the wrong place. A single trace whose inline or crossline number does not fit in with those around it is read where it belongs, and a warning tells about it.
- Lines may begin and end anywhere, have gaps, or have traces twice; line numbers may be negative or go down. All ways to read, write and cut give the same result.
- The locations of the inline and crossline numbers are found in more files: small surveys, falling or negative numbers, files sorted by crossline, 2-byte numbers, CDP gathers (21/25), regular shot gathers (such as 9/1 and 13/37), and prestack gathers without a regular offset. Only a few headers are read for it.
- Opening large files with irregular lines is much faster.
- Extended textual headers, traces with more than 32767 samples, files without a sample interval, and files filled up with empty traces can be read.
- ``SegyNP`` works better with numpy and PyTorch: ``np.asarray(d, dtype=...)``, ``d.size``, ``d.dtype`` is a ``np.dtype``, and it can be pickled, such as for the workers of a ``DataLoader``.
- ``fast_read=True`` gives the same slices as the normal way.
- ``cigsegy.inspect`` tells what a file is, why a place in the trace header is not taken, and how to open the file.
- What you give (``keylocs``, ``ndim``) is followed, or it is an error that tells why. Before, wrong places or a wrong name silently gave a 2D view.
- **Changed:** prestack data is opened as single traces, ``(n_trace, n_time)``, unless ``keylocs``, ``ndim=3`` / ``ndim=4`` or ``is4d`` asks for the regular grid. It opens at once, and no trace is left out. The same holds for ``fromfile``, ``tofile``, ``to_npy`` and ``metaInfo``. Files where less than 10% of the grid has a trace are no volume, too.
- ``SegyNP.headers('shot', 'offset', 189)`` reads numbers of all traces by name or byte, to choose traces with numpy.
- ``as_unsorted=True`` finds the inline and crossline numbers by itself, and ``keys=`` puts the traces where you want them.
- ``fromfile``, ``tofile``, ``to_npy``, ``metaInfo``, ``get_metaInfo`` and ``get_lineInfo`` accept ``keylocs``, as ``SegyNP`` does.
- IBM floats are converted much faster, with the same values.
- ``ix_to_xy`` and ``xy_to_ix`` work for files opened with ``as_unsorted=True`` or ``keys=``, and for 4D data. For unsorted files, the distances ``di`` and ``dx`` are known, too.
- Without coordinates in the trace headers, ``ix_to_xy`` and ``xy_to_ix`` raise an error instead of giving meaningless numbers. Single traces without coordinates are left out.
- ``create_by_sharing_header`` accepts ``keylocs`` as a dict, too. The meaning of a list has not changed.
- Fixed: ``SegyWriter.keylocs(iline=189, xline=193)`` took the steps as 1 and left out traces when the line numbers of the template go by 2 or more. Steps that are not given are found automatically now.
- Fixed: ``ix_to_xy`` and ``xy_to_ix`` with indices (the default) were wrong when the line numbers go by 2 or more, or fall.
- Fixed: ``xy_to_ix`` was wrong by hundreds of lines for very large coordinates (about 1e9, such as those stored 100 times larger).
- Fixed: ``arbitrary_line`` accepts line numbers (``ptype='line'``) again, and ``ptype='auto'`` recognises coordinates smaller than 100000.
- Fixed: the places of ``x/y`` in prestack data. The shot position was taken for the position of the gather when the first traces belong to one gather.
- Packages for Python 3.9 to 3.14, and for macOS on Intel, too. Python 3.9 or newer is needed.


v1.2.0
--------
**A breaking change.**

- Removed some dependencies, such as ``fmt``, ``progressbar``, making it easy to install.
- Refactored c++ code, making it more efficient and maintainable.
- A improved ``SegyNP`` class, which is more efficient and easier to use.


v1.1.9
--------
- fixed a bug with out-of-int32 range offsets (occurred on Windows)
- changed code for creating large files to speed things up
- optimize ``SegyNP``



v1.1.8
---------
- fixed a bug when create file on windows
- deal with interreput signal
- optimize ``SegyNP``



v1.1.7
--------

- Refine the ``scan`` function to support more situations.
- Add supports for dealing with more data sample formats, such as 4-byte, two's complement integer.
- Add a new class ``SegyNP`` to simulate the segy file accessed as a numpy array.
- Add functions: ``scan_unsorted3D`` and ``load_unsorted3D`` to support 3D unsorted data.
- Remove the comparison part of the documents, as ``segysak`` has a large update.
- ``use_guess`` in the functions like ``metaInfo`` has been deseperated.
- Added more atomic operations, enabling finer control of SEG-Y files
- And more ...


v1.1.6
-------

- Fixed a bug of ``create_by_sharing_header`` when the file is huge.
- Add functions: ``scan_prestack`` and ``load_prestack3D`` to support 3D prestack data (4D array).


v1.1.5
------

- Disable the progress bar in jupyter notbook.
- Allow ``numpy slice`` in ``create_by_sharing_header`` function. Now you **don't** need ``data.clone()`` to create a memory continuous sub-array to the function.
- Add a ``tools.read_header`` to read the full binary/trace header. This function is based on 3 functions of ``Pysegy``, i.e., ``Pysegy.get_binary_header()``, ``Pysegy.get_trace_header()``, ``Pysegy.get_trace()``.
- Add a function ``tools.get_metaInfo()`` obtain the meta information in dict.
- Add documents and post on `read the docs <https://cigsegy.readthedocs.io/>`_ website.

v1.1.4
------

- Support create a segy from a sub-volume array and a full volume segy header, using ``cigsegy.create_by_sharing_header('sub.segy', 'header-full.segy', dsub, iline=, xline=, istep=, xstep=, offset=)``
- Add a function ``Pysegy.cut(outsegy, ...)`` to cut a sub-volume from the full segy file and save to a segy file
- For all functions to create a segy file, you can use ``custom_info`` to custom the first 12 lines of textual header
- Support the segy files with inline first order, (i.e., the order is time->inline->crossline, the default is time->crossline->inline)
- Fixed a bug of ``scan()`` function
- Add a function ``tools.plot_region(...)`` to plot the region of a segy file

v1.1.2
------

- Add some useful functions, such as ``trace_count()``, ``get_traceInfo()``
- ``fromfile``, ``tofile``, ``create_by_sharing_header`` functions support ``istep`` and ``xstep`` parameters to deal with the segy whose steps of inline/crossline is not 1
- Add ``tools.guess`` function to guess the locations and steps of inline/crossline
- Add ``tools.fromfile_by_guess``, ``tools.tofile_by_guess``, ``create_by_sharing_header_guess`` to support unknown segy files
- Support windows/MSVC