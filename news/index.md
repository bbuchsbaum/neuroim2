# Changelog

## neuroim2 0.20.0

- `split_reduce(<NeuroVec>, fac)` with one factor element per volume
  (grouping time points) always failed with “x must be same length as
  split variable”. It now returns one row per level and one column per
  voxel, the summary of that voxel’s time points in the group. Grouping
  by voxel is unchanged. When the number of voxels equals the number of
  volumes the factor length is ambiguous: voxel grouping still takes
  precedence, now with a warning. The default mean (no `FUN`) is
  computed from group sums, about 150 times faster on a 64 x 64 x 40 x
  200 image grouped by time, with the same values.

- `grid_to_grid(<matrix>, vox)` offset a flipped axis by the size of the
  transform matrix (always 5 for a 4 x 4 matrix) instead of the image,
  so any flip gave wrong voxel coordinates. The matrix method gains a
  `dims` argument, the input grid dimensions, which it requires when the
  transform flips an axis; the offset now comes from the input axis that
  feeds each flipped output axis, so permuted flips are correct. It also
  now refuses a matrix that is not a signed permutation of the axes
  (entries within 1e-6 of -1, 0 or 1 are rounded). The `NeuroSpace`
  method is unchanged.

- [`read_vol_list()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vol_list.md)
  given volumes of different dimensions now gives its intended “list of
  volumes must all have same dimensions” error instead of an internal
  coercion error.

- The internal NIML reader dropped every attribute of an element (so
  data blocks could not be read) and printed attribute structure to the
  console; attributes are now kept and the reader is quiet. Labels of
  elements with no attributes no longer keep a trailing `>`. Text data
  blocks with several values per node (`ni_type="2*float"`) are read one
  row per node instead of coming back as `NA` and swallowing the next
  element; binary `double` blocks are read as 8-byte values; attribute
  values keep their slashes and, when quoted, their spaces.

- `matchAnatomy3D()`,
  [`which_dim()`](https://bbuchsbaum.github.io/neuroim2/reference/which_dim-methods.md)
  (axis not in the space) and
  [`strip_extension()`](https://bbuchsbaum.github.io/neuroim2/reference/strip_extension-methods.md)
  (file not matching the format) failed while building their own error
  messages (“no method for coercing this S4 class to a vector”); the
  errors now name the axes or the format.

- On R 4.6 and later, [`mean()`](https://rdrr.io/r/base/mean.html),
  [`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md),
  [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md),
  [`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
  and `show()` no longer copy the whole dense image. R 4.6 changed
  read-only access to shared vectors so that it duplicates them; these
  functions now read the shared image without triggering that. Results
  are unchanged. The in-place read is slower than the copy it avoids, by
  roughly 0.1 s per 200 MB of image for
  [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  and
  [`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md).
  Nothing changes on R 4.5 and earlier.

- `mmap`, `bigstatsr`, `RNiftyReg` and `patchwork` moved from Imports to
  Suggests, and `stringr` is no longer used, so neuroim2 installs and
  loads where those packages are unavailable (webR has no binaries for
  `mmap` or for `bigstatsr`’s `rmio`/`ff` dependencies). Reading, masked
  reading, file-backed access, arithmetic and `assemble = FALSE` plots
  need none of them. What does need one now stops with an error naming
  the package and its
  [`install.packages()`](https://rdrr.io/r/utils/install.packages.html)
  call: memory mapping (`read_vec(mode = "mmap")`,
  [`MappedNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/MappedNeuroVec-class.md),
  [`as_mmap()`](https://bbuchsbaum.github.io/neuroim2/reference/as_mmap.md))
  needs `mmap`;
  [`BigNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/BigNeuroVec-methods.md)
  and `read_vec(mode = "bigvec")` need `bigstatsr`; resampling an image
  ([`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md),
  [`resample_to()`](https://bbuchsbaum.github.io/neuroim2/reference/resample_to.md),
  [`deoblique()`](https://bbuchsbaum.github.io/neuroim2/reference/deoblique.md)
  on a volume) needs `RNiftyReg`; assembled figures
  ([`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
  and
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md),
  [`plot_checkerboard()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_checkerboard.md),
  [`plot_edge_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_edge_overlay.md)
  with the default `assemble = TRUE`) need `patchwork`. Users who
  install neuroim2 from source without these packages, and packages that
  relied on neuroim2 to pull them in, should install them explicitly.
  With `assemble = FALSE` the plot functions no longer build the
  assembled figure at all; the returned panels and assembled figures are
  unchanged. The `data` slot of `BigNeuroVec` is now declared `"ANY"`,
  with a validity check that it holds a `bigstatsr` FBM.

- Every 4-D class now supports what `DenseNeuroVec` did (audit of
  2026-12-20). `MappedNeuroVec`, `FileBackedNeuroVec`, `BigNeuroVec`,
  `NeuroVecSeq` and `SparseNeuroVec` take arithmetic with numbers and
  with other vectors, comparisons, unary minus, `Math` functions
  ([`abs()`](https://rdrr.io/r/base/MathFun.html),
  [`sqrt()`](https://rdrr.io/r/base/MathFun.html),
  [`round()`](https://rdrr.io/r/base/Round.html), …), `Summary`
  functions, `!`,
  [`as.array()`](https://bbuchsbaum.github.io/neuroim2/reference/as.array.md),
  [`as.vector()`](https://rdrr.io/r/base/vector.html),
  [`as.dense()`](https://bbuchsbaum.github.io/neuroim2/reference/as.dense.md),
  [`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md),
  [`as_nifti()`](https://bbuchsbaum.github.io/neuroim2/reference/as_neuro.md),
  [`downsample()`](https://bbuchsbaum.github.io/neuroim2/reference/downsample-methods.md),
  [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md),
  [`bilateral_filter_4d()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter_4d.md)
  and the `cgb_*()` functions; most of these used to error.
  `DenseNeuroVec` results are unchanged, and every other class returns
  the same type as a `DenseNeuroVec` does: `vec * 2`, `vec > 0`,
  `vec == vec` and `!vec` give a plain array, while unary minus and
  `Math` functions give a `DenseNeuroVec` on the same space. (Adding two
  `SparseNeuroVec`s still gives a `SparseNeuroVec`, as before.)
  [`is.na()`](https://rdrr.io/r/base/NA.html) on these classes now gives
  a logical array; it returned a single `FALSE`, and `!` on a
  `SparseNeuroVec` returned an empty vector.

- `SparseNeuroVol` arithmetic between two sparse volumes now works for
  every operator (`/`, `^`, `%%` and `%/%` errored), comparisons against
  dense or sparse volumes work, unary minus and `Math` functions work
  (returning a `DenseNeuroVol`, as for a dense volume),
  [`mean()`](https://rdrr.io/r/base/mean.html) is the mean over all
  voxels (it was `NA`), [`length()`](https://rdrr.io/r/base/length.html)
  is the number of voxels (it was 1) and
  [`as.matrix()`](https://bbuchsbaum.github.io/neuroim2/reference/as.matrix.md)
  has one row per voxel. [`prod()`](https://rdrr.io/r/base/prod.html) of
  a sparse object is 0 when it has a structural zero.
  [`is.na()`](https://rdrr.io/r/base/NA.html) on a `SparseNeuroVol`
  returns a logical array.

- One-voxel selections return a time x 1 matrix for every class:
  `series(x, i, drop = FALSE)`, `series(x, <1-row matrix>)` and
  `NeuroVecSeq` coordinate selections used to return a bare vector or
  mis-shaped matrix for some classes.
  [`split_reduce()`](https://bbuchsbaum.github.io/neuroim2/reference/split_reduce-methods.md)
  with a factor level that holds one voxel is fixed as a result.

- [`concat()`](https://bbuchsbaum.github.io/neuroim2/reference/concat-methods.md)
  and
  [`NeuroVecSeq()`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroVecSeq.md)
  now refuse inputs on different grids (dimensions, spacing or
  orientation) and sparse inputs with different masks; they used to
  combine them silently.
  [`NeuroVecSeq()`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroVecSeq.md)
  with no arguments is an error.

- Validity checks: `DenseNeuroVol`, `DenseNeuroVec`, `LogicalNeuroVol`
  and `SparseNeuroVol` objects whose data do not match the space’s
  dimensions are refused at construction, with a message that gives both
  sizes.
  [`ROIVol()`](https://bbuchsbaum.github.io/neuroim2/reference/ROIVol.md)
  refuses coordinates outside the space, and `x[[i]]` on a vector
  refuses 0, negative, `NA` and out-of-range volume numbers for every
  class (dense and sparse vectors returned an all-NA or a wrong volume).

- Smaller fixes:
  [`downsample()`](https://bbuchsbaum.github.io/neuroim2/reference/downsample-methods.md)
  works on every 4-D class and on `SparseNeuroVol` (densified);
  [`split_blocks()`](https://bbuchsbaum.github.io/neuroim2/reference/split_blocks-methods.md)
  with a factor drops unused levels instead of erroring;
  [`drop_dim()`](https://bbuchsbaum.github.io/neuroim2/reference/drop_dim-methods.md)
  refuses to drop a spatial axis of a 4-D space; `BinaryReader` reads
  gzip files; `NeuroSlice(indices = )` checks the indices;
  [`mask()`](https://bbuchsbaum.github.io/neuroim2/reference/mask-methods.md)
  works on a `NeuroVecSeq`;
  [`vectors()`](https://bbuchsbaum.github.io/neuroim2/reference/vectors-methods.md)
  on a matrix with a numeric subset no longer recurses forever.

- `ClusteredNeuroVec` indexing has one definition: `x[,,,t]` with one
  time point returns a volume, several time points return a 4-D array
  (they errored), and [`mean()`](https://rdrr.io/r/base/mean.html)
  returns the mean volume (it returned `NA`).
  [`summary()`](https://rdrr.io/r/base/summary.html) of an `ROIVol` with
  `NA` values or no voxels no longer fails, and `show()` prints “all NA”
  instead of warning on an all-NA image.

- [`extensions()`](https://bbuchsbaum.github.io/neuroim2/reference/extensions.md),
  [`extension()`](https://bbuchsbaum.github.io/neuroim2/reference/extension.md)
  and
  [`has_extensions()`](https://bbuchsbaum.github.io/neuroim2/reference/has_extensions.md)
  now work on images and headers read from NIfTI files;
  [`extensions()`](https://bbuchsbaum.github.io/neuroim2/reference/extensions.md)
  had no methods.

- neuroim2 no longer imports all of RNifti.
  [`ndim()`](https://bbuchsbaum.github.io/neuroim2/reference/ndim-methods.md),
  [`origin()`](https://bbuchsbaum.github.io/neuroim2/reference/origin-methods.md),
  [`extension()`](https://bbuchsbaum.github.io/neuroim2/reference/extension.md)
  and
  [`extensions()`](https://bbuchsbaum.github.io/neuroim2/reference/extensions.md)
  on an RNifti image defer to RNifti. `dbscan` is no longer a
  dependency.

- Duplicate method and class definitions that were silently shadowed
  have been removed (behaviour is that of the copy that was in effect).

- Memory-mapped and masked reads, and file names (audit 2026-12-20).

  - `read_vec(mode = "mmap")` and
    [`MappedNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/MappedNeuroVec-class.md)
    returned wrong values, with no error, for a file in the other byte
    order, for a `.nii.gz` passed to
    [`MappedNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/MappedNeuroVec-class.md),
    and for a `vox_offset` that is not a multiple of the element size.
    The last now reads correctly; the first two are refused with an
    error that names the reason. USHORT data can now be mapped; 64-bit
    and unsigned 32-bit data are still refused. A 3-D file maps as a
    one-volume 4-D vector, mapped values are always double, and a mapped
    vector restored by
    [`readRDS()`](https://rdrr.io/r/base/readRDS.html) says which file
    to re-map instead of failing with “invalid mmap pointer”. Anyone who
    memory-mapped big-endian or misaligned files should re-run those
    analyses.
  - The session-wide cache of memory maps is gone. A masked read after
    the file was rewritten or replaced could return the old values or
    fail, and every file read kept a file descriptor open until R
    exited.
  - `read_vec(<.nii.gz>, mode = "mmap")` failed on the second call for
    the same file, or for any file with the same base name, and needed
    R.utils; it now inflates to a new temporary file with base R each
    time.
  - `read_vec(mask = )` and
    [`read_hyper_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_hyper_vec.md)
    now read through the compiled reader. They failed on uncompressed
    USHORT, UINT, LONG and ULONG files, and returned wrong values for
    UINT above 2^31, LONG beyond the int32 range and INT_MIN. Masked
    reads are also 3x (`.nii`) to 6x (`.nii.gz`) faster, about the cost
    of reading the whole image rather than 3-7x it.
  - [`read_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md)
    now errors instead of ignoring `mask` with `mode = "mmap"` or
    `"filebacked"`, and `indices` with `"filebacked"`; a mask whose
    dimensions are permuted relative to the image is an error (it
    selected the wrong voxels); a name not ending in `.nii`/`.nii.gz`
    gets a message instead of a method-dispatch error.
  - Paths beginning with `~` can be read and written.
    `read_vol("sub-1")` no longer reads `sub-10_T1w.nii`: only an exact
    name, or that name plus an image extension, is opened.
    [`write_vol()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vol-methods.md)/[`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
    refuse `.hdr` and `.img` names (they wrote a file nothing could
    read) and compress `.NII.GZ` names.
  - TR, units, `sform_code`, `descrip` and the other carried header
    fields now survive a masked, mapped or file-backed read,
    [`sub_vector()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_vector-methods.md),
    `[[` and
    [`concat()`](https://bbuchsbaum.github.io/neuroim2/reference/concat-methods.md),
    so a later write no longer resets the TR to 0 or relabels an MNI
    image as scanner space.
  - [`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md)
    on a `FileBackedNeuroVec` reads only the requested elements (about
    20x faster for one voxel, and no longer reads the whole file);
    [`as.matrix()`](https://bbuchsbaum.github.io/neuroim2/reference/as.matrix.md)
    of a `MappedNeuroVec` builds the matrix a volume at a time; writing
    an image makes no payload-sized temporary copies (4x faster for an
    int16 image). Output files are unchanged.

- Experimental dense CIFTI-2 support reads scalar, label and time-series
  files. Open with
  [`neuroim2::read_cifti()`](https://bbuchsbaum.github.io/neuroim2/reference/read_cifti.md)
  and index by measurement and grayordinate.
  [`as_neurovec()`](https://bbuchsbaum.github.io/neuroim2/reference/as_neurovec.md)
  extracts the sampled voxels and
  [`surface_values()`](https://bbuchsbaum.github.io/neuroim2/reference/surface_values.md)
  returns cortical values in mesh vertex order.
  [`read_image()`](https://bbuchsbaum.github.io/neuroim2/reference/read_image.md)
  recognizes CIFTI before volumetric dispatch. CIFTI metadata requires
  the suggested xml2 package.

- Plot polish across
  [`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  and
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md).
  Outer margins scale with the device and the crop around the head is
  tighter, so brains fill more of small strips. Oriented anatomy is
  drawn with display-only cubic upsampling; layer data stay on the voxel
  grid and overlays are never smoothed. The colorbar no longer draws a
  grey stick between its arms: the sub-threshold range is a short gap,
  and an arm with no voxels past the threshold is left off.
  Negative-only maps now use the cold arm of the diverging scale (they
  were drawn in one warm colour). Automatic slices are evenly spaced,
  L/R letters sit in the lower corners of the first tile, and the
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md)
  edge fade no longer darkens overlay blobs. `scales` is now an imported
  package (already a ggplot2 dependency).

- Slice labels in
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  and
  [`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md)
  no longer sit on the anatomy in small tiles. The label has a fixed
  physical size while the crop margin around the head is proportional to
  the head, so with many slices in a row, a narrow figure, or an image
  whose head fills the field of view, the label (and in
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  its box) covered the top of the brain. The top of the tiles is now
  raised by just enough for the label to clear the foreground at the
  size the figure is drawn; figures whose margin already fits the label
  are unchanged.

- New
  [`as_neuro()`](https://bbuchsbaum.github.io/neuroim2/reference/as_neuro.md)
  and
  [`as_nifti()`](https://bbuchsbaum.github.io/neuroim2/reference/as_neuro.md)
  move images between neuroim2 and the rest of the R neuroimaging
  ecosystem without a round trip through a file.
  [`as_neuro()`](https://bbuchsbaum.github.io/neuroim2/reference/as_neuro.md)
  takes an RNifti `niftiImage` (or `internalImage`) or an oro.nifti
  `nifti` object – so also the output of RNiftyReg, neurobase and fslr –
  and returns a `DenseNeuroVol` or `DenseNeuroVec` with the image’s
  affine.
  [`as_nifti()`](https://bbuchsbaum.github.io/neuroim2/reference/as_neuro.md)
  returns a `niftiImage` from any volume or vector, writing the affine
  to both sform and qform.
  [`RNifti::asNifti()`](https://rdrr.io/pkg/RNifti/man/asNifti.html)
  dispatches on neuroim2 objects too.

- The coordinate conversions –
  [`index_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_coord-methods.md),
  [`index_to_grid()`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_grid-methods.md),
  [`coord_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_index-methods.md),
  [`coord_to_grid()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_grid-methods.md),
  [`grid_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_coord-methods.md)
  and
  [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  – now work on any volume or vector, not only on its `NeuroSpace`, and
  whether the indices or coordinates are stored as integer or double.
  Previously which calls had a method depended on both:
  `index_to_coord(vol, 100)` and `coord_to_index(vec, c(0, 0, 0))`
  failed with “unable to find an inherited method”, and
  `index_to_coord(vol, 100L)` with “non-conformable arguments”
  ([\#58](https://github.com/bbuchsbaum/neuroim2/issues/58)).

- [`index_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_coord-methods.md)
  accepts a single index and returns a one-row matrix; it failed with
  “non-conformable arguments” for one double index, as in
  `index_to_coord(space(vol), 5)`
  ([\#54](https://github.com/bbuchsbaum/neuroim2/issues/54)).

- [`coord_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_index-methods.md),
  [`coord_to_grid()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_grid-methods.md),
  [`grid_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_coord-methods.md)
  and
  [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  accept a data frame with one point per row, such as a table of peak
  coordinates. A matrix with the wrong number of columns is reported as
  such, with a hint when it looks transposed, rather than as
  “non-conformable arguments”.

- [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  with a length-3 grid coordinate works on a 4-D space; it failed with
  “`dimensions` must have length 3, not 4”.

- `vol[i]` with a single numeric index is now always linear indexing, as
  for base arrays
  ([\#60](https://github.com/bbuchsbaum/neuroim2/issues/60)). On
  `DenseNeuroVol`, an index vector whose values all fell within
  `dim(vol)[1]` used to return whole first-dimension slices instead, so
  `vol[which(mask)]` silently returned the wrong values when the mask
  lay in the first x-row, and
  [`conn_comp()`](https://bbuchsbaum.github.io/neuroim2/reference/conn_comp-methods.md)
  failed with “argument lengths differ” on such masks. `SparseNeuroVol`
  and `ClusteredNeuroVol` never did linear indexing through `vol[i]`;
  they do now and return plain values. `vol[i, drop = FALSE]` is linear
  indexing too, as in base R (it returned a slice only when `i` fitted
  the first dimension); use `vol[i, , , drop = FALSE]` for a slice.
  `vol[i, ]`, `vol[i, , ]` and `vol[i, , k]` still index the first
  dimension. The same mistake gave wrong values from
  [`split_fill()`](https://bbuchsbaum.github.io/neuroim2/reference/split_fill-methods.md)
  and an error from `as.sparse(<DenseNeuroVol>, <numeric>)` when the
  selected voxels all lay in the first x-row; both are fixed.

- [`conn_comp()`](https://bbuchsbaum.github.io/neuroim2/reference/conn_comp-methods.md)
  and
  [`ClusteredNeuroVol()`](https://bbuchsbaum.github.io/neuroim2/reference/ClusteredNeuroVol-class.md)
  no longer warn “clustered volume only contains 1 partition” when there
  is a single cluster
  ([\#59](https://github.com/bbuchsbaum/neuroim2/issues/59)). A single
  component is an ordinary result.

- Signed overlays in
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  and
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md)
  use the host’s diverging ramp,
  `options(neuro.palette.diverging = ...)`, when `ov_cmap` is `NULL`, so
  statistical maps are drawn in the same ramp as the design-matrix and
  contrast figures of fmridesign and fmrireg. With the option unset the
  default stays `"cold_hot"`; an unusable value is reported and ignored
  ([\#62](https://github.com/bbuchsbaum/neuroim2/issues/62)).

- A host ramp of anchors around a neutral middle (5, 7, … colours, such
  as `neuro.palette.diverging`) starts at its first anchor past the
  middle at +/-threshold, rather than at a washed-out tint 30% of the
  way along. Short colour vectors given as `ov_cmap` are interpolated to
  a graded ramp rather than drawn in a few flat bands. Named palettes
  and full palette vectors are unchanged
  ([\#62](https://github.com/bbuchsbaum/neuroim2/issues/62)).

- Slice labels on the tiles of every slice figure sit on a small box of
  the tile colour, so anatomy reaching the top of a cropped tile no
  longer runs through them. In
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  the L/R letters are left off the first tile when the key is shown (by
  default with `style = "report"`), because the key under the tiles
  already states the convention. `annotate = NULL` (the new default)
  draws the letters whenever the key is not shown; `annotate = TRUE`
  forces them
  ([\#63](https://github.com/bbuchsbaum/neuroim2/issues/63)).

- [`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md)
  (and so
  [`resample_to()`](https://bbuchsbaum.github.io/neuroim2/reference/resample_to.md))
  accepts a 4-D target – a `NeuroVec` or a 4-D `NeuroSpace`, e.g. a
  functional run – for a volume source, resampling onto the target’s
  spatial grid. Previously there was no method for a `NeuroVec` target,
  and a 4-D `NeuroSpace` target failed. `ClusteredNeuroVol` sources keep
  their labels as before.

- AFNI datasets (`.HEAD`/`.BRIK`) are now placed correctly in world
  space. AFNI records geometry in DICOM (RAI) coordinates, but the
  reader used the DICOM `ORIGIN` as an RAS origin and built the
  transform from `abs(DELTA)`, so datasets were mirrored in x and y
  (e.g. an LPI dataset read as RAS with its origin sign-flipped).
  [`trans()`](https://bbuchsbaum.github.io/neuroim2/reference/trans-methods.md),
  [`spacing()`](https://bbuchsbaum.github.io/neuroim2/reference/spacing-methods.md)
  and
  [`origin()`](https://bbuchsbaum.github.io/neuroim2/reference/origin-methods.md)
  of AFNI headers now come from `IJK_TO_DICOM_REAL` (or `IJK_TO_DICOM`,
  or `ORIENT_SPECIFIC`/`DELTA`/`ORIGIN`) converted to RAS, matching
  nibabel’s AFNI reader.

- `coords(<ROIVol>, real = TRUE)` now returns voxel-centre world
  coordinates, identical to
  [`grid_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_coord-methods.md).
  It previously subtracted 0.5 from the 1-based grid coordinates before
  applying the affine, placing every voxel half a voxel off its centre
  (by `spacing / 2` along each axis).

- The bundled template `inst/extdata/mni_downsampled.nii.gz` now has a
  correct sform. Its sform was the identity plus a translation, which
  takes precedence over the qform and made the image read as 1 mm
  voxels; it is the MNI152 template downsampled to 48 x 57 x 48, so
  [`spacing()`](https://bbuchsbaum.github.io/neuroim2/reference/spacing-methods.md)
  now reports about 4.02 mm and its world coordinates are MNI
  millimetres. Voxel values are unchanged. Code that relied on the old 1
  mm geometry of this file (mm radii, kernel widths, world coordinates)
  should scale accordingly; the vignettes have been updated
  ([\#50](https://github.com/bbuchsbaum/neuroim2/issues/50)).

- [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
  [`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md),
  [`plot_checkerboard()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_checkerboard.md)
  and
  [`plot_edge_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_edge_overlay.md)
  gain a `label_size` argument controlling the size of the in-tile slice
  label (orientation letters are drawn 10% larger). It was previously
  fixed at 3.1 and could not be changed by theme settings
  ([\#51](https://github.com/bbuchsbaum/neuroim2/issues/51)).

- `coords(x, i)` on a `SparseNeuroVec`, `BigNeuroVec` or
  `IndexLookupVol` now converts full spatial voxel indices to grid
  coordinates. Previously it decoded each voxel’s position within the
  mask as a grid index. Voxels outside the mask are omitted. If none
  match, the result is now a 0 × 3 matrix instead of a single `NA`. Use
  `nrow(coords(x, i)) == 0L` to check for an empty result. Omitting `i`
  returns all mask voxels in `indices(x)` order on all three classes.

- `coords(<ROIVec>, real = TRUE)` now returns voxel-centre world
  coordinates, identical to
  [`grid_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_coord-methods.md)
  and to the `ROIVol` method. It was half a voxel off on every axis (by
  `spacing / 2`), which affected the world coordinates of anything
  returned by
  [`series_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/series_roi.md)
  and the searchlight series functions. On a bare
  [`ROICoords()`](https://bbuchsbaum.github.io/neuroim2/reference/ROICoords.md),
  which has no image space, it now says so instead of failing with
  “non-conformable arguments”.

- `ClusteredNeuroVec` now returns the right cluster’s series for any set
  of cluster ids. Its voxel-to-column map held the raw ids, so
  [`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md),
  `x[i, j, k, t]` and `x[,,,t]` were correct only when the ids were
  exactly `1..K`: with a gap or no id 1 (ids `2, 3, 4`) they silently
  returned a neighbouring cluster’s series, and with atlas-style ids
  (`10, 20, 30`) they failed with “subscript out of bounds”. A second
  [`sub_clusters()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_clusters.md)
  on a `ClusteredNeuroVec` unmapped every voxel (all `NA`). Objects
  built from a parcellation whose ids are not `1..K` should be rebuilt.
  A matrix passed to
  [`ClusteredNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/ClusteredNeuroVec.md)
  must now have one column per cluster.

- The column names of `as.matrix(<ClusteredNeuroVec>)` now name each
  column after its own cluster id. They followed the order of
  `label_map` while the columns follow ascending ids, so with
  `label_map = list(B = 20, A = 10)` the column called “A” held cluster
  20.

- `space(<ClusteredNeuroVec>)` returns the object’s own space. It
  rebuilt one from the dimensions and spacing, dropping the origin and
  the affine, so world coordinates taken from it were wrong for any
  image with a non-zero origin or a non-RAS orientation.

- [`patch_set()`](https://bbuchsbaum.github.io/neuroim2/reference/patch_set.md)
  patches are now centred on their voxel. The offsets were built with a
  doubled [`seq()`](https://rdrr.io/r/base/seq.html), so a 3x3x3 patch
  covered the voxels one to three steps *after* its centre on every axis
  and did not contain the centre voxel at all, and `dims = c(1, 1, 1)`
  returned eight values instead of one. Every patch returned by earlier
  versions was displaced; results computed from them should be redone.

- [`split_fill()`](https://bbuchsbaum.github.io/neuroim2/reference/split_fill-methods.md)
  no longer mixes up groups when the factor has an unused level. With a
  level declared but absent from the volume (a parcel missing after
  masking, for instance), every group after it received another group’s
  result, silently when the groups were the same size. Calls with a
  factor in which every level occurs are unaffected.

- [`sub_vector()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_vector-methods.md)
  on a `NeuroVecSeq` (what
  [`read_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md)
  returns for several files) now returns the volumes in the order
  requested. It returned them grouped by run, so
  `sub_vector(x, c(6, 1))`, a permutation such as
  `sub_vector(x, order(condition))`, or a character index whose labels
  were not in run order gave the right volumes in the wrong order, with
  the volume labels reordered the same way. Requests that were already
  increasing are unaffected. An index that is empty, `NA` or below 1 is
  now an error.

- A voxel selector that falls outside the image is now an error instead
  of returning another voxel’s data. `series(x, i)` with a linear index
  past the last voxel decoded it modulo the dimensions and returned the
  series of some other voxel (dense and sequence vectors; the other
  containers already raised an error, which now says what is out of
  range), and so did `series_roi(x, i)` on any vector;
  `series(x, i, j, k)` and `[i, j, k]` on sparse and clustered volumes
  wrapped `i = dim + 1` to the first voxel of the next row; and
  [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  /
  [`coord_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_index-methods.md)
  turned a point outside the grid into a wrapped index, 0, a negative
  number or an index past the end.
  [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  now stops with a message naming the first such point.
  [`coord_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_index-methods.md)
  returns `NA` for a world coordinate outside the field of view (or with
  a missing coordinate), so one stray point in a peak table does not
  stop the lookup; filter with `!is.na()`.
  [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  also truncates each coordinate on its own: a fractional y or z no
  longer leaks into x. Code that relied on the silent wrap must now drop
  or clip points outside the image first.

- [`sub_vector()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_vector-methods.md)
  with a single volume index on a dense or memory-mapped vector (also
  through a one-volume block of
  [`split_blocks()`](https://bbuchsbaum.github.io/neuroim2/reference/split_blocks-methods.md)
  or a `NeuroVecSeq`) returns a usable 4-D vector. Its data had lost the
  fourth dimension, so `[[`, `[`,
  [`vols()`](https://bbuchsbaum.github.io/neuroim2/reference/vols-methods.md),
  [`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md),
  [`concat()`](https://bbuchsbaum.github.io/neuroim2/reference/concat-methods.md)
  and printing all failed with “incorrect number of dimensions”.
  [`sub_vector()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_vector-methods.md)
  on dense, mapped and sparse vectors now also refuses an index of 0, a
  negative or `NA` index, and an empty index; 0 and negative indices
  used to produce an object whose data did not match its declared number
  of volumes.

- [`mask()`](https://bbuchsbaum.github.io/neuroim2/reference/mask-methods.md)
  of a `DenseNeuroVec` or `FileBackedNeuroVec`, and the mask built when
  [`read_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md)
  is given `mask =` as an array or vector, now carry the image’s affine.
  They were rebuilt from the voxel size and origin alone, which gives an
  axis-aligned RAS space: for an LAS image (FSL and MNI templates) the
  mask was left-right mirrored in world space, for an oblique image
  rotated, so world coordinates taken from it were wrong, a mask written
  with
  [`write_vol()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vol-methods.md)
  did not overlay its data, and `apply_mask(x, mask(x))` failed. RAS
  axis-aligned images are unaffected.
  [`mask()`](https://bbuchsbaum.github.io/neuroim2/reference/mask-methods.md)
  of a `MappedNeuroVec` (`read_vec(mode = "mmap")`) failed with “no slot
  of name mask”; it now returns the full-grid mask.

- [`write_vol()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vol-methods.md)
  and
  [`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
  no longer turn `NA` into 0 when the image was read from an integer
  file. With no `data_type`, the writer kept the source’s integer type
  whenever the *finite* values fitted it, and stored every `NA`, `NaN`
  or `Inf` as 0, which reads back as 0 or, for a scaled source, as the
  scaling intercept: a masked int16 image written back had its
  masked-out voxels turned into real-looking values. Such images are now
  written as FLOAT and keep their missing values (read back as `NaN`),
  or as DOUBLE when a finite value is an integer that FLOAT cannot hold
  exactly (beyond 2^24, as in some atlas label sets), so the labels come
  back unchanged; unmodified integer images still round-trip in their
  own type. With an explicit integer `data_type`, non-finite values are
  still stored as 0 (no integer code exists for them), but now with a
  warning that says how many.

- Arithmetic between two `SparseNeuroVec` objects keeps every voxel of
  the union of their masks. A voxel with an `NA` or `NaN` at any time
  point (a 0/0 in a ratio, say) was dropped from the result, so its
  finite values at every other time point became zeros; a voxel that
  came out zero at every time point was dropped too, which made `x - x`
  an error and broke
  [`concat()`](https://bbuchsbaum.github.io/neuroim2/reference/concat-methods.md)
  with an operand. Results now equal the dense computation on the union
  mask.

- Several paths no longer transpose a vector’s data when the number of
  voxels equals the number of volumes.
  [`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md)
  on a mapped, file-backed or sequence vector and
  [`split_scale()`](https://bbuchsbaum.github.io/neuroim2/reference/split_scale-methods.md)
  on a `DenseNeuroVec` handed a time-by-voxel matrix to a constructor
  that guesses the orientation, and `read_vec(mode = "bigvec")` did the
  same with the mask voxels and time points; in the square case each
  voxel received another voxel’s (or time point’s) values.
  [`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md)
  on those containers now uses the dense method, so a constant voxel is
  0 instead of `NaN` there too. With a single volume,
  [`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md)
  on a dense vector divided by zero and returned `NaN` everywhere; it
  now returns 0 when centring (the values unchanged when only scaling),
  as the sparse method already did.
  [`as.matrix()`](https://bbuchsbaum.github.io/neuroim2/reference/as.matrix.md)
  of a one-volume `FileBackedNeuroVec` was 1 x n instead of n x 1, which
  broke
  [`concat()`](https://bbuchsbaum.github.io/neuroim2/reference/concat-methods.md),
  [`mean()`](https://rdrr.io/r/base/mean.html) and arithmetic on it; it
  is now also a single read of the file.
  [`BigNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/BigNeuroVec-methods.md)
  gains an `orientation` argument, as
  [`SparseNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/SparseNeuroVec-class.md)
  has.

- `as(<DenseNeuroVol>, "LogicalNeuroVol")` now converts the values to a
  mask (voxel \> 0, the rule of
  [`LogicalNeuroVol()`](https://bbuchsbaum.github.io/neuroim2/reference/LogicalNeuroVol-class.md),
  [`as.mask()`](https://bbuchsbaum.github.io/neuroim2/reference/as.mask.md)
  and the sparse coercion). It returned the original doubles under the
  logical class, so [`which()`](https://rdrr.io/r/base/which.html) on it
  failed, indexing an image with it selected voxels by their values, and
  [`ClusteredNeuroVol()`](https://bbuchsbaum.github.io/neuroim2/reference/ClusteredNeuroVol-class.md)
  built from a mask read from a file stored a numeric mask:
  [`sub_clusters()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_clusters.md)
  then failed, and a mask whose foreground was not exactly 1 (0/255, a
  probability map) failed the cluster-count check. Negative voxels now
  become `FALSE`, and an `NA` voxel stays `NA` in the mask.

### Faster, with the same results

From the 2026-12-20 performance audit. Times are CPU on an optimised
build. Results are identical to before, except
[`centroid()`](https://bbuchsbaum.github.io/neuroim2/reference/centroid-methods.md)
of a `NeuroSpace` and
[`grid_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_coord-methods.md)
/
[`coord_to_grid()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_grid-methods.md)
on oblique affines, which are equal to within floating-point rounding
(about 1e-15 relative), because the arithmetic is grouped differently.

- [`conn_comp()`](https://bbuchsbaum.github.io/neuroim2/reference/conn_comp-methods.md)
  with its default `local_maxima = TRUE` no longer compares every voxel
  of a plateau (a binary mask, a label image) with every voxel near it:
  4.2 s to 0.18 s for a 128 x 128 x 90 mask, and minutes to seconds at 1
  mm.
- [`laplace_enhance()`](https://bbuchsbaum.github.io/neuroim2/reference/laplace_enhance.md)
  no longer builds its weight matrices: peak memory for 65,536 voxels
  falls from 2.5 GB to the size of R itself, so a whole volume no longer
  needs tens of gigabytes. It is also slightly faster.
- [`split_scale()`](https://bbuchsbaum.github.io/neuroim2/reference/split_scale-methods.md)
  on a `DenseNeuroVec`: 1.35 s to 0.12 s and 1.9 GB to 0.77 GB allocated
  (64 x 64 x 40 x 100, four runs).
- [`mean()`](https://rdrr.io/r/base/mean.html) of a `DenseNeuroVec`,
  [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  and the first
  [`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md)
  call on an image no longer copy the whole image (250 MB less for a 64
  x 64 x 40 x 200 image).
- [`SparseNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/SparseNeuroVec-class.md)
  from a 4-D array (5x),
  [`vectors()`](https://bbuchsbaum.github.io/neuroim2/reference/vectors-methods.md)
  (9x dense, 24x sparse), sparse-plus-sparse arithmetic on one mask
  (4.5x), `sparse[,,,t]` (3x, 10x less memory), `show()` of a
  `DenseNeuroVol` (6.6x, no volume-sized allocation),
  [`centroids()`](https://bbuchsbaum.github.io/neuroim2/reference/centroids-methods.md)
  of a `ClusteredNeuroVol` (20x at 1,000 clusters),
  [`centroid()`](https://bbuchsbaum.github.io/neuroim2/reference/centroid-methods.md)
  of a `NeuroSpace` (constant time instead of enumerating every voxel,
  or every element of a 4-D grid), and the coordinate conversions
  [`index_to_grid()`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_grid-methods.md)
  (5x),
  [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  (14x),
  [`grid_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_coord-methods.md)
  and
  [`coord_to_grid()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_grid-methods.md)
  (2x, half the memory).

### Documentation

- Vignettes now describe lossless
  [`as_canonical()`](https://bbuchsbaum.github.io/neuroim2/reference/as_canonical.md)
  reorientation and the dimension and spacing updates made by
  [`reorient()`](https://bbuchsbaum.github.io/neuroim2/reference/reorient-methods.md).
- Corrected affine repair, physical-volume comparisons, spatial-grid
  checks before concatenation, and removal of background parcel
  summaries.
- Clarified compressed-file support, memory requirements when
  constructing `BigNeuroVec`, filter comparisons, and interpretation of
  simulated statistics.
- Shared vignette setup now guards optional font dependencies and
  respects each article’s theme parameters.

### Corrected results: geometry, resampling and filters

These fixes come from the 2026-12-20 audit. Each one changes numbers
that earlier versions returned.

- [`downsample()`](https://bbuchsbaum.github.io/neuroim2/reference/downsample-methods.md)
  now returns an affine that says where the averaged data are. Each
  output voxel is the mean of a block of input voxels, but the affine
  was taken from
  [`rescale_affine()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  which holds the centre voxel of the grid fixed, so the image was
  reported 0.5 to 1.5 input voxels away from its true position (1 mm for
  `factor = 0.5` on 2 mm data, with a sign that depended on whether each
  dimension was odd or even). The output affine now puts each voxel at
  the centre of its block, and the outer faces of the field of view do
  not move. Affected: every
  [`downsample()`](https://bbuchsbaum.github.io/neuroim2/reference/downsample-methods.md)
  result for `DenseNeuroVol`, `DenseNeuroVec` and `SparseNeuroVec`
  unless input and output dimensions were both odd. The voxel values of
  dense results are unchanged; redo any overlay, ROI lookup or
  resampling that used the affine of a downsampled image.
- [`downsample()`](https://bbuchsbaum.github.io/neuroim2/reference/downsample-methods.md)
  of a `SparseNeuroVec` now weights a voxel that straddles two output
  blocks by its overlap with each, as the dense methods do. It used to
  assign every voxel to a single block, so with a dimension that is not
  a multiple of the output dimension the blocks were of unequal size and
  a full-mask sparse image gave different values from the same data held
  densely. Affected: sparse results where some `old_dim / new_dim` is
  not a whole number; whole-number blocks give the same values as
  before. Sparse results still differ from dense ones where the data
  contain `NA` or `NaN`: the sparse method propagates them, the dense
  methods skip them.
- [`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md)
  and
  [`resample_to()`](https://bbuchsbaum.github.io/neuroim2/reference/resample_to.md)
  now honour an affine with shear (non-orthogonal axes, as in
  gantry-tilted CT or any 12-parameter affine stored in the sform). Only
  the voxel sizes, a quaternion and the offset were passed to NiftyReg,
  and those cannot describe shear, so the source or target grid was
  silently replaced by the nearest rotation: with a 1 degree shear on a
  256 x 256 x 180 grid at 1 mm the sampled positions were off by 1.4 mm
  at the image centre and 2.7 mm at a corner. The whole affine is now
  passed. Affected: any
  [`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md),
  [`resample_to()`](https://bbuchsbaum.github.io/neuroim2/reference/resample_to.md)
  or
  [`deoblique()`](https://bbuchsbaum.github.io/neuroim2/reference/deoblique.md)
  result where the source or the target affine has shear. Results for
  axis-aligned grids are bit-identical to before; for rotated orthogonal
  grids they change at the level of single-precision rounding (about
  1e-5 of the data range).
- [`cgb_make_graph()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_make_graph.md)
  and
  [`cgb_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_filter.md)
  now use the whole cubic window that the documentation describes.
  Window offsets were packed into one number and unpacked wrongly, which
  dropped every offset whose components have mixed signs (12 of the 26
  neighbours for `window = 1`, 72 of 124 for `window = 2`) and, for
  voxels on a face of the volume, linked them to voxels on the opposite
  face. Smoothing was therefore lopsided along the diagonals and mixed
  signal across the volume boundary. Affected: every graph and every
  [`cgb_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_filter.md)
  /
  [`cgb_smooth()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_smooth.md)
  result from earlier versions; rebuild graphs that were saved.
- [`cgb_make_graph()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_make_graph.md)
  and
  [`cgb_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_filter.md)
  with `time_weights`, `confounds` or `robust` no longer treat each
  voxel as its own neighbour. On that code path the centre voxel entered
  as a full-weight neighbour with correlation 1, so it kept about 40% of
  its own value (up to nearly all of it), took the place of a real
  neighbour when `topk` was set, and could appear twice in its row.
  Affected: every result that used any of the three arguments; smoothing
  is stronger than before.
- [`cgb_make_graph()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_make_graph.md)
  and
  [`cgb_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_filter.md)
  with `time_weights`, `confounds` or `robust` now handle constant
  series and missing values as the unweighted path does, so unit time
  weights give the same graph as no weights, up to rounding. A series
  with no variance left after the nuisance projection (for example a
  constant voxel) got a correlation made of round-off, which could link
  it to a neighbour: two voxels holding 2 and 5 were smoothed to 3.69
  and 3.31 with unit weights and left alone without weights. It now gets
  a correlation of 0, as without weights. Both paths now form the
  centred (or projected) series explicitly, so only a residual below
  round-off (1e-18 of the series’ weighted sum of squares) counts as no
  variance, and a series whose sd is as small as 1e-8 of its mean keeps
  its correlation. A frame with weight 0 is now left out of every sum,
  so censoring a frame gives the same graph as deleting it even when the
  frame holds `NA` (it used to turn the whole run’s correlations into
  0). A non-finite value in a frame with positive weight drops that
  frame from the correlations of pairs involving that voxel, the rule
  the unweighted path already used; before, it made those correlations
  0.  Large values on the dropped frames do not leak into the result: a
      voxel that is constant on a pair’s usable frames gets correlation
      0 there, even if it has spikes on the frames where its neighbour
      is `NA`. Run pooling still weights each run by its length,
      zero-weight frames included. Affected: weighted, confound or
      robust graphs with a constant or near-constant voxel, or with any
      non-finite value in the data.
- [`cgb_smooth()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_smooth.md)
  and
  [`cgb_smooth_loro()`](https://bbuchsbaum.github.io/neuroim2/reference/cgb_smooth_loro.md)
  now stop with an error when the graph was built for a grid of a
  different shape from the image, or when its index arrays do not fit
  the image. Such a call used to write outside the image and could
  return garbage or end the R session. The compiled graph builders also
  reject out-of-range mask indices, run boundaries and projector sizes
  instead of reading outside the data.
- [`guided_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/guided_filter.md)
  is now the published guided filter (He, Sun and Tang
  2013. all the way to the edges of the image. Its box means were
        zero-padded sums divided by the full box size, and every voxel
        equal to 0 was treated as outside the image, so values within
        `radius` voxels of a volume face or of any zero voxel were
        pulled toward zero: a constant image came back at 17-56% of its
        value on its faces, the rim of a skull-stripped brain at about
        half, and an interior voxel that was exactly 0 stayed 0. Box
        means now average only the voxels of the box that lie in the
        image. Zeros are data unless the new `mask` argument says
        otherwise; pass the brain as `mask` to keep a zero background
        out of the local models (voxels outside the mask are returned as
        0). Affected: every
        [`guided_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/guided_filter.md)
        result; values more than `radius` voxels from every face and
        from every zero voxel are unchanged.
- [`enhance_stat_map()`](https://bbuchsbaum.github.io/neuroim2/reference/enhance_stat_map.md)
  uses the same corrected box mean in its despiking, noise estimate,
  guided base layer and detail stage, averaging over the in-mask voxels
  of each box. Results change near the faces of the volume and near the
  edge of the mask (on a 20 x 20 x 20 test map, most voxels moved by
  more than 1%); maps produced for display should be regenerated.
- [`bilateral_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter.md)
  no longer returns its input unfiltered when the image has a `NaN`,
  `NA` or infinite value inside the mask. One such value made the
  estimated range scale `NaN`, every intensity weight 0 and the filter
  the identity, with no warning; the commonest case was a statistical
  map with `NaN` outside the brain filtered without a `mask`. Non-finite
  voxels are now returned unchanged and left out of the neighbour
  averages and of the range scale, as
  [`bilateral_filter_4d()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter_4d.md)
  already did. Affected: results from images with any non-finite in-mask
  value (they were the unfiltered input); finite images give the same
  values as before.
- [`bilateral_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter.md)
  stops with an error when `mask` does not have the dimensions of `vol`,
  and when `vol` is not a `NeuroVol`. A larger mask wrote past the end
  of the output and could crash R; a smaller one filtered the wrong
  voxels.
- [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md),
  [`bilateral_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter.md),
  [`guided_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/guided_filter.md),
  [`enhance_stat_map()`](https://bbuchsbaum.github.io/neuroim2/reference/enhance_stat_map.md)
  and
  [`bilateral_filter_4d()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter_4d.md)
  now stop with an error when `mask` has the image’s dimensions but a
  different affine (for example a reversed x axis, another voxel size or
  another origin), and the 3-D results keep the image’s space. The
  mask’s voxels were applied by index regardless, and the 3-D results
  were given the mask’s space, so the smoothed image was silently
  relabelled with the mask’s geometry. Affected: calls with a mask whose
  affine differs from the image’s by more than a relative 1e-4; resample
  such a mask to the image first. The usual way to hit the new error is
  a mask built as `LogicalNeuroVol(x, NeuroSpace(dim(img)))` for an
  image whose affine is not the default one; build it as
  `LogicalNeuroVol(x, space(img))`.
- [`Kernel()`](https://bbuchsbaum.github.io/neuroim2/reference/Kernel.md)
  now evaluates `FUN` at the documented distance, from the centre of
  each voxel to the centre of the kernel in the units of `vdim`. Every
  offset used to be pulled 0.5 units toward the centre on each axis
  whatever the voxel size, so kernels were flatter than their parameters
  said: with `dnorm(sd = 1)` on 1 mm voxels the centre weight was half
  the Gaussian’s, and on 2 mm voxels the centre-to-face ratio was 3.1
  instead of 7.4. The `coords` slot now holds the voxel-centre offsets.
  Affected: every
  [`Kernel()`](https://bbuchsbaum.github.io/neuroim2/reference/Kernel.md)
  and every
  [`mapf()`](https://bbuchsbaum.github.io/neuroim2/reference/map-methods.md)
  or
  [`embed_kernel()`](https://bbuchsbaum.github.io/neuroim2/reference/embed_kernel-methods.md)
  result built from one.
- [`embed_kernel()`](https://bbuchsbaum.github.io/neuroim2/reference/embed_kernel-methods.md)
  drops kernel voxels that fall outside the space. A kernel centred
  within its half-width of a face used to have those weights wrapped
  onto the opposite face (or the next row) of the volume, or failed for
  a corner. Affected: kernels embedded near a face.
- [`cluster_searchlight_series()`](https://bbuchsbaum.github.io/neuroim2/reference/cluster_searchlight_series.md)
  now measures the distance between cluster centroids in mm, as `radius`
  is documented. It used voxel units, so on 3 mm data a 3 mm radius
  reached three voxels, and on anisotropic voxels the `k` nearest
  clusters were the nearest in voxel counts, not in space. The seed
  cluster is now always the first column (with `radius` the neighbours
  came back in cluster order, so this held only for cluster 1), and the
  other clusters follow by increasing distance. Affected: `radius`
  results on any grid that is not 1 mm isotropic, `k` results on
  anisotropic grids, and any code that relied on column order with
  `radius`. The radius is inclusive with a relative tolerance of 1e-6,
  so a rotated 1 mm grid, whose stored steps are 1.00000003 mm, keeps
  its neighbours at exactly `radius`.
- [`cluster_searchlight_series()`](https://bbuchsbaum.github.io/neuroim2/reference/cluster_searchlight_series.md)
  names each window after its own cluster when the volume has a
  `label_map`. Names were taken in `label_map` order while the windows
  are in increasing id order, so with `label_map = list(B = 20, A = 10)`
  the window called “A” held cluster 20. Affected: results looked up by
  name for a `label_map` not sorted by id.

## neuroim2 0.19.2

CRAN release: 2026-12-08

- The tests for invalid NIfTI headers now accept line breaks in the
  error messages. This fixes the failures on CRAN’s macOS checks.

## neuroim2 0.19.1

CRAN release: 2026-10-06

- Dense
  [`vectors()`](https://bbuchsbaum.github.io/neuroim2/reference/vectors-methods.md)
  iteration now extracts its underlying array once, avoiding repeated
  full-array extraction on R-devel. Voxel order and returned values are
  unchanged; the complete vignette examples and tests remain enabled.

### Upgrading from CRAN 0.13.0

This release collects the changes recorded below for versions 0.14
through 0.19.1. It retains the R \>= 4.3 requirement. Analyses and
plotting code should account for these changes:

- The methodless
  [`neuroim2::scale()`](https://rdrr.io/r/base/scale.html) generic has
  been removed. Use [`base::scale()`](https://rdrr.io/r/base/scale.html)
  for ordinary matrices and vectors, and
  [`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md)
  for neuroimaging time series.
- [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  now derives its default kernel width from millimetre-scale `sigma` and
  voxel spacing. Use `window = 1` explicitly to reproduce the old
  default kernel; use the new default for the requested smoothing width.
- [`as_canonical()`](https://bbuchsbaum.github.io/neuroim2/reference/as_canonical.md)
  now permutes and flips voxels without interpolation or cropping.
  [`reorient()`](https://bbuchsbaum.github.io/neuroim2/reference/reorient-methods.md)
  also permutes dimensions and spacing. Previously processed images may
  have lost data; regenerate them from their originals.
- [`conn_comp()`](https://bbuchsbaum.github.io/neuroim2/reference/conn_comp-methods.md)
  now enforces `local_maxima_dist`. Peak counts and coordinates may
  change; rerun peak-based analyses and inspect the resulting tables.
- [`SparseNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/SparseNeuroVec-class.md)
  accepts an explicit matrix `orientation`. For a square matrix returned
  by
  [`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md),
  use `orientation = "time_x_voxels"`.
- The five `plot_*` helpers return figures visibly and share new slice,
  crop, palette, threshold and layout defaults. Use `draw = TRUE` to
  draw immediately and return invisibly. For panel lists from
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
  [`plot_edge_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_edge_overlay.md)
  or
  [`plot_checkerboard()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_checkerboard.md),
  replace `draw = FALSE` with `assemble = FALSE`. Recheck saved figures
  and downstream panel manipulation.

### Documentation checks

The
[`image()`](https://bbuchsbaum.github.io/neuroim2/reference/image.md),
[`as.raster()`](https://bbuchsbaum.github.io/neuroim2/reference/as.raster.md)
and ClusteredNeuroVol-to-DenseNeuroVol coercion help topics now include
usage matching their documented arguments.

### Decoded mapped reads and sequence orientation

`MappedNeuroVec` now applies source intensity slope/intercept exactly
once, including per-volume scaling. Previously mapped access could
return stored integers while dense and file-backed access returned
decoded intensities. Re-read mapped inputs and rerun analyses that used
scaled images.

`series(NeuroVecSeq, ...)` now preserves time-by-voxel orientation when
the number of selected voxels equals the number of time points in a
component. Previously those square blocks were silently transposed, also
affecting voxel-group reductions. These two correctness fixes are shared
with the separate 0.20.0 development work; lazy block iteration is not
included here.

Sparse
[`downsample()`](https://bbuchsbaum.github.io/neuroim2/reference/downsample-methods.md),
[`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md),
arithmetic,
[`concat()`](https://bbuchsbaum.github.io/neuroim2/reference/concat-methods.md)
and coercion from `ROIVec` now preserve time-by-voxel orientation when
the number of output voxels equals the number of time points. The former
shape heuristic silently transposed those results. Internal sparse reads
and dense-to-sparse conversions also declare their known matrix layout
explicitly, avoiding spurious ambiguity warnings.

[`as.sparse()`](https://bbuchsbaum.github.io/neuroim2/reference/as.sparse.md)
now preserves matrix dimensions when converting a `DenseNeuroVec` with
one time point or a mask selecting one voxel. Numeric voxel indices and
`LogicalNeuroVol` masks retain the same voxel-by-time matrix and
time-by-voxel series contracts. Previously these singleton cases errored
after dropping the selected data to a vector.

Numeric masks also retain each value at its original voxel when indices
are unsorted or repeated. Previously unsorted indices could silently
assign values to different voxels, and repeated indices could fail a
cardinality check. Numeric and equivalent logical masks now agree,
including negative exclusions, zeros and empty selections. Missing,
non-finite and positive out-of-bounds indices are rejected. Recompute
sparse conversions made with unsorted masks.

### Reproducible soft-alpha overlays ([\#21](https://github.com/bbuchsbaum/neuroim2/issues/21))

[`soft_alpha_params()`](https://bbuchsbaum.github.io/neuroim2/reference/soft_alpha_params.md)
is now exported. It validates its inputs, accepts an explicit `knee`,
and returns an `alpha_floor`, so the soft opacity curve can be previewed
and reused.
[`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
gains `alpha_knee`, `alpha_cap`, `alpha_floor`, `alpha_mid`, `gamma_min`
and `gamma_max` (appended to the signature), decoupling opacity from the
colour limits. The resolved curve is recorded in
`attr(result, "soft_alpha")`. Defaults are unchanged.

### Bilateral filter bandwidths across maps ([\#20](https://github.com/bbuchsbaum/neuroim2/issues/20))

The
[`bilateral_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter.md)
and
[`bilateral_filter_4d()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter_4d.md)
help now explains that `range_scale = NULL` estimates the intensity
bandwidth per input, so equal `intensity_sigma` values are not
comparable across subjects or contrasts. For batch or group work, reuse
one fixed `range_scale`.

### Skull-stripped backgrounds ([\#19](https://github.com/bbuchsbaum/neuroim2/issues/19))

The background window of the redesigned plot functions is computed over
head voxels, so bright tissue in skull-stripped images is no longer
clipped (0% of brain voxels clipped on a skull-stripped MNI152 T1,
versus 5.4% with the previous whole-image robust quantiles).
`bg_range = "data"` remains available for a full-range window.

### SparseNeuroVec matrix orientation ([\#31](https://github.com/bbuchsbaum/neuroim2/issues/31))

[`SparseNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/SparseNeuroVec-class.md)
documents the matrix layout convention and accepts an explicit
`orientation` argument (`"auto"`, `"voxels_x_time"`, `"time_x_voxels"`).
When `n_voxels == n_timepoints`, auto mode keeps the historic
voxels-by-time assumption but warns; pass
`orientation = "time_x_voxels"` for a square
[`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md)
result so the data are not silently transposed.

### Redesigned slice figures (behavior change)

[`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md),
[`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
[`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
[`plot_edge_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_edge_overlay.md)
and
[`plot_checkerboard()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_checkerboard.md)
now share one figure engine and look like one family: borderless black
tiles cropped to the head, world-coordinate slice labels (`z = -12 mm`),
haloed orientation letters, and a compact fixed-width colorbar placed
beside the tiles.

- **Defaults that work without tuning.** Slices are chosen inside the
  brain (or the supra-threshold overlay) instead of evenly across the
  whole field of view; the background window is computed over head
  voxels so white matter no longer clips; air renders black.
- **Honest overlay scales.** The robust overlay scale comes from the
  whole map’s supra-threshold values (so it no longer collapses below
  the threshold), is identical whichever slices are shown, always
  contains the threshold, greys out the sub-threshold band on the
  colorbar, and labels the end tick `>= cap` when data exceed it. Signed
  maps default to a new threshold-aware `"cold_hot"` palette; unsigned
  maps to `"hot"`. Graded opacity modes keep every supra-threshold voxel
  at least 60% opaque and fade the colorbar to match.
- **Figures fit the page they are saved on.** Every function returns a
  figure object (class `neuro_fig`, a patchwork) that is re-arranged for
  the device it is drawn on, so
  `ggsave("f.png", plot_overlay(...), width = 6, height = 9)` gives a
  filled, centred layout. `+`, `&`, `|` and `/` work, including
  `+ labs(title = ...)`.
- **Return convention.** Figures are returned visibly, like a ggplot;
  `draw = TRUE` prints immediately and returns the figure invisibly.
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
  [`plot_edge_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_edge_overlay.md)
  and
  [`plot_checkerboard()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_checkerboard.md)
  now return one assembled figure by default; pass `assemble = FALSE`
  for the list of panels (previously `draw = FALSE`).
- **plot_ortho()** draws all views at one physical scale from one 3-D
  head crop, with a gapped crosshair, per-view world coordinates, and an
  optional `overlay` (centred on its peak by default).
- **Registration QC.**
  [`plot_edge_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_edge_overlay.md)
  thins contours, focuses on the brain, draws coinciding contours in
  `agree_color` (`NA` turns this off), can compute edges itself
  (`compute_edges = TRUE`) and has a colour key.
  [`plot_checkerboard()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_checkerboard.md)
  quantile-matches the moving image, interleaves tiles only inside the
  brain, anchors the pattern to the visible top-left corner, and states
  it in a key. Both default their `labels` to `c("fixed", "moving")`.
- New shared arguments where missing: `unit` (`"index"` or `"mm"` for
  `zlevels`/`coord`), `n_slices`, `annotate`, `canvas`, `interpolate`
  and `draw` (all five), and `assemble` (all but
  [`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
  which returns a single faceted plot). `ncol = NULL` chooses the layout
  that fills the canvas.
- The `style = "report"` bottom legend strip is replaced by a one-line
  key (plane, neurological convention, and what the threshold shows).
- Errors use cli and name the offending argument; out-of-range slice
  positions report the valid range.

### Configurable colorbar titles

[`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md),
[`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
and
[`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md)
gain a `cbar_title` argument naming the quantity drawn above the
report-style colorbar. It defaults to `"value"`, which is what the
colorbar has always shown, so existing figures are unchanged. The new
argument is appended after the existing parameters so positional callers
of `legend` / `crop` / `interpolate` keep working. Set it to the
statistic actually being displayed – `cbar_title = "Semipartial r"`,
`"Delay coefficient (% signal change)"` – so a figure does not assert a
quantity it is not showing.

### Sign-neutral overlay legend (behavior change)

The `style = "report"` legend strip previously labeled its swatches
“Positive activation” / “Negative activation”, or “Activation” for
unsigned maps. An overlay is not necessarily a BOLD activation map – it
may be a correlation difference, a semipartial r, or a regression
coefficient – so the labels are now “Positive” / “Negative” and
“Suprathreshold”. The accompanying “higher than threshold” / “lower than
threshold” subtitles are unchanged. Figures using `style = "report"`
will render with the new wording.

## neuroim2 0.19.0

### Sparse NIfTI writing

[`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
now writes `SparseNeuroVec` images directly through the public API,
preserving voxel/time ordering, geometry, volume labels, and zeros
outside the mask in `.nii` and `.nii.gz` files
([\#36](https://github.com/bbuchsbaum/neuroim2/issues/36)). Writing
still expands the sparse values into a full voxel buffer, but no
explicit `DenseNeuroVec` conversion is required.

### Index-only searchlight geometry

`searchlight_indices(mask, radius, nonzero = TRUE)` now compiles
spherical searchlights directly to 1-based full-volume linear indices.
It uses the same cached, anisotropic spherical-offset and compiled
boundary-clipping machinery as the existing searchlight APIs, but
constructs no ROI objects or coordinate matrices and never changes
parallel execution state. The result records centre indices and spatial
metadata so downstream sparse-measurement builders can use the geometry
without taking on neuroim2’s analysis or execution policy.

### Slice plots now preserve anatomical orientation

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) for `NeuroVol`
and `NeuroSlice`,
[`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
[`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
and the overlay/registration-QC helpers now share one affine-derived
display transform. Native slice axes are permuted and flipped so right,
anterior, and superior point toward increasing screen coordinates. This
fixes axial plots whose anterior direction was rotated toward
screen-right, corrects sagittal orientation labels from L/R to P/A,
handles permuted voxel axes, and keeps oblique native slices on a
regular raster without silently shifting pixels or resampling values.

Seven defects found by measuring the image-processing layer against
`nilearn` 0.14.0 / scipy, which is the reference for the processing
neuroim2 also does. The harness is in `dev/bench/nilearn/` and the
findings in `dev/nilearn-gap-analysis.md`.

Four of these change results; the sections that do say so explicitly.

### `gaussian_blur()` now applies the smoothing it is asked for

`window` truncates the Gaussian at a fixed number of *voxels* while
`sigma` is in *millimetres*, so the old default of `window = 1` cut the
kernel off at one voxel either side regardless of how wide the kernel
was meant to be. Measured by smoothing an impulse and reading the width
back out:

                                      delivered   requested   shortfall
    gaussian_blur(sigma = 2, window = 1)  3.49 mm    4.71 mm     26%
    gaussian_blur(sigma = 3, window = 1)  3.70 mm    7.06 mm     48%
    gaussian_blur(sigma = 4, window = 1)  3.76 mm    9.42 mm     60%

Worse, the shortfall depended on the voxel size –
`sigma = 2, window = 1` delivered 3.49 mm FWHM on 2 mm voxels and 1.88
mm on 1 mm voxels, so the same call smoothed two acquisitions of the
same brain differently – and nothing warned.

`window` now defaults to `NULL`, meaning “derive the half-width from
`sigma` and the voxel size”, using `scipy.ndimage.gaussian_filter`’s
rule (`int(truncate * sigma / spacing + 0.5)`, `truncate = 4`). Requests
are now honoured to better than 1% of FWHM on isotropic and anisotropic
grids alike.

- **This changes results.** Any call that relied on the old default is
  now applying more smoothing – the amount it was asking for. Passing
  `window` explicitly reproduces the old kernel exactly, so old analyses
  remain reproducible.
- `fwhm` is accepted as an alternative to `sigma`, in millimetres, which
  is the unit smoothing is normally specified in. Giving both is an
  error.
- `truncate` controls how many standard deviations are kept when the
  window is derived.

### `as_canonical()` no longer discards data

Reorienting to RAS is a permutation and a flip of the array: the voxels
are the same voxels, relabelled. It was implemented by building a target
space and handing it to
[`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md),
and
[`reorient()`](https://bbuchsbaum.github.io/neuroim2/reference/reorient-methods.md)
rotated the affine while keeping the *source* dimensions. When the
reorientation permuted axes – which is the whole point – the output grid
did not contain the data:

                         in                 out            nonzero kept
    nilearn reorder_img  AIR 60x72x56  ->   RAS 56x60x72      100%
    as_canonical (was)   AIR 60x72x56  ->   RAS 60x72x56       76.4%

Nearly a quarter of the image was thrown away silently. Going through a
registration library also meant values were interpolated where they
should merely have moved, and that images smaller than four voxels on
any axis were refused outright.

[`as_canonical()`](https://bbuchsbaum.github.io/neuroim2/reference/as_canonical.md)
now permutes and flips the array and rebuilds the affine. It is exact
(the output is a permutation of the input, checked with
[`identical()`](https://rdrr.io/r/base/identical.html)), works at any
size, matches `nibabel::as_closest_canonical` voxel for voxel, and is
about 40x faster.
[`reorient()`](https://bbuchsbaum.github.io/neuroim2/reference/reorient-methods.md)
on a `NeuroSpace` permutes `dim` and `spacing` along with the affine.

### `conn_comp()`’s local maxima were never pruned

`local_maxima_dist` had no effect at any value. `.pruneCoords()` read
the neighbour distances out of
[`dbscan::kNN()`](https://michael.hahsler.net/dbscan/reference/kNN.html)’s
result as `ret$distances`; that component is called `dist`, and `$` does
not partially match a name longer than the one it is looking for, so the
lookup returned `NULL`, the comparison became `logical(0)`, and the
pruning loop exited on its first pass every time. The `local_maxima`
table listed every in-mask voxel – 25,538 rows for 12 components on a 3
mm map, 25,527 of them from a single component, each one voxel from the
next.

Underneath that, the rule did not deliver the minimum distance the
argument documents even when it ran. It compared each voxel only against
its single nearest neighbour, so three points at 0, 5 and 12 mm valued
5, 1 and 9 kept the 5 *and* the 9 at `local_maxima_dist = 15`: the 5
survived because its nearest neighbour was the 1. “The nearest
neighbour” was not well defined either – on a voxel grid more than half
of all points have several neighbours at exactly the same distance, and
which one came back depended on the kd-tree’s traversal order.

The rule is now the one the argument names: a voxel is reported when no
other voxel of its component within `local_maxima_dist` has a larger
value. It is deterministic and the reported maxima are at least
`local_maxima_dist` apart by construction.

                            local_maxima rows    closest pair of maxima
    26-connect   was              25,538              3 mm (one voxel)
                 now                  73              15.1 mm
    6-connect    was              25,538              3 mm (one voxel)
                 now               5,039              15.1 mm

- **This changes results** for anyone reading
  `conn_comp(...)$local_maxima`. What it returned before was the
  component’s voxel list, not its maxima.
- The search is now a single compiled pass over a uniform grid rather
  than a
  [`dbscan::kNN()`](https://michael.hahsler.net/dbscan/reference/kNN.html)
  call per component per round, which is also what made the rest of
  [`conn_comp()`](https://bbuchsbaum.github.io/neuroim2/reference/conn_comp-methods.md)
  worth speeding up. `dbscan` is no longer used here.

### Connected components in compiled code

[`conn_comp_3D()`](https://bbuchsbaum.github.io/neuroim2/reference/conn_comp_3D.md)
was a two-pass union-find written in interpreted R, building a 26x3
neighbour matrix per voxel and running
[`find()`](https://rdrr.io/r/utils/apropos.html) as an R closure.
`src/conncomp.cpp` existed but held only a commented-out sketch of it.
Against `scipy.ndimage.label()` it was 690x slower on a small volume and
4,450x slower on a 1 mm brain – fifteen minutes for one labelling – and
the ratio grew with size.

                                         scipy    before     after
    40x48x38    (7,312 in-mask)         0.001 s    1.4 s     0.024 s
    91x109x91  (90,357 in-mask)         0.016 s   38.4 s     0.31 s
    182x218x182 (720,916 in-mask)       0.152 s  916 s       3.37 s
    labelling alone, 91x109x91          0.016 s      --      0.027 s

The ratio to scipy no longer grows with size: it is flat at 18-22x
across a 100x range in voxel count, and the labelling itself is at
parity. What is left is the per-cluster voxel lists, the cluster table
and the local maxima that
[`conn_comp()`](https://bbuchsbaum.github.io/neuroim2/reference/conn_comp-methods.md)
returns and `scipy.ndimage.label()` does not;
`cluster_table = FALSE, local_maxima = FALSE` halves the remainder.

The labelling is unchanged: the compiled version reproduces the R one’s
labels, sizes and size-descending numbering including its tie-break,
pinned in `tests/testthat/test-conncomp-equivalence.R` against the
previous implementation, which is kept there as the reference.

[`conn_comp()`](https://bbuchsbaum.github.io/neuroim2/reference/conn_comp-methods.md)’s
wrapper was rewritten alongside it. It re-derived a coordinate matrix
per component with
[`as.matrix()`](https://bbuchsbaum.github.io/neuroim2/reference/as.matrix.md),
and then subset a data frame once per component to build the voxel
lists, which cost 0.39 s at 4,989 components against 0.03 s for the
labelling.
[`ClusteredNeuroVol()`](https://bbuchsbaum.github.io/neuroim2/reference/ClusteredNeuroVol-class.md)
no longer fills its cluster map with a name-by-name list lookup, which
was quadratic in the cluster count and cost 2.2 s at 12,396 clusters.

[`automask()`](https://bbuchsbaum.github.io/neuroim2/reference/automask-methods.md)
spent 92% of its time in the labeller and is **53x faster** (14.0 s to
0.26 s on a 60-volume run) with an unchanged result.

### The two searchlight iterators agree on their centres

`searchlight_coords(mask, radius)` returned one element per voxel *in
the grid* where `searchlight(mask, radius)` returned one per *nonzero
mask voxel* – 241,920 against 83,563 on an ordinary brain mask –
although both documented the latter.
[`searchlight_coords()`](https://bbuchsbaum.github.io/neuroim2/reference/searchlight_coords.md)
now centres on nonzero mask voxels like every other iterator in the
package, and `nonzero` decides only what each searchlight contains, as
it does in
[`searchlight()`](https://bbuchsbaum.github.io/neuroim2/reference/searchlight.md).
It also validates its arguments.

- **This changes results** for anyone who called
  [`searchlight_coords()`](https://bbuchsbaum.github.io/neuroim2/reference/searchlight_coords.md)
  without `nonzero = TRUE`: the iterator is now about a third as long,
  and no longer yields searchlights centred outside the mask.

### A resample target that misses its source says so

`NeuroSpace(dim, spacing, origin)` builds a positive-diagonal affine,
which mirrors the usual LAS-to-RAS source. Handing one to
[`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md)
as a target produced a near-empty image with no warning.
[`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md)
now compares the two world bounding boxes and warns when they barely
overlap, naming the likely cause.

### Reshapes that copied the payload

[`as.matrix()`](https://bbuchsbaum.github.io/neuroim2/reference/as.matrix.md)
on a `DenseNeuroVec` duplicated the whole image to reshape it to
voxels-by-time – 116 MB for a 60-volume run, and over half of
[`automask()`](https://bbuchsbaum.github.io/neuroim2/reference/automask-methods.md)’s
runtime. A reshape is a change of `dim`, not of memory, and R still
copies on the first write, so the source is untouched either way.
[`as.matrix()`](https://bbuchsbaum.github.io/neuroim2/reference/as.matrix.md)
is now effectively free, [`mean()`](https://rdrr.io/r/base/mean.html)
goes through [`.rowMeans()`](https://rdrr.io/r/base/colSums.html) with
no reshape at all (0.21 s to 0.12 s), and
[`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md)
uses the same route.

[`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md)
no longer scans the image to infer an output datatype for headers whose
geometry is all it uses.

### Smoothing a 4-D image runs in compiled code

[`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
on a `NeuroVec` looped its volumes in R. Each iteration copied a volume
out of the run and the result back in, re-allocated the kernel’s two
scratch buffers, and – with a mask – recomputed the in-mask weight
volume, which is the same for every volume. Smoothing 60 volumes cost
1.66 s against nilearn’s 0.51-0.71 s.

The separable kernel now has a 4-D driver that walks the run itself:
nothing is copied per volume, the scratch buffers are allocated per
worker, the in-mask weights are computed once, and volumes run in
parallel (`RcppParallel`, so
[`RcppParallel::setThreadOptions()`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html)
controls it). **0.20 s**, which is 2.6-3.6x faster than nilearn rather
than 2.3x slower. The arithmetic per volume is unchanged and happens in
the same order, so the result is bit-identical to smoothing the volumes
one at a time – pinned in `tests/testthat/test-processing-defects.R`
over both engines, both mask conventions and both `normalize` settings.

The dense kernel, which
[`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
chooses when the mask is a small fraction of the volume, has no 4-D form
and still loops; everything invariant across volumes is hoisted out of
that loop.

## neuroim2 0.18.0

### Bug Fixes

- **Breaking:** Removed the exported S4 generic
  [`scale()`](https://rdrr.io/r/base/scale.html). It had no methods
  whatsoever, so attaching neuroim2 masked
  [`base::scale()`](https://rdrr.io/r/base/scale.html) and broke it for
  *every* input, not just neuroimaging objects (`scale(c(1, 2, 3))`
  errored with “unable to find an inherited method”). The package itself
  already called [`base::scale()`](https://rdrr.io/r/base/scale.html)
  internally to work around the mask.
  [`scale()`](https://rdrr.io/r/base/scale.html) now resolves to base R
  again; use
  [`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md)
  for the neuroimaging-specific scaling generic (GitHub
  [\#16](https://github.com/bbuchsbaum/neuroim2/issues/16)).

### NIfTI I/O rewritten on a compiled core

The read and write paths no longer go through `readBin`/`writeBin`. A
single translation unit (`src/nifti_data_io.cpp`) converts between the
file’s stored type and `double` in one pass, for plain and gzipped files
alike, and both
[`read_vol()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vol.md)/[`read_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md)
and
[`write_vol()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vol-methods.md)/[`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
now call it. On this machine, against `nibabel` 5.4.2 reading the same
files:

                                       before     after    nibabel
    read 3-D int16 .nii  (14 MB)        0.46 s    0.049 s    0.027 s
    read 3-D float32 .nii.gz            0.45 s    0.220 s    0.247 s
    read 4-D int16 .nii  (56 MB)        3.09 s    0.371 s    0.107 s
    read 4-D int16 .nii.gz              2.81 s    0.750 s    0.585 s

Two things were behind the 4-D case in particular. `read_mapped_vols()`
built a 236 MB vector of `double` indices via
[`outer()`](https://rdrr.io/r/base/outer.html) simply to enumerate a
*contiguous* range, gathered it element by element through the memory
map, and handed back a time-by-voxel matrix that
[`DenseNeuroVec()`](https://bbuchsbaum.github.io/neuroim2/reference/DenseNeuroVec-class.md)
then transposed straight back. It now reads whole volumes sequentially
and returns them voxels-by-volumes, the layout the object stores. And
building the object no longer copies the payload: an S4 class extending
`array` *is* that array with the slots as attributes, so the read path
sets them in place, the same technique the ROI constructors already
used. The equivalence to `new()` is pinned by
[`identical()`](https://rdrr.io/r/base/identical.html) in the test
suite.

`read_mapped_vols()` is internal, but its return layout changed from
`[volumes x voxels]` to `[voxels x volumes]`. Two callers were also
missing `scl_slope`/`scl_inter` scaling entirely; both are fixed.

### Every NIfTI datatype the standard defines

`int8`, `uint16`, `uint32`, `int64` and `uint64` are read and written.
They were rejected before with *“Unsupported NIfTI data-type code”* —
`uint16` in particular is not exotic.

`int32` images no longer lose voxels holding `-2147483648`. That bit
pattern is R’s `NA_integer_`, so routing the payload through an R
integer vector turned it into `NA` and dropped it from every downstream
statistic; the compiled reader lands in `double` and never sees an R
integer.

Complex (`DT_COMPLEX64/128/256`), colour (`DT_RGB24`, `DT_RGBA32`),
`DT_FLOAT128` and 1-bit `DT_BINARY` are still not read, but the error
now names the type and says why: a `NeuroVol` holds one real number per
voxel, and inventing a projection — a modulus, a luminance — would be
answering a question the caller did not ask.

### Writing preserves the header

[`as_nifti_header()`](https://bbuchsbaum.github.io/neuroim2/reference/as_nifti_header.md)
built every header from defaults plus the object’s geometry, so a
read-write round trip silently discarded everything else. It now starts
from the header the image was read from. Concretely, a round trip used
to lose:

- **the repetition time** (`pixdim[4]` reset to 0) and `xyzt_units`,
- **`sform_code`**, rewritten from whatever it was to 1 — so an image in
  MNI space came back labelled scanner-anatomical,
- `descrip`, `aux_file`, `intent_code`, `intent_name`,
  `cal_min`/`cal_max`, the slice-timing fields and `toffset`.

All of them survive now. The source header travels on a new `header`
slot on `NeuroObj`, which every image class inherits; `header(x)` reads
it, and that method now accepts images as its documentation always
claimed.

[`write_vol()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vol-methods.md)/[`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
also default to the source file’s datatype rather than `FLOAT`, when the
values are still exactly representable in it. An unmodified `int16`
image round-trips byte for byte instead of doubling in size; computed
data that no longer fits is promoted to `FLOAT` rather than quietly
quantised.

#### Integer output is scaled, not truncated

`write_vol(x, f, data_type = "SHORT")` went through
`writeBin(as.integer(x), ...)`, which truncates toward zero without a
warning: data spanning ±3.7 came back with a maximum error of **0.998**.
`scl_slope` and `scl_inter` are now derived to fit the target type,
giving **5.4e-05** on the same data — the same precision `nibabel`
produces. Data that is already integral and in range is still written
unscaled, so masks, label volumes and atlases stay exact.

### NIfTI-2

Read and written, plain or gzipped.
[`write_vol()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vol-methods.md)/[`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
take `version = 2` or `format = "NIFTI2"`, and select it automatically
when a dimension exceeds 32767, which NIfTI-1’s 16-bit `dim` field
cannot represent. Files written this way are read correctly by
`nibabel`, including the affine, TR and units.

### Conformance and diagnostics

- **`scl_slope = NaN` no longer aborts the read.** It is one of the
  three legal spellings of “this file is not scaled”, alongside `0` and
  an absent field, and it is what `nibabel`’s in-memory header carries
  by default — so neuroim2 was refusing to open files the reference
  implementation writes. An intercept recorded next to a dead slope is
  dropped with it.
- **Singleton axes are preserved.** The number of axes is taken from
  `dim[0]`, as the standard says, instead of being inferred by stopping
  at the first extent equal to 1. A 64 × 64 × 1 single-slice volume used
  to load as 64 × 64, and a one-volume run as a 3-D volume.
- **5-D files keep their shape.** `read_nifti_header()` used to fold a
  degenerate fourth axis and warn, so
  [`read_header()`](https://bbuchsbaum.github.io/neuroim2/reference/read_header.md)
  and
  [`read_hyper_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_hyper_vec.md)
  could not see what the file actually declared. The fold now happens
  only inside
  [`read_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md),
  where it is a documented convenience; a genuinely 5-D file is refused
  there with a pointer to
  [`read_hyper_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_hyper_vec.md).
- **`qform_code == 0` and `sform_code == 0` now follow METHOD 1.** Both
  transforms being marked unknown means the quaternion is not a
  statement about where the image is; the affine is derived from
  `pixdim` with the image centred on the origin, which is what the
  standard specifies and what `nibabel` returns. This also gives ANALYZE
  7.5 files their correct affine instead of `diag(2, 2, 2)` with a zero
  translation.
- **A truncated file says what is missing**: how many elements the
  header describes, at what offset, and how many bytes the file actually
  supplies. It used to fail with `argument is of length zero`. A file
  that is not an image at all now reports its leading `sizeof_hdr` field
  and what that field must be.
- `intent_name` is read as the fixed-width byte field it is. Reading it
  as a C string ran past the field whenever those 16 bytes held no null
  terminator.

### Filtering

[`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
accepts a `NeuroVec` and smooths it volume by volume, with the argument
checks, kernel and mask resolved once instead of per volume.

The separable kernel also got two exact optimisations. Its `y` and `z`
passes accumulate over whole contiguous rows and slices rather than
walking a column with stride `d0` (or `d0 * d1`), which touched a fresh
cache line per iteration; the additions for each output element still
happen in the same order, so the result is bit-identical. And when the
mask covers every voxel — what `gaussian_blur(vol)` with no mask means —
the mask-insulation denominator is the zero-padded convolution of a
constant, which factorises into three per-axis edge corrections,
replacing three full-volume passes with `d0 + d1 + d2` additions.

                                              before     after   nibabel/scipy
    3-D, FWHM 6 mm, no mask                   0.60 s    0.21 s      0.13 s
    4-D, FWHM 6 mm, 200 volumes               2.04 s    0.97 s      0.57 s

Equivalence to the dense kernel is checked over 432 configurations of
dimension, window, sigma, spacing, mask and `normalize` in the test
suite.

### Documentation

- Clarified that
  [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)’s
  `sigma` is expressed in the spatial units of the image (millimetres
  for typical NIfTI data), **not** voxels, while `window` remains a
  voxel half-width. Mixing the two silently under-smooths: an FWHM
  converted to sigma in voxels applies roughly half the intended
  smoothing with no error or warning. Added a Details section on units
  and an FWHM → sigma conversion example (GitHub
  [\#23](https://github.com/bbuchsbaum/neuroim2/issues/23)).
- [`vignette("large-data")`](https://bbuchsbaum.github.io/neuroim2/articles/large-data.md)
  and
  [`?read_vec`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md)
  now recommend the masked and memory-mapped paths for anything large,
  rather than presenting them as a fallback for when memory runs out.
  For the scattered access that searchlight, ROI and connectivity work
  perform they are also *faster*: 5,000 voxel time courses from a 64 ×
  64 × 36 × 200 run measured 44 ms with `mask=` and 144 ms via
  `mode = "mmap"`, against 4.8 s for loading the image and then indexing
  it.

### Other changes

- [`as.array()`](https://bbuchsbaum.github.io/neuroim2/reference/as.array.md)
  on a dense image returns a plain array. It used to hand back the
  payload still carrying the `space`, `header` and `class` attributes,
  because the slots of an S4 class extending `array` *are* attributes on
  that array.
- [`linear_access()`](https://bbuchsbaum.github.io/neuroim2/reference/linear_access.md)
  on a `FileBackedNeuroVec` gathers in one vectorised step instead of
  looping over the request in R, and applies data scaling, which it
  previously ignored.
- `dev/bench/nibabel/` holds the conformance and timing harnesses these
  numbers come from; `dev/nibabel-gap-analysis.md` is the write-up. 30
  probes covering the standard now agree with `nibabel` on 28, with the
  remaining two refused by design.

## neuroim2 0.17.0

### Testing

- The test suite now runs clean: 2969 passing, no failures and no
  errors. Previously `R CMD check` reported 7 failures and 2 errors on
  every platform.
- `test-plot-registration-qc.R` called
  [`ggplot2::get_labs()`](https://ggplot2.tidyverse.org/reference/labs.html),
  which only exists from ggplot2 3.5.2 while DESCRIPTION sets no version
  floor, so it errored on older ggplot2. Tests now read plot titles
  through a version-agnostic helper.
- The vdiffr golden-image tests have moved to `dev/visual-snapshots/`.
  They compare SVG text byte-for-byte, which encodes the font metrics of
  the machine that produced the snapshot, so a single stored image
  cannot match the Windows, macOS and Linux check matrix — and testthat
  deletes any `_snaps/` directory whose test file did not run, so they
  could not simply be skipped. `tests/testthat/test-plot-structure.R`
  covers the same plotting calls with platform-independent structural
  assertions (panel counts, layer counts, data shape, argument
  validation) and runs on every check. See the README in
  `dev/visual-snapshots/` for reviewing intentional visual changes.

### Documentation

- The vignettes have been rewritten as nine articles in three tiers:
  *Learn* (`neuroim2`, `spaces-and-coordinates`, `volumes-and-vectors`,
  `reading-and-writing`), *Do* (`regions-and-searchlights`,
  `resampling-and-orientation`, `smoothing-and-filtering`,
  `visualization`) and *Scale* (`large-data`), replacing the previous
  fourteen. Old article URLs redirect to their successors on the package
  website; [`vignette()`](https://rdrr.io/r/utils/vignette.html) calls
  using the old names will need updating.
- Vignette examples no longer take time series from
  `global_mask_v4.nii`, which is a binary mask repeated across four
  timepoints — every “time series” drawn from it was a constant vector.
  Anything with a time axis now uses
  [`simulate_fmri()`](https://bbuchsbaum.github.io/neuroim2/reference/simulate_fmri.md),
  so time courses have real temporal structure and the smoothing,
  searchlight and ROI examples demonstrate measurable effects.
- Vignette YAML placed `css` and `includes` at the document root, where
  `html_vignette` ignores them, so the package stylesheet never reached
  the rendered articles. They are now nested under the output format.

### Performance

- Searchlight and ROI extraction are substantially faster. Each of the
  three changes below was landed and verified as output-preserving on
  its own — compared against a build of the previous version across
  8,625 configurations of
  [`spherical_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi.md),
  [`spherical_roi_set()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi_set.md),
  [`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md)
  and the four searchlight iterators — before the correctness fixes
  listed under *Bug Fixes* deliberately changed some of those outputs.
  The speed-ups and the behaviour changes are independent.

  - ROI objects are no longer built with `new()`. `ROIVolWindow` reaches
    a basic type through two levels of `contains=`, so the default
    `initialize()` walked that chain with `callNextMethod()` and ran
    `validObject()` at each level, recursing into the `NeuroSpace`
    slot’s nested axis tree — about 450 us per object regardless of ROI
    size, which was roughly 70% of an exhaustive searchlight’s runtime.
    An internal constructor clones a cached prototype and asserts the
    class invariants once, producing an
    [`identical()`](https://rdrr.io/r/base/identical.html) object about
    11x cheaper.

  - The voxel offsets of a spherical neighbourhood depend only on the
    radius and the voxel spacing, so they are computed once per
    `(radius, spacing)` pair and reused; per centre the work is a
    translate-and-clip. Candidate windows are also sized per axis rather
    than from `min(spacing)`, which scanned about 3x too many candidates
    on anisotropic voxels.

  - [`series()`](https://bbuchsbaum.github.io/neuroim2/reference/series-methods.md)
    gathers in a single compiled pass. `series(DenseNeuroVec, matrix)`
    previously looped over timepoints, rebuilding a double index vector
    each pass (~17x faster); `series(AbstractSparseNeuroVec, integer)`
    allocated a zero matrix and scattered into it (~1.8x faster, close
    to memory-bandwidth-bound). The sparse fast path is gated on the
    concrete `SparseNeuroVec` class so subclasses that override
    [`matricized_access()`](https://bbuchsbaum.github.io/neuroim2/reference/matricized_access-methods.md)
    keep their hook.

  - The searchlight iterators do the whole per-centre job in one
    compiled pass – translate the cached offset template, clip to the
    volume, apply the mask, gather values, locate the centre row – with
    everything invariant hoisted out of the iterator closure.
    [`searchlight_coords()`](https://bbuchsbaum.github.io/neuroim2/reference/searchlight_coords.md)
    in particular used to build a full `ROIVolWindow` per centre and
    then discard all but its coordinates.
    [`spherical_roi_set()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi_set.md)
    expands every centre in one batched call, so
    `searchlight(eager = TRUE)` benefits too.

  - The iterators remain lazy. Materialising a whole-brain radius-8 mm
    searchlight at once would be about 0.9 GB of coordinates, or 1.5 GB
    as ROI objects, so the work went into making the per-element call
    cheap rather than into emitting everything up front.

  On a 91x109x91 volume at 2 mm with a 290,137-voxel mask and radius-8
  mm searchlights, per element and projected over the whole brain:

      searchlight_coords()        97.0 -> 7.7 us     28.1 s -> 2.2 s
      searchlight(eager = FALSE)  92.3 -> 28.0 us    26.8 s -> 8.1 s
      spherical_roi()            660.0 -> 85.0 us   191.5 s -> 24.7 s

- [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  now evaluates the kernel separably where that is cheaper. A Gaussian
  is a tensor product, so the full `(2 * window + 1)^3` kernel is
  equivalent to three 1-D passes — 15x fewer multiplies at `window = 3`.
  The masked default (`normalize = TRUE`) is separable too, as the ratio
  of two separable convolutions: the mask-insulated blur is
  `blur(x * m) / blur(m)`, where `m` is the mask indicator.

  Which form is cheaper depends on both the window and the mask fraction
  — the separable passes cover the whole volume, while the dense kernel
  visits mask voxels only — so the two implementations are both kept and
  the cost is estimated per call. Measured on a 91x109x91 volume at 2 mm
  across mask fractions from 2% to 100%, the dispatch rule picks the
  slower kernel by more than 5% in 7 of 224 cases and never by more than
  1.4x, and its total time is within 0.6% of always choosing the
  per-case winner.

  For a brain-mask-shaped input (about a quarter of the bounding box)
  and for unmasked whole-volume smoothing:

                           mask 25%   whole volume
      window = 1              1.7x         6.8x
      window = 2              2.9x         9.6x
      window = 3              5.0x        17.3x

  Speed-ups are larger with `normalize = FALSE` (3.9x / 5.5x / 9.4x
  masked, 15x / 19x / 32x unmasked), which needs half as many passes.
  The whole-volume column is the case `gaussian_blur(vol)` hits when no
  mask is supplied.

  Results are unchanged to within floating-point summation order: over
  3,200 configurations of dimension, spacing, sigma, window, mask shape
  and `normalize`, the largest absolute difference from the previous
  kernel was 2.6e-16, and where the two differ most in relative terms
  the separable result is the closer of the two to a high-precision
  reference. Code comparing blurred volumes with
  [`identical()`](https://rdrr.io/r/base/identical.html) rather than
  [`all.equal()`](https://rdrr.io/pkg/Matrix/man/all.equal-methods.html)
  may see the difference. The separable path needs working memory the
  dense one did not: two vectors of `prod(dim)` doubles, or three plus a
  byte per voxel when normalizing. Measured peak-RSS delta on a
  200x200x200 volume at `window = 1`, `normalize = TRUE`: 153 MB against
  the dense path’s 77 MB at a 20% mask, 167 against 139 at 50%, and 190
  against 230 at a full mask — where the separable form is the cheaper
  of the two, because the dense path’s voxel-coordinate matrix costs 24
  bytes per mask voxel. The scratch is `malloc`ed rather than allocated
  by R, so it is not counted against `mem.maxVSize` and exhaustion
  surfaces as a C++ allocation failure rather than R’s “cannot allocate
  vector of size”.

  One input does change materially, and only there: at `window >= 23`
  the dense kernel’s three-axis weight product underflows to exactly
  zero in the far corners, so an `Inf` in the data multiplied to `NaN`
  and poisoned the output. The separable form applies the three factors
  in separate passes, none of which underflow, and propagates the `Inf`.
  Neither answer is meaningful — the input is not finite — but they
  differ.

- Five scalar R loops over voxels are now vectorised. Each was verified
  against a reference that reproduces the loop it replaced, and against
  a build of the previous version across 9,163 recorded outputs.

                                                           before    after
      ClusteredNeuroVec [i, j, k, m]   10,000 voxels     0.194 s   0.005 s   39x
      mapf(NeuroVol, Kernel)           64^3, 3x3x3        3.81 s   0.096 s   40x
                                       64^3, 5x5x5        4.10 s   0.288 s   14x
      random_searchlight()             289,148 voxels    16.8 s    3.6 s      4.7x
      NeuroHyperVec [i, j, k, l, m]    64,000 voxels      0.342 s  0.195 s    1.8x
      as.dense(NeuroHyperVec)          40^3 x 40 x 10     1.10 s   0.653 s    1.7x

  - [`mapf()`](https://bbuchsbaum.github.io/neuroim2/reference/map-methods.md)
    evaluated `sum(x[cbind(ii, jj, kk)] * weights)` once per centre. A
    kernel tap is a fixed coordinate offset, so in linear-index terms it
    is a fixed scalar offset: the convolution is now one vectorised pass
    per tap — a few dozen — rather than one R iteration per centre, of
    which there can be a million. Whether a tap can leave the volume at
    all is decided by the extreme centres, so that is a scalar test per
    tap and not a per-centre one.
  - [`random_searchlight()`](https://bbuchsbaum.github.io/neuroim2/reference/random_searchlight.md)
    rebuilt its list of unclaimed voxels with
    `remain_indices[remaining[remain_indices]]` on every iteration,
    which is quadratic in the mask size. It now keeps a free list whose
    removals cost O(batch): survivors from the tail are swapped into the
    holes left behind.
  - [`as.dense()`](https://bbuchsbaum.github.io/neuroim2/reference/as.dense.md)
    on a `NeuroHyperVec` built a fresh volume-sized vector and a fresh
    3-D array for every (feature, trial) pair; it now writes the in-mask
    positions of all trials of a feature in one scatter. What is left is
    allocating and filling the dense result itself, which is why the
    speed-up is modest — that result is 195 MB for the largest case
    above.

### Bug Fixes

- **Breaking:**
  [`random_searchlight()`](https://bbuchsbaum.github.io/neuroim2/reference/random_searchlight.md)
  returns a different set of searchlights for a given random seed.
  Sampling is still uniform over the unclaimed voxels, so the
  distribution of results is unchanged — over 60 seeds the number of
  searchlights was 466.7 +/- 8.6 before and 463.6 +/- 9.0 after, with
  exactly the same voxels claimed in every run — but the realized
  sequence differs because the free list is no longer held in ascending
  order. The first searchlight of a run is unaffected. Analyses that
  recorded a seed and expect the identical partition will need to
  re-run.

- **Breaking:**
  [`mapf()`](https://bbuchsbaum.github.io/neuroim2/reference/map-methods.md)
  now clips the kernel at the volume boundary instead of failing there.
  Taps falling outside the volume contribute nothing. Previously a
  coordinate past the far face raised `subscript out of bounds`, and one
  before the near face made the gather return a *shorter* vector, which
  then recycled against the weights and produced a silently wrong value
  with only a recycling warning. Two cases are affected: any `mask`
  reaching within the kernel’s radius of a face, which made the masked
  form unusable; and an unmasked volume thinner than twice the kernel
  half-width, because the centre range `hwidth:(dim - hwidth)` counts
  *backwards* when `dim < 2 * hwidth` and so yields centres inside the
  margin rather than none — on a 10 x 3 x 10 slab with a 3x3x3 kernel,
  86 voxels change. Interior results are unchanged.

- [`mapf()`](https://bbuchsbaum.github.io/neuroim2/reference/map-methods.md)’s
  mask dimension check was written `!all.equal(dim(mask), dim(ovol))`.
  [`all.equal()`](https://rdrr.io/pkg/Matrix/man/all.equal-methods.html)
  returns a character description rather than `FALSE` on a mismatch, so
  the guard raised `invalid argument type` instead of its own message.
  It now reports “mask must have same dimensions as input volume”.

- `ClusteredNeuroVec[i, j, k, m]` now rejects voxel coordinates outside
  the volume. They previously reached an `if (NA > 0)` and failed with
  “missing value where TRUE/FALSE needed”.

- Removed `radius_search_3d_nonisotropic()`,
  `radius_search_3d_direct()`, `radius_search_3d_precomputed()`,
  `local_spheres()` and `kernel_filt_3d_cpp()`. All five were compiled
  and registered but called from nowhere in the package;
  `kernel_filt_3d_cpp()` was in any case a 2-D filter despite its name.

- **Breaking:** `nonzero = TRUE` now drops voxels whose value is `NA` or
  `NaN`, in every ROI builder and every searchlight iterator. Previously
  the filter was written `vals != 0`, which evaluates to `NA` for a
  missing voxel; an `NA` logical subscript emits an all-`NA` row, so a
  `ROIVolWindow` could come back with `NA NA NA` coordinates. Missing
  values also made the eager and lazy searchlight iterators disagree
  with each other: on a 3x3x3 volume with one `NA` voxel they differed
  on 21 of 25 searchlights. “Nonzero” cannot be established for a
  missing value, so it is dropped. The rule now lives in one place, in
  the compiled searchlight core.

- Fixed a `SIGFPE` crash in
  [`index_to_grid()`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_grid-methods.md)
  for spaces whose running product of dimensions exceeds `int`:
  `index_to_grid(NeuroSpace(c(65536L, 65536L, 2L)), 1:3)` killed the R
  session. The stride accumulator wrapped to zero and the next division
  faulted. It is now 64-bit.

- [`searchlight()`](https://bbuchsbaum.github.io/neuroim2/reference/searchlight.md)
  and
  [`searchlight_coords()`](https://bbuchsbaum.github.io/neuroim2/reference/searchlight_coords.md)
  again reject a `radius` smaller than the finest voxel dimension, as
  the single-ROI builders always have. The lazy iterators had stopped
  validating it and returned degenerate one-voxel windows instead.

- Fixed a segfault in
  [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  when `mask` and `vol` had different dimensions. Nothing checked that
  they matched, and the kernel built its membership lookup by writing at
  `mask_idx` into a vector sized for the volume, so an index past the
  end was an unbounded write.
  [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  now requires matching dimensions, and the kernel bounds-checks the
  index regardless.
  [`enhance_stat_map()`](https://bbuchsbaum.github.io/neuroim2/reference/enhance_stat_map.md)
  gained the same dimension check.

- Fixed
  [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  returning an all-zero volume for `sigma` above about 1e203. The kernel
  carried a per-axis `sqrt(2 * pi * sigma)` factor that cancelled
  exactly in the normalization but cubed to `Inf` first, and `Inf/Inf`
  made every weight `NaN`. The factor is no longer formed, which leaves
  the normalized kernel unchanged for every finite `sigma`.

- Fixed a session-killing crash in `gaussian_weights()` for
  `window >= 645`, where `(2 * window + 1)^3` wrapped negative in `int`
  and allocated a vector of negative length.

- [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  now rejects a `sigma` or `window` that is missing, non-finite, or not
  length one; previously `window = Inf` and `sigma = Inf` were accepted
  and produced an all-zero volume. A `window` larger than the volume is
  clamped to `max(dim(vol))`, which changes no result — every tap that
  far out is out of bounds from every voxel — and keeps absurd values
  out of the kernel builders.
  [`enhance_stat_map()`](https://bbuchsbaum.github.io/neuroim2/reference/enhance_stat_map.md)
  now validates `spatial_sigma` and `intensity_sigma`, which were the
  two numeric arguments it did not check.

- **Breaking:**
  [`spherical_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi.md),
  [`cuboid_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/cuboid_roi.md)
  and
  [`square_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/square_roi.md)
  now share one definition of centroid handling, `nonzero` filtering and
  the centre/parent bookkeeping. Each previously implemented these
  separately and the three disagreed with one another; where they
  disagreed, at least one was wrong.

  - `nonzero = TRUE` now means what it documents.
    [`cuboid_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/cuboid_roi.md)
    and
    [`square_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/square_roi.md)
    used to force the centre voxel back into the ROI after filtering, so
    a “nonzero” region could contain a zero value; they had done this
    only so that `parent_index` could be read back off the coordinate
    matrix. `parent_index` is now derived from the requested centroid
    directly, so the workaround is gone and a zero-valued centre is
    dropped like any other zero voxel.
  - `center_index` is the row of the centre voxel in `coords`, or
    `NA_integer_` when the centre is not part of the ROI.
    [`spherical_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi.md)
    used to fall back to `1L`, silently pointing at an unrelated voxel,
    and then computed `parent_index` *from that voxel* — so a filtered
    ROI reported the wrong parent index entirely.
  - `parent_index` is always the linear index of the requested centroid
    in the parent space, whatever the filtering, matching what the slot
    documents.
  - All three now validate the centroid identically: length 3 (or a 1x3
    matrix), `>= 1`, and within the volume.
    [`cuboid_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/cuboid_roi.md)
    and
    [`square_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/square_roi.md)
    previously accepted out-of-bounds centroids and proceeded with a
    warning from [`matrix()`](https://rdrr.io/r/base/matrix.html).
  - A fractional centroid such as `c(5.7, 5, 5)` is truncated once and
    the same value is used both to build the neighbourhood and to locate
    the centre within it. Previously the grid was built from the
    truncated value while the centre was matched against the original,
    so the centre was never found.
  - `coords` is now an integer matrix with no dimnames, and rows are
    ordered lexicographically by `(x, y, z)` in every builder.
    [`cuboid_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/cuboid_roi.md)
    and
    [`square_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/square_roi.md)
    returned [`expand.grid()`](https://rdrr.io/r/base/expand.grid.html)
    output, which varies `x` fastest and so was ordered the opposite
    way, and carried `x`/`y`/`z` dimnames.

- **Breaking:** The `use_cpp` argument of
  [`spherical_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi.md)
  is deprecated and ignored; the compiled implementation is always used,
  and passing `FALSE` warns. The `use_cpp = FALSE` branch was wrong in
  two independent ways: it returned coordinates offset by **+1 voxel on
  every axis** (it produced 1-based coordinates where the internal
  contract is 0-based, and the caller then added 1 regardless), and it
  sized its candidate cube with
  [`round()`](https://rdrr.io/r/base/Round.html) rather than
  [`ceiling()`](https://rdrr.io/r/base/Round.html) while comparing
  distances exclusively at the boundary, so it also dropped legitimate
  boundary voxels. Checked against brute-force enumeration over 384
  geometries — every in-bounds voxel within the radius, computed
  directly — the compiled path was correct in all 384 and the fallback
  wrong in 35. The offset also made
  [`spherical_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi.md)
  throw `subscript out of bounds` for centroids near the volume edge;
  those calls now succeed.

- **Breaking:** Fixed
  [`reorient()`](https://bbuchsbaum.github.io/neuroim2/reference/reorient-methods.md),
  which never returned the orientation it was asked for. It applied a
  transform derived only from the target axis codes, ignoring the
  space’s current orientation, and it interpreted those codes with the
  sense inverted, so `reorient(sp, c("R", "A", "S"))` produced an `LPI`
  space and asking for an image’s existing orientation was not a no-op.
  Orientation codes are now read the way
  [`affine_to_axcodes()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md)
  reports them — naming the direction each axis increases *towards* —
  and the transform is computed relative to the current orientation.
  Code that compensated for the old inversion by requesting the opposite
  codes will need updating.

- **Breaking:** Fixed a half-voxel offset in
  [`index_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/index_to_coord-methods.md)
  and
  [`coord_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_index-methods.md).
  Both used a 0.5-voxel shift where
  [`grid_to_coord()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_coord-methods.md)
  and
  [`coord_to_grid()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_grid-methods.md)
  use the 1-based-to-0-based offset of 1, so the shortcut conversions
  disagreed with the equivalent two-step path by half a voxel and
  [`coord_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_index-methods.md)
  could return a neighbouring voxel. Voxel `(1, 1, 1)` now maps exactly
  to
  [`origin()`](https://bbuchsbaum.github.io/neuroim2/reference/origin-methods.md)
  by either route. Raster extents produced by the plotting helpers shift
  by half a voxel as a consequence, placing voxel centres on their
  affine positions.

- Fixed an off-by-one in world-to-index conversion on anisotropic and
  large-origin grids.
  [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  truncates, and `NeuroSpace` stores affines to 7 significant figures,
  so a coordinate that is arithmetically an exact voxel centre could
  arrive as `2.9999985` and truncate to the voxel below — on the shipped
  EPI mask the error reached 1.6e-6 grid units.
  [`coord_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/coord_to_index-methods.md)
  now rounds to the nearest voxel centre, and
  [`grid_to_index()`](https://bbuchsbaum.github.io/neuroim2/reference/grid_to_index-methods.md)
  snaps values within 1e-4 of an integer. Genuinely fractional grid
  coordinates still truncate, matching R’s array indexing. (The previous
  0.5-voxel offset was partly masking this, since `trunc(x + 0.5)`
  rounds; correcting the offset alone exposed it.)

- Fixed
  [`linear_access()`](https://bbuchsbaum.github.io/neuroim2/reference/linear_access.md)
  on sparse `NeuroVec` objects, which could return wrong values or error
  when there were more masked voxels than time points. The sparse data
  matrix is stored as `[time × voxel]`; the linear-index path now
  indexes rows and columns in the correct order.

- Fixed `ROIVol` arithmetic so values are aligned by voxel index, not by
  the original coordinate order, and fixed sparse `Summary` group
  methods so reductions include implicit structural zeros. `ROIVol`
  arithmetic now documents and enforces a same-support contract
  (identical space and voxel set; order may differ); missing voxels are
  not treated as zero.

- Hardened
  [`simulate_fmri()`](https://bbuchsbaum.github.io/neuroim2/reference/simulate_fmri.md)
  edge cases: zero FWHM values now disable the corresponding smoothing
  step, `n_time = 1` no longer trips AR loops, tiny or constant masks no
  longer produce `NA` heteroscedasticity fields, and scalar arguments
  now receive explicit validation.

### Improvements

- Faster data access for dense and sparse neuroimaging objects:
  `DenseNeuroVol` and `DenseNeuroVec` subsetting now indexes the backing
  array directly instead of materialising full spatial grids via
  [`expand.grid()`](https://rdrr.io/r/base/expand.grid.html);
  `ArrayLike3D` builds column-major linear indices with vector
  arithmetic; and
  [`linear_access()`](https://bbuchsbaum.github.io/neuroim2/reference/linear_access.md),
  [`lookup()`](https://bbuchsbaum.github.io/neuroim2/reference/lookup.md),
  and `validate_indices()` use lighter bounds checks (`anyNA` +
  [`range()`](https://rdrr.io/r/base/range.html) instead of allocating
  large logical vectors).
- `NeuroVec` arithmetic now uses matrix-level operations instead of
  per-volume S4 dispatch, `NeuroVec` comparisons work for sparse-backed
  inputs, and temporal [`mean()`](https://rdrr.io/r/base/mean.html)
  methods now honor `na.rm`.

## neuroim2 0.16.0

### New Features

- Added
  [`enhance_stat_map()`](https://bbuchsbaum.github.io/neuroim2/reference/enhance_stat_map.md),
  a display-oriented preprocessor for unsmoothed (“salt-and-pepper”)
  statistical maps. It runs a selective median despike, an
  edge-preserving base smooth (guided/bilateral/gaussian), and a
  signal-gated unsharp pass so true clusters keep (or sharpen) their
  amplitude while the noise floor is denoised.
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  and
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md)
  gained an `enhance` argument (`TRUE`, `FALSE`, or a list forwarded to
  [`enhance_stat_map()`](https://bbuchsbaum.github.io/neuroim2/reference/enhance_stat_map.md))
  to apply it inline.
- **Breaking:**
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  now returns a single assembled patchwork object by default
  (`assemble = TRUE`), honoring `ncol`/labels and suitable for
  `ggsave()`, with an overlay statistic colorbar (`colorbar = TRUE`,
  threshold marked). Pass `assemble = FALSE` for the previous behavior
  (draw a panel grid and return the per-slice ggplot list invisibly).
  `patchwork` is now a hard dependency.
- Added a publication `style = "report"` shared across
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md),
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
  and
  [`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md)
  for a consistent look (dark brain tiles on a light card, bold/italic
  typography, a titled colorbar, brain-bounding-box cropping, and a
  smoothed background);
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  additionally adds a positive/negative legend strip. In report mode
  these functions return a single assembled patchwork object. The
  underlying features are individually toggleable via `crop` and
  `interpolate` (and `legend` on
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)).
- [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  now renders signed statistical maps correctly by default: overlays
  with both positive and negative values use a diverging palette and
  symmetric limits, so negatives are as visible as positives. Choosing a
  sequential `ov_cmap` for signed data now warns. A new
  `ov_alpha_mode = "ramp"` ramps opacity from the threshold to the cap,
  and `ov_cap` pins the magnitude scale.
- [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  gained `ov_alpha_mode = "soft"`: a nonlinear, self-tuning opacity
  curve (`alpha = clamp((|v|-lo)/(hi-lo),0,1)^gamma`). The knee `lo`
  defaults to the threshold, or — when unset — to the median in-mask
  magnitude (a robust noise-floor proxy), and `gamma` is auto-tuned from
  the value distribution so opacity rises rapidly away from zero while
  the noisy bulk stays transparent. Override the exponent with
  `alpha_gamma`.
- [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md),
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
  and
  [`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md)
  now accept explicit numeric display ranges
  (e.g. `ov_range = c(-6, 6)`, `range = c(0, 1000)`) in addition to
  `"robust"`/`"data"`, for consistent scaling across panels and
  subjects. The overlay color limits and proportional-alpha denominator
  are now computed once over the displayed volume rather than per slice.
- [`bilateral_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter.md)
  and
  [`bilateral_filter_4d()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter_4d.md)
  now accept `range_scale` so callers can fix the intensity-kernel scale
  across observed and null maps instead of re-estimating it separately
  for each input.
- [`bilateral_filter()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter.md),
  internal vector bilateral filtering, and
  [`bilateral_filter_4d()`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter_4d.md)
  now filter each center voxel using only in-mask, in-bounds neighbors
  with weight renormalization.
- [`gaussian_blur()`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md)
  now insulates the blur to the mask by default (new `normalize = TRUE`
  argument). Each in-mask output voxel is computed from in-mask
  neighbors only and the kernel is renormalized by the in-mask weight (a
  “smooth-in-mask” convolution, cf. AFNI `3dBlurInMask`). Previously the
  masked path read out-of-mask neighbor values into the convolution and
  normalized by the full kernel, so (1) out-of-mask `NaN`/`Inf`
  (e.g. brain-exterior values in first-level statistic maps) silently
  erased a `~window`-voxel shell of the masked region, and (2) finite
  exterior values (e.g. zero padding) biased in-mask edge voxels.
  Out-of-mask values — finite or not — can no longer affect in-mask
  outputs. Pass `normalize = FALSE` to restore the legacy full-kernel
  behavior (GitHub
  [\#22](https://github.com/bbuchsbaum/neuroim2/issues/22)).

### Improvements

- [`resolve_cmap()`](https://bbuchsbaum.github.io/neuroim2/reference/resolve_cmap.md)
  now resolves any palette in
  [`grDevices::hcl.pals()`](https://rdrr.io/r/grDevices/palettes.html)
  (e.g. `"RdBu"`, `"Spectral"`, `"Reds"`) and the `"coolwarm"` diverging
  alias, instead of silently returning a viridis-like ramp. Unknown
  palette names now emit a warning rather than silently returning
  incorrect colours. Added the internal `is_diverging_cmap()`
  classifier.
- The 3D bilateral backend now guards zero or non-finite auto-estimated
  range scales, avoiding `NaN` outputs for singleton or constant masks.

### Testing

- Added tests for
  [`enhance_stat_map()`](https://bbuchsbaum.github.io/neuroim2/reference/enhance_stat_map.md)
  covering impulse (salt-and-pepper) suppression, signal-peak
  preservation, noise-floor denoising, mask restriction, all three base
  methods, and the `enhance` plot arguments.
- Added tests for
  [`resolve_cmap()`](https://bbuchsbaum.github.io/neuroim2/reference/resolve_cmap.md)
  palette resolution and warnings, `is_diverging_cmap()`, numeric
  display ranges across
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)/[`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md)/[`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
  signed-map diverging defaults, `ov_alpha_mode = "ramp"`, and
  `assemble`/`colorbar` (including `ggsave()` round-trip).
- Added `tools/visual-qc-plots.R`, which renders labelled PNGs of the
  overlay scenarios (signed diverging vs. the sequential-palette bug,
  alpha modes, colorbar, and
  [`enhance_stat_map()`](https://bbuchsbaum.github.io/neuroim2/reference/enhance_stat_map.md)
  despeckling) over the bundled MNI template for human visual QC.
- Added regression tests for mask-normalized bilateral filtering,
  volume-boundary behavior, fixed `range_scale` parity with the default
  auto scale, singleton-mask stability, and 4D mask-normalized
  filtering.

## neuroim2 0.15.0

### New Features

- Added registration QC plotting helpers:
  [`plot_checkerboard()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_checkerboard.md)
  for alternating tiles from two registered volumes, and
  [`plot_edge_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_edge_overlay.md)
  for comparing fixed and moving edge maps over a structural background.
- Added a dark plotting style via `theme_neuro(style = "dark")` and
  matching `style` arguments for montage, overlay, orthogonal,
  checkerboard, and edge-overlay plots.
- Added diverging colormap aliases `coldhot` and `blue-red` for signed
  statistical overlays.

### Improvements

- Registration QC plots now validate that all inputs share the same 3D
  `NeuroSpace` grid, not just matching array dimensions.
- QC panel layouts now validate `zlevels`, `along`, and `ncol` before
  drawing and provide clear errors for empty or invalid layouts.
- `title`, `subtitle`, and `caption` are now layout-level draw labels,
  preserving per-slice panel titles such as `z = 12`.
- [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  now validates same-grid inputs, supports `draw = FALSE`, uses
  consistent intensity limits across selected slices, hides repeated
  background legends, and supports symmetric overlay limits for signed
  maps.
- [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md)
  now supports `draw = FALSE`, layout-level labels, dark styling,
  coordinate validation, and a cleaner no-legend three-plane layout.
- [`scale_fill_neuro()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_fill_neuro.md)
  now squishes out-of-range values to the nearest color endpoint instead
  of censoring them to `NA`, preventing robust intensity limits from
  creating black/transparent holes in high-intensity anatomy.
- [`plot_checkerboard()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_checkerboard.md)
  now accepts `cmap` so registration checkerboards can use the same
  anatomical display palette as surrounding QC plots.
- [`plot_edge_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_edge_overlay.md)
  now keeps all-zero edge slices transparent instead of tinting the full
  panel when edge limits collapse.

### Testing

- Added focused tests for registration QC plotting, including same-grid
  validation, invalid layout arguments, invisible `ggplot` return
  values, and `draw = TRUE` rendering.
- Added tests for
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  grid validation and no-draw return values, `plot_ortho(draw = FALSE)`,
  invalid orthogonal coordinates, scale squishing, and all-zero edge
  overlay transparency.

## neuroim2 0.14.0

### New Features

- `NeuroVecSeq` now supports matrix conversion and dense coercion
  helpers for easier interoperability with standard matrix workflows.
- `NeuroVec` now supports optional per-volume
  [`volume_labels()`](https://bbuchsbaum.github.io/neuroim2/reference/volume_labels-methods.md)
  metadata across dense, sparse, mapped, file-backed, bigvec, and
  `NeuroVecSeq` backends.
- Named volume access is now supported via `vec[["label"]]`, with strict
  unique-match semantics, and
  [`sub_vector()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_vector-methods.md)
  now accepts character label vectors.
- [`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
  now round-trips per-volume labels through a custom NIfTI extension;
  [`read_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md)
  and low-footprint readers restore labels on load.
- Added AFNI-inspired masking helpers:
  [`apply_mask()`](https://bbuchsbaum.github.io/neuroim2/reference/apply_mask-methods.md)
  to apply an existing 3D mask,
  [`clip_level()`](https://bbuchsbaum.github.io/neuroim2/reference/clip_level-methods.md)
  to estimate a foreground clip threshold or gradual clip map, and
  [`automask()`](https://bbuchsbaum.github.io/neuroim2/reference/automask-methods.md)
  to derive a brain-like mask from image intensities for `NeuroVol`,
  `NeuroVec`, sparse, mapped, and file-backed objects.

### Testing

- The test suite now runs clean: 2969 passing, no failures and no
  errors. Previously `R CMD check` reported 7 failures and 2 errors on
  every platform.
- `test-plot-registration-qc.R` called
  [`ggplot2::get_labs()`](https://ggplot2.tidyverse.org/reference/labs.html),
  which only exists from ggplot2 3.5.2 while DESCRIPTION sets no version
  floor, so it errored on older ggplot2. Tests now read plot titles
  through a version-agnostic helper.
- The vdiffr golden-image tests have moved to `dev/visual-snapshots/`.
  They compare SVG text byte-for-byte, which encodes the font metrics of
  the machine that produced the snapshot, so a single stored image
  cannot match the Windows, macOS and Linux check matrix — and testthat
  deletes any `_snaps/` directory whose test file did not run, so they
  could not simply be skipped. `tests/testthat/test-plot-structure.R`
  covers the same plotting calls with platform-independent structural
  assertions (panel counts, layer counts, data shape, argument
  validation) and runs on every check. See the README in
  `dev/visual-snapshots/` for reviewing intentional visual changes.

### Documentation

- Added new introductory workflow and container vignettes and refocused
  the advanced volume and ROI vignettes around current package
  workflows.
- Standardized vignette theme/setup chunks, fixed vignette metadata and
  dependency declarations, and clarified return types in the
  [`read_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md),
  [`read_vol()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vol.md),
  and
  [`read_image()`](https://bbuchsbaum.github.io/neuroim2/reference/read_image.md)
  documentation.

### Improvements

- Fixed `NeuroVec` label inference for lists of `NeuroVol` inputs and
  refreshed the generated documentation for
  [`volume_labels()`](https://bbuchsbaum.github.io/neuroim2/reference/volume_labels-methods.md)
  and related extractors.
- Improved 4D masking performance by moving representative-volume
  reduction for
  [`clip_level()`](https://bbuchsbaum.github.io/neuroim2/reference/clip_level-methods.md)/[`automask()`](https://bbuchsbaum.github.io/neuroim2/reference/automask-methods.md)
  into compiled code while preserving the existing `median` and
  `mean_abs` semantics.

### Testing

- Added differential tests for
  [`clip_level()`](https://bbuchsbaum.github.io/neuroim2/reference/clip_level-methods.md)
  against explicit voxelwise `median` and `mean_abs` reference volumes,
  plus a regression test for integer-valued histogram behavior.
- Added metamorphic tests for `mean_abs` sign-flip invariance and
  backend-parity tests covering
  [`clip_level()`](https://bbuchsbaum.github.io/neuroim2/reference/clip_level-methods.md),
  [`automask()`](https://bbuchsbaum.github.io/neuroim2/reference/automask-methods.md),
  and
  [`apply_mask()`](https://bbuchsbaum.github.io/neuroim2/reference/apply_mask-methods.md)
  on dense, mapped, and file-backed vectors.

## neuroim2 0.12.0

### Bug Fixes

- [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  no longer renders the overlay flipped relative to the background.
  Previously the overlay was drawn via
  [`grid::rasterGrob`](https://rdrr.io/r/grid/grid.raster.html), which
  ignored the slice’s affine transform, so voxel `(1,1)` was placed at
  the top-left of the panel while the background placed it at its true
  world (mm) position. Overlays are now reoriented to match the
  background and span the full pixel-edge extent.
- [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  no longer errors with “NAs are not allowed in subscripted assignments”
  when the overlay contains `NA` voxels and `ov_thresh > 0`.
- [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  panel titles now use `x =`, `y =`, or `z =` based on the slicing axis
  (`along`).

### New Features

- `NeuroVec` now supports optional per-volume
  [`volume_labels()`](https://bbuchsbaum.github.io/neuroim2/reference/volume_labels-methods.md)
  metadata across dense, sparse, mapped, file-backed, bigvec, and
  `NeuroVecSeq` backends.
- Named volume access is now supported via `vec[["label"]]`, with strict
  unique-match semantics, and
  [`sub_vector()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_vector-methods.md)
  now accepts character label vectors.
- [`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
  now round-trips per-volume labels through a custom NIfTI extension;
  [`read_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_vec.md)
  and low-footprint readers restore labels on load.

### Testing

- Added focused tests for per-volume label access, concatenation
  semantics, `NeuroVecSeq`, and NIfTI label round-tripping.

## neuroim2 0.11.0

### Bug Fixes

- Fixed
  [`NeuroSpace()`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroSpace.md)
  to derive
  [`spacing()`](https://bbuchsbaum.github.io/neuroim2/reference/spacing-methods.md)
  and
  [`origin()`](https://bbuchsbaum.github.io/neuroim2/reference/origin-methods.md)
  from the affine matrix when constructed with `trans=`. Previously,
  [`spacing()`](https://bbuchsbaum.github.io/neuroim2/reference/spacing-methods.md)
  returned `(1,1,1)` for spaces created from an explicit affine.
- Fixed
  [`drop_dim()`](https://bbuchsbaum.github.io/neuroim2/reference/drop_dim-methods.md)
  for 3D-to-2D `NeuroSpace` objects to properly subset the affine
  matrix, preserving spatial transforms instead of lossy reconstruction
  from spacing/origin.

### Dependency Changes

- Replaced `crayon` with `cli` for all user-facing output. The `cli`
  package provides structured error messages, progress bars, and
  consistent ANSI formatting.
- Replaced `assertthat` with
  [`cli::cli_abort()`](https://cli.r-lib.org/reference/cli_abort.html)
  across all 253 assertion sites, providing richer error messages with
  argument and class markup.
- Added `vdiffr` to Suggests for visual regression testing.

### Improvements

- All 28 `show()` methods now use a unified formatting style via
  internal `show_header()`/`show_rule()`/`show_field()` helpers.
- New `show()` methods for `DenseNeuroVol` and `NeuroSpace` (previously
  had no informative display).
- [`random_searchlight()`](https://bbuchsbaum.github.io/neuroim2/reference/random_searchlight.md)
  and `searchlight(eager=TRUE)` now display a `cli` progress bar in
  interactive sessions.
- New
  [`normalize_mask()`](https://bbuchsbaum.github.io/neuroim2/reference/normalize_mask.md)
  internal helper consolidates duplicated mask-coercion logic.

### Testing

- New `NeuroSpace` test suite (26 tests) covering construction,
  coordinate transforms, affine operations, and dimension manipulation.
- New NIfTI I/O round-trip tests (9 tests) verifying data/affine
  preservation across read-write cycles.
- New oblique affine regression tests (6 tests) for downsample,
  resample, and deoblique.
- New `vdiffr` plot snapshot tests (7 tests) for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`plot_ortho()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_ortho.md),
  [`plot_montage()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_montage.md),
  and
  [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md).
- New shared test helper module with factory functions (`make_vol()`,
  `make_vec()`, `make_mask()`, etc.).

### Testing

- The test suite now runs clean: 2969 passing, no failures and no
  errors. Previously `R CMD check` reported 7 failures and 2 errors on
  every platform.
- `test-plot-registration-qc.R` called
  [`ggplot2::get_labs()`](https://ggplot2.tidyverse.org/reference/labs.html),
  which only exists from ggplot2 3.5.2 while DESCRIPTION sets no version
  floor, so it errored on older ggplot2. Tests now read plot titles
  through a version-agnostic helper.
- The vdiffr golden-image tests have moved to `dev/visual-snapshots/`.
  They compare SVG text byte-for-byte, which encodes the font metrics of
  the machine that produced the snapshot, so a single stored image
  cannot match the Windows, macOS and Linux check matrix — and testthat
  deletes any `_snaps/` directory whose test file did not run, so they
  could not simply be skipped. `tests/testthat/test-plot-structure.R`
  covers the same plotting calls with platform-independent structural
  assertions (panel counts, layer counts, data shape, argument
  validation) and runs on every check. See the README in
  `dev/visual-snapshots/` for reviewing intentional visual changes.

### Documentation

- New “Coordinate Systems and Spatial Transforms” vignette explaining
  affine transforms, voxel/world coordinate conversion, orientation
  codes, and common gotchas.
- Consolidated `@rdname` method families, reducing man pages from 276 to
  265.

## neuroim2 0.10.0

- Fixed
  [`downsample()`](https://bbuchsbaum.github.io/neuroim2/reference/downsample-methods.md)
  for `DenseNeuroVol` and `DenseNeuroVec` so output `NeuroSpace` objects
  now carry a correctly rescaled affine transform. Previously, voxel
  dimensions could change while
  [`trans()`](https://bbuchsbaum.github.io/neuroim2/reference/trans-methods.md)
  still reflected the pre-downsample grid.

## neuroim2 0.9.1

- [`plot_overlay()`](https://bbuchsbaum.github.io/neuroim2/reference/plot_overlay.md)
  gains an `ov_alpha_mode` argument: `"binary"` (default, existing
  behaviour) applies a uniform alpha to thresholded pixels, while
  `"proportional"` scales per-pixel alpha by the absolute overlay value
  for smoother blending. Internal helpers `matrix_to_colors()`,
  `matrix_to_rgba()`, and `matrix_to_raster_grob()` now accept an
  `alpha_map` argument to support this.
- Refactored orientation internals in `R/axis.R`: new helpers
  `.default_axcode_labels()`, `.validate_ornt()`, `ornt_transform()`,
  `inv_ornt_aff()`,
  [`apply_orientation()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md),
  `flip_axis()`, `io_orientation()`, `axcodes2ornt()`, and
  `ornt2axcodes()` provide a comprehensive NiBabel-compatible
  orientation API.
- Plot colorbar guides improved with better default labelling.
- Fixed dimension comments in the `ClusteredNeuroVec` vignette:
  searchlight
  [`values()`](https://bbuchsbaum.github.io/neuroim2/reference/values-methods.md)
  dimensions were documented as N x T but are actually T x N (time
  points x neighbors).
- Removed stale `albersdown` dependency from vignette setup chunks; all
  vignettes now use
  [`neuroim2::theme_neuro()`](https://bbuchsbaum.github.io/neuroim2/reference/theme_neuro.md)
  exclusively.
- Added `.ecosystem.yml` to `.Rbuildignore` to silence hidden-file NOTE.
- Added AFNI-style
  [`deoblique()`](https://bbuchsbaum.github.io/neuroim2/reference/deoblique.md)
  for `NeuroSpace`/`NeuroVol`, with `gridset`/`newgrid` controls and
  default isotropic grid spacing equal to the minimum input voxel size.
  `NeuroVol` inputs are resampled to an axis-aligned deobliqued target
  space.
- Fixed `plot(NeuroVol)` and `plot(NeuroSlice)` memory blowups for
  oblique/sheared affines by rasterizing on pixel-grid coordinates
  instead of world-coordinate grids; added regression tests for oblique
  affine plotting.

## neuroim2 0.9.0

- Added 5D NIfTI support for hyper-vectors: new
  [`read_hyper_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/read_hyper_vec.md)
  reader returns `NeuroHyperVec`; `read_image(type = "auto")` now
  dispatches to `NeuroHyperVec` for 5D inputs (with optional spatial
  masking); and
  [`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
  now supports `NeuroHyperVec` so 5D NIfTI read/write round-trips are
  supported.
- Fixed
  [`write_vec()`](https://bbuchsbaum.github.io/neuroim2/reference/write_vec-methods.md)
  affine round-trip regression: NIfTI sform (direct affine) is now
  preferred over qform (quaternion-derived) on read, matching the
  convention used by FSL, FreeSurfer, and ANTs. Previously, the sform
  was silently replaced by the qform, causing world-coordinate drift for
  vector fields and warp images.
- Fixed
  [`as_nifti_header()`](https://bbuchsbaum.github.io/neuroim2/reference/as_nifti_header.md)
  to derive `qoffset` from the transform matrix translation column,
  ensuring internal header consistency between quaternion parameters and
  the sform.
- Relaxed `NeuroSpace` affine precision from 6 to 7 significant digits,
  matching NIfTI float32 precision and reducing cumulative round-trip
  truncation.

## neuroim2 0.8.7

- New public orientation utility API:
  [`affine_to_orientation()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md),
  [`orientation_transform()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md),
  [`apply_orientation()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md),
  [`orientation_inverse_affine()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md),
  [`orientation_to_axcodes()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md),
  [`axcodes_to_orientation()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md),
  and
  [`affine_to_axcodes()`](https://bbuchsbaum.github.io/neuroim2/reference/orientation_utils.md).
- New public space utility API:
  [`output_aligned_space()`](https://bbuchsbaum.github.io/neuroim2/reference/space_utils.md)
  (with NiBabel-compatible alias
  [`vox2out_vox()`](https://bbuchsbaum.github.io/neuroim2/reference/space_utils.md))
  and
  [`slice_to_volume_affine()`](https://bbuchsbaum.github.io/neuroim2/reference/space_utils.md)
  (alias
  [`slice2volume()`](https://bbuchsbaum.github.io/neuroim2/reference/space_utils.md)),
  including support for `NeuroSpace`/`NeuroVol` inputs, \>3D spatial
  handling via first 3 axes, and optional zero-based indexing
  compatibility.
- New public affine utility API:
  [`apply_affine()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  [`to_matvec()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  [`from_matvec()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  [`append_diag()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  [`dot_reduce()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  [`voxel_sizes()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  [`obliquity()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  and
  [`rescale_affine()`](https://bbuchsbaum.github.io/neuroim2/reference/affine_utils.md),
  with stricter validation and center-preserving affine rescaling
  semantics.
- Fixed `reorient(NeuroSpace, orient)` so returned spaces now carry the
  requested orientation axes (instead of preserving original axes).
- New
  [`sub_clusters()`](https://bbuchsbaum.github.io/neuroim2/reference/sub_clusters.md)
  generic: subset a `ClusteredNeuroVol` or `ClusteredNeuroVec` by
  integer cluster ID, numeric, or character name (looked up in the label
  map). Returns a new object of the same class containing only the
  selected clusters.
- [`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md)
  for `DenseNeuroVec` is now ~10x faster by operating row-wise on the
  voxels-by-time matrix instead of double-transposing through
  [`base::scale`](https://rdrr.io/r/base/scale.html).
- New dedicated
  [`scale_series()`](https://bbuchsbaum.github.io/neuroim2/reference/scale_series-methods.md)
  method for `SparseNeuroVec`: scales only masked voxels in-place on the
  T×K `@data` matrix, returns 0 (not NaN) for zero-variance voxels, and
  stays sparse.
- [`as.dense()`](https://bbuchsbaum.github.io/neuroim2/reference/as.dense.md)
  is now an identity (no-copy) for `DenseNeuroVol`.
- Arithmetic ops (`+`, `-`, `*`, `/`, `^`) now work for
  `ClusteredNeuroVol` (with a warning that cluster structure is not
  preserved) and scalar ops for `DenseNeuroVol` and `SparseNeuroVol`.
- Logic ops (`&`, `|`) and negation (`!`) now work across
  `DenseNeuroVol`, `SparseNeuroVol`, and `LogicalNeuroVol`, returning
  `LogicalNeuroVol`.
- Compare ops (`>`, `<`, `==`, etc.) for `SparseNeuroVol` and
  `DenseNeuroVol` now correctly return `LogicalNeuroVol` instead of raw
  sparse vectors or mistyped volumes.
- Added NIfTI extension classes (`NiftiExtension`, `NiftiExtensionList`)
  and
  [`read_image()`](https://bbuchsbaum.github.io/neuroim2/reference/read_image.md)
  convenience wrapper.

## neuroim2 0.8.5

CRAN release: 2026-01-14

- Windows build fix: added `Makevars.win` to correctly link TBB
  libraries from RcppParallel without the non-existent `-lRcppParallel`
  flag.
- PDF manual fix: replaced Unicode characters (Greek letters, special
  symbols) in roxygen documentation with ASCII equivalents to resolve
  LaTeX errors during PDF generation.

## neuroim2 0.8.4

- I/O reliability: enforce full-length binary reads (detects truncated
  images) and ensure gz connections are cleaned up on error.
- Data correctness: apply per-volume slope+intercept scaling
  consistently across NeuroVol/NeuroVec/SparseNeuroVec loaders (treat
  NIfTI slope==0 as identity).
- Performance: SparseNeuroVecSource no longer materializes full 4D
  arrays; reads masked voxels via mmap for uncompressed files or streams
  volumes sequentially for gz files.
- Docs: fix missing Rd entries/aliases for several exported functions
  and S4 methods; remove vignette dependency on albersdown.

## neuroim2 0.8.3

- Arithmetic/comparison fixes: SparseNeuroVec now unions masks and keeps
  outputs sparse; sparse–sparse NeuroVol arithmetic returns
  SparseNeuroVol; numeric vs SparseNeuroVol comparison no longer errors.
- 4D bilateral filter now measures intensity variance across all
  timepoints in the mask and skips non-finite neighbours, eliminating
  spurious NaNs on constant or noisy inputs.
- Added regression tests covering the zero-window identity and
  constant-volume stability for the parallel 4D bilateral filter
  backend.
- New
  [`meta_info()`](https://bbuchsbaum.github.io/neuroim2/reference/meta_info.md)
  helper returns a normalized list of basic header metadata from a
  filename or `FileMetaInfo` (dim, spacing, origin, trans, path, etc.),
  making 3D/4D image introspection simpler for new users.

## neuroim2 0.8.2

- README refreshed: CRAN/R-universe install, CI/coverage badges, website
  & cheatsheet links.
- Docs:
  [`spherical_roi()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi.md)
  now cross-links to
  [`spherical_roi_set()`](https://bbuchsbaum.github.io/neuroim2/reference/spherical_roi_set.md);
  ROI vignette shows multi-ROI creation.
- SparseNeuroVec:
  - New validity checks to catch data/mask/space shape mismatches
    ([\#5](https://github.com/bbuchsbaum/neuroim2/issues/5)).
  - Robust `as.matrix.SparseNeuroVec()` implementation
    ([\#2](https://github.com/bbuchsbaum/neuroim2/issues/2)).
- New
  [`resample_to()`](https://bbuchsbaum.github.io/neuroim2/reference/resample_to.md)
  wrapper for readable interpolation names; delegates to existing
  [`resample()`](https://bbuchsbaum.github.io/neuroim2/reference/resample-methods.md)
  methods.

## neuroim2 0.8.1

CRAN release: 2025-04-10

- Initial CRAN submission.
