# CIFTI-2 support in neuroim2

Revised implementation plan, 2026-12-10.

Ship an experimental reader first. An R user should be able to open a dense CIFTI file, inspect its axes without loading its values, and retrieve measurements for named structures. Release construction and writing separately, once both NiBabel and Connectome Workbench can read the output and recover its values at the correct vertices and voxels.

## Ownership and scope

| Package | Responsibility |
|---|---|
| neuroim2 | Own the geometry-free file format, typed axes, payload access and eventual writer. Support uncompressed, single-file, two-dimensional CIFTI-2 dense scalar, label and time-series files. |
| neurosurf | Bind indexed surface values to caller-supplied geometry for single-map, series and bilateral views. Vertex count and hemisphere are necessary checks. Establish registration from supplied domain information. |
| neuroatlas | Delegate scalar and label reads as soon as the experimental reader is available. Keep its public `CiftiData` orientation, availability mask, atlas identity, transforms and provenance. Migrate its writer separately. |
| ciftier | Reuse its axis concepts, suitable constructors and tests with attribution. Inventory consumers before deciding retirement. Parcel and connectivity APIs need their own migration path. |

Keep RNifti in neuroim2’s Imports and xml2 in Suggests. Reject CIFTI-1, compressed files, unsupported mapping combinations and higher-rank matrices before loading values. Each downstream package that promises an operational CIFTI interface declares xml2 in Imports and the minimum neuroim2 version when its delegation lands. neuroatlas currently suggests xml2. neurosurf currently has no xml2 entry. [neuroim2 dependencies](../DESCRIPTION) · [neuroatlas dependencies](https://github.com/bbuchsbaum/neuroatlas/blob/8dc2295/DESCRIPTION) · [neurosurf dependencies](https://github.com/bbuchsbaum/neurosurf/blob/7a3c792/DESCRIPTION)

## Independent fixture and observed failures

The offline reference is a 2,128-byte **NiBabel 5.3.2** dense scalar file. It has two named maps and seven grayordinates, ordered right cortex, left thalamus, left cortex. All fourteen values are distinct. Its NIfTI dimension vector is `6 1 1 1 1 2 7 1`, its payload begins at byte 2016, and its SHA-256 is `27c173a0f422beb8a57f3395b34d8dfee2ff16671d71b863e0d20826dec6a671`. The generator constructs explicit axes and values without reading a donor file. To regenerate from the repository root, use the pinned command below. [Reference file](../tests/testthat/fixtures/cifti/two-map.dscalar.nii) · [Generator and expected values](bench/nibabel/make_cifti_scalar.py) · [CIFTI-2 specification](https://www.nitrc.org/forum/attachment.php?attachid=341&forum_id=1955&group_id=454)

```sh
uv run --no-project --with nibabel==5.3.2 python dev/bench/nibabel/make_cifti_scalar.py tests/testthat/fixtures/cifti/two-map.dscalar.nii
```

- NiBabel agreed with both axis orders of neuroatlas’s scalar fixture on all fourteen keyed values, map names and metadata, intent, brain models and volume affine. neuroatlas also read all fourteen values from the NiBabel file. These are semantic comparisons. Each writer is free to serialize its own XML. [neuroatlas fixture](https://github.com/bbuchsbaum/neuroatlas/blob/8dc2295/tests/testthat/test-cifti.R)
- ciftier returned `11, 400` for the two maps at the first grayordinate of the NiBabel file. The actual values are `11, 31`. Its writer and reader agree on their own output despite the misplaced NIfTI dimensions and incorrect payload ordering. Use the NiBabel file as the first regression oracle and compare every keyed value. [Donor I/O](https://github.com/bbuchsbaum/ciftier/blob/dc2f46b/R/cifti_io.R)
- On this file, neuroim2’s current `read_image(type = "auto")` emitted an invalid-extension warning, routed to `read_hyper_vec()` and failed its 5D check with dimensions `1 x 1 x 1 x 1 x 2 x 7`. Use the same fixture to demonstrate successful CIFTI dispatch once the reader lands. Include a copy named simply `image.nii`. [Dispatcher](../R/read_image.R)

## Release A — experimental reader and inspection

1. **Repair the shared extension reader.** The underlying connection advances correctly. The loop’s bookkeeping starts at `current_pos <- 352L`, leaving it 192 bytes behind for NIfTI-2. Pass `.nifti_header_size(version) + 4` from the header reader and start counting there. Bound each extension by `vox_offset`, reject short reads and finish at the payload boundary. Pair NIfTI-1 and NIfTI-2 regressions. Assert that the NIfTI-2 XML fixture has both expected extensions, produces no warning, and has `vox_offset %% 16 == 0` after padding. The sequential extension writer and size calculation need no change for this defect. Repeat the alignment assertion on neuroim2 output in Release B. [Extension reader and writer](../R/nifti_extensions.R) · [Version and header size](../R/nifti_io.R)
2. **Open metadata and expose the axes.** `read_cifti(path)` returns an S4 `CiftiImage` with two typed axes and a file-backed payload descriptor. Validate NIfTI-2 magic, rank, declared dimensions, storage width, exactly one code-32 extension, XML version and intent/axis agreement. Accept either assignment of the brain-model axis. Retain original XML, dimension assignments and other extensions. Use a copy of the reference truncated exactly at `vox_offset`: both `read_cifti()` and `cifti_axes()` must succeed. Count payload reads and assert zero. A nonempty `cifti_values()` request must then issue the package’s truncation diagnostic with path, offset and expected size. Validate the actual payload extent on value access, before allocation. A short header or extension still fails at open. [Existing payload diagnostic](../src/nifti_data_io.cpp)
3. **Read values by their mapped locations.** `cifti_values()` returns measurements × grayordinates in both input layouts, including singleton and empty selections. Preserve structure names, surface totals, sampled vertex IDs, voxel IJKs, volume dimensions, affine and units. Honor `IndexOffset` even if XML models appear out of order. Validate complete, disjoint coverage, spatial bounds and duplicate samples. R selections are one-based. File-native vertex IDs and IJKs are explicitly zero-based. Keep scalar missing values, per-map metadata, label keys (including negative keys), names and RGBA. Warn and return integer label keys absent from their map’s table. Reject noninteger or nonfinite label values. When a structure and explicit grayordinates are supplied together, reject indices outside the structure. Preserve series start, step, exponent and unit. Test scaled integers, floating-point data, both byte orders, unsupported datatypes and offsets above 2 GiB.
4. **Dispatch and release.** Detect CIFTI headers before `read_image()` selects its volume, series or hyper branch. Direct volume-only calls to the explicit CIFTI interface. Test ordinary NIfTI auto dispatch, plain-suffix CIFTI and unsupported CIFTI inputs. Run offline conformance fixtures for all three supported intents, the I/O cost tests below, and the existing NIfTI regressions before tagging the reader as experimental on a feature release after the maintenance line. Run the XML-dependent CIFTI tests with `skip_if_not_installed("xml2")`. In a separate installation with xml2 absent, verify that neuroim2 loads, ordinary NIfTI works, and CIFTI reports the missing optional package. That dependency-diagnostic test must actually run in this configuration.

```r
x <- neuroim2::read_cifti("run.dtseries.nii")
cifti_axes(x)
cifti_structures(x)
left <- cifti_values(x, maps = 2:4, structure = "CORTEX_LEFT")
```

### What a selected read costs

In the standard dense layout, XML dimension 0 holds maps or series and dimension 1 holds brain models. NIfTI `dim[5]` varies fastest, so all measurements for one grayordinate are adjacent. The NiBabel reference starts with doubles `11, 31, 12, 32`. A separate synthetic NiBabel dtseries confirmed this ordering and its reversal on swapping axes. [NiBabel CIFTI-2 reference](https://nipy.org/nibabel/reference/nibabel.cifti2.html)

For the experimental reader, use sequential, capped-size blocks over each selected grayordinate range and discard unrequested maps as each block is decoded. This bounds temporary memory and makes the amount of over-read predictable. A contiguous range is one logical span, which may take several block reads. Disjoint ranges cost one span each. In the table, the synthetic standard-order run has 91,282 grayordinates, 600 time points, float32 values and one contiguous 30,000-grayordinate test structure. Bytes are payload bytes requested from the file connection, excluding header bytes, operating-system readahead and R’s output allocation.

| Request | File access under this policy | Payload bytes read | Payload bytes retained at file precision |
|---|---|---:|---:|
| All 600 measurements for the structure | One span covering its grayordinates | 72,000,000 | 72,000,000 |
| Maps 2–4 across all grayordinates | Stream the full payload in blocks | 219,076,800 | 1,095,384 |
| Maps 2–4 for the structure, as in the example | Stream the structure’s span in blocks | 72,000,000 | 360,000 |

An exact-range strategy for the middle row would request just 1,095,384 bytes across 91,282 short spans. The mixed case would take 30,000 short spans. For Release A, instrument the payload reader and assert the chosen policy’s bytes, offsets, span count and maximum block size, alongside returned values. Pin the maximum block size in the test and check the streaming working buffer independently of the result matrix. For transposed input the fast axis changes: three adjacent maps across all grayordinates become one 1,095,384-byte span. Exercise that layout explicitly and verify all three requests against the same keyed answers. Record elapsed time and peak memory separately on a representative external 91k file before making producer-specific performance claims.

## Release B — construction and qualified writing

- Construct from explicit axes and a matrix. Validate new images and same-shape replacements with the reader’s axis and label rules. Choose storage that preserves exact integer keys and the promised numeric precision. Range-check before conversion, retain singleton axes and write in blocks to a sibling temporary file. A failed write must leave an existing destination intact.
- **Every ordinary write emits the standard dense layout**, including a write from a reversed input. Update header dimensions, XML dimension assignments and payload order together. Preserve map and matrix metadata, labels, series timing, spatial mappings and unrelated extensions. Fail an edit if it would silently discard metadata.
- Expose an explicit **exact copy** operation for an unmodified file-backed object. Verify source identity and copy the original bytes, including a nonstandard layout. Reject exact copy for an edited or newly constructed object. Test byte equality and overwrite behavior. A modified file always goes through the standard writer.
- Release writing only when **both NiBabel and Workbench** reopen newly constructed and edited files for each of dscalar, dlabel and dtseries and recover the correct values at their mapped locations. Include singleton axes, reversed input rewritten in standard order, extra extensions, precision, label tables, series timing and affine. Use each tool’s independently produced files for the reverse-direction reader checks. Run these interop checks in CI or a recorded release job, with pinned tool versions. Keep Python, Workbench and network access out of offline R package tests. [Existing comparison harness](bench/nibabel/README.md)

## Downstream migration and native views

- **After Release A**, neuroatlas can delegate reads while retaining its existing writer. Preserve its public grayordinates × maps return shape, provenance and availability metadata. Adapting an eager measurements × grayordinates matrix requires a full transpose and copy. Limit that wrapper to its existing scalar and label inputs. Series users can select from the core orientation without duplicating a 91k × T matrix. Run the existing neuroatlas suite with the delegated reader and legacy writer before releasing this change. [neuroatlas API and implementation](https://github.com/bbuchsbaum/neuroatlas/blob/8dc2295/R/cifti.R)
- **After Release B**, migrate neuroatlas writes where contracts agree. Its current tests require original layout on write. An unchanged reversed input can use explicit exact copy. Keep the legacy path for edited reversed-layout inputs while neuroatlas promises that behavior. Changing that promise requires a documented downstream migration. Preserve availability through transform, replace, write and read, including supported zero, missing scalars and explicitly unassigned labels. [Downstream tests](https://github.com/bbuchsbaum/neuroatlas/blob/8dc2295/tests/testthat/test-cifti.R)
- **Native views can follow Release A independently of writing.** neuroim2 returns a sparse volume or vector with its support mask. Reorder values to match voxel-mask order, apply XML spatial units and preserve series timing. Test shuffled IJKs, an oblique translated affine, and measured zero beside an unsampled voxel. neurosurf’s adapters check supplied geometry, preserve omitted vertices and map left/right nonconsecutive IDs to the correct hemisphere. Run each downstream package’s adapter tests with its declared xml2 import.

The first implementation change is the extension-counter repair and its paired tests. The first reader acceptance test uses the NiBabel file to recover all fourteen keyed values, including `11, 31` at the first grayordinate.
