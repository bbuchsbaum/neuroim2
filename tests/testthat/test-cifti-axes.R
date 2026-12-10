test_that("dense scalar axes retain reordered model ranges and metadata", {
  skip_if_not_installed("xml2")
  xml <- paste0(
    '<CIFTI Version="2.0"><Matrix><MetaData><MD><Name>source</Name><Value>x</Value></MD></MetaData>',
    '<MatrixIndicesMap AppliesToMatrixDimension="1" IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS">',
    '<BrainModel ModelType="CIFTI_MODEL_TYPE_SURFACE" BrainStructure="CIFTI_STRUCTURE_CORTEX_LEFT" IndexOffset="2" IndexCount="2" SurfaceNumberOfVertices="5"><VertexIndices>4 1</VertexIndices></BrainModel>',
    '<BrainModel ModelType="CIFTI_MODEL_TYPE_SURFACE" BrainStructure="CIFTI_STRUCTURE_CORTEX_RIGHT" IndexOffset="0" IndexCount="2" SurfaceNumberOfVertices="6"><VertexIndices>0 3</VertexIndices></BrainModel>',
    '</MatrixIndicesMap><MatrixIndicesMap AppliesToMatrixDimension="0" IndicesMapToDataType="CIFTI_INDEX_TYPE_SCALARS">',
    '<NamedMap><MapName>one</MapName><MetaData><MD><Name>a</Name><Value>b</Value></MD></MetaData></NamedMap>',
    '<NamedMap><MapName>two</MapName></NamedMap></MatrixIndicesMap></Matrix></CIFTI>'
  )
  parsed <- neuroim2:::.cifti_parse_axes(xml, c(2, 4), 3006)
  expect_identical(parsed$brain_dimension, 1L)
  expect_equal(parsed$measurements$type, "scalar")
  expect_equal(parsed$measurements$names, c("one", "two"))
  expect_equal(parsed$measurements$metadata[[1]], c(a = "b"))
  expect_equal(parsed$metadata, c(source = "x"))
  expect_equal(parsed$brain_models$structures$offset, c(0, 2))
  expect_equal(parsed$brain_models$models[[1]]$indices, c(0, 3))
  expect_equal(parsed$brain_models$models[[2]]$surface_total, 5)
})

test_that("label and series measurements have typed metadata", {
  skip_if_not_installed("xml2")
  brain <- paste0(
    '<MatrixIndicesMap AppliesToMatrixDimension="0" IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS">',
    '<BrainModel ModelType="CIFTI_MODEL_TYPE_SURFACE" BrainStructure="CIFTI_STRUCTURE_CORTEX_LEFT" IndexOffset="0" IndexCount="1" SurfaceNumberOfVertices="2"><VertexIndices>0</VertexIndices></BrainModel></MatrixIndicesMap>'
  )
  label_xml <- paste0('<CIFTI Version="2"><Matrix>', brain,
    '<MatrixIndicesMap AppliesToMatrixDimension="1" IndicesMapToDataType="CIFTI_INDEX_TYPE_LABELS"><NamedMap><MapName>regions</MapName><LabelTable>',
    '<Label Key="-1" Red="0" Green=".5" Blue="1" Alpha="1">none</Label><Label Key="4" Red="1" Green="0" Blue="0" Alpha=".75">four</Label>',
    '</LabelTable></NamedMap></MatrixIndicesMap></Matrix></CIFTI>')
  label <- neuroim2:::.cifti_parse_axes(label_xml, c(1, 1), 3007)
  expect_equal(label$measurements$type, "label")
  expect_equal(label$measurements$label_tables[[1]]$key, c(-1, 4))
  expect_equal(names(label$measurements$label_tables[[1]]), c("key", "name", "red", "green", "blue", "alpha"))
  int_min <- neuroim2:::.cifti_parse_axes(
    sub('Key="-1"', 'Key="-2147483648"', label_xml, fixed = TRUE), c(1, 1), 3007
  )
  expect_equal(int_min$measurements$label_tables[[1]]$key[[1]], -2147483648)
  series_xml <- paste0('<CIFTI Version="2.0"><Matrix>', brain,
    '<MatrixIndicesMap AppliesToMatrixDimension="1" IndicesMapToDataType="CIFTI_INDEX_TYPE_SERIES" NumberOfSeriesPoints="3" SeriesStart=".5" SeriesStep="2" SeriesUnit="SECOND" SeriesExponent="-3"/>',
    '</Matrix></CIFTI>')
  series <- neuroim2:::.cifti_parse_axes(series_xml, c(1, 3), 3002)
  expect_equal(series$measurements[c("type", "start", "step", "unit", "exponent")],
    list(type = "series", start = .5, step = 2, unit = "SECOND", exponent = -3))
})

test_that("voxel models require valid matching volume geometry", {
  skip_if_not_installed("xml2")
  xml <- paste0('<CIFTI Version="2"><Matrix>',
    '<MatrixIndicesMap AppliesToMatrixDimension="0" IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS">',
    '<Volume VolumeDimensions="3 4 5"><TransformationMatrixVoxelIndicesIJKtoXYZ MeterExponent="-3">1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1</TransformationMatrixVoxelIndicesIJKtoXYZ></Volume>',
    '<BrainModel ModelType="CIFTI_MODEL_TYPE_VOXELS" BrainStructure="CIFTI_STRUCTURE_THALAMUS_LEFT" IndexOffset="0" IndexCount="2"><VoxelIndicesIJK>0 1 2 2 3 4</VoxelIndicesIJK></BrainModel></MatrixIndicesMap>',
    '<MatrixIndicesMap AppliesToMatrixDimension="1" IndicesMapToDataType="CIFTI_INDEX_TYPE_SCALARS"><NamedMap><MapName>x</MapName></NamedMap></MatrixIndicesMap>',
    '</Matrix></CIFTI>')
  parsed <- neuroim2:::.cifti_parse_axes(xml, c(2, 1), 3006)
  expect_equal(parsed$brain_models$models[[1]]$indices, matrix(c(0, 1, 2, 2, 3, 4), ncol = 3, byrow = TRUE))
  expect_equal(parsed$brain_models$volume$dimensions, c(3, 4, 5))
  expect_error(neuroim2:::.cifti_parse_axes(sub('2 3 4</VoxelIndicesIJK>', '3 3 4</VoxelIndicesIJK>', xml, fixed = TRUE), c(2, 1), 3006), "outside")
})

test_that("axis parser rejects structural violations", {
  skip_if_not_installed("xml2")
  good <- paste0('<CIFTI Version="2"><Matrix>',
    '<MatrixIndicesMap AppliesToMatrixDimension="0" IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS"><BrainModel ModelType="CIFTI_MODEL_TYPE_SURFACE" BrainStructure="CIFTI_STRUCTURE_CORTEX_LEFT" IndexOffset="0" IndexCount="1" SurfaceNumberOfVertices="1"><VertexIndices>0</VertexIndices></BrainModel></MatrixIndicesMap>',
    '<MatrixIndicesMap AppliesToMatrixDimension="1" IndicesMapToDataType="CIFTI_INDEX_TYPE_SCALARS"><NamedMap><MapName>x</MapName></NamedMap></MatrixIndicesMap></Matrix></CIFTI>')
  expect_error(neuroim2:::.cifti_parse_axes(good, c(1, 1), 3007), "intent")
  expect_error(neuroim2:::.cifti_parse_axes(sub('IndexOffset="0"', 'IndexOffset="1"', good, fixed = TRUE), c(1, 1), 3006), "cover")
  expect_error(neuroim2:::.cifti_parse_axes(sub('AppliesToMatrixDimension="1"', 'AppliesToMatrixDimension="0"', good, fixed = TRUE), c(1, 1), 3006), "one MatrixIndicesMap")
  expect_error(neuroim2:::.cifti_parse_axes(sub('<MapName>x</MapName>', '<MapName>x</MapName><MapName>y</MapName>', good, fixed = TRUE), c(1, 1), 3006), "MapName")
  expect_error(neuroim2:::.cifti_parse_axes('<!DOCTYPE CIFTI [<!ENTITY x "y">]><CIFTI/>', c(1, 1), 3006), "unsafe")
})

test_that("axis parser rejects malformed labels, series, and voxel definitions", {
  skip_if_not_installed("xml2")
  voxel_without_volume <- paste0('<CIFTI Version="2"><Matrix>',
    '<MatrixIndicesMap AppliesToMatrixDimension="0" IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS"><BrainModel ModelType="CIFTI_MODEL_TYPE_VOXELS" BrainStructure="CIFTI_STRUCTURE_THALAMUS_LEFT" IndexOffset="0" IndexCount="1"><VoxelIndicesIJK>0 0 0</VoxelIndicesIJK></BrainModel></MatrixIndicesMap>',
    '<MatrixIndicesMap AppliesToMatrixDimension="1" IndicesMapToDataType="CIFTI_INDEX_TYPE_SCALARS"><NamedMap><MapName>x</MapName></NamedMap></MatrixIndicesMap></Matrix></CIFTI>')
  expect_error(neuroim2:::.cifti_parse_axes(voxel_without_volume, c(1, 1), 3006), "require volume")
  bad_label <- paste0('<CIFTI Version="2"><Matrix>',
    '<MatrixIndicesMap AppliesToMatrixDimension="0" IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS"><BrainModel ModelType="CIFTI_MODEL_TYPE_SURFACE" BrainStructure="CIFTI_STRUCTURE_CORTEX_LEFT" IndexOffset="0" IndexCount="1" SurfaceNumberOfVertices="1"><VertexIndices>0</VertexIndices></BrainModel></MatrixIndicesMap>',
    '<MatrixIndicesMap AppliesToMatrixDimension="1" IndicesMapToDataType="CIFTI_INDEX_TYPE_LABELS"><NamedMap><MapName>x</MapName><LabelTable><Label Key="1" Red="2" Green="0" Blue="0" Alpha="1">bad</Label></LabelTable></NamedMap></MatrixIndicesMap></Matrix></CIFTI>')
  expect_error(neuroim2:::.cifti_parse_axes(bad_label, c(1, 1), 3007), "RGBA")
  bad_series <- sub('CIFTI_INDEX_TYPE_LABELS', 'CIFTI_INDEX_TYPE_SERIES', bad_label, fixed = TRUE)
  bad_series <- sub('<NamedMap><MapName>x</MapName><LabelTable><Label Key="1" Red="2" Green="0" Blue="0" Alpha="1">bad</Label></LabelTable></NamedMap>', '', bad_series, fixed = TRUE)
  bad_series <- sub('IndicesMapToDataType="CIFTI_INDEX_TYPE_SERIES"',
    'IndicesMapToDataType="CIFTI_INDEX_TYPE_SERIES" NumberOfSeriesPoints="1" SeriesStart="0" SeriesStep="0" SeriesUnit="SECOND" SeriesExponent="0"',
    bad_series, fixed = TRUE)
  expect_error(neuroim2:::.cifti_parse_axes(bad_series, c(1, 1), 3002), "SeriesStep")
})

test_that("axis parser rejects invalid surface samples and series declarations", {
  skip_if_not_installed("xml2")
  series <- paste0('<CIFTI Version="2"><Matrix>',
    '<MatrixIndicesMap AppliesToMatrixDimension="0" IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS"><BrainModel ModelType="CIFTI_MODEL_TYPE_SURFACE" BrainStructure="CIFTI_STRUCTURE_CORTEX_LEFT" IndexOffset="0" IndexCount="1" SurfaceNumberOfVertices="1"><VertexIndices>0</VertexIndices></BrainModel></MatrixIndicesMap>',
    '<MatrixIndicesMap AppliesToMatrixDimension="1" IndicesMapToDataType="CIFTI_INDEX_TYPE_SERIES" NumberOfSeriesPoints="2" SeriesStart="0" SeriesStep="1" SeriesUnit="SECOND" SeriesExponent="0"/></Matrix></CIFTI>')
  expect_error(neuroim2:::.cifti_parse_axes(series, c(1, 1), 3002), "NumberOfSeriesPoints")
  negative <- sub('<VertexIndices>0</VertexIndices>', '<VertexIndices>-1</VertexIndices>', series, fixed = TRUE)
  expect_error(neuroim2:::.cifti_parse_axes(negative, c(1, 1), 3002), "surface vertex")
  mixed <- sub('</VertexIndices>', '</VertexIndices><VoxelIndicesIJK>0 0 0</VoxelIndicesIJK>', series, fixed = TRUE)
  expect_error(neuroim2:::.cifti_parse_axes(mixed, c(1, 1), 3002), "must not contain")
  degree <- sub('SeriesUnit="SECOND"', 'SeriesUnit="DEGREE"', series, fixed = TRUE)
  expect_error(neuroim2:::.cifti_parse_axes(degree, c(1, 2), 3002), "series unit")
})
