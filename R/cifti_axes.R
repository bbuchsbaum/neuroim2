# CIFTI-2 axis parsing.  This deliberately does not construct a spatial object:
# CIFTI XML supplies samples and volume geometry, not a registered surface.
#
# Validation rules were adapted from neuroatlas/R/cifti.R (2026-12-10), with
# additional series and dimensional checks against independent NiBabel fixtures.

.cifti_parse_axes <- function(xml, dims, intent) {
  if (!is.character(xml) || length(xml) != 1L || is.na(xml) ||
      grepl("<![[:space:]]*(DOCTYPE|ENTITY)", xml, ignore.case = TRUE)) {
    cli::cli_abort("Invalid or unsafe CIFTI XML.")
  }
  dims <- .cifti_axes_counts(dims)
  intent <- .cifti_axes_integer(intent, "intent", lower = 0)
  doc <- tryCatch(xml2::read_xml(xml, options = "NONET"), error = function(e) {
    cli::cli_abort("Invalid CIFTI XML: {conditionMessage(e)}")
  })
  root <- .cifti_axes_one(doc, "/CIFTI", "CIFTI root")
  if (!xml2::xml_attr(root, "Version") %in% c("2", "2.0")) {
    cli::cli_abort("Only CIFTI-2 XML is supported.")
  }
  matrix <- .cifti_axes_one(root, "./Matrix", "Matrix")
  maps <- xml2::xml_find_all(matrix, "./MatrixIndicesMap")
  dimensions <- xml2::xml_attr(maps, "AppliesToMatrixDimension")
  if (length(maps) != 2L || anyNA(dimensions) ||
      any(!grepl("^[01]$", dimensions)) || anyDuplicated(dimensions)) {
    cli::cli_abort("CIFTI requires one MatrixIndicesMap for each matrix dimension.")
  }
  dimensions <- as.integer(dimensions)
  types <- xml2::xml_attr(maps, "IndicesMapToDataType")
  brain_i <- which(types == "CIFTI_INDEX_TYPE_BRAIN_MODELS")
  measurement_i <- which(types %in% c(
    "CIFTI_INDEX_TYPE_SCALARS", "CIFTI_INDEX_TYPE_LABELS",
    "CIFTI_INDEX_TYPE_SERIES"
  ))
  if (length(brain_i) != 1L || length(measurement_i) != 1L) {
    cli::cli_abort("CIFTI requires dense brain models and one supported measurement axis.")
  }
  kind <- c(
    CIFTI_INDEX_TYPE_SCALARS = "scalar",
    CIFTI_INDEX_TYPE_LABELS = "label",
    CIFTI_INDEX_TYPE_SERIES = "series"
  )[[types[[measurement_i]]]]
  expected_intent <- c(scalar = 3006L, label = 3007L, series = 3002L)[[kind]]
  if (intent != expected_intent) {
    cli::cli_abort("CIFTI intent and measurement mapping disagree.")
  }
  brain_dimension <- dimensions[[brain_i]]
  measurement_dimension <- dimensions[[measurement_i]]
  brain_models <- .cifti_axes_brain_models(maps[[brain_i]], dims[[brain_dimension + 1L]])
  measurements <- .cifti_axes_measurements(
    maps[[measurement_i]], dims[[measurement_dimension + 1L]], kind
  )
  list(
    measurements = measurements,
    brain_models = brain_models,
    brain_dimension = as.integer(brain_dimension),
    metadata = .cifti_axes_metadata(matrix)
  )
}

.cifti_axes_counts <- function(dims) {
  if (!is.numeric(dims) || length(dims) != 2L || any(!is.finite(dims)) ||
      any(dims != trunc(dims)) || any(dims < 1) || any(dims > .Machine$integer.max)) {
    cli::cli_abort("CIFTI dimensions must be two positive integer-valued lengths.")
  }
  as.double(dims)
}

.cifti_axes_integer <- function(value, field,
                                 lower = -as.double(.Machine$integer.max) - 1) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value != trunc(value) || value < lower ||
      value > .Machine$integer.max) {
    cli::cli_abort("Invalid CIFTI integer field: {field}")
  }
  as.double(value)
}

.cifti_axes_number <- function(value, field) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
    cli::cli_abort("Invalid CIFTI numeric field: {field}")
  }
  value <- suppressWarnings(as.double(value))
  if (!is.finite(value)) cli::cli_abort("Invalid CIFTI numeric field: {field}")
  value
}

.cifti_axes_attr_integer <- function(node, name,
                                     lower = -as.double(.Machine$integer.max) - 1) {
  text <- xml2::xml_attr(node, name)
  if (is.na(text) || !grepl("^[+-]?[0-9]+$", text)) {
    cli::cli_abort("Invalid CIFTI integer attribute: {name}")
  }
  .cifti_axes_integer(.cifti_axes_number(text, name), name, lower)
}

.cifti_axes_numbers <- function(text, count, field, integer = FALSE) {
  if (!is.character(text) || length(text) != 1L || is.na(text)) {
    cli::cli_abort("Invalid CIFTI numeric field: {field}")
  }
  text <- trimws(text)
  tokens <- if (nzchar(text)) strsplit(text, "[[:space:],]+")[[1]] else character()
  if (length(tokens) != count || (integer && any(!grepl("^[+-]?[0-9]+$", tokens)))) {
    cli::cli_abort("Invalid CIFTI numeric field or count: {field}")
  }
  values <- suppressWarnings(as.double(tokens))
  if (any(!is.finite(values)) || (integer && any(values != trunc(values)))) {
    cli::cli_abort("Invalid CIFTI numeric field: {field}")
  }
  values
}

.cifti_axes_one <- function(node, path, what) {
  found <- xml2::xml_find_all(node, path)
  if (length(found) != 1L) cli::cli_abort("Expected exactly one CIFTI {what}.")
  found[[1]]
}

.cifti_axes_metadata <- function(node) {
  nodes <- xml2::xml_find_all(node, "./MetaData")
  if (length(nodes) > 1L) cli::cli_abort("Duplicate CIFTI MetaData elements.")
  if (!length(nodes)) return(stats::setNames(character(), character()))
  entries <- xml2::xml_find_all(nodes[[1]], "./MD")
  result <- vapply(entries, function(entry) {
    value <- .cifti_axes_one(entry, "./Value", "metadata Value")
    xml2::xml_text(value)
  }, character(1))
  names(result) <- vapply(entries, function(entry) {
    name <- .cifti_axes_one(entry, "./Name", "metadata Name")
    value <- xml2::xml_text(name)
    if (!nzchar(value)) cli::cli_abort("CIFTI metadata names must not be empty.")
    value
  }, character(1))
  if (anyDuplicated(names(result))) cli::cli_abort("Duplicate CIFTI metadata names.")
  result
}

.cifti_axes_measurements <- function(axis, count, kind) {
  if (length(xml2::xml_find_all(axis, "./BrainModel|./Volume|./Parcel|./Surface"))) {
    cli::cli_abort("Unexpected spatial mapping on the CIFTI measurement axis.")
  }
  if (kind == "series") {
    if (length(xml2::xml_find_all(axis, "./NamedMap"))) {
      cli::cli_abort("CIFTI series axes must not contain NamedMap elements.")
    }
    unit <- xml2::xml_attr(axis, "SeriesUnit")
    allowed <- c("SECOND", "HERTZ", "METER", "RADIAN")
    if (is.na(unit) || !unit %in% allowed) cli::cli_abort("Unsupported CIFTI series unit.")
    start <- .cifti_axes_number(xml2::xml_attr(axis, "SeriesStart"), "SeriesStart")
    step <- .cifti_axes_number(xml2::xml_attr(axis, "SeriesStep"), "SeriesStep")
    if (step == 0) cli::cli_abort("CIFTI SeriesStep must not be zero.")
    exponent <- .cifti_axes_attr_integer(axis, "SeriesExponent", -300)
    if (exponent > 300) cli::cli_abort("CIFTI SeriesExponent is outside supported bounds.")
    points <- .cifti_axes_attr_integer(axis, "NumberOfSeriesPoints", 1)
    if (points != count) cli::cli_abort("CIFTI NumberOfSeriesPoints disagrees with its matrix dimension.")
    # CIFTI stores timing as raw start/step plus a decimal exponent; callers
    # that need scaled seconds or hertz apply `10 ^ exponent` explicitly.
    return(list(type = "series", names = character(),
      start = start, step = step, unit = unit, exponent = exponent))
  }
  named <- xml2::xml_find_all(axis, "./NamedMap")
  if (length(named) != count) cli::cli_abort("CIFTI NamedMap count disagrees with its matrix dimension.")
  names <- vapply(named, function(map) xml2::xml_text(
    .cifti_axes_one(map, "./MapName", "MapName")
  ), character(1))
  map_metadata <- lapply(named, .cifti_axes_metadata)
  if (kind == "scalar" && length(xml2::xml_find_all(axis, "./NamedMap/LabelTable"))) {
    cli::cli_abort("CIFTI scalar maps cannot carry label tables.")
  }
  result <- list(type = kind, names = unname(names), metadata = map_metadata)
  if (kind == "label") {
    result$label_tables <- lapply(named, function(map) {
      .cifti_axes_label_table(.cifti_axes_one(map, "./LabelTable", "LabelTable"))
    })
  }
  result
}

.cifti_axes_label_table <- function(node) {
  labels <- xml2::xml_find_all(node, "./Label")
  values <- lapply(c("Key", "Red", "Green", "Blue", "Alpha"), function(field) {
    vapply(labels, function(label) {
      text <- xml2::xml_attr(label, field)
      if (field == "Key") {
        .cifti_axes_attr_integer(label, field)
      } else {
        .cifti_axes_number(text, field)
      }
    }, numeric(1))
  })
  names(values) <- c("key", "red", "green", "blue", "alpha")
  table <- as.data.frame(values, stringsAsFactors = FALSE)
  table$name <- xml2::xml_text(labels)
  rgba <- as.matrix(table[c("red", "green", "blue", "alpha")])
  if (anyDuplicated(table$key) || any(rgba < 0 | rgba > 1)) {
    cli::cli_abort("Invalid CIFTI label keys or RGBA values.")
  }
  table[c("key", "name", "red", "green", "blue", "alpha")]
}

.cifti_axes_brain_models <- function(axis, count) {
  if (length(xml2::xml_find_all(axis, "./NamedMap|./Parcel|./Surface"))) {
    cli::cli_abort("Unexpected mapping on the CIFTI brain-model axis.")
  }
  models <- xml2::xml_find_all(axis, "./BrainModel")
  if (!length(models)) cli::cli_abort("CIFTI brain-model axis is empty.")
  parsed <- lapply(models, .cifti_axes_brain_model)
  keys <- vapply(parsed, function(model) paste(model$type, model$structure), character(1))
  if (anyDuplicated(keys)) cli::cli_abort("Duplicate CIFTI brain structures of one type.")
  offsets <- vapply(parsed, `[[`, numeric(1), "offset")
  sizes <- vapply(parsed, `[[`, numeric(1), "count")
  ordering <- order(offsets)
  expected <- c(0, utils::head(cumsum(sizes[ordering]), -1L))
  if (!identical(unname(offsets[ordering]), unname(expected)) || sum(sizes) != count) {
    cli::cli_abort("CIFTI brain-model ranges must cover the axis without gaps or overlap.")
  }
  parsed <- parsed[ordering]
  offsets <- offsets[ordering]
  sizes <- sizes[ordering]
  volume <- .cifti_axes_volume(axis)
  voxel_models <- vapply(parsed, function(model) identical(model$type, "voxels"), logical(1))
  if (any(voxel_models) && is.null(volume)) {
    cli::cli_abort("CIFTI voxel brain models require volume geometry.")
  }
  if (any(voxel_models)) {
    all_voxels <- do.call(rbind, lapply(parsed[voxel_models], `[[`, "indices"))
    if (anyDuplicated(all_voxels, MARGIN = 1L)) {
      cli::cli_abort("Duplicate CIFTI voxel indices in the brain-model mapping.")
    }
    for (model in parsed[voxel_models]) {
      if (any(sweep(model$indices, 2L, volume$dimensions, `>=`))) {
        cli::cli_abort("CIFTI voxel indices are outside the declared volume dimensions.")
      }
    }
  }
  structures <- data.frame(
    structure = vapply(parsed, `[[`, character(1), "structure"),
    type = vapply(parsed, `[[`, character(1), "type"),
    offset = offsets,
    count = sizes,
    stringsAsFactors = FALSE
  )
  list(type = "brain_models", structures = structures, models = parsed, volume = volume)
}

.cifti_axes_brain_model <- function(node) {
  type <- xml2::xml_attr(node, "ModelType")
  type <- unname(c(CIFTI_MODEL_TYPE_SURFACE = "surface", CIFTI_MODEL_TYPE_VOXELS = "voxels")[type])
  structure <- xml2::xml_attr(node, "BrainStructure")
  if (is.na(type) || is.na(structure) || !grepl("^CIFTI_STRUCTURE_[A-Z_]+$", structure)) {
    cli::cli_abort("Invalid CIFTI brain-model type or structure.")
  }
  count <- .cifti_axes_attr_integer(node, "IndexCount", 1)
  offset <- .cifti_axes_attr_integer(node, "IndexOffset", 0)
  if (type == "surface") {
    total <- .cifti_axes_attr_integer(node, "SurfaceNumberOfVertices", 1)
    if (length(xml2::xml_find_all(node, "./VoxelIndicesIJK"))) {
      cli::cli_abort("CIFTI surface models must not contain VoxelIndicesIJK.")
    }
    indices <- .cifti_axes_numbers(xml2::xml_text(
      .cifti_axes_one(node, "./VertexIndices", "VertexIndices")
    ), count, "VertexIndices", integer = TRUE)
    if (any(indices < 0 | indices >= total) || anyDuplicated(indices)) {
      cli::cli_abort("Invalid or duplicate CIFTI surface vertex indices.")
    }
  } else {
    total <- NULL
    if (length(xml2::xml_find_all(node, "./VertexIndices"))) {
      cli::cli_abort("CIFTI voxel models must not contain VertexIndices.")
    }
    indices <- matrix(.cifti_axes_numbers(xml2::xml_text(
      .cifti_axes_one(node, "./VoxelIndicesIJK", "VoxelIndicesIJK")
    ), count * 3L, "VoxelIndicesIJK", integer = TRUE), ncol = 3L, byrow = TRUE)
    if (any(indices < 0)) {
      cli::cli_abort("Invalid negative CIFTI voxel index.")
    }
  }
  list(type = type, structure = structure, offset = offset, count = count,
    indices = indices, surface_total = total)
}

.cifti_axes_volume <- function(axis) {
  nodes <- xml2::xml_find_all(axis, "./Volume")
  if (!length(nodes)) return(NULL)
  if (length(nodes) != 1L) cli::cli_abort("Expected at most one CIFTI Volume element.")
  dimensions <- .cifti_axes_numbers(xml2::xml_attr(nodes[[1]], "VolumeDimensions"),
    3L, "VolumeDimensions", integer = TRUE)
  if (any(dimensions < 1 | dimensions > .Machine$integer.max)) {
    cli::cli_abort("Invalid CIFTI volume dimensions.")
  }
  transform <- .cifti_axes_one(nodes[[1]],
    "./TransformationMatrixVoxelIndicesIJKtoXYZ", "volume transformation")
  exponent <- .cifti_axes_attr_integer(transform, "MeterExponent", -300)
  if (exponent > 300) cli::cli_abort("CIFTI MeterExponent is outside supported bounds.")
  affine <- matrix(.cifti_axes_numbers(xml2::xml_text(transform), 16L,
    "TransformationMatrixVoxelIndicesIJKtoXYZ"), nrow = 4L, byrow = TRUE)
  if (!identical(unname(affine[4, ]), c(0, 0, 0, 1)) ||
      abs(det(affine[1:3, 1:3])) == 0) {
    cli::cli_abort("Invalid CIFTI voxel-to-world affine.")
  }
  list(dimensions = dimensions, affine = affine, meter_exponent = exponent)
}
