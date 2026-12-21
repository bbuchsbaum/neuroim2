#' Composite a statistical map on a structural background
#'
#' Draws a grid of slices through a structural background (e.g. a T1) with a
#' thresholded statistical map on top, in the style of a journal figure: black
#' tiles cropped to the head, world-coordinate slice labels, L/R markers, and a
#' compact colorbar that marks the threshold.
#'
#' @param bgvol Background 3D volume.
#' @param overlay Overlay 3D volume on the same NeuroSpace grid as `bgvol`.
#' @param zlevels Slices to plot, as indices along `along` (\code{unit =
#'   "index"}, the default) or world coordinates in mm (\code{unit = "mm"}).
#'   \code{NULL} (default) chooses \code{n_slices} slices spread over the
#'   extent of the supra-threshold overlay.
#' @param along Native voxel-grid axis for slicing. Display orientation and
#'   anatomical plane labels are inferred from the image affine.
#' @param bg_cmap Background palette (e.g., "grays").
#' @param ov_cmap Overlay palette. \code{NULL} (default) chooses automatically:
#'   for signed data the host's diverging ramp,
#'   \code{getOption("neuro.palette.diverging")}, when it is set, else the
#'   two-sided \code{"cold_hot"} map; \code{"hot"} otherwise. Any name accepted
#'   by [resolve_cmap()] or a vector of colours; a short vector is taken as
#'   the anchors of a ramp and interpolated. With a threshold the ramp starts
#'   30\% of the way along each arm, skipping the palette's neutral start,
#'   except for a two-sided ramp of 5, 7, ... anchors around a neutral middle
#'   (such as a host ramp), which starts at the first anchor past the middle.
#' @param bg_range,ov_range Background/overlay scaling. Either a mode string,
#'   \code{"robust"} or \code{"data"}, or an explicit numeric \code{c(lo, hi)}
#'   to pin the scale (e.g. \code{ov_range = c(-6, 6)}) for consistent
#'   colouring across figures and subjects. The robust background window is
#'   computed over head voxels only; the robust overlay scale is computed once
#'   from the whole overlay volume (supra-threshold values when a threshold is
#'   set) and rounded to two significant digits, so a given map always gets
#'   the same scale whichever slices are shown.
#' @param probs Quantiles for robust scaling.
#' @param ov_thresh Numeric threshold; values with |v| < thresh are not drawn.
#' @param ov_alpha Global opacity of the overlay (0..1).
#' @param ov_alpha_mode One of \code{"binary"} (default: every supra-threshold
#'   voxel fully opaque), \code{"proportional"}, \code{"ramp"}, or
#'   \code{"soft"} (opacity rises nonlinearly with magnitude; the curve
#'   \code{alpha = floor + (1 - floor) * t^gamma} self-tunes \code{gamma} from
#'   the data). In the graded modes every voxel that passes a threshold keeps at
#'   least 60\% opacity, and the colorbar is faded with the same curve so it
#'   matches the picture.
#' @param alpha_gamma Optional exponent for \code{ov_alpha_mode = "soft"}.
#'   \code{NULL} (default) auto-tunes it from the data.
#' @param alpha_knee,alpha_cap Optional lower (non-negative) and upper
#'   (positive) magnitude anchors of the soft opacity curve, independent of the
#'   colour limits. \code{NULL} uses the threshold (or median magnitude) and
#'   the colour-scale cap. Fix both and \code{alpha_gamma} to reproduce one
#'   opacity mapping across figures; see \code{\link{soft_alpha_params}}.
#' @param alpha_floor Minimum soft opacity (0--1) above the knee, before
#'   \code{ov_alpha}; values below \code{ov_thresh} stay transparent.
#'   \code{NULL} (default) uses 0.6 when a threshold is set, otherwise 0.
#' @param alpha_mid,gamma_min,gamma_max Auto-gamma policy passed to
#'   \code{\link{soft_alpha_params}} (0.2 at the median supra-knee magnitude,
#'   gamma clamped to [1.5, 5]).
#' @param ov_symmetric Logical or \code{NULL}. \code{NULL} (default) uses
#'   symmetric limits around zero when the overlay has both signs, or only
#'   negative values (which then take the cold arm of the two-sided palette).
#' @param ov_cap Optional numeric; the magnitude at the upper end of the
#'   colour/opacity scale. Defaults to the data-driven limit.
#' @param ncol Number of columns. \code{NULL} (default) picks the layout that
#'   best fills the canvas.
#' @param title,subtitle,caption Optional figure labels, left-aligned with the
#'   tiles.
#' @param draw Logical; if \code{TRUE}, also print the figure immediately (and
#'   return it invisibly). By default the figure is returned visibly, like a
#'   ggplot, so it prints at the console or in a knitr chunk.
#' @param style Visual style: \code{"light"} (white card), \code{"report"}
#'   (warm off-white card with the key strip on), or \code{"dark"} (black
#'   card). Tiles are black in every style.
#' @param enhance Display-only enhancement of the (unsmoothed) statistical
#'   \code{overlay}. \code{FALSE} (default) leaves it untouched; \code{TRUE}
#'   applies \code{\link{enhance_stat_map}} with defaults; a named \code{list}
#'   is forwarded as arguments to \code{enhance_stat_map()}.
#' @param assemble Logical; if \code{TRUE} (default), return one assembled
#'   \pkg{patchwork} figure. If \code{FALSE}, return the list of per-slice
#'   ggplots. The assembled figure needs the suggested \pkg{patchwork}
#'   package; the list does not.
#' @param colorbar Logical; draw the colorbar (default \code{TRUE}).
#' @param cbar_title Character; the quantity label drawn above the colorbar.
#'   Defaults to \code{"value"}; set it to the statistic actually shown (e.g.
#'   \code{"t"}, \code{"Semipartial r"}).
#' @param legend Logical or \code{NULL}; add a one-line key under the tiles
#'   (plane, neurological convention, and what the threshold shows).
#'   \code{NULL} (default) shows it for \code{style = "report"} only.
#' @param crop Logical; crop every panel to the head bounding box (shared
#'   across slices, and always containing every supra-threshold voxel).
#' @param interpolate Logical; smooth the background raster (default
#'   \code{TRUE}). The overlay itself is always drawn with crisp voxels.
#' @param unit \code{"index"} or \code{"mm"}: how \code{zlevels} is interpreted.
#'   Panels are always labelled in world coordinates (mm).
#' @param annotate Logical or \code{NULL}; draw L/R orientation letters on the
#'   first panel. \code{NULL} (default) draws them unless the key is shown,
#'   since the key already states the convention ("neurological view (L =
#'   left)") and the letters would sit on the anatomy.
#' @param n_slices Number of slices chosen when \code{zlevels} is \code{NULL}.
#' @param canvas Optional \code{c(width, height)} in inches to freeze the
#'   layout for one size. By default (\code{NULL}) the layout is re-fitted to
#'   whatever device the figure is drawn on, including \code{ggsave()}.
#' @param label_size Size of the in-tile text, in ggplot2 text units (mm):
#'   the slice label is drawn at this size and the orientation letters 10\%
#'   larger. Theme settings do not reach this text, so use this argument to
#'   scale it with the figure. Default \code{3.1}.
#'
#' @return A figure (class \code{neuro_fig}, a \pkg{patchwork} whose
#'   layout is re-fitted to the device it is drawn on) when
#'   \code{assemble = TRUE} or a list of
#'   ggplots (\code{assemble = FALSE}); invisibly when \code{draw = TRUE}.
#'
#' @details
#' \strong{Signed maps.} For overlays with both signs (t/z/contrast maps), the
#' default palette is two-sided and the limits symmetric, so negative values
#' are as visible as positive ones. With a threshold, the colour ramp starts at
#' a saturated colour at \eqn{\pm}threshold and brightens toward the cap. The
#' colorbar ticks the threshold and cap; the sub-threshold interval, where no
#' voxel is drawn, is shown as a short empty gap between the two arms, and an
#' arm with no supra-threshold voxels is left off the bar. When the data
#' exceed the cap, the end tick reads \eqn{\ge} cap.
#'
#' \strong{Soft opacity.} In \code{ov_alpha_mode = "soft"} the resolved
#' curve is recorded in \code{attr(result, "soft_alpha")} for either return
#' form; pass it back through \code{alpha_knee}, \code{alpha_cap},
#' \code{alpha_gamma} and \code{alpha_floor} to reuse it.
#'
#' \strong{Saving.} The figure's layout is fitted to the device it is drawn
#' on: \code{p <- plot_overlay(...); ggsave("fig.png", p, width = 6, height =
#' 9)} re-arranges the tiles for a 6 x 9 in page, and additions such as
#' \code{p + patchwork::plot_annotation(title = "...")} are kept. Pass
#' \code{canvas} only to freeze the layout for one size.
#'
#' @examples
#' \donttest{
#' bg <- read_vol(system.file("extdata", "mni_downsampled.nii.gz", package = "neuroim2"))
#' stat <- bg
#' stat[] <- rnorm(length(stat)) * (bg[] > stats::quantile(bg[], 0.6))
#' # The assembled figure needs the suggested patchwork package
#' if (requireNamespace("patchwork", quietly = TRUE)) {
#'   p <- plot_overlay(bg, stat, ov_thresh = 1.5, cbar_title = "z")
#'   tf <- tempfile(fileext = ".png")
#'   ggplot2::ggsave(tf, p, width = 7, height = 5)
#' }
#' # Without patchwork, ask for the slices as a list of ggplot panels
#' panels <- plot_overlay(bg, stat, ov_thresh = 1.5, assemble = FALSE)
#' }
#' @family plot_neuro
#' @export
plot_overlay <- function(
  bgvol, overlay, zlevels = NULL, along = 3L,
  bg_cmap = "grays", ov_cmap = NULL,
  bg_range = c("robust","data"), ov_range = c("robust","data"),
  probs = c(.02,.98), ov_thresh = 0, ov_alpha = 1,
  ov_alpha_mode = c("binary", "proportional", "ramp", "soft"), ov_symmetric = NULL,
  alpha_gamma = NULL,
  ov_cap = NULL, ncol = NULL, title = NULL, subtitle = NULL, caption = NULL,
  draw = FALSE, style = c("light", "dark", "report"), enhance = FALSE,
  assemble = TRUE, colorbar = TRUE, legend = NULL,
  crop = TRUE, interpolate = TRUE, cbar_title = "value",
  unit = c("index", "mm"), annotate = NULL, n_slices = 12L, canvas = NULL,
  alpha_knee = NULL, alpha_cap = NULL, alpha_floor = NULL,
  alpha_mid = 0.2, gamma_min = 1.5, gamma_max = 5, label_size = 3.1
) {
  unit_missing <- missing(unit)
  assert_same_neuro_grid(bgvol, overlay = overlay)
  cbar_title <- validate_cbar_title(cbar_title)
  ov_alpha_mode <- match_choice(ov_alpha_mode, c("binary", "proportional", "ramp", "soft"),
                                "ov_alpha_mode")
  style <- match_choice(style, c("light", "dark", "report"))
  unit <- match_choice(unit, c("index", "mm"), "unit")
  tokens <- neuro_style_tokens(style)
  label_size <- check_label_size(label_size)

  is_report   <- identical(style, "report")
  show_legend <- if (is.null(legend)) is_report else isTRUE(legend)
  do_crop     <- if (is.null(crop)) TRUE else isTRUE(crop)
  interp_bg   <- isTRUE(interpolate)
  show_orient <- if (is.null(annotate)) !show_legend else isTRUE(annotate)

  # Optional display-only enhancement of the (unsmoothed) statistical overlay.
  overlay <- apply_enhance_arg(overlay, enhance)
  ov_thresh <- check_overlay_args(ov_thresh, ov_alpha)
  check_count(n_slices, "n_slices")
  check_ncol(ncol)
  unit_hint(zlevels, unit_missing, bgvol)
  ov_all <- as.numeric(as.array(overlay))

  if (is.null(zlevels)) {
    support <- array(is.finite(ov_all) & ov_all != 0 & abs(ov_all) >= ov_thresh,
                     dim(overlay)[1:3])
    zlevels <- resolve_slice_levels(NULL, bgvol, along, n = n_slices,
                                    support = if (any(support)) support else NULL)
  } else {
    zlevels <- resolve_slice_levels(zlevels, bgvol, along, unit = unit)
  }
  panel_args <- validate_slice_panel_args(zlevels, along, dim(bgvol), 1L)
  zlevels <- panel_args$zlevels
  along <- panel_args$along

  bg_vals <- unlist(lapply(zlevels, function(z) as.numeric(volume_slice_matrix(bgvol, z, along = along))))
  bg_lim <- background_display_limits(bg_range, bg_vals, probs = probs)

  # One colour scale for the whole map (reproducible across slice choices).
  scale <- overlay_scale(ov_all, ov_range = ov_range, probs = probs,
                         thresh = ov_thresh, ov_cmap = ov_cmap,
                         ov_symmetric = ov_symmetric, ov_cap = ov_cap)
  cap <- max(abs(scale$lim))
  soft <- if (ov_alpha_mode == "soft") {
    soft_alpha_params(abs(ov_all), thresh = ov_thresh,
                      cap = if (is.null(alpha_cap)) cap else alpha_cap,
                      gamma = alpha_gamma, knee = alpha_knee,
                      alpha_floor = if (is.null(alpha_floor)) default_alpha_floor(ov_thresh) else alpha_floor,
                      alpha_mid = alpha_mid, gamma_min = gamma_min, gamma_max = gamma_max)
  }
  alpha_fun <- overlay_alpha_fun(ov_alpha_mode, ov_thresh, cap, soft = soft)

  # Shared head bounding box (so every panel is framed identically).
  crop_win <- if (isTRUE(do_crop)) {
    foreground_crop_window(bgvol, zlevels, along, extra = list(overlay),
                           extra_thresh = max(ov_thresh, 0))
  }

  first <- orient_volume_slice_for_raster(bgvol, zlevels[[1L]], along = along)
  plots <- lapply(seq_along(zlevels), function(k) {
    z <- zlevels[[k]]
    bg_oriented <- if (k == 1L) first else orient_volume_slice_for_raster(bgvol, z, along = along)
    g_ov <- overlay_slice_grob(overlay, z, along, scale, ov_thresh, alpha_fun,
                               alpha = ov_alpha)
    neuro_tile(
      bg_oriented, bg_lim = bg_lim, bg_cmap = bg_cmap, layers = list(g_ov),
      window = crop_win, label = slice_world_label(bgvol, z, along),
      orient = if (show_orient && k == 1L) orientation_letters(bg_oriented) else NULL,
      tokens = tokens, interpolate = interp_bg, label_size = label_size
    )
  })

  cbar <- if (isTRUE(colorbar)) {
    neuro_colorbar(scale$lim, scale$pal, thresh = ov_thresh,
                   diverging = scale$diverging, skip = scale$skip, tokens = tokens, title = cbar_title,
                   alpha_fun = if (ov_alpha_mode == "binary") NULL else alpha_fun,
                   alpha = ov_alpha, over_hi = scale$over_hi, over_lo = scale$over_lo,
                   show_lo = scale$shown_lo, show_hi = scale$shown_hi)
  }
  # The key strip is a patchwork element, so it is made inside build(): with
  # assemble = FALSE the figure is never built and patchwork is not needed.
  make_key <- function() if (isTRUE(show_legend)) {
    overlay_key(ov_thresh, scale$diverging, cbar_title, tokens, plane = first$plane)
  }
  # How much room the crop left above the anatomy, for the slice labels.
  fg_top <- attr(crop_win, "fg_top")
  label_room <- if (!is.null(fg_top)) {
    list(room = crop_win$ylim[2L] - fg_top, label_size = label_size)
  }
  build <- function(cv) neuro_assemble(plots, ncol = ncol, tile_aspect = tile_aspect_of(crop_win, first),
                        colorbar = cbar, key = make_key(), tokens = tokens,
                        title = title, subtitle = subtitle, caption = caption,
                        canvas = cv, label_room = label_room)
  # Record the resolved soft-alpha curve on either return form.
  attr(plots, "soft_alpha") <- soft
  neuro_finish(build, canvas, tokens, plots, draw = draw, assemble = assemble,
               title = title, subtitle = subtitle, caption = caption, style = style,
               fig_attrs = list(soft_alpha = soft),
               panel_names = vapply(zlevels, function(z) slice_world_label(bgvol, z, along), ""))
}
