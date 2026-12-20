# Edge-Preserving Guided Filter for Volumetric Images

This function applies a guided filter to a volumetric image (3D brain
MRI data) to perform edge-preserving smoothing. The guided filter
smooths the image while preserving edges, providing a balance between
noise reduction and structural preservation.

## Usage

``` r
guided_filter(vol, radius = 4, epsilon = 0.7^2, mask = NULL)
```

## Arguments

- vol:

  A
  [`NeuroVol`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroVol-class.md)
  object representing the image volume to be filtered.

- radius:

  An integer specifying the spatial radius of the filter. Default is 4.

- epsilon:

  A numeric value specifying the regularization parameter. It controls
  the degree of smoothing and edge preservation. Default is 0.49
  (0.7^2).

- mask:

  Optional
  [`NeuroVol`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroVol-class.md)
  in the same space as `vol` (same dimensions and affine). Non-zero
  voxels are filtered; the others are neither read nor filtered and are
  0 in the result. If `NULL` (the default) every voxel is filtered, and
  voxels whose value is 0 are treated as data.

## Value

A
[`NeuroVol`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroVol-class.md)
object representing the filtered image.

## Details

The guided filter operates by computing local linear models between the
guidance image (which is the same as the input image in this
implementation) and the output. The 'radius' parameter determines the
size of the local neighborhood, while 'epsilon' controls the smoothness
of the filter.

This is Algorithm 1 of He, Sun and Tang (2013) with the image as its own
guide. Each box mean is taken over the voxels of the \\(2r+1)^3\\ box
that lie inside the image and inside `mask`, so a constant region is
returned unchanged up to the volume faces and the mask edge. To keep a
zero background (for example around a skull-stripped brain) from
entering the local models of the voxels next to it, pass the brain as
`mask`. Non-finite values in the filtered region spread to every voxel
within `2 * radius` of them.

## References

He, K., Sun, J., & Tang, X. (2013). Guided Image Filtering. IEEE
Transactions on Pattern Analysis and Machine Intelligence, 35(6),
1397-1409.

## See also

[`gaussian_blur`](https://bbuchsbaum.github.io/neuroim2/reference/gaussian_blur.md),
[`bilateral_filter`](https://bbuchsbaum.github.io/neuroim2/reference/bilateral_filter.md),
[`NeuroVol-class`](https://bbuchsbaum.github.io/neuroim2/reference/NeuroVol-class.md)

## Examples

``` r
# Load an example brain volume
brain_vol <- read_vol(system.file("extdata", "global_mask_v4.nii", package = "neuroim2"))

# Apply guided filtering to the brain volume
# \donttest{
filtered_vol <- guided_filter(brain_vol, radius = 4, epsilon = 0.49)

# Visualize a slice of the original and filtered volumes
oldpar <- par(mfrow = c(1, 2))
image(brain_vol[,,12], main = "Original")
image(filtered_vol[,,12], main = "Filtered")

par(oldpar)
# }
```
