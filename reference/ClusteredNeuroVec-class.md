# ClusteredNeuroVec Class

A class representing a 4D neuroimaging dataset where voxels are grouped
into clusters. Each cluster has a single time-series that is shared by
all voxels within that cluster.

## Slots

- `cvol`:

  A
  [`ClusteredNeuroVol`](https://bbuchsbaum.github.io/neuroim2/reference/ClusteredNeuroVol-class.md)
  object defining cluster assignments

- `ts`:

  A numeric matrix of dimensions T x K (time points x clusters)

- `cl_map`:

  An integer vector giving, for each voxel, the column of `ts` that
  holds its cluster's series (0 for outside mask). Columns are the
  clusters in increasing id order, so this equals the cluster id only
  when the ids are exactly 1..K.

- `label`:

  A character string label for the object
