"""Generate the small series and label reader fixtures from the scalar reference."""

import argparse
from pathlib import Path

import nibabel as nib
import numpy as np


def write_91k_series(path):
    # Synthetic dimensions for testing I/O. The vertex indices carry no atlas identity.
    ntime, ngray = 600, 91282
    left = nib.cifti2.BrainModelAxis.from_surface(np.arange(30000), 30000, name="CortexLeft")
    right = nib.cifti2.BrainModelAxis.from_surface(np.arange(ngray - 30000), ngray - 30000, name="CortexRight")
    values = np.empty((ntime, ngray), dtype=np.float32, order="F")
    for start in range(0, ngray, 1024):
        end = min(start + 1024, ngray)
        values[:, start:end] = 128 * np.arange(ntime)[:, None] + np.arange(start, end)[None, :] % 127
    axes = (nib.cifti2.SeriesAxis(0, 0.72, ntime), left + right)
    image = nib.Cifti2Image(values, nib.Cifti2Header.from_axes(axes))
    image.nifti_header.set_intent("ConnDenseSeries")
    nib.save(image, path)


def main():
    if nib.__version__ != "5.3.2":
        raise RuntimeError("These fixtures use nibabel==5.3.2")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--series-91k", type=Path, help="write only the large synthetic I/O probe")
    args = parser.parse_args()
    if args.series_91k:
        write_91k_series(args.series_91k)
        return
    directory = Path(__file__).resolve().parents[3] / "tests/testthat/fixtures/cifti"
    brain = nib.load(directory / "two-map.dscalar.nii").header.get_axis(1)

    def save(name, axes, values, intent):
        image = nib.Cifti2Image(values, header=nib.Cifti2Header.from_axes(axes))
        image.nifti_header.set_intent(intent)
        nib.save(image, directory / name)

    series = nib.cifti2.SeriesAxis(start=1.25, step=0.72, size=6)
    values = np.arange(42, dtype="<f4").reshape(6, 7)
    save("series.dtseries.nii", (series, brain), values, "ConnDenseSeries")
    save("reversed.dtseries.nii", (brain, series), values.T, "ConnDenseSeries")

    tables = [
        {0: ("background", (0, 0, 0, 0)), -3: ("left", (1, 0, 0, 1))},
        {0: ("unassigned", (0, 0, 0, 0)), 7: ("right", (0, 1, 0, 0.5))},
    ]
    labels = nib.cifti2.LabelAxis(["network", "parcel"], tables)
    keys = np.array([[0, -3, -3, 0, -3, 0, -3], [7, 0, 7, 0, 7, 7, 0]], dtype="<i2")
    save("labels.dlabel.nii", (labels, brain), keys, "ConnDenseLabel")


if __name__ == "__main__":
    main()
