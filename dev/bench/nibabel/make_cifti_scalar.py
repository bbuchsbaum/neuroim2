"""Generate the offline two-map scalar reference using NiBabel 5.3.2."""

import argparse
from pathlib import Path

import nibabel as nib
import numpy as np
from nibabel.cifti2 import BrainModelAxis, ScalarAxis


def write_reference(path):
    if nib.__version__ != "5.3.2":
        raise RuntimeError("Regenerate this fixture with nibabel==5.3.2")

    right = BrainModelAxis.from_surface([3, 0, 5], 6, name="CortexRight")
    left = BrainModelAxis.from_surface([4, 1], 6, name="CortexLeft")
    affine = np.array([[2, 0, 0, 10], [0, -3, 0, 20], [0, 0, 4, -30], [0, 0, 0, 1]])
    thalamus = BrainModelAxis(
        "ThalamusLeft", voxel=[[0, 0, 0], [1, 0, 1]], affine=affine, volume_shape=(2, 1, 2)
    )
    maps = ScalarAxis(["first & map", "second map"], [{"notes": "preserve me"}, {}])
    values = np.array(
        [[11, 12, 13, -100, 200, 21, 22], [31, 32, 33, 400, -500, 41, 42]], dtype="<f8"
    )
    header = nib.Cifti2Header.from_axes((maps, right + thalamus + left))
    image = nib.Cifti2Image(values, header=header)
    image.nifti_header.set_intent("ConnDenseScalar")
    image.nifti_header.extensions.append(nib.nifti1.Nifti1Extension(6, b"extra extension preserved"))
    path.parent.mkdir(parents=True, exist_ok=True)
    nib.save(image, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    write_reference(parser.parse_args().output)
