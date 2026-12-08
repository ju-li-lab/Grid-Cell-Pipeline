"""Side-by-side EPIs with the outline of a reference drawn on every panel.

Shows whether unwarping moved the EPI onto the anatomy: each column is one
image, each row one slice, and the yellow/red contours come from the
reference, so an edge that sits on the contour in one column and off it in
another has moved.

usage:
  python3 tools/unwarp_figure.py OUT.png REFERENCE IMAGE [IMAGE ...]
         [--labels "a;b;c"] [--vols 60] [--axial 9,14] [--sagittal 44]

  REFERENCE  where the contours come from, shown as the last column. Any
             image on the same grid, e.g. the reverse-PE scan as SCOPE
             corrected it (fmap/scope_task-<label>/scope_reverse_vol1.nii).
  IMAGE      the EPIs to compare, e.g. the raw BOLD and the unwarped u*_bold.
             A 4D file is averaged over its first --vols volumes; file,N
             picks volume N instead (counted from 1, as SPM does).

All images must be on the same voxel grid as the reference (no resampling
here), which is true for a run's raw and unwarped series and for the
topup/SCOPE outputs. The correlation of each image with the reference inside
the brain is printed too.

Every image is first turned to RAS order (no resampling, only flips and axis
swaps), so axial is axial whatever order the scanner stored the slices in.
Slice numbers therefore count from 0 at the bottom (--axial) and at the
subject's left (--sagittal), which can differ from the numbers in a viewer.

Needs numpy, scipy, nibabel and matplotlib (pip install nibabel matplotlib scipy).
"""
import argparse
import os
import numpy as np
import nibabel as nib
from scipy.ndimage import binary_erosion, gaussian_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def load(spec, nvols):
    """3D array, reoriented to RAS so every dataset is shown the same way."""
    path, _, vol = spec.partition(',')
    img = nib.as_closest_canonical(nib.load(os.path.expanduser(path)))
    if len(img.shape) == 3:
        return np.nan_to_num(np.asarray(img.dataobj, dtype=np.float32)), img.header.get_zooms()[:3]
    if vol:
        data = img.dataobj[..., int(vol) - 1]
    else:
        data = img.dataobj[..., :nvols]
    data = np.asarray(data, dtype=np.float32)
    data = data.mean(-1) if data.ndim == 4 else data
    return np.nan_to_num(data), img.header.get_zooms()[:3]


p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
p.add_argument('out')
p.add_argument('reference')
p.add_argument('images', nargs='+')
p.add_argument('--labels', help='column titles, separated by ;  (default: file names)')
p.add_argument('--vols', type=int, default=60, help='volumes averaged from a 4D file (default 60)')
p.add_argument('--axial', help='axial slices, comma-separated, 0 = bottom (default: 30%% and 47%% up)')
p.add_argument('--sagittal', type=int, help='sagittal slice, 0 = subject\'s left (default: 40%% across)')
a = p.parse_args()

ref, vox = load(a.reference, a.vols)
imgs = [load(s, a.vols)[0] for s in a.images]
for s, im in zip(a.images, imgs):
    if im.shape != ref.shape:
        raise SystemExit(f'{s} is {im.shape}, the reference is {ref.shape}: not the same grid')

names = a.labels.split(';') if a.labels else [os.path.basename(s) for s in a.images + [a.reference]]
if len(names) == len(imgs):
    names.append('reference')

brain = ref > 0.15 * np.percentile(ref, 99.5)
inner = binary_erosion(brain, iterations=2)
for n, im in zip(names, imgs):
    r = np.corrcoef(im[brain], ref[brain])[0, 1]
    ri = np.corrcoef(im[inner], ref[inner])[0, 1]
    print(f'{n.replace(chr(10), " "):<45s} r with reference: brain {r:.3f}   eroded {ri:.3f}')

nx, ny, nz = ref.shape
axial = [int(k) for k in a.axial.split(',')] if a.axial else [round(0.30 * nz), round(0.47 * nz)]
sag = a.sagittal if a.sagittal is not None else round(0.40 * nx)
views = [(f'axial slice {k}', lambda v, k=k: np.rot90(v[:, :, k]), vox[1] / vox[0]) for k in axial]
views.append((f'sagittal slice {sag}', lambda v: np.rot90(v[sag, :, :]), vox[2] / vox[1]))

cols = list(zip(names, imgs + [ref]))
contour = gaussian_filter(ref, 0.7)
contour = contour / np.percentile(contour[brain], 99)
fig, ax = plt.subplots(len(views), len(cols), figsize=(3.1 * len(cols), 3.3 * len(views)), squeeze=False)
for r, (vname, cut, aspect) in enumerate(views):
    for c, (cname, im) in enumerate(cols):
        x = ax[r, c]
        x.imshow(cut(im), cmap='gray', vmin=0, vmax=np.percentile(im[brain], 99.5),
                 aspect=aspect, interpolation='nearest')
        x.contour(cut(contour), levels=[0.35, 0.8], colors=['#f6c142', '#ff5f5f'], linewidths=0.6)
        x.set_xticks([])
        x.set_yticks([])
        if r == 0:
            x.set_title(cname, fontsize=9)
        if c == 0:
            x.set_ylabel(vname, fontsize=9)
fig.suptitle('Contours come from the reference (last column). Anterior is up in the axial views, '
             'right in the sagittal view; the subject\'s left is on the left.', fontsize=9)
fig.savefig(a.out, dpi=110, bbox_inches='tight')
print('wrote', a.out)
