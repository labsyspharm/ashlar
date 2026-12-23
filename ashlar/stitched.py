"""Align new tiles to a single channel of a previously rendered mosaic.

Adapted from Yu-An Chen's ashlar/rc/align_to_stitched.py (orion branch).
https://github.com/Yu-AnChen/ashlar/blob/1a36f981532cfdc712f0051fc41c9e9610e8829a/ashlar/rc/align_to_stitched.py
Use ASHLAR's translation registration and a fresh reference crop per tile.
"""

from contextlib import ExitStack, contextmanager
from types import SimpleNamespace
import xml.etree.ElementTree as ET

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree
import tifffile
import zarr

from . import reg, thumbnail, utils
from .assembly import AssemblyError


def _pixel_size(tiff):
    """Read pixel size in microns from OME metadata or TIFF resolution."""
    if tiff.ome_metadata:
        pixels = ET.fromstring(tiff.ome_metadata).find('.//{*}Pixels')
        if pixels is not None and 'PhysicalSizeX' in pixels.attrib:
            sizes = []
            for key in ('PhysicalSizeX', 'PhysicalSizeY'):
                unit = pixels.get(key + 'Unit', 'µm')
                factor = {'µm': 1, 'um': 1, 'nm': 0.001, 'mm': 1000}.get(unit)
                if factor is None or key not in pixels.attrib:
                    raise AssemblyError("Invalid reference pixel size metadata")
                sizes.append(float(pixels.get(key)) * factor)
            return sizes
    tags = tiff.pages[0].tags
    if 'ResolutionUnit' in tags:
        unit = {2: 25400, 3: 10000}.get(tags['ResolutionUnit'].value)
        if unit:
            sizes = []
            for key in ('XResolution', 'YResolution'):
                num, den = tags[key].value
                if not num or not den:
                    raise AssemblyError("Invalid TIFF resolution")
                sizes.append(unit * den / num)
            return sizes
    return None


@contextmanager
def open_reference(path, channel, flips, record=None):
    """Keep the level-0 Zarr store open only for registration and rendering."""
    with ExitStack() as stack:
        try:
            tiff = stack.enter_context(tifffile.TiffFile(path))
            series = tiff.series[0]
            if series.axes not in ('YX', 'CYX'):
                raise AssemblyError("Expected a YX or CYX reference mosaic")
            channels = 1 if series.axes == 'YX' else series.shape[0]
            if not 0 <= channel < channels:
                raise AssemblyError(f"Invalid reference channel {channel}")
            if record:
                geometry = record.cycles[0]['geometry']
                if (series.shape[-2:] != record.shape or
                        series.dtype.name != geometry['dtype']):
                    raise AssemblyError("Reference does not match assembly")
            store = series.aszarr(level=0)
            stack.callback(store.close)
            image = zarr.open(store, mode='r')
            ref = StitchedReference(image, channel, flips, _pixel_size(tiff))
        except (OSError, ValueError, LookupError, ET.ParseError) as e:
            raise AssemblyError(f"Cannot read reference mosaic {path}: {e}") from e
        yield ref


class StitchedReference:
    """Read bounded windows in the original, pre-output-flip coordinates."""

    def __init__(self, image, channel, flips, pixel_size):
        self.image = image
        self.channel = channel
        self.flips = flips
        self.pixel_size = pixel_size
        self.mosaic_shape = image.shape[-2:]

    def crop(self, position, size):
        start = np.rint(position).astype(int)
        stop = start + size
        lo = np.maximum(0, start)
        hi = np.minimum(self.mosaic_shape, stop)
        if np.any(hi <= lo):
            return np.zeros(size, self.image.dtype)
        index = () if self.image.ndim == 2 else (self.channel,)
        for a, b, n, flip in zip(lo, hi, self.mosaic_shape, self.flips):
            index += (slice(n-b, n-a) if flip else slice(a, b),)
        tile = np.asarray(self.image[index])
        for axis, flip in enumerate(self.flips):
            if flip:
                tile = np.flip(tile, axis)
        if np.any(lo != start) or np.any(hi != stop):
            tile = np.pad(tile, np.column_stack((lo - start, stop - hi)))
        return tile

    def prepare(self, moving, record):
        """Sample the mosaic on the nominal grid for thumbnail correlation."""
        meta = moving.metadata
        if self.pixel_size is not None and not np.allclose(
            self.pixel_size, meta.pixel_size, rtol=1e-4, atol=0
        ):
            raise AssemblyError("Reference and moving pixel size must match")
        if record:
            cycle = record.cycles[0]
            geom = cycle['geometry']
            if (list(meta.size) != geom['tile_size'] or
                    meta.pixel_size != geom['pixel_size'] or
                    np.dtype(meta.pixel_dtype).name != geom['dtype']):
                raise AssemblyError(
                    "Tile size, pixel size and dtype must match cycle 0"
                )
            stage = np.asarray(geom['stage_positions'])
            self.anchors = np.asarray(cycle['positions'])
            self.tree = cKDTree(stage)
        else:
            # A standalone TIFF has no original stage coordinates.
            stage = meta.positions - meta.origin
            self.anchors = stage
            self.tree = None
        self.metadata = SimpleNamespace(
            positions=stage, origin=stage.min(axis=0), size=meta.size,
            num_images=len(stage)
        )
        self.thumbnail_scale = thumbnail.calculate_scale(self)
        self.thumbnail = thumbnail.make_thumbnail(self, scale=self.thumbnail_scale)
        if not np.ptp(self.thumbnail):
            raise AssemblyError("Reference channel has no contrast")

    def read(self, series, c):
        return self.crop(self.anchors[series], self.metadata.size)


class StitchedLayerAligner(reg.LayerAligner):
    """Pair each moving field with the mosaic crop underneath it."""

    def __init__(self, reader, reference, **kwargs):
        super().__init__(
            reader, SimpleNamespace(reader=reference, channel=0), **kwargs
        )
        self.reference = reference
        self.mosaic_shape = reference.mosaic_shape

    def coarse_align(self):
        ref = self.reference
        if not np.ptp(self.reader.thumbnail):
            raise AssemblyError("Moving alignment channel has no contrast")
        self.cycle_offset = thumbnail.calculate_cycle_offset(
            ref, self.reader, scale=ref.thumbnail_scale
        )
        positions = self.metadata.positions + self.cycle_offset
        if ref.tree is not None:
            # Transfer local stitching corrections from the closest saved
            # stage position without loading the corresponding original tile.
            _, idx = ref.tree.query(positions)
            positions += ref.anchors[idx] - ref.metadata.positions[idx]
        self.corrected_nominal_positions = positions

    def register(self, t):
        pos = self.corrected_nominal_positions[t]
        origin = np.rint(pos)
        crop = self.reference.crop(origin, self.metadata.size)
        tile = self.reader.read(series=t, c=self.channel)
        if not np.ptp(crop) or not np.ptp(tile):
            return (0, 0), np.inf
        shift, error = utils.register(crop, tile, self.filter_sigma)
        return origin - pos + shift, error

    def _grid_drift(self, valid):
        """Estimate a smooth stage-spacing error in TIFF-only mode.

        Without the original geometry, even a small pitch error can move
        edge tiles beyond max_shift. Accept a linear trend only if it is
        overdetermined and *all* measured shifts agree within max_shift.
        Only the outlier test and unregistered tiles use this prediction.
        """
        zeros = np.zeros_like(self.shifts)
        if self.reference.tree is not None or valid.sum() < 4:
            return zeros
        stage = self.metadata.positions
        centered = stage - stage[valid].mean(axis=0)
        shifts = self.shifts[valid]
        delta = shifts - shifts.mean(axis=0)
        slope = np.linalg.lstsq(centered[valid], delta, rcond=None)[0]
        trend = centered @ slope
        errors = np.linalg.norm(delta - trend[valid], axis=1)
        return trend if np.all(errors <= self.max_shift_pixels) else zeros

    def calculate_positions(self):
        # Zero shift is valid against a re-cut mosaic. Keep local consensus
        # for separated tissue pieces, and fill gaps from the nearest piece.
        valid = np.isfinite(self.errors) & np.isfinite(self.shifts).all(axis=1)
        if not valid.any():
            raise AssemblyError("No tiles registered to the reference mosaic")
        nominal = self.corrected_nominal_positions
        drift = self._grid_drift(valid)
        shifts = self.shifts - drift
        graph = nx.Graph()
        graph.add_nodes_from(np.flatnonzero(valid))
        tree = cKDTree(self.metadata.positions)
        for i, j in tree.query_pairs(self.metadata.size.max() + 1, p=1):
            if valid[i] and valid[j]:
                if np.linalg.norm(shifts[i] - shifts[j]) <= self.max_shift_pixels:
                    graph.add_edge(i, j)
        groups = [list(g) for g in nx.connected_components(graph) if len(g) > 1]
        if not groups:
            groups = [np.flatnonzero(valid)]
        model = np.zeros_like(self.shifts)
        trusted = np.zeros(len(valid), dtype=bool)
        for group in groups:
            model[group] = np.median(shifts[group], axis=0)
            trusted[group] = True
        if not trusted.all():
            _, nearest = cKDTree(nominal[trusted]).query(nominal[~trusted])
            model[~trusted] = model[trusted][nearest]
        model += drift
        residual = np.linalg.norm(self.shifts - model, axis=1)
        self.discard = ~valid | (residual > self.max_shift_pixels)
        if self.discard.all():
            raise AssemblyError(
                "No consistent shifts against the reference mosaic"
            )
        self.positions = nominal + np.where(
            self.discard[:, None], model, self.shifts
        )
        self.centers = self.positions + self.metadata.size / 2
