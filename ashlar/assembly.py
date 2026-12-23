"""Portable alignment state for the single-specimen ASHLAR workflow."""

from datetime import datetime, timezone
import json
import math
from pathlib import Path
import tempfile
import warnings

import numpy as np
from sklearn.linear_model import LinearRegression

from . import __version__


class AssemblyError(ValueError):
    pass


SETTING_TYPES = {
    'align_channel': int, 'output_channels': list,
    'flip_x': bool, 'flip_y': bool,
    'flip_mosaic_x': bool, 'flip_mosaic_y': bool,
    'maximum_shift': float, 'stitch_alpha': float, 'maximum_error': float,
    'filter_sigma': float, 'barrel_correction': float,
}


def validate_settings(settings):
    if not isinstance(settings, dict) or settings.keys() != SETTING_TYPES.keys():
        raise AssemblyError("Invalid assembly settings")
    for name, value in settings.items():
        if value is None and name in ('maximum_error', 'output_channels'):
            continue
        kind = SETTING_TYPES[name]
        if kind is float:
            valid = type(value) in (float, int) and math.isfinite(value)
        elif kind is list:
            valid = (isinstance(value, list) and value
                     and all(type(c) is int and c >= 0 for c in value))
        else:
            valid = type(value) is kind
        if not valid:
            raise AssemblyError(f"Invalid assembly setting: {name}")


def absolute_input(spec):
    """Keep the optional reader name and arguments around the absolute path."""
    parts = spec.split('|')
    index = 0 if len(parts) == 1 else 1
    parts[index] = str(Path(parts[index]).resolve())
    return '|'.join(parts)


def geometry(metadata):
    return {
        'tile_size': metadata.size.tolist(),
        'pixel_size': float(metadata.pixel_size),
        'dtype': np.dtype(metadata.pixel_dtype).name,
        'channels': int(metadata.num_channels),
        'stage_positions': metadata.positions.tolist(),
    }


def check_array(values, shape):
    array = np.asarray(values)
    if (array.shape != shape or array.dtype.kind not in 'iuf'
            or not np.isfinite(array).all()):
        raise AssemblyError(f"Expected a finite array of shape {shape}")


class Assembly:
    """Only persist data needed for rendering and subsequent LayerAligners."""

    def __init__(self, path, settings):
        validate_settings(settings)
        self.path = Path(path).resolve()
        self.settings = settings
        self.cycles = []
        self.runs = []
        self.model = None
        self.shape = None

    @classmethod
    def load(cls, path):
        try:
            with open(path, encoding='utf-8') as stream:
                data = json.load(stream)
            if data['schema'] != 'ashlar-assembly-v1':
                raise AssemblyError("Unsupported assembly schema")
            record = cls(path, data['settings'])
            record.shape = tuple(data['mosaic_shape'])
            record.cycles = data['cycles']
            record.runs = data['runs']
            record.model = data['reference_model']
            check_array(record.model['coef'], (2, 2))
            check_array(record.model['intercept'], (2,))
            if not isinstance(record.cycles, list) or not record.cycles:
                raise AssemblyError("Missing cycles")
            for cycle in record.cycles:
                stage = cycle['geometry']['stage_positions']
                n = len(stage)
                check_array(stage, (n, 2))
                check_array(cycle['positions'], (n, 2))
                if not isinstance(cycle['input'], str) or not n:
                    raise AssemblyError("Invalid cycle")
                for field in ('ffp', 'dfp'):
                    value = cycle[field]
                    if value is not None and not isinstance(value, str):
                        raise AssemblyError(f"Invalid {field} path")
            count = 0
            for run in record.runs:
                size = run['pyramid_tile_size']
                if size is not None and (
                    type(size) is not int or size <= 0 or size % 16
                ):
                    raise AssemblyError("Invalid pyramid tile size")
                if run['first_cycle'] != count or run['cycle_count'] <= 0:
                    raise AssemblyError("Invalid cycle numbering")
                count += run['cycle_count']
            if count != len(record.cycles):
                raise AssemblyError("Inconsistent cycle count")
            if record.runs[-1]['ashlar_version'] != __version__:
                warnings.warn(
                    "Assembly was written by a different ASHLAR version"
                )
            return record
        except (OSError, ValueError, TypeError, LookupError, OverflowError) as e:
            raise AssemblyError(f"Cannot load assembly {path}: {e}") from e

    def reference_output(self):
        """Locate the rendered cycle-0 alignment channel in the first run."""
        run = self.runs[0]
        path = run.get('output')
        if not isinstance(path, str) or not path:
            raise AssemblyError("Missing assembly output path")
        channel = self.settings['align_channel']
        channels = self.settings['output_channels']
        if channels is not None and channel not in channels:
            raise AssemblyError("Alignment channel was omitted from the first output")
        if run['pyramid_tile_size'] is None:
            return path.format(cycle=0, channel=channel), 0
        return path, channels.index(channel) if channels else channel

    def add(self, aligner, filepath, ffp, dfp):
        if not self.cycles:
            self.shape = aligner.mosaic_shape
            self.model = {
                'coef': aligner.lr.coef_.tolist(),
                'intercept': aligner.lr.intercept_.tolist(),
            }
        self.cycles.append({
            'input': absolute_input(filepath),
            'ffp': str(Path(ffp).resolve()) if ffp else None,
            'dfp': str(Path(dfp).resolve()) if dfp else None,
            'geometry': geometry(aligner.metadata),
            'positions': aligner.positions.tolist(),
        })

    def restore(self, aligner, index):
        cycle = self.cycles[index]
        if geometry(aligner.metadata) != cycle['geometry']:
            raise AssemblyError(f"Input geometry changed for cycle {index}")
        aligner.positions = np.asarray(cycle['positions'], dtype=float)
        if index == 0:
            if aligner.mosaic_shape != self.shape:
                raise AssemblyError("Inconsistent reference mosaic shape")
            # LayerAligner uses the reference regression to constrain shifts.
            aligner.lr = LinearRegression()
            aligner.lr.coef_ = np.asarray(self.model['coef'])
            aligner.lr.intercept_ = np.asarray(self.model['intercept'])
            aligner.lr.n_features_in_ = 2

    def save(self, output, start, tile_size):
        run = {
            'ashlar_version': __version__,
            'completed_utc': datetime.now(timezone.utc).isoformat(),
            'first_cycle': start,
            'cycle_count': len(self.cycles) - start,
            'output': str(Path(output).resolve()),
            'pyramid_tile_size': tile_size,
        }
        if start:
            path, channel = self.reference_output()
            run['stitched_reference'] = {'path': path, 'channel': channel}
        self.runs.append(run)
        data = {
            'schema': 'ashlar-assembly-v1',
            'settings': self.settings,
            'mosaic_shape': self.shape,
            'reference_model': self.model,
            'cycles': self.cycles,
            'runs': self.runs,
        }
        # Replace only after the writer and JSON serialization both succeed.
        stream = tempfile.NamedTemporaryFile(
            mode='w', encoding='utf-8', dir=self.path.parent, delete=False
        )
        temp = Path(stream.name)
        try:
            with stream:
                json.dump(data, stream, indent=2, allow_nan=False)
                stream.write('\n')
            temp.replace(self.path)
        finally:
            if temp.exists():
                temp.unlink()
