import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import tifffile

from ashlar import reg
from ashlar.stitched import StitchedReference, StitchedLayerAligner
from ashlar.scripts import ashlar


class AssemblyTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.job = self.root / 'assembly.json'
        self.series = self.root / 'cycle{cycle}_c{channel}.tif'
        self.inputs = []
        rng = np.random.default_rng(7)
        scene = rng.integers(1, 62000, (240, 240), dtype=np.uint16)
        for i in range(3):
            folder = self.root / str(i)
            folder.mkdir()
            for row in range(2):
                for col in range(2):
                    y, x = 96 * row + i, 96 * col + 2 * i
                    tile = scene[y:y+128, x:x+128]
                    tile = tile + rng.integers(0, 1024, tile.shape, dtype=np.uint16)
                    tifffile.imwrite(folder / f'{row}_{col}.tif', tile)
            self.inputs.append(
                f'filepattern|{folder}|pattern={{row}}_{{col}}.tif|overlap=0.25'
            )

    def cli(self, *args, status=0):
        output = io.StringIO()
        with contextlib.redirect_stdout(output), patch.object(
            ashlar, 'configure_warning_format'
        ):
            result = ashlar.main(['ashlar', *map(str, args), '--quiet'])
        self.assertEqual(result, status, output.getvalue())
        return output.getvalue()

    def save_first(self):
        self.cli(self.inputs[0], '-o', self.series, '--save-assembly', self.job,
                 '--flip-mosaic-y', '-m', 25)

    def test_incremental_matches_one_shot(self):
        baseline = self.root / 'full.ome.tif'
        replay = self.root / 'replay.ome.tif'
        self.cli(*self.inputs, '-o', baseline, '--flip-mosaic-y', '-m', 25)
        self.save_first()
        original = (self.root / 'cycle0_c0.tif').read_bytes()
        (self.root / '0').rename(self.root / 'reference-offline')
        with patch.object(reg.EdgeAligner, 'run', side_effect=AssertionError):
            self.cli(self.inputs[1], '-o', self.series, '--append-assembly', self.job)
            # An intermediate cycle need not be online to append the next one.
            (self.root / '1').rename(self.root / 'offline')
            self.cli(self.inputs[2], '-o', self.series, '--append-assembly', self.job)
            (self.root / 'offline').rename(self.root / '1')
            (self.root / 'reference-offline').rename(self.root / '0')
            state = self.job.read_bytes()
            with patch.object(reg.LayerAligner, 'run', side_effect=AssertionError):
                self.cli('--replay-assembly', self.job, '-o', replay)
            self.assertEqual(state, self.job.read_bytes())
        self.assertEqual(original, (self.root / 'cycle0_c0.tif').read_bytes())
        expected = tifffile.imread(baseline)
        for i, plane in enumerate(expected):
            actual = tifffile.imread(self.root / f'cycle{i}_c0.tif')
            np.testing.assert_array_equal(plane, actual)
        np.testing.assert_array_equal(expected, tifffile.imread(replay))

    def test_multiple_cycles_and_profiles(self):
        ffp = self.root / 'flat.tif'
        tifffile.imwrite(ffp, np.full((128, 128), 2.0, dtype=np.float32))
        self.cli(self.inputs[0], '--save-assembly', self.job, '--ffp', ffp,
                 '-o', self.root / 'first.ome.tif', '--tile-size', 128)
        (self.root / '0').rename(self.root / 'offline')
        current = self.root / 'new-flat.tif'
        ffp.rename(current)
        self.cli(*self.inputs[1:], '--append-assembly', self.job, status=1)
        new = self.root / 'new.ome.tif'
        self.cli(*self.inputs[1:], '--append-assembly', self.job, '--ffp', current,
                 '-o', new)
        (self.root / 'offline').rename(self.root / '0')
        ffp.write_bytes(current.read_bytes())
        replay = self.root / 'all.ome.tif'
        self.cli('--replay-assembly', self.job, '-o', replay)
        with tifffile.TiffFile(new) as f:
            self.assertEqual(f.pages[0].tilewidth, 128)
            np.testing.assert_array_equal(f.asarray(), tifffile.imread(replay)[1:])

    def test_refuse_overwrite_and_failed_append(self):
        self.save_first()
        state = self.job.read_bytes()
        args = (self.inputs[1], '-o', self.series, '--append-assembly', self.job)
        self.cli(*args, '-m', 15, status=1)
        self.cli(self.inputs[0], '--append-assembly', self.job, status=1)
        out = self.root / 'cycle1_c0.tif'
        out.write_bytes(b'keep')
        self.cli(*args, status=1)
        self.assertEqual(out.read_bytes(), b'keep')
        out.unlink()
        with patch.object(reg.TiffListWriter, 'run', side_effect=OSError('full')):
            self.assertIn('full', self.cli(*args, status=1))
        self.assertEqual(state, self.job.read_bytes())

    def test_invalid_records_and_geometry(self):
        self.save_first()
        data = json.loads(self.job.read_text())
        data['cycles'][0]['geometry']['pixel_size'] = 2
        self.job.write_text(json.dumps(data))
        args = ('--replay-assembly', self.job, '-o', self.root / 'test.ome.tif')
        self.assertIn('geometry', self.cli(*args, status=1))
        data['cycles'][0]['positions'].pop()
        self.job.write_text(json.dumps(data))
        self.assertIn('shape', self.cli(*args, status=1))
        self.job.write_text('{"schema":"future"}')
        self.assertIn('schema', self.cli(*args, status=1))
        self.job.write_text('{')
        self.cli(*args, status=1)

    def test_missing_input_and_incompatible_append(self):
        self.save_first()
        state = self.job.read_bytes()
        args = ('--append-assembly', self.job, '-o', self.series)
        self.assertIn('pixel size', self.cli(
            self.inputs[1] + '|pixel_size=2', *args, status=1
        ))
        self.cli(*self.inputs[1:], *args, '--plates', status=1)
        (self.root / '0').rename(self.root / 'offline')
        (self.root / 'cycle0_c0.tif').unlink()
        self.assertIn('reference mosaic', self.cli(
            self.inputs[1], *args, status=1
        ))
        self.assertEqual(state, self.job.read_bytes())

    def test_malformed_settings_and_history(self):
        self.save_first()
        state = self.job.read_text()
        settings = json.loads(state)['settings']
        settings['flip_x'] = 'false'
        for key, value in [('settings', settings), ('runs', []),
                           ('mosaic_shape', [5, 7])]:
            data = json.loads(state)
            data[key] = value
            self.job.write_text(json.dumps(data))
            target = self.root / 'invalid.ome.tif'
            self.cli('--replay-assembly', self.job, '-o', target, status=1)
            self.assertFalse(target.exists())

    def test_append_standalone_ome_without_record(self):
        first = self.root / 'first.ome.tif'
        self.cli(self.inputs[0], '-o', first)
        (self.root / '0').rename(self.root / 'offline')
        image = tifffile.imread(first)
        first.unlink()
        # Only the second reference channel has signal. The new tiles use c=0.
        reference = self.root / 'prior.ome.tiff'
        tifffile.imwrite(
            reference, np.stack([np.zeros_like(image), image]),
            metadata={'axes': 'CYX'}, tile=(64, 64), photometric='minisblack'
        )
        args = (*self.inputs[1:], '--append-assembly', reference)
        out = self.root / 'added.ome.tif'
        self.assertIn('no contrast', self.cli(*args, '-o', out, status=1))
        self.assertIn('Invalid reference channel', self.cli(
            *args, '--reference-channel', 2, '-o', out, status=1
        ))
        self.assertFalse(out.exists())
        with patch.object(reg.EdgeAligner, 'run', side_effect=AssertionError):
            self.cli(*args, '--reference-channel', 1, '-o', out)
        result = tifffile.imread(out)
        self.assertEqual(result.shape, (2, *image.shape))
        for plane in result:
            roi = np.s_[10:-10, 10:-10]
            correlation = np.corrcoef(image[roi].ravel(), plane[roi].ravel())
            self.assertGreater(correlation[0, 1], 0.99)
        self.assertFalse(self.job.exists())

    def test_recorded_channel_order_and_flips(self):
        specs = []
        for i in (0, 1):
            for path in (self.root / str(i)).glob('*.tif'):
                tile = tifffile.imread(path)
                tifffile.imwrite(path.with_name(path.stem + '_0.tif'), tile)
                tifffile.imwrite(path.with_name(path.stem + '_1.tif'),
                                 np.zeros_like(tile))
                path.unlink()
            specs.append(self.inputs[i].replace('{col}', '{col}_{channel}'))
        first = self.root / 'first.ome.tif'
        self.cli(specs[0], '-o', first, '--save-assembly', self.job,
                 '--output-channels', 1, 0, '--flip-mosaic-x', '--flip-mosaic-y')
        (self.root / '0').rename(self.root / 'offline')
        new = self.root / 'new.ome.tif'
        self.cli(specs[1], '-o', new, '--append-assembly', self.job)
        run = json.loads(self.job.read_text())['runs'][-1]
        self.assertEqual(run['stitched_reference'],
                         {'path': str(first.resolve()), 'channel': 1})
        a, b = (tifffile.imread(f)[1, 10:-10, 10:-10] for f in (first, new))
        self.assertGreater(np.corrcoef(a.ravel(), b.ravel())[0, 1], 0.99)

    def test_reference_channel_required_in_saved_output(self):
        self.save_first()
        data = json.loads(self.job.read_text())
        data['settings']['output_channels'] = [1]
        self.job.write_text(json.dumps(data))
        self.assertIn('omitted', self.cli(
            self.inputs[1], '--append-assembly', self.job, '-o', self.series,
            status=1
        ))

    def test_padded_crops_do_not_wrap(self):
        image = np.arange(20).reshape(4, 5)
        ref = StitchedReference(image, 0, (False, False), None)
        np.testing.assert_array_equal(
            ref.crop((-1, -2), (3, 4)), np.pad(image[:2, :2], ((1, 0), (2, 0)))
        )
        np.testing.assert_array_equal(
            ref.crop((3, 4), (2, 2)), [[19, 0], [0, 0]]
        )
        self.assertFalse(ref.crop((-10, 10), (2, 2)).any())

    def test_grid_drift_and_separate_pieces(self):
        grid = np.array([[r, c] for r in (0, 100, 200) for c in (0, 100)])
        meta = SimpleNamespace(positions=grid, size=np.array([128, 128]),
                               pixel_size=1)
        aligner = StitchedLayerAligner(
            SimpleNamespace(metadata=meta), SimpleNamespace(
                mosaic_shape=(340, 230), tree=None
            ), channel=0, max_shift=2
        )
        aligner.corrected_nominal_positions = grid
        aligner.errors = np.zeros(6)
        aligner.shifts = -0.04 * grid
        aligner.calculate_positions()
        np.testing.assert_allclose(aligner.positions, grid * 0.96)
        # Two pieces separated by a row with no usable registration.
        aligner.errors[2:4] = np.inf
        aligner.shifts = np.array([[1., 0]] * 4 + [[-12., 4]] * 2)
        aligner.calculate_positions()
        np.testing.assert_array_equal(aligner.discard,
                                      [False, False, True, True, False, False])
        np.testing.assert_allclose(aligner.positions[4:], grid[4:] + [-12., 4])

    def test_standalone_refuses_overwrite_and_invalid_sampling(self):
        ref = self.root / 'ref.ome.tif'
        self.cli(self.inputs[0], '-o', ref)
        original = ref.read_bytes()
        args = ('--append-assembly', ref, '-o', ref)
        self.assertIn('pixel size', self.cli(
            self.inputs[1] + '|pixel_size=0.5', *args, status=1
        ))
        self.assertIn('overwrite', self.cli(self.inputs[1], *args, status=1))
        self.assertEqual(original, ref.read_bytes())
