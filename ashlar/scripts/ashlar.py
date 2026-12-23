from contextlib import nullcontext
import warnings
import sys
import re
import argparse
import pathlib
import blessed
from .. import __version__ as VERSION
from .. import reg
from ..stitched import StitchedLayerAligner, open_reference
from ..assembly import Assembly, AssemblyError, SETTING_TYPES, absolute_input
from ..reg import PlateReader, BioformatsReader
from ..filepattern import FilePatternReader
from ..fileseries import FileSeriesReader
from ..zen import ZenReader


def main(argv=sys.argv):

    parser = argparse.ArgumentParser(
        description='Stitch and align multi-tile cyclic microscope images',
        formatter_class=HelpFormatter,
    )
    parser.add_argument(
        'filepaths', metavar='FILE', nargs='*',
        help='Image file(s) to be processed, one per cycle',
    )
    parser.add_argument(
        '-o', '--output', dest='output', default='ashlar_output.ome.tif',
        metavar='PATH',
        help=("Output file. If PATH ends in .ome.tif a pyramidal OME-TIFF will"
              " be written. If PATH ends in just .tif and includes {cycle} and"
              " {channel} placeholders, a series of single-channel plain TIFF"
              " files will be written. If PATH starts with a relative or"
              " absolute path to another directory, that directory must already"
              " exist."),
    )
    parser.add_argument(
        '-c', '--align-channel', dest='align_channel', type=int,
        default=0, metavar='CHANNEL',
        help=('Reference channel number for image alignment. Numbering starts'
              ' at 0.'),
    )
    parser.add_argument(
        '--flip-x', default=False, action='store_true',
        help='Flip tile positions left-to-right',
    )
    parser.add_argument(
        '--flip-y', default=False, action='store_true',
        help='Flip tile positions top-to-bottom',
    )
    parser.add_argument(
        '--flip-mosaic-x', default=False, action='store_true',
        help='Flip output image left-to-right',
    )
    parser.add_argument(
        '--flip-mosaic-y', default=False, action='store_true',
        help='Flip output image top-to-bottom',
    )
    parser.add_argument(
        '--output-channels', nargs='+', type=int, metavar='CHANNEL',
        help=('Output only specified channels for each cycle. Numbering starts'
              ' at 0. (default: all channels)'),
    )
    parser.add_argument(
        '-m', '--maximum-shift', type=float, default=15, metavar='SHIFT',
        help='Maximum allowed per-tile corrective shift in microns',
    )
    parser.add_argument(
        "--stitch-alpha", type=float, default=0.01, metavar="ALPHA",
        help="Significance level for permutation testing during alignment error"
        " quantification. Larger values include more tile pairs in the spanning"
        " tree at the cost of increased false positives."
    )
    parser.add_argument(
        "--maximum-error", type=float, default=None, help=argparse.SUPPRESS,
    )
    parser.add_argument(
        '--filter-sigma', type=float, default=0, metavar='SIGMA',
        help=('Filter images before alignment using a Gaussian kernel with s.d.'
              ' of SIGMA pixels (default: no filtering)'),
    )
    parser.add_argument(
        '-f', '--filename-format', dest='filename_format',
        default='cycle_{cycle}_channel_{channel}.tif', help=argparse.SUPPRESS,
    )
    parser.add_argument(
        '--pyramid', default=False, action='store_true', help=argparse.SUPPRESS
    )
    parser.add_argument(
        '--tile-size', type=int, default=1024, metavar='PIXELS',
        help='Pyramid tile size for OME-TIFF output',
    )
    parser.add_argument(
        '--ffp', metavar='FILE', nargs='+',
        help=("Perform flat field illumination correction using the given"
              " profile image. Specify one common file for all cycles or one"
              " file for every cycle. Channel counts must match input files."
              " (default: no flat field correction)"),
    )
    parser.add_argument(
        '--dfp', metavar='FILE', nargs='+',
        help=("Perform dark field illumination correction using the given"
              " profile image. Specify one common file for all cycles or one"
              " file for every cycle. Channel counts must match input files."
              " (default: no dark field correction)"),
    )
    parser.add_argument(
        "--barrel-correction", type=float, default=0, help=argparse.SUPPRESS
    )
    parser.add_argument(
        '--plates', default=False, action='store_true',
        help='Enable plate mode for HTS data',
    )
    parser.add_argument(
        '-q', '--quiet', dest='quiet', default=False,
        action='store_true', help='Suppress progress display',
    )
    parser.add_argument(
        '--version', action='version', version=f"ashlar {VERSION}"
    )
    assembly_group = parser.add_mutually_exclusive_group()
    assembly_group.add_argument(
        '--save-assembly', metavar='JSON',
        help='Record the assembly in a new JSON file after writing images',
    )
    assembly_group.add_argument(
        '--replay-assembly', metavar='JSON',
        help='Render all recorded cycles without registration (omit FILE)',
    )
    assembly_group.add_argument(
        '--append-assembly', metavar='JSON_OR_TIFF',
        help='Align only new FILEs to an existing stitched TIFF or the first'
             ' output of an assembly record. Only JSON records are updated.',
    )
    parser.add_argument(
        '--reference-channel', type=int, metavar='CHANNEL',
        help='Channel in a standalone stitched reference TIFF (default: 0)',
    )
    # Distinguish omitted options from explicit overrides of recorded settings.
    options = argparse.Namespace(tile_size=None, **dict.fromkeys(SETTING_TYPES))
    args = parser.parse_args(argv[1:], namespace=options)

    configure_terminal()
    configure_warning_format()

    try:
        assembly = prepare_assembly(parser, args)
    except AssemblyError as e:
        print_error(str(e))
        return 1
    filepaths = args.filepaths

    output_path = pathlib.Path(args.output)
    op_tiff = bool(re.search(r"\.tiff?$", output_path.name, re.IGNORECASE))
    ff_default = args.filename_format == parser.get_default("filename_format")
    if op_tiff and ff_default:
        # Standard usage: -o includes a .tif filename, -f not included.
        args.filename_format = output_path.name
        output_path = output_path.parent
    else:
        # Old, deprecated usage: -o is a directory and/or -f was specified.
        if ff_default:
            warnings.warn(
                "The output path must include a filename with a .tif or .tiff"
                " suffix. Specifying only a directory path with -o/--output has"
                " been deprecated and will be disabled in a future version. See"
                " the -o documentation for details.",
                reg.Warning,
            )
        else:
            warnings.warn(
                "The -f/--filename-format argument has been deprecated and its"
                " functionality merged into the -o argument. See the -o"
                " documentation for details.",
                reg.Warning,
            )
        if op_tiff and not output_path.is_dir():
            # Checking is_dir() avoids erroring out in the strange but legal
            # situation where output_path is a DIRECTORY that ends in .tif !
            print_error(
                "Filename may be appended to the output path specified by"
                " -o/--output, or specified separately with"
                " -f/--filename-format, but not both at the same time"
            )
            return 1
        if not re.search(r"\.tiff?$", args.filename_format, re.IGNORECASE):
            print_error(
                f"Filename format does not end in .tif: {args.filename_format}"
            )
            return 1
    if not output_path.is_dir():
        print_error(
            "Output location does not exist or is not a directory:"
            f" {output_path}"
        )
        return 1
    if re.search(r"\.ome\.tiff?$", args.filename_format, re.IGNORECASE):
        args.pyramid = True

    if args.tile_size is None:
        args.tile_size = parser.get_default("tile_size")
        if assembly and assembly.runs and args.pyramid:
            args.tile_size = assembly.runs[0]['pyramid_tile_size'] or args.tile_size
    if args.tile_size != parser.get_default("tile_size") and not args.pyramid:
        print_error("--tile-size can only be used with OME-TIFF output")
        return 1

    ffp_paths = args.ffp
    if ffp_paths:
        if len(ffp_paths) not in (0, 1, len(filepaths)):
            print_error(
                "Wrong number of flat-field profiles. Must be 1, or {}"
                " (number of input files)".format(len(filepaths))
            )
            return 1
        if len(ffp_paths) == 1:
            ffp_paths = ffp_paths * len(filepaths)

    dfp_paths = args.dfp
    if dfp_paths:
        if len(dfp_paths) not in (0, 1, len(filepaths)):
            print_error(
                "Wrong number of dark-field profiles. Must be 1, or {}"
                " (number of input files)".format(len(filepaths))
            )
            return 1
        if len(dfp_paths) == 1:
            dfp_paths = dfp_paths * len(filepaths)

    aligner_args = {}
    aligner_args['channel'] = args.align_channel
    aligner_args['verbose'] = not args.quiet
    aligner_args['max_shift'] = args.maximum_shift
    aligner_args["alpha"] = args.stitch_alpha
    aligner_args["max_error"] = args.maximum_error
    aligner_args['filter_sigma'] = args.filter_sigma

    mosaic_args = {}
    if args.output_channels:
        mosaic_args['channels'] = args.output_channels
    if args.pyramid:
        mosaic_args['tile_size'] = args.tile_size
    if args.quiet is False:
        mosaic_args['verbose'] = True
    mosaic_args['flip_mosaic_x'] = args.flip_mosaic_x
    mosaic_args['flip_mosaic_y'] = args.flip_mosaic_y

    try:
        if args.plates:
            return process_plates(
                filepaths, output_path, args.filename_format, args.flip_x,
                args.flip_y, ffp_paths, dfp_paths, args.barrel_correction,
                aligner_args, mosaic_args, args.pyramid, args.quiet
            )
        else:
            mosaic_path_format = str(output_path / args.filename_format)
            reference = nullcontext()
            if args.append_assembly:
                if assembly:
                    path, channel = assembly.reference_output()
                else:
                    path = args.append_assembly
                    channel = args.reference_channel or 0
                if not args.quiet:
                    print(f"Using stitched reference {path}, channel {channel}")
                flips = (args.flip_mosaic_y, args.flip_mosaic_x)
                reference = open_reference(path, channel, flips, assembly)
            with reference as stitched:
                return process_single(
                    filepaths, mosaic_path_format, args.flip_x, args.flip_y,
                    ffp_paths, dfp_paths, args.barrel_correction, aligner_args,
                    mosaic_args, args.pyramid, args.quiet, assembly=assembly,
                    replay=bool(args.replay_assembly), stitched=stitched,
                )
    except (ProcessingError, AssemblyError, OSError) as e:
        print_error(str(e))
        return 1


def prepare_assembly(parser, args):
    if not args.replay_assembly and not args.filepaths:
        parser.error("at least one FILE is required unless replaying an assembly")
    path = args.append_assembly or args.replay_assembly
    if (path or args.save_assembly) and args.plates:
        raise AssemblyError("Assembly files do not support --plates")
    standalone = args.append_assembly and path.lower().endswith(('.tif', '.tiff'))
    if args.reference_channel is not None and not standalone:
        raise AssemblyError("--reference-channel requires --append-assembly TIFF")
    record = Assembly.load(path) if path and not standalone else None
    for key in SETTING_TYPES:
        value = getattr(args, key)
        if record:
            saved = record.settings[key]
            if value is not None and value != saved:
                option = key.replace('_', '-')
                raise AssemblyError(f"--{option} conflicts with assembly")
            setattr(args, key, saved)
        elif value is None:
            setattr(args, key, parser.get_default(key))

    if args.save_assembly:
        target = pathlib.Path(args.save_assembly)
        if target.exists() or not target.parent.is_dir():
            raise AssemblyError(f"Expected a new assembly path: {target}")
        settings = {k: getattr(args, k) for k in SETTING_TYPES}
        record = Assembly(target, settings)
    elif args.replay_assembly:
        if args.filepaths or args.ffp or args.dfp:
            raise AssemblyError("Replay uses the recorded inputs and profiles")
        args.filepaths = [c['input'] for c in record.cycles]
        args.ffp = [c['ffp'] for c in record.cycles]
        args.dfp = [c['dfp'] for c in record.cycles]
    elif args.append_assembly and record:
        for field in ('ffp', 'dfp'):
            if record.cycles[-1][field] and not getattr(args, field):
                raise AssemblyError(f"Supply --{field} for the new cycles")
        inputs = {c['input'] for c in record.cycles}
        for spec in args.filepaths:
            path = absolute_input(spec)
            if path in inputs:
                raise AssemblyError(f"Duplicate cycle input: {path}")
            inputs.add(path)
    return record


def check_compatible(metadata, reference):
    if (metadata.pixel_size != reference.pixel_size
            or metadata.pixel_dtype != reference.pixel_dtype
            or (metadata.size != reference.size).any()):
        raise AssemblyError("Tile size, pixel size and dtype must match cycle 0")


def check_outputs(record_path, output, mosaics, start, pyramid):
    paths = [output] if pyramid else [
        output.format(cycle=i, channel=c)
        for i, mosaic in enumerate(mosaics, start) for c in mosaic.channels
    ]
    used = {record_path.resolve()} if record_path else set()
    for path in paths:
        target = pathlib.Path(path).resolve()
        if target.exists() or target in used:
            raise AssemblyError(f"Refusing to overwrite {path}")
        used.add(target)


def process_single(
    filepaths, output_path_format, flip_x, flip_y, ffp_paths, dfp_paths,
    barrel_correction, aligner_args, mosaic_args, pyramid, quiet,
    plate_well=None, assembly=None, replay=False, stitched=None
):

    mosaic_args = mosaic_args.copy()
    writer_args = {}
    if pyramid:
        writer_args["tile_size"] = mosaic_args.pop("tile_size", None)
    mosaics = []
    if barrel_correction:
        mosaic_args["barrel_correction"] = barrel_correction

    def open_cycle(index, path):
        if not quiet:
            print(f"Cycle {index}:")
            print(f"    reading {path}")
        if assembly or stitched:
            source = path.split('|')[1] if '|' in path else path
            if not pathlib.Path(source).exists():
                raise AssemblyError(f"Missing input for cycle {index}: {source}")
        reader = build_reader(path, barrel_correction, plate_well=plate_well)
        if assembly or stitched:
            count = reader.metadata.num_channels
            channels = [aligner_args['channel'], *mosaic_args.get('channels', [])]
            if any(c < 0 or c >= count for c in channels):
                raise AssemblyError(f"Invalid channel for cycle {index}")
        process_axis_flip(reader, flip_x, flip_y)
        return reader

    if not quiet:
        if replay:
            print("Replaying assembly")
        else:
            print("Stitching and registering input images")
    layer_args = aligner_args.copy()
    for arg in ("alpha", "max_error"):
        layer_args.pop(arg, None)
    start = len(assembly.cycles) if assembly and stitched else 0
    edge_aligner = None
    for i, filepath in enumerate(filepaths):
        cycle = start + i
        reader = open_cycle(cycle, filepath)
        if stitched:
            if i:
                check_compatible(reader.metadata, mosaics[0].aligner.metadata)
            if i == 0 or not assembly:
                stitched.prepare(reader, assembly)
            aligner = StitchedLayerAligner(reader, stitched, **layer_args)
        elif cycle == 0:
            edge_aligner = reg.EdgeAligner(
                reader, do_make_thumbnail=len(filepaths) > 1, **aligner_args
            )
            aligner = edge_aligner
        else:
            if assembly:
                check_compatible(reader.metadata, edge_aligner.metadata)
            aligner = reg.LayerAligner(reader, edge_aligner, **layer_args)
        ffp = ffp_paths[i] if ffp_paths else None
        dfp = dfp_paths[i] if dfp_paths else None
        if replay:
            assembly.restore(aligner, cycle)
        else:
            aligner.run()
            if assembly:
                assembly.add(aligner, filepath, ffp, dfp)
        mosaics.append(reg.Mosaic(
            aligner, (stitched or edge_aligner).mosaic_shape,
            ffp_path=ffp, dfp_path=dfp,
            **mosaic_args
        ))

    # Disable reader caching to save memory during mosaicing and writing.
    if edge_aligner is not None:
        edge_aligner.reader = edge_aligner.reader.reader

    if not quiet:
        print()
        print(f"Merging tiles and writing to {output_path_format}")
    if assembly or stitched:
        record_path = assembly.path if assembly else None
        check_outputs(record_path, output_path_format, mosaics, start, pyramid)
    if start:
        writer_args['start_cycle'] = start
    writer_class = reg.PyramidWriter if pyramid else reg.TiffListWriter
    writer = writer_class(
        mosaics, output_path_format, verbose=not quiet, **writer_args
    )
    writer.run()
    if assembly and not replay:
        assembly.save(output_path_format, start, writer_args.get('tile_size'))

    return 0


def process_plates(
    filepaths, output_path, filename_format, flip_x, flip_y, ffp_paths,
    dfp_paths, barrel_correction, aligner_args, mosaic_args, pyramid, quiet
):

    temp_reader = build_reader(filepaths[0])
    metadata = temp_reader.metadata
    if metadata.num_plates == 0:
        # FIXME raise ProcessingError here instead?
        print("Dataset does not contain plate information.")
        return 1

    for p, plate_name in enumerate(metadata.plate_names):
        print("Plate {} ({})\n==========\n".format(p, plate_name))
        for w, well_name in enumerate(metadata.well_names[p]):
            print("Well {}\n-----".format(well_name))
            if len(metadata.plate_well_series[p][w]) > 0:
                plate_path = output_path / plate_name
                if pyramid:
                    out_file_path = plate_path / f"{well_name}_{filename_format}"
                else:
                    out_file_path = plate_path / well_name / filename_format
                out_file_path.parent.mkdir(parents=True, exist_ok=True)
                mosaic_path_format = str(out_file_path)
                process_single(
                    filepaths, mosaic_path_format, flip_x, flip_y,
                    ffp_paths, dfp_paths, barrel_correction, aligner_args,
                    mosaic_args, pyramid, quiet, plate_well=(p, w)
                )
            else:
                print("Skipping -- No images found.")
            print()
        print()

    return 0


def process_axis_flip(reader, flip_x, flip_y):
    metadata = reader.metadata
    # Trigger lazy initialization.
    _ = metadata.positions
    sx = -1 if flip_x else 1
    sy = -1 if flip_y else 1
    metadata._positions *= [sy, sx]


readers = {
    'filepattern': FilePatternReader,
    'fileseries': FileSeriesReader,
    'bioformats': BioformatsReader,
    'zen': ZenReader,
}

# This is a short-term hack to provide a way to specify alternate reader
# classes and pass specific args to them.
def build_reader(path, barrel_correction=0, plate_well=None):
    # Default to BioformatsReader if name not specified.
    reader_class = BioformatsReader
    kwargs = {}
    match = re.match(
        r'(?P<reader>\w+)\|(?P<path>.*?)(\|(?P<kwargs>.*))?$', path
    )
    if match:
        path = match.group('path')
        reader_name = match.group('reader')
        reader_class = readers.get(reader_name)
        if reader_class is None:
            raise ProcessingError("Unknown reader: {}".format(reader_name))
        kwargs.update(parse_kwargs_string(match.group('kwargs')))
    if plate_well is not None:
        if not issubclass(reader_class, PlateReader):
            raise ProcessingError(
                "The %s reader does not support plate/well processing"
                % reader_class.__name__
            )
        kwargs.update(plate=plate_well[0], well=plate_well[1])
    reader = reader_class(path, **kwargs)
    if barrel_correction != 0:
        reader = reg.BarrelCorrectionReader(reader, barrel_correction)
    return reader


def parse_kwargs_string(string):
    kwargs = {}
    if string is not None:
        for piece in string.split('|'):
            name, value = piece.split('=')
            # Optimistically parse as float.
            try:
                value = float(value)
            except ValueError:
                pass
            kwargs[name] = value
    return kwargs


def configure_terminal():
    global terminal
    terminal = blessed.Terminal()


def print_error(message):
    print(terminal.bright_red("ERROR:"), message)


def warning_formatter(message, category, filename, lineno, line=None):
    if issubclass(category, reg.Warning):
        return terminal.bright_yellow("WARNING:") + f" {message}\n"
    else:
        return _old_formatwarning(message, category, filename, lineno, line)


def configure_warning_format():
    global _old_formatwarning
    _old_formatwarning = warnings.formatwarning
    warnings.formatwarning = warning_formatter


class HelpFormatter(argparse.HelpFormatter):
    """Help message formatter which adds default values to argument help.

    Based on argparse.ArgumentDefaultsHelpFormatter.
    """

    def _get_help_string(self, action):
        help = action.help
        if isinstance(action, (argparse._HelpAction, argparse._VersionAction)):
            help = help.capitalize()
        elif (
            not isinstance(action, argparse._StoreTrueAction)
            and "%(default)" not in help
            and "(default:" not in help
            and action.default is not argparse.SUPPRESS
        ):
            defaulting_nargs = [argparse.OPTIONAL, argparse.ZERO_OR_MORE]
            if action.option_strings or action.nargs in defaulting_nargs:
                help += " (default: %(default)s)"
        return help


class ProcessingError(RuntimeError):
    pass


if __name__ == '__main__':
    sys.exit(main())
