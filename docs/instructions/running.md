---
layout: default
nav_exclude: false
title: Running ASHLAR
parent: Instructions
nav_order: 12
---

# Running ASHLAR

This page serves as a reference guide for ASHLAR syntax. Refer to the [quick start guide](./) for step-by-step instructions.

## Description
**Ashlar** performs fast, high-quality stitching of microscopy images. It also co-registers multiple rounds of cyclic imaging for methods such as CyCIF and CODEX. 

## Input
An ```.ome.tiff``` file of **unstitched**\* images

{: .fs-3 }
{: .fw-300 }
> Many BioFormats-supported microscope vendor file formats are supported. Further information on how to determine if your file format is compatible will be added soon. 

{: .fs-3 }
{: .fw-300 }
> New cycles require unstitched tiles. An earlier stitched mosaic can serve as the alignment reference with `--append-assembly`.

## Output
A pyramidal, tiled ```.ome.tif```

## Usage:
Stitch and align one or more multi-series images
```
ashlar FILE [FILE ...] [OPTIONS] 
```

## Append cycles using a stitched image

Keep the original stitched TIFF with its alignment channel (usually DAPI).
**No earlier raw tiles or illumination profiles are required to append.**
Only the new cycles need unstitched input tiles.

### With a TIFF alone

```bash
# Channel 0 of first.ome.tif and channel 0 of each new acquisition are DAPI.
ashlar C2.ome.tif C3.ome.tif --append-assembly first.ome.tif -o added.ome.tif
```

This also works with an existing mosaic made before assembly records were
available. Use `--reference-channel` to select a different zero-based channel
in the TIFF and `-c` to select the alignment channel in the new tiles. For
example, use `--reference-channel 2 -c 0` when DAPI is the third channel in
the mosaic and the first in the new acquisition. Supply the original flip
options if applicable. Without a record, numbering for separate TIFF files
starts at 0 within the new batch. No JSON is created or changed.

### With an assembly record and its first output

```bash
# Stitch the first two cycles and record the result.
ashlar C0.ome.tif C1.ome.tif -c 0 -m 30 --save-assembly slide.json -o first.ome.tif

# Keep slide.json and first.ome.tif online. The raw C0 and C1 files can be offline.
ashlar C2.ome.tif C3.ome.tif --append-assembly slide.json -o added.ome.tif

# Optional. Bring all raw files and profiles back to render a combined output.
ashlar --replay-assembly slide.json -o combined.ome.tif
```

The JSON identifies the first output and its alignment channel, including any
channel reordering. It also supplies the original tile geometry, flips and
processing settings. If you save separate images using
`-o 'cycle_{cycle}_channel_{channel}.tif'`, only the cycle 0 alignment TIFF
is needed and numbering continues from the next cycle. Keep that reference
at its recorded path and include the alignment channel in the original
`--output-channels` selection. If illumination correction was used, supply
`--ffp` and/or `--dfp` for the **new** inputs. Each option accepts one shared
profile or one per new cycle.

### What append does

ASHLAR estimates a coarse translation from thumbnails, then matches each new
tile to a full-resolution crop of the stitched reference. The approach is
adapted from [Yu-An Chen's align_to_stitched.py](https://github.com/Yu-AnChen/ashlar/blob/1a36f981532cfdc712f0051fc41c9e9610e8829a/ashlar/rc/align_to_stitched.py).
This implementation handles translations and local offsets. It does not
rotate or resample acquisitions to a different pixel size. Use a matching
field of view, orientation and pixel size, and check the alignment channel
for overlap. In TIFF-only mode the new tile grid supplies the initial layout.
If pixel size metadata is absent, equal sampling is assumed.

* Use a grayscale YX or CYX TIFF. ASHLAR uses the first series at full
  resolution. The new output contains **only the added cycles**, on the
  reference pixel grid. Tissue outside that canvas is clipped. Always use
  the same original reference to avoid accumulating registration errors.
* Registration against blended and corrected pixels can give slightly
  different positions from registering against the original tiles.
* JSON mode additionally requires matching tile dimensions and data type.
  The record stores absolute paths, settings, stage and aligned tile positions
  in (y, x) pixels, the reference model, mosaic shape and run history. Only
  open trusted records. Geometry checks cannot detect changed pixel values.
* Use a new output path for each OME-TIFF. Assembly modes refuse to overwrite
  existing images. Use one writer per record. The JSON is replaced only after
  output succeeds. After a failed write, remove incomplete images or select
  a fresh output path before retrying.
* Replay reuses the saved tile positions but reads every original input and
  profile for blending, illumination correction and writing. It leaves the
  JSON unchanged. A standalone TIFF cannot restore the original tile history.
* Assembly modes apply to a single specimen and cannot be combined with
  `--plates`.

### Required arguments

| Name | Description |
|---|---|
| ```FILE``` | an image file to be processed (one file per cycle). Omit for `--replay-assembly`. |

### Optional arguments

|  Name; Shorthand | Description | Default|
|---|---|---|
|```--help; -h```| Show this help message and exit| |
|```--output DIR; -o DIR```|Write image files to DIR|Current directory|
|```--align-channel CHANNEL; -c CHANNEL```| Align images using channel number CHANNEL | Numbering starts at 0|
|```--flip-x```|Flip tile positions left-to-right to account for unusual microscope configurations | |
|```--flip-y```|Flip tile positions top-to-bottom to account for unusual microscope configurations | |
|```--flip-mosaic-x```|Flip mosaic image horizontally||
|```--flip-mosaic-y```|Flip mosaic image vertically||
|```--output-channels CHANNEL [CHANNEL...]```|Output only channels listed in CHANNELS|Numbering starts at 0|
|```--maximum-shift SHIFT; -m SHIFT```|Maximum allowed per-tile corrective shift in microns||
|```--filter-sigma SIGMA```|Width in pixels of Gaussian filter to apply to images before alignment| Default is 0 (which disables filtering)|
|```--filename-format FORMAT; -f FORMAT```|Use FORMAT to generate output filenames, with {cycle} and {channel} as required placeholders for the cycle and channel numbers | default is cycle\_{cycle}\_channel\_{channel}.tif|
|```--pyramid```|Write output as a single pyramidal TIFF||
|```--tile-size PIXELS```|Set tile width and height to PIXELS (pyramid output only)|Default is 1024|
|```--ffp FILE [FILE ...]```|Read flat field profile image from FILES|If specified must be one common file for all cycles or one file for each cycle|
|```--dfp FILE [FILE ...]```|Read dark field profile image from FILES|If specified must be one common file for all cycles or one file for each cycle|
|`--save-assembly JSON`|Create an assembly record after writing the mosaic||
|`--append-assembly JSON_OR_TIFF`|Align new cycles to a prior mosaic. Update the record when given JSON.||
|`--reference-channel CHANNEL`|Reference channel for a standalone TIFF|0|
|`--replay-assembly JSON`|Render all cycles using saved positions||
|```--plates```|Enable mode for multi-well plates (for high-throughput screening assays)||
|```--quiet; -q```|Suppress progress display||
|```--version```|Print version||

  
{: .fs-3 }
{: .fw-300 }
**Note:** Detailed information on how to tune these parameters will be added soon.

