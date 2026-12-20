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
> \*Ashlar requires unstitched individual "tile" images as input - it is not suitable for microscopes or slide scanners that only provide pre-stitched images. A list of microscopes that we know are compatible with ASHLAR will be coming soon. 

## Output
A pyramidal, tiled ```.ome.tif```

## Usage:
Stitch and align one or more multi-series images
```
ashlar FILE [FILE ...] [OPTIONS] 
```

## Save an assembly and add more cycles

Use an assembly record when you acquire a specimen over multiple sessions.
The first input is always the reference (cycle 0). Keep that raw image available.

```bash
# Stitch the first two cycles and record the result.
ashlar C0.ome.tif C1.ome.tif -c 0 -m 30 --save-assembly slide.json -o first.ome.tif

# Later, register and render only the newly acquired cycles.
ashlar C2.ome.tif C3.ome.tif --append-assembly slide.json -o added.ome.tif

# Optional. Render all four cycles from raw tiles without registering them again.
ashlar --replay-assembly slide.json -o combined.ome.tif
```

Append restores the reference tile positions and fitted model, rebuilds the
reference thumbnail, and registers each new cycle directly against cycle 0.
Earlier non-reference inputs and existing mosaics can be offline. The new
OME-TIFF contains **only the added cycles** in the original coordinate system.
For separate TIFFs, use `-o 'cycle_{cycle}_channel_{channel}.tif'` on both runs.
Numbering continues at the next cycle. The canvas stays fixed, so new tissue
outside the reference bounds is clipped.

Replay reads every recorded input and correction profile and repeats blending,
illumination correction and writing. It leaves the JSON unchanged. You can
choose another output format or pyramid tile size. Use the same ASHLAR version
and unchanged source data for reproducible results.

* The versioned JSON contains absolute input and profile paths, reader options,
  alignment and rendering settings, stage and aligned tile coordinates in
  (y, x) pixels, the reference model, mosaic shape, and run history. It contains
  no image pixels. Keep paths stable, including container mount points. Only load
  trusted records. Geometry checks cannot detect changed pixel values.
* Append uses the saved alignment channel, flips, correction settings and
  output channel selection. Supply `--ffp` and `--dfp` for the **new inputs**
  if used previously. Each accepts one shared profile or one per new cycle.
  Tile dimensions, pixel size and data type must match the reference.
* Use a new output path for each OME-TIFF. Assembly modes refuse to overwrite
  existing images. Only one process should update a record at a time. The JSON
  is replaced after all output succeeds. After a failed write, remove incomplete
  images or select a fresh output path before retrying.
* These options apply to a single specimen and cannot be combined with
  `--plates`. A previously stitched image alone cannot recover the alignment.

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
|`--append-assembly JSON`|Register only new cycles and update the record||
|`--replay-assembly JSON`|Render all cycles using saved positions||
|```--plates```|Enable mode for multi-well plates (for high-throughput screening assays)||
|```--quiet; -q```|Suppress progress display||
|```--version```|Print version||

  
{: .fs-3 }
{: .fw-300 }
**Note:** Detailed information on how to tune these parameters will be added soon.

