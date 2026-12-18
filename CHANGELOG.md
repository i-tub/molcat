# Changelog

## [Unreleased]

### Improvements

- New `--silent` option to write a PNG without displaying it. It's the default
  when stdout is not a terminal; use `--no-silent` to display anyway.
- When writing several structures without `--cols`, write one numbered file
  per structure (`x-1.png`, `x-2.png`, ...) instead of only the last one.
- With `--cols`, `-y` sets the height of the whole image.
- Show stereo labels (R/S/E/Z) in multi-column mode too.

### Fixes

- Crash when stdout is not a terminal and no size was given.

## [0.3.0] - 2026-04-30

### Improvements

- Determine window size automatically.
- Optionally generate a single image with all of the structures in multiple
  columns.

### Fixes

- Use chunking under kitty. It's necessary when the images get large enough.

## [0.2.0] - 2026-04-26

### Improvements

- Copy to clipboard using kitty protocol.
- Write PNG to file.
- Show only structures with a minimum number of atoms.
- Show stereo labels (R/S/E/Z).
- Recognize quoted SMILES when parsing plain text.

### Fixes

- Loss of cis/trans stereochemistry.

## [0.1.0] - 2026-04-21

Initial release.
