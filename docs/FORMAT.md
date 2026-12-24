# rnxz file format, version 2

This document describes the file header and the order of the coded parts. The prediction model, the filter settings and the coding tables are defined by the source code, `src/rnxz.c`.

## File header

The header has 20 bytes. Numbers are little-endian.

| Offset | Length | Content |
|---:|---:|---|
| 0 | 4 | signature, ASCII `RNXZ` |
| 4 | 1 | upper 4 bits: format version (2), lower 4 bits: compression level (1 or 2) |
| 5 | 7 | size of the original file in bytes |
| 12 | 4 | CRC-32C of the original file |
| 16 | 4 | CRC-32C of the coded data, from byte 20 to the end |

## Coded data

The coded data are one continuous range coder stream with these parts:

1. Length of the RINEX header, number of epochs and the bits that describe the text layout.
2. Text of the RINEX header. The text model is first trained with a sample header that is part of the source code.
3. Native step of the values for every system and signal, for example 1/256 m or 0.25 dB-Hz.
4. Epochs. Each epoch holds the time, the receiver clock offset, the picoseconds of RINEX 4.02 if present, the list of satellites, the residuals of the observations, and the loss of lock and signal strength digits. Event records are stored as text at their place.
5. Corrections for lines that the layout bits do not reproduce exactly. If all lines are reproduced, this part is a single bit.

## Arithmetic

The program that restores a file has to repeat the predictions of the compressor bit by bit.

- Predictions use IEEE 754 double precision with addition, subtraction, multiplication, division and square root in the order of the source code.
- Multiplication and addition are not fused, and the compiler does not reorder operations. The source code sets this for gcc and clang and stops the build with `-ffast-math`.
- Prediction coefficients, filter settings and initial tables are part of the format. A program with other values uses a new format version number.
- A program refuses a file with a format version that it does not know.

## Check of an implementation

The folder `examples/reference` holds compressed files. A program follows this format if it restores them to the RINEX files in `examples`. `make test` runs this check and also compares newly compressed files with the reference files byte by byte.
