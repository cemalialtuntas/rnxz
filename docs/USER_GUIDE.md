# rnxz user guide

Version 1.0.0

1. [Installation](#1-installation)
2. [Check of the installation](#2-check-of-the-installation)
3. [Compressing a file](#3-compressing-a-file)
4. [Restoring a file](#4-restoring-a-file)
5. [Compression levels](#5-compression-levels)
6. [Compact RINEX archives](#6-compact-rinex-archives)
7. [Whole folders](#7-whole-folders)
8. [Round trip test](#8-round-trip-test)
9. [Use from Python and MATLAB](#9-use-from-python-and-matlab)
10. [How the data are protected](#10-how-the-data-are-protected)
11. [Exit codes and messages](#11-exit-codes-and-messages)
12. [Memory and speed](#12-memory-and-speed)

## 1. Installation

rnxz is one C source file without external libraries. It needs a 64-bit system and gcc or clang.

### Linux

```
make
sudo make install
```

`make` builds the program `rnxz` in the current folder. `make install` copies it to `/usr/local/bin`. Another place can be given, for example `make install PREFIX=$HOME/.local`.

The program can also be built without make:

```
gcc -O3 -march=native -o rnxz src/rnxz.c -lm
```

The option `-march=native` uses all instructions of the processor on which the program is built. A program that is to be copied to other computers is built with `make CFLAGS=-O3`. The compressed files are the same in both cases.

### macOS

The compiler comes with the command line tools of Xcode (`xcode-select --install`). The build uses the same commands as on Linux.

### Windows

rnxz can be built with MinGW-w64, for example in the MSYS2 UCRT64 terminal after `pacman -S mingw-w64-ucrt-x86_64-gcc`:

```
gcc -O3 -static -o rnxz.exe src/rnxz.c
```

It can also be used in the Windows Subsystem for Linux (WSL) with the commands for Linux.

## 2. Check of the installation

```
make test
```

The test compresses and restores all files in `examples/` at both levels and compares them with the originals byte by byte. It also compares the compressed files with the reference files in `examples/reference/`, tries unusual input such as Windows line ends and cut files, and checks that damaged files are refused. The last line reads

```
All 79 checks passed.
```

## 3. Compressing a file

```
rnxz c FILE.rnx FILE.rnxz
```

The input is a RINEX observation file of version 2, 3 or 4. The original file is not changed or deleted. An existing output file is replaced.

RINEX 2 files have names such as `casc1000.13o`. It is useful to keep the full name and add the new extension, so that the original name can be recovered:

```
rnxz c casc1000.13o casc1000.13o.rnxz
```

## 4. Restoring a file

```
rnxz d FILE.rnxz FILE.rnx
```

The level does not have to be given. It is stored in the file. `-` as a file name means standard input or standard output, so a file can be passed to another program without a copy on the disk:

```
rnxz d FILE.rnxz - | head -50
```

## 5. Compression levels

| Option | Use |
|---|---|
| `-1` | default, one adaptive filter per signal |
| `-2` | three adaptive filters per signal, usually slightly smaller files, more computing time |

```
rnxz c -2 FILE.rnx FILE.rnxz
```

## 6. Compact RINEX archives

Archives usually hold Compact RINEX files that were compressed with gzip (`.crx.gz`) or compress (`.d.Z`). With the program crx2rnx of the RNXCMP package they can be converted in one step:

```
gzip -dc FILE.crx.gz | crx2rnx - | rnxz c - FILE.rnxz
gzip -dc casc1000.13d.Z | crx2rnx - | rnxz c - casc1000.13o.rnxz
```

The way back is

```
rnxz d FILE.rnxz - | rnx2crx - | gzip > FILE.crx.gz
```

## 7. Whole folders

Compress all RINEX 3 and 4 files of a folder, in bash:

```
for f in *.rnx; do rnxz c "$f" "${f%.rnx}.rnxz"; done
```

Compress all RINEX 2 files:

```
for f in *.[0-9][0-9]o; do rnxz c "$f" "$f.rnxz"; done
```

Delete each original only after it was compressed and verified:

```
for f in *.rnx; do rnxz c "$f" "${f%.rnx}.rnxz" && rm "$f"; done
```

Restore all files:

```
for f in *.rnxz; do rnxz d "$f" "${f%.rnxz}.rnx"; done
```

Use four processor cores:

```
ls *.rnx | xargs -P 4 -I{} sh -c 'rnxz c "$1" "${1%.rnx}.rnxz"' - {}
```

In the Windows PowerShell:

```
Get-ChildItem *.rnx | ForEach-Object { .\rnxz.exe c $_.Name ($_.BaseName + ".rnxz") }
```

## 8. Round trip test

`rnxz b` compresses and restores files in memory and compares the result with the original. It writes no files. The output shows the original and the compressed size, the times and the result of the comparison.

```
rnxz b examples/*.rnx
```

## 9. Use from Python and MATLAB

Python:

```python
import subprocess

def compress(rinex_file, rnxz_file, level=1):
    """Compress a RINEX file."""
    subprocess.run(["rnxz", "c", f"-{level}", rinex_file, rnxz_file], check=True)

def read_rinex(rnxz_file):
    """Return the RINEX text of a compressed file without writing it to the disk."""
    r = subprocess.run(["rnxz", "d", rnxz_file, "-"], check=True, stdout=subprocess.PIPE)
    return r.stdout.decode("latin-1")
```

`check=True` raises an exception if the program ends with an error.

MATLAB:

```matlab
status = system('rnxz d FILE.rnxz FILE.rnx');   % 0 means success
```

## 10. How the data are protected

1. After compressing, the program restores the data in memory and compares them with the input byte by byte. It writes the output file only if both are identical.
2. The compressed file holds the size of the original and two CRC-32C checksums, one for the original and one for the compressed data. Both are checked when a file is restored.
3. Lines that do not follow the RINEX format are stored as text. They are restored exactly like all other lines. The same holds for comments, event records, blanks and line ends.

## 11. Exit codes and messages

| Code | Meaning |
|---:|---|
| 0 | success |
| 1 | wrong usage, or a file could not be read or written |
| 2 | the input is not a RINEX observation file, not an rnxz file, or a damaged rnxz file |
| 3 | the comparison with the original failed |
| 9 | not enough memory |

Messages go to standard error. No output file is written with the codes 2, 3 and 9.

| Message | Meaning |
|---|---|
| `no RINEX header found` | the input has no line `END OF HEADER`, for example because it is still a compressed file |
| `not a RINEX 2, 3 or 4 observation file` | the input is another type of RINEX file, for example a navigation file |
| `not an rnxz file` | the input of `rnxz d` does not begin with the rnxz signature |
| `file is damaged (checksum)` | the compressed file was changed or is incomplete, for example after an interrupted copy |
| `format version N is not supported by this program` | the file was written with another version of the format |

## 12. Memory and speed

A daily file with 30 s sampling needs 0.2 to 0.3 GB of memory. On one core of an Intel Core i7-7700 processor, compression with the comparison runs at about 34 MB of RINEX text per second at level 1, and decompression at about 70 MB per second. Several files can be processed at the same time, as shown in [section 7](#7-whole-folders).
