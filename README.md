# rnxz

rnxz compresses GNSS observation files in RINEX 2, 3 and 4 format without any loss. The restored file is identical to the original in every byte. Daily files become about 60% smaller than with Compact RINEX (Hatanaka) and gzip.

- **Lossless.** Every file is restored in memory and compared with the original before the compressed file is written. Checksums protect the compressed and the restored data.
- **Small.** The total size of 1188 daily files from 297 IGS and EUREF stations was 61.1% smaller than with Compact RINEX and gzip.
- **Fast.** Compression runs at about 34 MB/s including the comparison, decompression at about 70 MB/s, on one core of an Intel Core i7-7700.
- **All observations.** GPS, GLONASS, Galileo, BeiDou, QZSS, NavIC and SBAS, all signals, any sampling interval, header lines, flags, comments and event records.
- **Simple.** One C source file, no external libraries. The compressed file is the same on every computer.

## Quick start

A C compiler (gcc or clang) and make are needed.

```
git clone https://github.com/cemalialtuntas/rnxz.git
cd rnxz
make
make test
```

`make test` compresses and restores the files in `examples/`, compares them with the originals and prints a table of the sizes. It takes less than a minute and ends with `All 79 checks passed.`

Compress and restore one file and compare it with the original:

```
./rnxz c examples/casc1000.13o casc1000.13o.rnxz
./rnxz d casc1000.13o.rnxz restored.13o
cmp examples/casc1000.13o restored.13o && echo identical
```

## Results for the example files

Sizes in bytes. The column crx+gz is Compact RINEX (rnx2crx 4.1.0) followed by gzip. It can differ by a few bytes, because Compact RINEX stores the time of the conversion.

| File | RINEX | Receiver | Original | crx+gz | rnxz | rnxz compared with crx+gz |
|---|---|---|---:|---:|---:|---:|
| `zimm1000.98o` | 2 | TRIMBLE 4000SSE | 1,628,425 | 258,234 | 129,288 | -50% |
| `casc1000.13o` | 2.11 | LEICA GRX1200GGPRO | 3,507,009 | 417,433 | 150,976 | -64% |
| `MERS00TUR_R_20242500000_01D_30S_MO.rnx` | 3.03 | LEICA GR50 | 10,915,486 | 1,678,666 | 626,223 | -63% |
| `PENC00HUN_R_20252600000_01D_30S_MO.rnx` | 3.04 | LEICA GRX1200GGPRO | 4,487,510 | 531,194 | 193,028 | -64% |
| `STFU00USA_S_20252002000_15M_01S_MO.rnx` | 3.05 | JAVAD TRE_G3TH DELTA | 5,232,109 | 515,307 | 262,997 | -49% |
| `DOUR00BEL_R_20261900000_02H_30S_MO.rnx` | 4.01 | SEPT POLARX5 | 2,729,940 | 372,935 | 142,890 | -62% |
| `UNBD00CAN_R_20261900000_02H_30S_MO.rnx` | 4.02 | SEPT POLARX5S | 3,194,779 | 410,420 | 214,307 | -48% |
| **Total** | | | 31,695,258 | 4,184,189 | 1,719,709 | -59% |

## Usage

```
rnxz c [-1|-2] in.rnx out.rnxz   compress (-1 fast, default; -2 strongest)
rnxz d in.rnxz out.rnx           decompress
rnxz b [-1|-2] files...          round trip test in memory: size, time, comparison
rnxz --help | --version
```

`-` as a file name means standard input or standard output. An existing Compact RINEX archive file can be converted in one step:

```
gzip -dc FILE.crx.gz | crx2rnx - | rnxz c - FILE.rnxz
```

The [user guide](docs/USER_GUIDE.md) covers installation on Linux, macOS and Windows, whole folders, Compact RINEX archives, calls from Python and MATLAB, and exit codes.

## Contents

| Path | Content |
|---|---|
| `src/rnxz.c` | source code |
| `Makefile` | build, test and install |
| `docs/USER_GUIDE.md` | user guide |
| `docs/FORMAT.md` | description of the file format |
| `examples/` | RINEX files of versions 2, 2.11, 3.03, 3.04, 3.05, 4.01 and 4.02 with their compressed files |
| `tests/run_tests.sh` | the checks behind `make test` |
| `CITATION.cff` | how to cite rnxz |
| `LICENSE` | MIT License |

## How it works

The text is converted to integers, and the layout of the lines is described by a few bits. In every epoch, rnxz estimates the change of the receiver clock from the carrier phases of all satellites. One reference phase of each satellite then predicts its other phases, pseudoranges and Doppler values. Adaptive filters predict the remaining part, the native step of every signal is detected, and a range coder stores the residuals.

## Author

Cemali Altuntas, Department of Geomatic Engineering, Yildiz Technical University, Istanbul, Türkiye
cemali@yildiz.edu.tr, [ORCID 0000-0002-9660-6124](https://orcid.org/0000-0002-9660-6124)

## License

rnxz is released under the [MIT License](LICENSE). The RINEX files in `examples/` are observations of the International GNSS Service and the EUREF Permanent Network. Their sources and citations are given in [examples/README.md](examples/README.md).
