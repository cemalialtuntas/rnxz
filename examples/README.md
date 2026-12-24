# Example files

| File | RINEX | Station | Receiver | Data | Source file |
|---|---|---|---|---|---|
| `zimm1000.98o` | 2 | Zimmerwald, Switzerland | TRIMBLE 4000SSE | 10 April 1998, whole day, 30 s | `zimm1000.98d.Z` |
| `casc1000.13o` | 2.11 | Cascais, Portugal | LEICA GRX1200GGPRO | 10 April 2013, whole day, 30 s | `casc1000.13d.Z` |
| `MERS00TUR_R_20242500000_01D_30S_MO.rnx` | 3.03 | Mersin, Türkiye | LEICA GR50 | 6 September 2024, whole day, 30 s | `MERS00TUR_R_20242500000_01D_30S_MO.crx.gz` |
| `PENC00HUN_R_20252600000_01D_30S_MO.rnx` | 3.04 | Penc, Hungary | LEICA GRX1200GGPRO | 17 September 2025, whole day, 30 s | `PENC00HUN_R_20252600000_01D_30S_MO.crx.gz` |
| `STFU00USA_S_20252002000_15M_01S_MO.rnx` | 3.05 | Stanford, USA | JAVAD TRE_G3TH DELTA | 19 July 2025, 20:00 to 20:15, 1 s | `STFU00USA_S_20252000000_01D_01S_MO.crx.tar.gz` |
| `DOUR00BEL_R_20261900000_02H_30S_MO.rnx` | 4.01 | Dourbes, Belgium | SEPT POLARX5 | 9 July 2026, 00:00 to 02:00, 30 s | `DOUR00BEL_R_20261900000_01D_30S_MO.crx.gz` |
| `UNBD00CAN_R_20261900000_02H_30S_MO.rnx` | 4.02 | Fredericton, Canada | SEPT POLARX5S | 9 July 2026, 00:00 to 02:00, 30 s | `UNBD00CAN_R_20261900000_01D_30S_MO.crx.gz` |

The folder `reference/` holds the same files compressed with `rnxz c -1`. `SHA256SUMS` lists the checksums of all files. They can be checked with `sha256sum -c SHA256SUMS`.

The source files come from the public archive of the BKG GNSS Data Center (https://igs.bkg.bund.de) and were restored to RINEX with crx2rnx 4.1.0. The two files of RINEX 4 hold the first two hours of the day. In the header of the DOUR file, the time of the last observation was set accordingly and the number of satellites was removed.

The data were provided by the International GNSS Service (IGS), the EUREF Permanent Network (EPN) and the operators of the stations. Work with these data should cite the networks:

- Johnston, G., Riddell, A., Hausler, G. (2017). The International GNSS Service. In: Springer Handbook of Global Navigation Satellite Systems, pp. 967-982. https://doi.org/10.1007/978-3-319-42928-1_33
- Bruyninx, C., Legrand, J., Fabian, A., Pottiaux, E. (2019). GNSS metadata and data validation in the EUREF Permanent Network. GPS Solutions 23, 106. https://doi.org/10.1007/s10291-019-0880-9
