# Two DESI quasars at z ≈ 1.049 behind a third quasar in the J0044+0621 field

Ronak Patel (Avon Labs) · December 13, 2026

[Read the paper](paper/desi-dr1-j0044-0621-quasar-pair.pdf) · [LaTeX source](paper/desi-dr1-j0044-0621-quasar-pair.tex) · [Verification receipt](RUN_RECEIPT.md)

DESI DR1 spectroscopy resolves a wide quasar pair behind foreground quasar C at z = 0.80343. A and B lie **14.416″** apart, or **116.70 proper kpc** at their mean redshift. The formal rest-frame velocity difference is **437 ± 65 km/s**. The difference in Mg II widths and equivalent widths favors distinct nuclei. Binding remains uncertain and complex lensing is possible.

| Component | DESI TARGETID | Redshift | Mg II FWHM (km/s) | Rest Mg II EW (Å) |
|---|---|---:|---:|---:|
| A, northeast | 39627935723815356 | 1.050364 | 10,093 | 8.71 |
| B, southwest | 39627935723815331 | 1.047380 | 4,023 | 23.11 |

[Chen et al. (2023)](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/265/46) already reported C–B as Table 1 Pair 2857. A had earlier photometric identifications. The contribution here is the spectroscopic A–B association and second background sightline. The searches described in the paper found no earlier A–B report. Their coverage is incomplete. The separation exceeds the 110 kpc cut of [Jing et al. (2025)](https://arxiv.org/abs/2505.03103).

## Reproduce offline

Run from the repository root with Python 3 and assertions enabled. Only the standard library is required. The two reductions use the same archived extracts.

```sh
python3 -B verify_primary.py
python3 -B verify_independent.py
sha256sum -c SHA256SUMS.txt
```

The snapshot in `data/` includes the sky graph, coadds, catalog records, query metadata and HTTP retrieval hashes. Full parent FITS files are omitted. The offline checks do not repeat their extraction.

## Retrieve live public data

Use a fresh copy of the repository with an empty data directory. The fetcher writes relative to the working directory and appends request records. Network access is required. Public services, catalog rows and timestamps may change.

```sh
python3 -B fetch_public_data.py
```

## Review and reuse

AI tools assisted development and writing. An independent Gemini AI reviewer examined the analysis in two rounds and reported no outstanding blockers after revision. Human journal peer review remains separate.

The code is MIT licensed. The manuscript and original figures are CC BY 4.0. Public survey and catalog data retain their respective terms. See [LICENSE](LICENSE).
