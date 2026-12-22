# J0706-5057: a quiet red dwarf that switched on in mid-2019

**2MASS J07064804-5057505 = Gaia DR4 5504778498598579968** (RA 106.70019, Dec -50.96405). M3.5 dwarf, G = 16.04, 166.9 pc (544 light years).
Found 22 December 2026 in public archives only. Nothing has been submitted or sent to anyone. Figure: `j0706_discovery.png`.

## What happened
| When | What the archives show | Source |
|---|---|---|
| 2010 to Apr 2019 | Bare star. W1 and W2 constant to 0.01-0.02 mag over 11 visits; 12 um flux in 2010 also photospheric; ordinary M3 colours in Feb 2019 | WISE, NEOWISE, SkyMapper |
| 9 Dec 2017 to 12 Jan 2018 | A small forerunner: G brighter by 0.09 mag (7 sigma, two passes), half that a month later, gone by February. No infrared sign in the visits before and after | Gaia DR4 epoch photometry |
| 2 May to 7 Jul 2019 | Start. Visible light begins to climb: G 16.05 to 15.85 by 30 Nov 2019, BP up 0.44 mag, RP 0.14 | Gaia DR4 epoch photometry |
| 7 Jul to 30 Nov 2019 | Low-resolution spectra taken by Gaia during the rise (8 against 69 quiet ones): extra light of about 10 per cent through the red, 50 per cent near 440 nm and 160 per cent at 385-400 nm, where the calcium H and K and high hydrogen lines lie. The usual signature of gas striking a star | Gaia DR4 epoch BP/RP spectra |
| 7 Jul to 30 Nov 2019 | The three calcium lines near 850-866 nm turn from absorption (36 quiet spectra) to emission (6 spectra), all three equally, at the star's own velocity. 6.6 sigma formally, about 5 allowing for the extra spread in my null; none of 500 random groups of dates comes close. Found by S7 (`src/rvs.py`), repeated by me with separate code (`rvs_check.py`) | Gaia DR4 epoch RVS spectra |
| By 30 Oct 2019 | W2 brighter by 1.1 mag, W1 by 0.65 | NEOWISE |
| Dec 2020 to Mar 2021 | Visible light restless: day-long excursions up to +9 per cent and down to -5 per cent; before the event 0.4 per cent. Control stars in the same images stay at 0.12-0.25 per cent | TESS sectors 6-8 against 33, 35 |
| 3 and 6 Feb 2021 | Near-ultraviolet 2.3 mag (8 times) too bright for the star's type | SkyMapper u and v |
| 30 Oct 2021 | Infrared peak: W2 +1.47 mag. Dust at 937 K radiates 0.26 of the star's luminosity | NEOWISE |
| Apr 2024 | Dust at 878 K, 0.10 of the star's luminosity | NEOWISE |
| Apr 2025 to 22 Nov 2026 | Still there: featureless 882 +- 24 K blackbody from 2.3 to 5 um, 0.18 of the star's luminosity, steady to 10 per cent | SPHEREx, 326 exposures |

In every one of the ten NEOWISE visits after the event the dust light swings by 10-20 per cent on 2.3-2.7 days, both bands together (correlation 0.90; before the event 0.15). The best common period is 2.48 d, or 4.89 d with two humps. The star itself rotates in 2.307 d (TESS, all sectors). Formally these differ; with two or three cycles per visit I would not insist on it.

## What it probably is
Hot dust and hot gas arrived together at a star that had neither. The near-ultraviolet and blue light, with its excess at the calcium and hydrogen lines, means material is falling onto the star, not just orbiting it. Dust at this temperature sits near 0.013 au (blackbody grains) to 0.024 au (the co-rotation radius; small grains run hotter).
- **A shredded body.** A planet or large planetesimal broken up close to the star, by collision or tides. The dust alone needs at least about 5e16 kg in micron-sized grains. If the ultraviolet light is accretion, very roughly 1e-10 solar masses a year is landing on the star, which over seven years is of the order of the mass of Ceres or more.
- **A reawakened disc.** A cold gas disc too faint for WISE in 2010 (the 22 um limit allows up to about 15 times the star) that began feeding the star in 2019. For a star of this age that would also be new. **This is the main rival and cannot be excluded with the data in hand.**

**A clue, not a proof.** Calcium went into emission but hydrogen did not visibly follow: H-alpha added -0.2 +- 4.1 A, below 12 to 20 A at 3 sigma depending on the assumed instrument profile (`halpha.py`). Red dwarfs of this type that accrete ordinary disc gas usually show more than about 20 A. Weak hydrogen with strong calcium is what falling rock would give. But the spectra date from the first five months, and Gaia's resolution at H-alpha is very low.

## Age
BANYAN Sigma (current Gaia DR4 models): 0.80 for the corona of the cluster IC 2391, about 50 million years old, 0.88 for any young group, using the star's own poor velocity (25.7 +- 8.0 km/s). Five more stars within 3 degrees share its distance and motion, one with probability 0.998. It lies about 0.5 mag above the main sequence. S7, using the measured velocity at face value, finds no match to a young group, so the age is **probable, not established**. A spectrum would settle it (lithium, radial velocity, H-alpha profile).

## Checks that could have killed it
- **Instrument:** two independent reductions of WISE (single exposures, and yearly coadds differenced by me), nine control stars constant to 0.03 mag; then Gaia, TESS, SkyMapper and SPHEREx all agree.
- **Background object:** S7 fitted Gaia's individual position measurements through the brightening. The *new* visible light sits at (-0.2 +- 0.9, +0.4 +- 0.8) milliarcsec from the star, less than 2.1 at 95 per cent, which is 0.35 au. The new infrared light is centred on the star within about 0.04 arcsec. Chance alignment with a flaring galaxy is of order one in a million over all nearby red dwarfs. No radio, X-ray or ultraviolet catalogue source.
- **Someone else on it:** no Hubble, JWST or ALMA observation of the position; no pointing within a quarter degree by Chandra, XMM, Swift, NuSTAR or NICER (query tested on the Crab). ESO's raw archive holds no frame within 1 arcmin (22 Dec 2026, 11:55 CST; the same query returned 126 frames at a control position). Gemini's archive needs a login: **not checked**.
- **Companion:** Gaia sees a single, well-behaved star (RUWE 0.99) and GALEX saw nothing there in the quiet years, which excludes a hot white dwarf. A cool, close companion inside 0.35 au is not excluded.

## Novelty
Not found in arXiv, Zenodo (searched by identifier, position, author and topic), TNS, SIMBAD (one reference, as an emission-line star) or the variable-star index. It is in the VarWISE catalogue as one of 1.9 million machine-classified variables, labelled "long-period variable". The one systematic search for such events on Zenodo (25115525, 12 Dec 2026) covered only F, G and K stars. The similar K dwarf Gaia DR3 5792808347020475136, which S7 also found, **is already published** (Zenodo 23907718).
NASA ADS full text (API, 22 Dec 2026, 11:52 CST): no hit for the Gaia, 2MASS, WISE or TIC names or for J0706-5057; the control query (TRAPPIST-1, 2026) returned 374 papers.
Not checked: AAVSO forum posts, private follow-up lists.

## What would decide it
One proper optical spectrum (accretion line profiles, lithium, velocity), and JWST/MIRI or ALMA for cold gas and dust. If there is no cold disc, the best explanation left is a star eating a freshly destroyed world.

## Files
`irmodel.py` dust history, `sphx.py` and `sphan.py` SPHEREx, `period.py` and `period2.py` modulation, `tess.py` and `tess2.py` TESS with controls, `fig2.py` figure; S7's independent work is in `REPORT.md`, `src/`, `data/`, `out/`; where the two of us differ (peak dust luminosity 0.22 against 0.26 of the star) the cause is the adopted stellar luminosity, 0.025 against 0.021 Lsun.
