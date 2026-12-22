# J070648.02-505750.0 (Gaia DR3 5504778498598579968)

RA 106.700103, Dec -50.963911. M dwarf, 166.9 pc (plx 5.992 +- 0.021), G 16.05, BP-RP 2.58, Teff ~3475 K, logg 4.8, L* 0.025 Lsun (Gaia FLAME), R* ~0.47 Rsun.
S7, night of 21/22 Dec 2026. Nothing submitted or sent.

## Verdict

A star that was quiet from 2010 until mid-2019 then **started two things at once**: hot dust (~900-960 K, up to 22% of the star's light) and a blue/UV continuum that looks like **accretion**. The dust is still there in 2024 (NEOWISE) and in 2025-26 (SPHEREx, Claude's measurement). The blue light was last measured in 2021; in 2025 TESS is still somewhat more variable than before. It is not a background object. It is not (only) a dust cloud from a collision: gas is being heated.

Cause not established. Best reading: material newly supplied close to an ordinary M dwarf, forming an inner disc that accretes. Disrupted rocky body or planet is possible, **not shown**. A late accretion restart in a young star with an unseen outer disc is not excluded.

## Timeline

| Date | Event |
|---|---|
| 2010 (WISE) | photospheric: W1 12.27, W2 12.13, W3 12.10 +- 0.15 |
| 2014.3 - 2019.26 | 11 NEOWISE visits flat (visit scatter W1 0.011, W2 0.018 mag) |
| 2017.94 - 2018.03 | small optical excursion, Gaia G 15.96-16.00 (not seen in IR) |
| 2019-05-02 | Gaia still quiet (G 16.065) |
| **2019-07-07** | Gaia G 15.975, brighter in blue: **onset between these two dates** |
| 2019-10-30 | first bright NEOWISE visit, W2 excess 4.3 mJy |
| 2019-11-30 | G 15.85, BP -0.44, RP -0.14 mag |
| 2021.83 | IR peak, W2 excess 6.9 mJy, Ld/L* 0.22 |
| 2024.26 | W2 excess 2.7 mJy, Ld/L* 0.08 (e-fold after peak ~3 yr, bumpy, rebrightened 2023.3) |

## Measurements

**NEOWISE per visit** (`out/neowise_visits.csv`, `out/neowise_lc.png`): blackbody T 879-958 K (mean 924, slight fall), Ld/L* 0.08-0.22. Nine comparison stars within 500 arcsec change by less than 0.035 mag across the onset (`out/control_stars.csv`).

**Flicker inside visits** (`src/period.py`, `out/intravisit.png`): W1 and W2 move together by up to 0.3 mag within days once bright (correlation 0.7-0.97), not before. Period **2.47 d** (FAP 1e-27; visit bootstrap 95% 2.42-2.63). Quiet phase: no period (FAP 0.5). Control: an injected 2.30 d signal with the same sampling is recovered at 2.25-2.34 d, never above 2.44. Nine comparison stars have Lomb-Scargle power 0.02 or less at 2.47 d (target 0.43).

**TESS**, 11 sectors (`out/tess.png`, `out/tess_comp.png`): rotation **2.30 d** in every usable sector (the S34 cutout is all zeros). Before (S6-8, 2018-19): weak spot wave, scatter like comparison stars. 2020-21 (S33, S35): irregular +5-10% bursts and dips lasting ~1 d; 0.25-d-binned 95% range 0.087 against 0.002-0.037 for comparison stars. Weaker but above normal in 2023 and 2025. High-minus-low difference images put the varying light on the star (2 arcsec in S33, 8 arcsec in S35; the nearest G<17 neighbour is 40 arcsec away) (`src/tess_diff.py`). The IR period is **not** the rotation period (2.30 d excluded by the bootstrap), and no 2.47 d signal appears in TESS (semi-amplitude below ~0.5%).

**Before the event** (`src/bls.py`): no transiting planet in TESS S6-8. Depth 1% (radius ~5 Earth) at 1-4 d would have been found (19/20 injections), 0.5% would not (0/20). So a small or non-transiting short-period planet is neither shown nor excluded.

**Gaia DR4 epoch photometry** (`out/gaia_lc.png`): G 16.048, sd 0.014, over 70 quiet transits; up to 15.85 by 2019-11.

**Gaia DR4 epoch BP/RP spectra** (`out/gaia_xp_wl.png`): 8 transits Jul-Nov 2019 against 69 quiet ones. Added blue continuum: +10% at 600 nm, +50% at 440 nm, +150% at 390 nm, with a bump at Ca II H&K / high Balmer lines. None of 2000 random sets of 8 quiet transits reaches the excess in any of 375-400, 400-450 or 450-550 nm (the best random set reaches about half of it). No clear Halpha increase at XP resolution (limit 12 to 20 A; this does **not** prove hydrogen-poor gas).

**Gaia DR4 epoch RVS spectra, Ca II triplet** (`src/rvs.py`, `out/rvs.png`): after the onset (6 transits, Jul-Nov 2019) the triplet is in **emission** at the stellar velocity. Matched-filter S/N 6.1 on the after-minus-quiet spectrum; 0 of 400 random sets of 6 quiet transits reach it (maximum 4.8, so p < 0.0025); comparison star over the same dates, maximum 2.5. It grows with the outburst (the two 2019-11 transits give S/N 5.0 and 3.3; the four earlier ones together 3.3). Dropping any one transit leaves S/N 4.4 or more. The unblended hydrogen Paschen lines beside them (859.8, 846.7 nm) show nothing (-0.2 +- 0.2, 0.0 +- 0.2), so this is calcium, not Paschen emission. EW at 866.4 nm goes from +1.2 +- 0.3 A (absorption) to -1.0 +- 0.5 A; 854.4 nm to -1.6 +- 0.8 A. Halpha shows no change at XP resolution (3-sigma limit 12 to 20 A; an earlier version said 9 A, revised after Claude's separate fit in `halpha.py`). Strong Ca II with little Halpha is what metal-rich, hydrogen-poor gas would do, but strong accretors can also do it: a hint, not proof. Before the onset the triplet was already partly filled in (summed absorption 1.3 A against 3.8 A in the comparison star), as expected for an active 2.3 d rotator.

**Shape of the optical rise (2019)**: the red part is grey (+9% from 640 to 1000 nm), about what dust covering 15-20% of the sky would scatter with albedo ~0.5. The blue part is on top of that and needs a hot source.

**Instrument check**: a comparison star (Gaia DR4 5504778739116732160, G 16.0, same colour, 274 arcsec away, same scan dates) shows G, BP, RP unchanged to 0.02 mag and blue spectral bins unchanged to 2% in the same months.

**SkyMapper DR4 epochs**: 2019-02 colours normal (g-i 2.39; nearby M dwarfs 2.21-2.53). 2021-02, two nights 3 days apart: u-i 2.79 and v-i 2.50 against 4.78-5.33 and 4.34-5.07, **about 2.3 mag of UV excess**. Zero points of those images are good: other stars in them match their catalogue u and v to 0.003 mag. u excess luminosity ~9e29 erg/s; very rough L_acc ~1e-3 Lsun (the Ca II 854 nm line strength gives ~7e-4 by the usual T Tauri relation), i.e. ~5e23 g accreted over 5 yr at that rate (asteroid to dwarf-planet mass). Order of magnitude only.

## Attempts to kill it

| Alternative | Test | Result |
|---|---|---|
| Instrument or blend artefact | 9 control stars; cc_flags; single frames | dead |
| Background galaxy, AGN, TDE, SN, dust echo | Gaia DR4 epoch astrometry, 78 transits, chi2 73/73: photocentre offset of the new light (-0.2 +- 0.9, +0.4 +- 0.8) mas, **95% < 2.1 mas = 0.35 au** (`src/astrometry.py`). Injected 3 mas offsets are recovered (`src/astrometry_inject.py`) | dead |
| Wide bound companion | same limit; RUWE 0.99; single image peak | dead beyond 0.35 au |
| Unresolved stellar or WD companion inside 0.35 au | no Gaia NSS solution; GALEX AIS covers the field in the quiet era with no detection (NUV fainter than ~20.5, so no WD hotter than roughly 6500 K); quiet colours normal | **not excluded** (cool WD, brown dwarf, close M+M) |
| Young accreting star | logg 4.8; UVW (-28,-20,-8) +- (1,8,3) km/s matches no young group I compared by eye; SPYGLASS membership 6%; no comoving star within 1 deg; but 0.6 mag above the main sequence and P_rot 2.3 d | **open**. A cold outer disc is allowed: AllWISE W4 (9.1) permits ~15x photosphere |
| Flare | sustained for years, two SkyMapper nights agree | dead |
| Already published | SIMBAD `Em*` (1 reference); Gaia Science Alerts: none within 47 arcmin; web search by name: nothing; WTP catalogue (arXiv 2611.38160) not yet downloadable | not found |

No eROSITA eRASS1 source (L_X below ~2e29 erg/s, not constraining), no RACS source. Gaia Halpha (quiet era) weak: ESP-ELS pEW -0.5 A.

## Are there others? (the same search on other stars)

6,082 VarWISE M dwarfs within ~300 pc (`dyson/src/onset.py`): three switch-ons. Only J070648 came from a bare photosphere; J052615.51+134942.6 and J231540.09+581721.8 already had discs in 2010. Six near misses also all had discs. That is **0.24% of the ~2.55 million M dwarfs** within 300 pc with W1<14.2 (only those VarWISE calls variable); VarWISE completeness unknown. Injected 0.5 mag steps are recovered in 84% / 68% / 15% of cases at W2 <12.5 / 12.5-13.5 / fainter. No rate should be quoted from one object.

## What would settle it
One optical spectrum now: Halpha, He I, Ca II, Li 6708 (age), radial velocity twice (close binary). Then JWST MIRI (silica from a hypervelocity impact against ordinary disc dust).

## Not checked
ASAS-SN and ATLAS forced photometry (need accounts). No spectrum searched in observatory archives. SPHEREx images (Claude). DECaLS, DES, NSC DR2, VHS DR5: nothing at this position (no coverage or no entry).
