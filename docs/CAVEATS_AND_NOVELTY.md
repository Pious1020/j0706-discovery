# Caveats and novelty checks (snapshot: 22 Dec 2026)

## Prior-claim searches
| Place | Result | Note |
|---|---|---|
| Skydex (local clone, pulled 22 Dec) | none | by Gaia id, 2MASS name, position within 25" |
| Sciscape, Zenodo, OpenAlex, arXiv, GitHub code, VSX | none | `code/scoop.py`, re-run 22 Dec ~12:40 CST |
| TNS | none earlier in the day; **403 on the re-run** | re-run counts as not checked |
| SIMBAD | one reference, as an emission-line star (`Em*`); re-run **failed** | not evidence either way on re-run |
| NASA ADS full text | 0 hits for Gaia, 2MASS, WISE, TIC names and J0706-5057; control query (TRAPPIST-1, 2026) returned 374 papers | API, 22 Dec 11:52 CST |
| ESO raw archive, 1' cone | 0 frames; same query at a control position returned 126 | 22 Dec 11:55 CST. Covers ESO raw data only, not other southern observatories |
| NOIRLab, MAST, ALMA, Chandra, XMM, Swift, NuSTAR, NICER | no pointing within 0.25 deg (X-ray), no HST/JWST/ALMA | `data/archive_checks/` |
| Gemini archive | **not checked** (needs login) | |
| rubin.community | **not checked** (refuses automated search) | |
| AAVSO forum, private lists | **not checked** | |
| TNS | **not checked now**: 403 on the 22 Dec 12:40 re-run and again at ~12:50 (main agent). Clean earlier in the day. | search the position by hand in a browser |
| SIMBAD | re-run failed | |

Note: ADS does not index Zenodo or Skydex posts (it also returned 0 for J0254+0552, which others had already posted). So ADS 0 hits does not show nobody posted it.

## Already known
- VarWISE lists it as one of 1.9 million machine-classified variables ("long-period variable").
- SIMBAD has it as an emission-line star with one reference.
- The one systematic search for such events on Zenodo (25115525, 12 Dec 2026) covered only F, G, K stars.
- A similar K dwarf, Gaia DR3 5792808347020475136, is already published (Zenodo 23907718).

## The star is not new; the switch-on is
The star is catalogued (SIMBAD emission-line star, one reference not read in full; VarWISE long-period variable). The 2019 switch-on (dust + accretion signatures) is what we find unreported. Wording: "no earlier report found in the places we could search".

## What the data do not show
- "Hydrogen-poor": no. Halpha is uninformative at Gaia XP resolution.
- Shredded planet: one of two readings; a restarted cold disc is the main rival (22 um limit allows ~15x the photosphere).
- Age: probable (BANYAN IC 2391 corona 0.80; 0.88 any young group), not established; S7's UVW comparison disagrees.
- Ca II emission: one star, 6 epoch spectra against 36 quiet ones; 500 random date groups never exceed 4.2 sigma.
  Two reductions agree (`code/s7/rvs.py`, `code/claude/rvs_check.py`).
- Companion inside 0.35 au not excluded.
- Dust pulse period (2.48 d) is close to but formally different from the rotation period (2.307 d).

## Lessons already learned this week (why the checks matter)
Two other finds from the same campaign (J0254+0552 and a retrograde outer-Solar-System object) turned out to
be posted by others 10-20 days earlier on Zenodo, Skydex and GitHub. Re-run `code/scoop.py` the minute before posting.
