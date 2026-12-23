# J0706-5057: a quiet red dwarf that switched on in mid-2019

![summary figure](figures/j0706_discovery.png)

**2MASS J07064804-5057505 = Gaia DR4 5504778498598579968** (RA 106.70019, Dec -50.96405).
M3.5 dwarf, G = 16.04, 166.9 pc (544 light years). Found 22 December 2026 in public archives only.

**Cite as:** Singh, P. (2026), J0706-5057 v0.1.0, Zenodo, [doi:10.5281/zenodo.25543987](https://doi.org/10.5281/zenodo.25543987)

**Status: unrefereed candidate, not peer reviewed, no spectrum yet. Not submitted to any journal or ATel as of 22 Dec 2026.**

## One-paragraph summary
The star was bare (no dust, no disc) from 2010 until April 2019. Between 2 May and 7 July 2019 it
acquired hot dust (about 900 K, up to 22-26 per cent of the star's light), an ultraviolet and blue
excess (8 times too bright in the near-UV in Feb 2021) and, in Gaia's epoch spectra, the calcium
infrared triplet turned from absorption into emission (about 5 sigma allowing for the extra spread
in the null; 6.6 sigma formal). The dust is still there in SPHEREx data of 22 Nov 2026.
Gas falling on the star plus hot dust means either a shredded planet/planetesimal or a hidden
cold disc that restarted. The data in hand cannot tell these apart. A spectrum can.

## Where to start
| File | What |
|---|---|
| [docs/DISCOVERY_NOTE.md](docs/DISCOVERY_NOTE.md) | Full timeline, interpretation, kill tests, novelty (Claude's write-up) |
| [docs/S7_REPORT.md](docs/S7_REPORT.md) | Independent analysis by a second agent (S7): Gaia epoch photometry/astrometry/spectra, TESS, SkyMapper |
| [docs/CAVEATS_AND_NOVELTY.md](docs/CAVEATS_AND_NOVELTY.md) | What is and is not established; exactly which archives were searched, which were not |
| [docs/TWEET_DRAFT.md](docs/TWEET_DRAFT.md) | Draft posts and a priority checklist |
| `figures/` | Summary figure and all supporting plots |
| `code/claude/`, `code/s7/` | Analysis scripts of the two independent reductions; `code/scoop.py` is the prior-claim checker |
| `data/` | Small derived tables, Gaia DR4 epoch data, SPHEREx and WISE tables, archive-check logs |

## Reproducing
Scripts were written to run inside the original working tree (`space/front/dyson/j0706/`) and
use relative paths for `data/`, `out/` and `tess/`. TESS FITS cutouts (306 MB) are **not** included;
`code/s7/tess_dl.py` and `code/claude/tess.py` re-download them from MAST. All input data are public
(WISE/NEOWISE, Gaia DR4, TESS, SkyMapper DR4, SPHEREx, 2MASS, GALEX). Expect to adjust paths.

## Honesty box
- The claim "calcium-rich, hydrogen-poor" is **not** supported. The Halpha limit is -0.2 +- 4.1 A
  at Gaia XP resolution (3-sigma upper limit 12 to 20 A), too coarse to call the gas hydrogen-poor.
- Age (about 50 Myr, IC 2391 corona, BANYAN 0.80) is probable, not established. S7's own UVW
  comparison found no young-group match.
- Not excluded: an unresolved cool companion inside 0.35 au; a late accretion restart.
- Not checked: Gemini archive (login required), AAVSO forum, private follow-up lists, ATel/RNAAS
  as of the time of writing.
- The star itself is catalogued (SIMBAD emission-line star; VarWISE long-period variable). The 2019 switch-on is what we found no earlier report of.
- Not checked at last run: TNS (403), SIMBAD (error), rubin.community, Gemini.
- Search for prior work is a snapshot. Other people post similar finds within days.

## Credit
Analysis by AI agents (Claude, Anthropic; a second Claude agent "S7") directed by the repository owner,
using public archive data. Please cite the underlying surveys (Gaia, WISE/NEOWISE, TESS, SkyMapper,
SPHEREx). Code and text: MIT License (see `LICENSE`), copyright Pious1020.
