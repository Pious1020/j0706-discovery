# Draft posts (not sent)

Attach `figures/j0706_discovery.png` to post 1. Replace `<REPO URL>` once the repo is public.
Wording is deliberately "candidate": the data support the event, not the cause.

**1/**
A quiet red dwarf 544 light-years away, 2MASS J07064804-5057505, switched on in mid-2019. Bare star until April, then hot ~900 K dust, a big blue/UV excess and calcium emission, as if material is falling on it. Still glowing in Nov 2026. Candidate, from public archives. 🧵

**2/**
Two readings: a planet or planetesimal shredded near the star, or a hidden cold disc that restarted (the disc is the main rival). The star is known (SIMBAD: emission-line star); the 2019 switch-on isn't, as far as I can find. I can't separate them without a spectrum. Caveats: the calcium emission is ~5 sigma, the ~50 Myr age is probable not proven, an unseen close companion isn't excluded.

**3/**
Built from WISE, Gaia DR4, TESS, SkyMapper, SPHEREx by AI agents (Claude) under my direction. I found no earlier report of the switch-on in arXiv, Zenodo, Skydex, ADS or the ESO archive. TNS, Gemini, rubin.community: couldn't check. Prior work? Tell me. Code/data: <REPO URL>

**4/**
Ask: anyone with a southern optical spectrograph. Gaia DR4 5504778498598579968, G = 16.0, RA 106.70019 Dec -50.96405. Halpha profile, lithium, radial velocity would settle a lot.

## Do not say
- "new star": SIMBAD has it as an emission-line star and VarWISE as a long-period variable. Only the 2019 switch-on is unreported.
- "clean everywhere": TNS and SIMBAD failed on the last run; rubin.community and Gemini were never checked. ADS does not index Zenodo/Skydex posts, so its 0 hits prove little.
- "100% mine" / "no one else is looking": we found no one, we did not prove no one. Earlier this week two "unreported" finds had been posted by others.
- "hydrogen-poor": not shown.
- "discovery of a shredded planet": the cause is open.

## Priority checklist (your call, none done)
0. The user decides whether, when and under which name to upload anything (Zenodo, ATel and RNAAS need the user's own account). Main agent (22 Dec 12:52 CST) agrees with the wording changes above.
1. Make the repo public and archive it on Zenodo (gets a DOI and timestamp; this is how the other finds were stamped). Needs a license and your author name.
2. Re-run `python3 code/scoop.py 106.70019 -50.96405 5504778498598579968 J07064804-5057505` right before posting.
3. Optional: ATel (rapid, citable) or an RNAAS note.
4. Optional: spectrum request (SOAR, SALT, ESO DDT, Las Cumbres) once public.

---

# Variant B: lowercase, blunt, hacker-ish (style guessed; the two X profiles could not be read)

**1/** (attach figure)
a red dwarf 544 light-years away sat there as a boring bare star for 9 years. then in mid-2019 it lit up: ~900 K dust, a big blue/UV excess, calcium flipping into emission. still glowing in nov 2026. from public archives (WISE, Gaia, TESS). 2MASS J07064804-5057505

**2/**
two options: a planet got shredded next to the star, or a hidden cold disc restarted. the data can't split them. calcium emission is ~5 sigma, the ~50 Myr age is probable not proven. candidate, not a verdict.

**3/**
analysis by AI agents (claude) on public data, i steered. no earlier report of the switch-on in arxiv, zenodo, skydex, ADS, ESO archive. couldn't check TNS, gemini, rubin.community. if someone posted it already, tell me. code + data: <REPO URL>

**4/**
if you have a southern spectrograph: Gaia DR4 5504778498598579968, G=16.0, RA 106.70019 Dec -50.96405. halpha, lithium, RV would settle most of it.
