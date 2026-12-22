# Draft posts (not sent)

Attach `figures/j0706_discovery.png` to post 1. Replace `<REPO URL>` once the repo is public.
Wording is deliberately "candidate": the data support the event, not the cause.

**1/**
A quiet red dwarf 544 light-years away, 2MASS J07064804-5057505, switched on in mid-2019. Bare star until April, then hot ~900 K dust, a big blue/UV excess and calcium emission, as if material is falling on it. Still glowing in Nov 2026. Candidate, from public archives. 🧵

**2/**
Two readings: a planet or planetesimal shredded near the star, or a hidden cold disc that restarted. I can't separate them without a spectrum. Caveats: the calcium emission is ~5 sigma, the ~50 Myr age is probable not proven, an unseen close companion isn't excluded.

**3/**
Built from WISE/NEOWISE, Gaia DR4 epoch data, TESS, SkyMapper and SPHEREx by AI agents (Claude) under my direction. I searched arXiv, Zenodo, Skydex, ADS, TNS, SIMBAD and the ESO archive and found nothing as of 22 Dec. If you know of prior work, tell me. Code and data: <REPO URL>

**4/**
Ask: anyone with a southern optical spectrograph. Gaia DR4 5504778498598579968, G = 16.0, RA 106.70019 Dec -50.96405. Halpha profile, lithium, radial velocity would settle a lot.

## Do not say
- "100% mine" / "no one else is looking": we found no one, we did not prove no one. Earlier this week two "unreported" finds had been posted by others.
- "hydrogen-poor": not shown.
- "discovery of a shredded planet": the cause is open.

## Priority checklist (your call, none done)
1. Make the repo public and archive it on Zenodo (gets a DOI and timestamp; this is how the other finds were stamped). Needs a license and your author name.
2. Re-run `python3 code/scoop.py 106.70019 -50.96405 5504778498598579968 J07064804-5057505` right before posting.
3. Optional: ATel (rapid, citable) or an RNAAS note.
4. Optional: spectrum request (SOAR, SALT, ESO DDT, Las Cumbres) once public.
