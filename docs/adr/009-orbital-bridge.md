# 009 — The orbital bridge: a satellite in a halo

**Status**: Accepted (the maintainer, 2026-12-22: "Accept all, start part 1")
**Date**: 2026-12-22

## Context

brahmanda knows how a halo's mass is spread. falak follows a body under any pull it is given, through a callback (its ADR 011). Neither can say where a satellite galaxy was a billion
years ago; together they can.

## Decision

`src/orbital.cyr`, on falak 2.1.1, as `dist/brahmanda-orbital.cyr`.

| Name | What it is |
|---|---|
| `BrahmandaOrbitalHalo` | an NFW halo in falak's units: `mu_s_m3_s2`, 4πGρ_s r_s³; `r_s_m`; `r_edge_m`, 0 for none; `push_per_s2`, Ω_Λ H₀² or 0 |
| `brahmanda_orbital_halo(out, p, edge_kpc, dark_energy, c, err)` | fills it from a `BrahmandaHaloProperties`: the core's own, or one with a measured mass, scale radius and concentration |
| `brahmanda_orbital_pull(halo, call)` | the pull at a place, for `falak_propagate_cowell`: pass `&brahmanda_orbital_pull` and the halo |
| `_eq`, `_to_json`, `_from_json` | as for the core's records |

The pull is (`push` − `mu_s` m(x)/r³) times the place, with m(x) = ln(1 + x) − x/(1 + x), x = min(r, r_edge)/r_s, and brahmanda's series for small x. Within 1e-10 m of the centre, where falak has no pull of its μ either, the halo has none. falak's own μ is then what
sits at the centre, such as the galaxy's stars.

**The caller says where the halo ends**, and there is no default. An NFW halo's mass grows without end, and two papers on the same galaxy, Leo I, take opposite sides. Each has printed numbers, and
the potential of the pull above meets both (worked out apart from the draft's code; the bridge has no function for the speed of escape):

| | Halo | Published | By this pull |
|---|---|---|---|
| Sohn et al. 2013: cut at the virial radius | 1.0, 1.5 and 2.0e12 M☉: speed of escape at 260.6 kpc | 182, 222 and 256 km/s | 181.7, 221.9 and 255.1 |
| the same with no edge | | larger by 45–55 km/s | larger by 49, 54 and 58 |
| Boylan-Kolchin et al. 2013: the mass outside counts | 7e11 M☉, c = 8: speed of escape at 260.6 kpc | 199.8 km/s, Leo I's own speed, which "places Leo I on a parabolic orbit" | 202, by their radius (94 times the critical density at H₀ = 73) |
| the same, cut at Leo I | | about 160 km/s | 158 |

It matters more than anything else here. In the 1.5e12 M☉ halo the draft and falak turn Leo I back at 1,131 kpc with the edge, and at 724 without it.

**Refused:**

- a mass, scale radius or concentration that is not finite and positive, an edge below 0, and a `dark_energy` other than 0 or 1;
- the push of a cosmological constant below 0, and of dark energy that is none. That changes with time, and falak tells the pull how long the run has gone on, not the date it began at;
- **a record that is no halo, inside the pull**, by a NaN, which falak answers with `FALAK_ERR_MATH`. A record can come from JSON, and a draft without this check carried a satellite 2.4e40 m with
  success.

**Checks:**

- the record and single pulls, on both sides of the edge, at 256 bits within K = 16. Over two draws of 10,000 rows (5,000 for a step) the worst are 2.7 for the record, 2.5 for a pull and 1.9 for a step;
- one step of Cowell's method in a halo at 256 bits, and whole runs bit for bit against the model. That is how falak holds its own integrator;
- whole orbits against the exact period and turning points, as the steps get smaller, one of them crossing an edge;
- the published figures above, and Leo I's last pericentre: 82.8 kpc, 1.09 billion years ago, where Sohn et al. have 90 ± 35 and 1.1 ± 0.1;
- planted faults: no edge, the edge in kpc, r_s below 0, the push twice.

**What the guide has to say:**

- The halo is today's and stands still. Halos were smaller, so a run many billion years back says less than its digits do.
- **There is no dynamical friction.** The pull is right for light satellites such as Leo I, and wrong for the Magellanic Clouds and the Sagittarius dwarf. Friction would be the next function: falak
  already hands over the velocity.
- The state is Galactocentric. No sibling turns a place on the sky into one yet.
- The mass is all that is inside the radius it is named for. Stars given to falak as μ are taken off it first. falak asks for a μ above 0, and 1.0 is nothing at these distances.
- **An edge puts a bend in the pull**, and halving the step then no longer cuts the error by 16. Over 6 billion years of Leo I, going from 500 steps to 1,000 moves the
  end by 5e-8 kpc without an edge and by 3e-4 with one; from 8,000 to 16,000, by 1e-11 and 1e-6.
- What falls straight into the centre is not followed well, and into stars given as μ not at all: they are a point, and falak reports success. *(Found by the review of part 2.)*

## Consequences

- **Positive** — a satellite's past and future in any halo of brahmanda's, on falak's integrator, at some 110 ns a pull (x86_64).
- **Negative** — one record, two functions and JSON, for 448 KB more in `lib/`.
- **Negative** — falak reports success for a run that friction or a growing halo would have changed. Only the guide can say so.

## Alternatives considered

- **Always an edge, or never one.** Either contradicts one of the two papers. With the core's own radius, 200 times the critical density, a forced edge would end a 1.5e12 M☉ halo at 242 kpc, short of where
  Leo I is now.
- **A function that runs the orbit.** It would be `falak_propagate_cowell` again under another name.
- **The timing argument for the Local Group's mass** in this bridge. It does not need falak ([008](008-how-bridges-are-built.md)).
- **Discs and bulges.** They need shapes that brahmanda does not have.
