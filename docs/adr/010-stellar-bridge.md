# 010 — The stellar bridge: stars and cosmic time

**Status**: Accepted (the maintainer, 2026-12-22: "Accept all, start part 1"). The part to leave out if 2.1.0 has to
shrink
**Date**: 2026-12-22

## Context

brahmanda knows how much time passes between two redshifts. tara knows how long a star of a given mass and metallicity lives. Two questions need both: which stars of an old population are leaving the main
sequence now, and when was a star born that dies at a given redshift.

## Decision

`src/stellar.cyr`, on tara 2.1.2, as `dist/brahmanda-stellar.cyr`: two functions, no record and no JSON.

| Function | Gives |
|---|---|
| `brahmanda_stellar_turnoff_mass(out, z, z_form, metallicity, c, err)` | the initial mass, in M☉, of the stars that leave the main sequence at z, in a population born at z_form |
| `brahmanda_stellar_birth_redshift(out, mass, metallicity, z, c, err)` | the redshift at which a star of that initial mass was born, if it dies at z |

The time is the core's march over ln(1 + z). The first bisects tara's main-sequence life down to neighbouring f64s; that life fell strictly with mass at 61 metallicities and 20,001 masses each. The second
inverts the core's time integral by Newton's steps, held inside a bracket. By the draft, for Planck 2018:

| | Z = 0.02 | Z = 0.0001 |
|---|---:|---:|
| turnoff today, born at z = 10 | 0.9519 M☉ | 0.8036 M☉ |
| turnoff at z = 2, born at z = 10 | 1.4876 M☉ | 1.2530 M☉ |
| birth of an 8 M☉ star that dies at z = 2 | z = 2.0268 | z = 2.0258 |

The turnoff masses agree to 1e-15 with tara's reference model and a time integral written apart from the bridge.

**Refused:** a metallicity outside 0.0001 to 0.03, tara's range, where tara itself would take the nearest end; a mass outside 0.1 to 100 M☉; a z_form not above z; a population too young or too old for any
star in that range to be leaving; and a star that outlives the universe.

**Checks:** at 256 bits the draft's worst are 2.12 and 2.15 over 1 + conditioning, on 160 and 188 rows (K = 16). For the turnoff the truth works out tara's main-sequence formula too, from its
coefficients; for the birth it takes tara's life as given. Then as [008](008-how-bridges-are-built.md) has it.

**What the comments have to say:**

- The life is that of a star that keeps its mass. With tara's winds it is 5.7 % longer at 60 M☉ and Z = 0.02, and 6.8 % shorter at Z = 0.0001; near 1 M☉ the difference is small.
- A birth redshift is not checked against when the first stars formed. A 0.9732 M☉ star of Z = 0.02 that dies today comes out at z = 144.
- The fits rest on models of 0.5 to 50 M☉ (Hurley, Pols & Tout 2000). Above 50, where a star leaves the main sequence within some 4.5 million years, they are extrapolated; below 0.5
  every star outlives the universe, and is refused.
- **No published value tests the join.** Star clusters test tara's fit, not the bridge.

**Held until tara has what they need.** The study built these too:

| Function | Why it waits |
|---|---|
| the rate of core collapses at z | its integral misses K = 16 by six orders of magnitude or more, because the masses at which tara's lives bend are private to it. Up to z = 2 the stars' lives move the rate by less than 1 % from a constant times ψ(z), which the core has |
| the remnants of a population, and the census of all stars that ever formed | the least mass that leaves a black hole depends on where the search starts: 20.7 or 21.3 M☉ at Z = 0.021. tara's 2.5 plans "metallicity-dependent remnant type boundaries", and its 2.10 populations |

## Consequences

- **Positive** — two answers that no sibling has, at some 41 and 97 µs a call (the draft, x86_64).
- **Negative** — it is thin: an inverse of tara's life at a time that brahmanda supplies, and one of brahmanda's time at a life that tara supplies.
- **Negative** — tara's isochrones, when they come, may take over the first.

## Alternatives considered

- **Leave both to the caller**: `brahmanda_age_of_universe` twice, a difference, and a search. The difference loses digits for short lives, and the search is what each caller would write again.
- **Only the redshift a given time before z**, in the core. It is worth having, and is on the roadmap by 008. It answers half of the second question and none of the first.
- **All six functions of the study.** Four fail the house's gate or rest on tara's unfinished parts.
