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

The time is the core's march over ln(1 + z). The first bisects tara's main-sequence life down to neighbouring f64s; that life fell strictly with mass at 61 metallicities and 20,001 masses each (between neighbouring f64s its last digits do not, so a mass a few units heavier in the last place can live as long). The second
inverts the core's time integral by Newton's steps, held inside a bracket. For Planck 2018:

| | Z = 0.02 | Z = 0.0001 |
|---|---:|---:|
| turnoff today, born at z = 10 | 0.9519 M☉ | 0.8036 M☉ |
| turnoff at z = 2, born at z = 10 | 1.4876 M☉ | 1.2530 M☉ |
| birth of an 8 M☉ star that dies at z = 2 | z = 2.0268 | z = 2.0258 |

The suite holds each to its exact value within 2e-15.

The bridge's integrals start at 1/(1 + z), rounded, as the core's age does. Where dark energy is steep (w₀ above some 25) and z small, that rounding alone took both answers past K = 16, by up to
some 60 units. So the bridge carries it: the
sliver between the rounded start and the true one is taken off one end of the integral and put on the other. *(Found by the review of part 3.)*

**Refused:** a metallicity outside 0.0001 to 0.03, tara's range, where tara itself would take the nearest end; a mass outside 0.1 to 100 M☉; a z_form not above z; a population too young or too old for any
star in that range to be leaving; a star that outlives the universe; a z_form above 1.3e154, whose square is past an f64; and a birth past z = 8e149, where the core's terms leave an f64's range, or whose life is the
universe's age to the last digits.

**Checks:** at 256 bits, over two draws of 200 rows for a turnoff and 400 for a birth, the worst are 2.2 and 2.9 over 1 + conditioning, and 2.5 and 6.7 where the expansion loiters or dark
energy all but stops the clock for a while (K = 16). For the turnoff the truth works out tara's main-sequence formula too, from its coefficients. Its x is that of Hurley's SSE code and not the
paper's eq. 6, from which it differs by up to 0.84 % between Z = 0.001 and 0.01, less than the fit's own error. For the birth the truth takes tara's life as given. Both lives of 515 stars, worked out by
tara's own reference model from its pinned tag (`scripts/oracle/tara_lives.py`), are held bit for bit. Then as [008](008-how-bridges-are-built.md) has it.

**What the comments have to say:**

- The life is that of a star that keeps its mass. With tara's winds it is 5.7 % longer at 60 M☉ and Z = 0.02, and 6.8 % shorter at Z = 0.0001; near 1 M☉ the difference is small.
- A birth redshift is not checked against when the first stars formed. A 0.9732 M☉ star of Z = 0.02 that dies today comes out at z = 144.
- The fits rest on models of 0.5 to 50 M☉ (Hurley, Pols & Tout 2000). Above 50, where a star leaves the main sequence within some 4.5 million years, they are extrapolated; below 0.5
  every star outlives the universe, and is refused.
- **No published value tests the join.** tara's own checks, against Hurley's code, test its fit and not the bridge.

**Held until tara has what they need.** The study built these too:

| Function | Why it waits |
|---|---|
| the rate of core collapses at z | its integral misses K = 16 by six orders of magnitude or more, because the masses at which tara's lives bend are private to it. Up to z = 2 the stars' lives move the rate by less than 1 % from a constant times ψ(z), which the core has |
| the remnants of a population, and the census of all stars that ever formed | the least mass that leaves a black hole depends on where the search starts: 20.7 or 21.3 M☉ at Z = 0.021. tara's 2.5 plans "metallicity-dependent remnant type boundaries", and its 2.10 populations |

## Consequences

- **Positive** — two answers that no sibling has, at some 40 µs a call for a turnoff and 70 to 110 for a birth (x86_64).
- **Negative** — it is thin: an inverse of tara's life at a time that brahmanda supplies, and one of brahmanda's time at a life that tara supplies.
- **Negative** — tara's isochrones, when they come, may take over the first.

## Alternatives considered

- **Leave both to the caller**: `brahmanda_age_of_universe` twice, a difference, and a search. The difference loses digits for short lives, and the search is what each caller would write again.
- **Only the redshift a given time before z**, in the core. It is worth having, and is on the roadmap by 008. It answers half of the second question and none of the first.
- **All six functions of the study.** Four fail the house's gate or rest on tara's unfinished parts.
