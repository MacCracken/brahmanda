# 008 — How the bridges are built, and which 2.1.0 holds

**Status**: Accepted (the maintainer, 2026-12-22: "Accept all, start part 1"). It amends §11 of the
[port plan](../development/brahmanda-port-plan.md), which named one bridge, hisab-mimamsa's scale 5
**Date**: 2026-12-22

## Context

The port plan leaves 2.1.0 to the bridges and names one: hisab-mimamsa's scale 5, "once it is ported". hisab-mimamsa is still Rust 1.0.1, so there is
nothing to call. Its port waited for hisab 3.6.0, which is out, and its own plan counts 13 parts.

Two siblings that brahmanda can meet today are Cyrius libraries: falak 2.1.1 (orbits) and tara 2.1.2 (stars). falak's ADR 012, tara's 006 and jyotish's 008
say how such bridges are built. This record says what brahmanda takes from them, and what 2.1.0 is; [009](009-orbital-bridge.md) and
[010](010-stellar-bridge.md) say what each bridge carries.

A probe on 2026-12-22 built brahmanda 2.0.1, tara 2.1.2, falak 2.1.1 and a draft of both bridges into one program at brahmanda's pin:

- They fit with no warning, in 232 KB with dead code removed. No name of one is another's.
- It prints the same on x86_64, aarch64 (qemu) and Windows (wine).

**Nobody has asked for either bridge.** kiran 1.0.0 only re-exports modules of brahmanda's, agnosai 2.8.7 never mentions it, and joshua has no repository
here. They would be groundwork.

## Decision

**2.1.0 is two small bridges**, `orbital` on falak and then `stellar` on tara, each in its own part. If the release has to shrink, `stellar` goes.

They are built as falak's are:

- **A bridge answers what neither library answers alone.** It does not rename a sibling's function, nor offer a second version of one.
- **It calls public names only of the sibling.** Of brahmanda it may use the private helpers, since the core and its bridges come from one tag.
- **The core does not change** for a bridge, and gains no dependency by one. Each is one file, `src/<name>.cyr`, and one bundle, `dist/brahmanda-<name>.cyr`, which
  a program lists after `dist/brahmanda.cyr`, beside the sibling. Who uses none pays nothing.
- **In `cyrius.cyml`**: an optional `[deps.<sibling>]` at a released tag, `[features] <name> = ["<sibling>"]` and `[lib.<name>]`. `lib/` grows by 448 KB for
  falak and 328 KB for tara, from 7.6 MB. The features are for this checkout and do not reach a consumer: a program that uses a bridge lists the sibling in its own manifest.
- **Checked as the core is** ([ADR 004](004-two-gates-truth-and-bits.md)): the truth at 256 bits within K = 16 and the model at 0 ulp, golden rows on three targets,
  published values where there are any, planted faults, benches, JSON for a new record type, an example and a section of the guide. **What cannot meet K = 16 waits.**

And four rules that the probes showed are needed here:

- **Error codes.** `BRAHMANDA_ERR_INVALID_STRUCTURE` (2) for a redshift or a halo, `BRAHMANDA_ERR_INVALID_GALAXY` (1) for a star's mass or metallicity. The core is split over a
  negative redshift, and stays as it is.
- **A record's field names its unit**, as the core's do. falak works in metres and brahmanda in kpc, so `r_s_m` stands beside `r_s_kpc`.
- **Metallicity is the mass fraction Z** in the stellar bridge, and 12 + log(O/H) in the core. Each comment says which.
- **The name `brahmanda_stellar_mass_density` is the core's**, not the stellar bridge's. The guide is to say so (part 3).

**hisab-mimamsa owns the scale 5 bridge.** It is the library that takes brahmanda's numbers in; its plan's §12 already lists the bridge, and bhava's roadmap assigns it the wiring.
Two claims would end in two bundles. brahmanda's plan and roadmap say so, and hisab-mimamsa's ADR 003, by which its bridges import nothing, needs a line of its own then.

**What the probes found missing in the core goes on the roadmap**, each item with its own ADR when it comes, and not in 2.1.0:

- the redshift a given time before z, which the stellar bridge carries as a private helper until then;
- the mass of the Local Group from the approach of Andromeda (Kahn & Woltjer's timing argument). It needs hisab's rule and no falak: over 400 drawn cases the two ways agree
  to 15.2 units of 2^-53. bhava's roadmap asks brahmanda for the Andromeda approach;
- Dutton & Macciò's concentration at z > 0, with R₂₀₀ at that z. The core has their fit for z = 0, which gives 8.36 for 1e12 M☉ where theirs at z = 2 is 4.18.

bhava also asks brahmanda for the Milky Way's structure, a catalogue of the Local Group and the Laniakea flow. Those are data and core work. The catalogue joins the
timing argument on the roadmap; the other two are listed as not planned until someone takes them up.

**2.1.0's parts**, each ending with a summary and a request to commit:

1. The manifest, and `scripts/gates.sh`: its test for a name that nothing defines has to stop at the core's bundle, as falak's does, because a bridge's bundle always has such
   names. *(Done 2026-12-22, with what trying it showed. A name that nothing defines is still found when a program builds the bridge, so each bridge must have an example
   that does. And plain `cyrius deps --locked` skips an optional dependency: a tag moved in `cyrius.cyml` alone passed it, as did a feature that named no dependency. The gate
   now asks with every feature on, and counts what is resolved; and once without, where only hisab may be, since nothing else would notice that a bridge's library was no
   longer optional. Each `[lib.<name>]` joins with its source file.)*
2. `orbital`.
3. `stellar`.
4. Two corrections to the guide that the scale 5 study found (below), the full gate on three targets, and `VERSION` on the maintainer's word. *(Done 2026-12-22.
   The release's text, which named hisab alone, now names each bridge's library too, by what `cyrius.cyml` says.)*

The corrections: φ* is divided by the cube of the h that *the paper* assumed, not the cosmology's, and the answer is then in that paper's masses. With 0.674 for a paper's
0.7 the stellar mass comes out 0.01 dex too high for a halo of 1e14 M☉ and 0.12 for one of 1e11 (φ* = 0.004 Mpc⁻³, log M*₀ = 10.65, α = −1.2); and Tremonti's metallicity fit is for 8.5 < log M* < 11.5, which only the source says today.

The toolchain stays at 6.7.24, though 6.8.0 is out: a pin moves in a release of its own.

## Consequences

- **Positive** — the first three answers that need brahmanda and a sibling both, checked once, and the way of building them settled for those that follow.
- **Negative** — about 190 lines of code that no known program calls yet.
- **Negative** — a sibling's new release reaches brahmanda only when its tag is moved here. tara is about to move: remnants (2.5) and populations (2.10) are on its roadmap.
- **Negative** — `cyrius distlib --all` writes the bridges' bundles and then exits 1, because a bridge does not compile without the core. `distlib --check` passes, and
  is what the gates and the release use.
- **Neutral** — consumers of the core see no change from 2.0.1.

## Alternatives considered

- **Port hisab-mimamsa first**, and make scale 5 the first bridge. It keeps the plan as written and has the one named user, bhava. It puts 2.1.0 behind a port of 13 parts. This is the real alternative.
- **`orbital` alone.** It saves tara's 328 KB and one tag to follow. It gives up two answers that no sibling has.
- **A scale 5 bundle now**, of plain numbers. The study built one: of its nine outputs seven are brahmanda's own calls or numbers passed through, and it can only guess
  at the shape hisab-mimamsa's port will have.
- **A looser bound than K = 16 for integrals over tara's stars.** It would let a supernova rate in. The study's is 3e7 to 5e8 units of 2^-53 from converged, because the masses at which tara's
  lives bend are private to it. A first bridge that bends the rule would be hard to undo.
