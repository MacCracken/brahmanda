# The bridges

A bridge is a bundle of its own that joins brahmanda to another AGNOS library and answers what neither answers alone
([ADR 008](../adr/008-how-bridges-are-built.md)). A program that uses none pays nothing for them.

| Bundle | Adds | Stands on |
|---|---|---|
| `dist/brahmanda-orbital.cyr` | where a satellite galaxy has been in its halo, and where it goes | falak 2.1.1 |
| `dist/brahmanda-stellar.cyr` | which stars an old population has left, and when a star that dies was born | tara 2.1.2 |

## Getting one

List the library it stands on before brahmanda, and the bridge after the core:

```toml
[deps.falak]
git = "https://github.com/MacCracken/falak.git"
tag = "2.1.1"
modules = ["dist/falak.cyr"]

[deps.brahmanda]
git = "https://github.com/MacCracken/brahmanda.git"
tag = "2.1.0"
modules = ["dist/brahmanda.cyr", "dist/brahmanda-orbital.cyr"]
```

hisab comes with brahmanda, and falak does not: without its entry the bridge's names have nothing to stand on, and the build says so. The tag of
falak is yours to keep. Another than the one in the table is taken without a word, and is not one that the bridge was tested with.

For `stellar` it is tara in place of falak, with its tag and `dist/tara.cyr`, and `dist/brahmanda-stellar.cyr` after the core. A program can have both.

Keep `dce = true` under `[build]`: it leaves out of your program what it never calls.

## orbital

falak follows a body under any pull that it is given. `brahmanda_orbital_pull` is the pull of an NFW halo, and of dark energy if you ask for it.

```cyrius
var c: BrahmandaCosmology;
var p: BrahmandaHaloProperties;
if (brahmanda_cosmology_planck2018(&c) != BRAHMANDA_ERR_NONE) { return 1; }
if (brahmanda_halo_properties_from_mass(&p, 1500000000000.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }

# 6e10 M☉ of that are the galaxy's stars, which falak takes as its own μ, at the centre.
var stars: f64 = 60000000000.0;
p.m_vir_msun = p.m_vir_msun - stars;
var mu: f64 = BRAHMANDA_G * (stars * BRAHMANDA_M_SUN);

# A halo that ends at 300 kpc, without dark energy.
var halo: BrahmandaOrbitalHalo;
if (brahmanda_orbital_halo(&halo, &p, 300.0, 0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }

# Leo I: 260.6 kpc from the centre, leaving at 167.9 km/s, with 101 km/s across.
var s: FalakStateVector;
memset(&s, 0, sizeof(FalakStateVector));
s.position.x = 260.6 * BRAHMANDA_KPC_M;
s.velocity.x = 167900.0;
s.velocity.y = 101000.0;

# Half a billion years ago, by steps of a million years.
var myr: f64 = 31557600000000.0;
var code = falak_propagate_cowell(&s, &s, mu, -500.0 * myr, myr, &brahmanda_orbital_pull, &halo, 0);
if (code != FALAK_ERR_NONE) { return 1; }
var r2: f64 = s.position.x * s.position.x + s.position.y * s.position.y + s.position.z * s.position.z;
var r: f64 = f64_sqrt(r2) / BRAHMANDA_KPC_M;
fmt_float(r, 1);                              # 166.9
println(" kpc from the centre");
```

| Function | Gives |
|---|---|
| `brahmanda_orbital_halo` | the halo in falak's units, from the core's `BrahmandaHaloProperties` or from one that you fill with a measured mass, scale radius and concentration |
| `brahmanda_orbital_pull` | its pull at a place. It is for `falak_propagate_cowell`, which takes `&brahmanda_orbital_pull` and the halo |
| `brahmanda_orbital_halo_eq`, `_to_json`, `_from_json` | as for the core's records |

- **You say where the halo ends**, and it matters more than anything else here. An NFW halo's mass grows without end, so some authors cut it at the
  virial radius and some do not. In leo_i.cyr's halo, 1.5e12 M☉ within 299 kpc at a concentration of 9.56, Leo I turns back at 1,131 kpc with a cut
  there, and at 724 without. (The halo above has that mass within 242 kpc: 799 with its cut and 622 without.) The core's own `r_vir_kpc` is the radius of
  200 times the critical density; other definitions put it further out.
- **The mass is all of it**, the stars too, inside `concentration` times `r_s_kpc`. `r_vir_kpc` is not read: for a measured mass and virial radius set
  `r_s_kpc` to the radius over the concentration, as leo_i.cyr does. An edge further out takes in more: the galaxy above has 1.7e12 M☉ within 300 kpc.
- **The stars** can be falak's μ, once you have taken them off the halo, as above. They are then a point, which is right only well outside the galaxy's
  disc. If you do not give them, give a μ of 1.0: falak wants one above 0, and that is nothing at these distances.
- **The halo is today's and stands still.** Halos were smaller, so a run many billion years back says less than its digits do.
- **There is no dynamical friction.** Light satellites such as Leo I hardly feel it. The Magellanic Clouds and the Sagittarius dwarf do, and for them the
  answer is wrong, while falak reports success.
- **Places and velocities are about the galaxy's centre**, in metres and m/s. No AGNOS library turns a place on the sky into one yet.
- **Dark energy** has to be a cosmological constant (w₀ = −1, w_a = 0) and not negative. The push of any other changes with time. In
  leo_i.cyr's halo it takes some 5 % off the pull at 500 kpc and 12 to 18 % at 724. It balances the pull at 1.28 Mpc with the cut and at 1.62 without,
  and what passes that on its way out does not come back.
- **The step** is yours, as always with `falak_propagate_cowell`: halve it and compare. Without an edge the error falls to a sixteenth each time, once a
  step is short beside the time that the closest approach takes. With the stars as μ a million years is, for an approach of 5 kpc, and is not for one of
  half a kiloparsec. An orbit that crosses the edge meets a bend in the pull there, and gains less.
- **What falls straight into the centre** gains only a factor of two, since the halo's pull turns round there at full strength. If the stars are falak's μ
  it has no answer at any step: a point throws it out of the galaxy, and falak reports success.
- **A halo that no function made** can hold anything, one read from JSON too. If it is no halo, `falak_propagate_cowell` returns `FALAK_ERR_MATH`.

[leo_i.cyr](../examples/leo_i.cyr) finds Leo I's last closest approach and its next farthest one, in three such halos.

## stellar

brahmanda knows how much time passes between two redshifts, and tara how long a star lives. This bridge joins them.

```cyrius
var c: BrahmandaCosmology;
if (brahmanda_cosmology_planck2018(&c) != BRAHMANDA_ERR_NONE) { return 1; }

# A galaxy at z = 1 that made its stars at z = 3, as metal-rich as the Sun: the heaviest left on the main sequence.
var heaviest: f64 = 0.0;
if (brahmanda_stellar_turnoff_mass(&heaviest, 1.0, 3.0, 0.02, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
fmt_float(heaviest, 2);                       # 1.36
println(" M_sun");

# A star of 8 M☉ that dies at z = 2 was born at:
var born: f64 = 0.0;
if (brahmanda_stellar_birth_redshift(&born, 8.0, 0.02, 2.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
fmt_float(born, 3);                           # 2.027
println("");
```

| Function | Gives |
|---|---|
| `brahmanda_stellar_turnoff_mass` | the initial mass of the stars that leave the main sequence at z, in a population all born at `z_form`. The heavier ones have left it |
| `brahmanda_stellar_birth_redshift` | the redshift at which a star of a given initial mass was born, if it dies at z |

`brahmanda_stellar_mass_density` is not of this bridge. It is the core's: the mass of all the stars formed from z = 10 to z, in M☉ per comoving Mpc³,
with nothing taken off for those that have died since.

- **The metallicity is a mass fraction**, Z, as tara's `tara_sse_*` functions take it, with 0.02 for the Sun. A `TaraStar`'s `metallicity` is [Fe/H] in
  dex, and is not this number: 0.0 is refused, but 0.02 is taken for a Z. The core's `brahmanda_mass_metallicity_tremonti` and `_z` give 12 + log(O/H)
  instead, and the bridge does not turn one into the other: that takes the Sun's own oxygen, on which papers differ. Outside 0.0001 to 0.03 the bridge refuses, where
  tara by itself takes the nearest end.
- **The two lives are not the same.** A turnoff counts the main sequence alone. A birth counts all of the star's life, until its
  remnant forms or nothing is left of it.
- **A star keeps its mass here.** With tara's winds a star of 60 M☉ lives 5.7 % longer at Z = 0.02, and 6.8 % shorter at Z = 0.0001. Near 1 M☉ the
  difference is small. From 1.44 M☉ to some 5 or 6 a star that keeps its mass ends in a supernova that leaves nothing, where one with winds leaves a white
  dwarf, up to 1 % sooner.
- **A birth is not held to when the first stars formed.** In the Planck 2018 cosmology a star of 0.9732 M☉ and Z = 0.02 that dies today comes out at
  z = 144, before there were any. Compare it with the redshift that you hold to be the first.
- **tara's fits rest on models of 0.5 to 50 M☉** (Hurley, Pols & Tout 2000). From 50 to 100, where a star leaves the main sequence within some 4.5 million
  years, they are extrapolated. Below 0.5 a star lives more than five times as long as the universe has, and the bridge says that it outlives it.
- **No published value tests the join.** tara holds its lives to Hurley's own code, and the suites here hold the time between two redshifts to its exact
  value.

| Refused with | When |
|---|---|
| `BRAHMANDA_ERR_INVALID_GALAXY` | the metallicity is outside tara's range, or the mass outside 0.1 to 100 M☉ |
| `BRAHMANDA_ERR_INVALID_STRUCTURE` | a redshift is below 0, or `z_form` is not above z |
| `BRAHMANDA_ERR_COMPUTATION` | no star of 0.1 to 100 M☉ is leaving the main sequence then, since the population is too young or too old; the universe never was at `z_form`, or it is above 1.3e154; the star lives longer than the universe is old, or so nearly as long that no redshift can be given; or it was born past z = 8e149, as it can be in a universe of dark energy alone |

[old_stars.cyr](../examples/old_stars.cyr) follows such a galaxy down to today, and tells when the stars that die in one were born.
