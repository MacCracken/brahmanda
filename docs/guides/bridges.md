# The bridges

A bridge is a bundle of its own that joins brahmanda to another AGNOS library and answers what neither answers alone
([ADR 008](../adr/008-how-bridges-are-built.md)). A program that uses none pays nothing for them.

| Bundle | Adds | Stands on |
|---|---|---|
| `dist/brahmanda-orbital.cyr` | where a satellite galaxy has been in its halo, and where it goes | falak 2.1.1 |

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
