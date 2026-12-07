# FOOT simulations

Source `sim/sourceme.sh` in the build shell, then build from the repository root.

```sh
cmake -S sim -B sim/build
cmake --build sim/build -j4
sim/build/reactions/reactions --which=1,2 --probability 0.3,0.7 --events 10000 --save=root,pdf --info=boron
```

## Prompt decays

`--list` defaults to [reaction_list.json](reactions/reaction_list.json). The list
references the FOOT setup, the intrinsic resolution file, and the incident beam
profile in [experiment.json](config/experiment.json). Use `--setup`, `--covariance`,
or `--experiment` to override those paths. `--energy-per-u` overrides the mean
energy at the centre of the transverse beam profile. The entrance generator
samples the x/y spot and the energy spread at fixed x, then adds the x-dependent
dispersion to the energy.

Each incident particle is assigned at most one reaction channel. Geant4
transports it to a uniformly sampled depth in the Be slab, which spans the
transverse world. The excited mother inherits the projectile's local velocity.
Excitations are sampled in keV from a Breit–Wigner within five widths of the
nominal value and above threshold. Prompt decay uses unweighted phase space.
The two-proton model omits intermediate resonances and final-state interactions.

Silicon midplane crossings are smeared with the intrinsic resolutions, and the
fit uses three or four complete X/Y pairs. The downstream target face is z = 0
in the fit. With `--scaling`, reconstructed ρ uses the same depth and dispersion
estimate as `quick/hit/physics.cc`, referenced to the simulation's nominal beam
energy. Track association uses the simulated daughter identities.

`--close-hit-merging` removes individually unresolved measurements when daughter
crossings are less than three effective strip pitches apart in the measured
coordinate. Both branches use the same generated events and smeared hits.
The `Acceptance` canvas shows survival versus generated ρ, and
`MergingComparison` overlays the selected reconstructed spectra when merging is
enabled.

Use `--save=root` to write the canvases under
`autosave/simulated/reactions/root`. Use `--info` to add directory components.

## Scattering-only transport

See [the transport notes](transport/README.md) for `foot_transport` and
`analyse_transport`, geometry inputs, plots and resolution studies.
