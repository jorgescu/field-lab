# Field Lab — Inspectable Electromagnetic Systems

An interactive scientific workbench for exploring electromagnetic fields, numerical simulations, physical assumptions and reproducible computational evidence.

[Open Field Lab](https://jorgescu.github.io/instruments/field-lab/) · [Paper Lab and the scientific CLI](https://github.com/jorgescu/paper-lab)

Start with Interface. Click the space–time map where the packet splits. Switch to **Coarse mesh** and compare the two reflection targets under Verification. **Run carrier sweep** repeats that measurement at nine frequencies. In Cavity, compare the node spacing with the free-mode frequency. Convergence holds physical time fixed as the grid doubles. Meep displays a recorded 2D run.

## Reproduce

From the Field Lab repository root, use Node 24.22.3. No npm packages are needed.

```sh
node build.mjs field-lab
node --test tests/native.cjs
sha256sum -c build.sha256
node -e "console.log(JSON.stringify(require('./evidence/schneider.json').study.model_spec.parameters))" | node field-lab/run.cjs
```

Open `dist/field-lab/index.html` directly. This proposal adds uniform Ohmic loss to **Propagation**. Set **Conductivity** to `0.005` S/m and select **Run experiment** to compare attenuation with the lossless reference. Browser exports identify the executable by SHA-256.

The CLI replays lossless presets only. The records in `evidence/` retain their original source hashes. The historical interface benchmark produced Re Γ = −0.330675 against −1/3. The coarse grid gave −0.244769, outside the fixed continuum tolerance. The 1D solver omits transverse geometry and physical measurements. The virtual loop has no connection to a real controller.

Read [the numerical method and external solvers](https://github.com/jorgescu/field-lab/blob/main/docs/physics.md) and [the upstream integration matrix](https://github.com/jorgescu/paper-lab/blob/main/docs/upstream.md). Native CST requires a licensed Windows installation and has not run here. Meep is a separate solver with a different model and units.

Original work by Jorge. No outbound license is assigned to the original code. The unchanged Neil2DP runner retains its MIT notice in `vendor/neil/LICENSE`.

![Field profile and space–time map](https://jorgescu.github.io/instruments/field-lab/preview.png)

The [v1.0.0 release ZIP](https://github.com/jorgescu/field-lab/releases/tag/v1.0.0) includes sources, the standalone page and screenshots. Unzip and open `dist/field-lab/index.html`. The [v1.0.0 joint package](https://github.com/jorgescu/paper-lab/releases/tag/v1.0.0) supports offline navigation between instruments. Both packages predate the conductive solver. Build this checkout to test it.
