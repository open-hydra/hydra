# igloo-two-materials — two injected IGLOO materials, each with its own gas species

`test/MI2/cases/igloo-evap`'s closed box (every face a symmetry plane, time accurate, 20 coupling steps of 50 MOSE
iterations) with two IGLOO materials, both injected on the same four DB streams of `[IGLOO-BC]` (20 µm, 1e-6 kg/s
per stream and material, 320 K):

- `water` (constant cp 4184 and rho 997, `h0` the formation enthalpy of liquid water, `p_sat`, `Lv`, `Mv` and the
  vapour cp from the pair `H2O(L)`/`H2O`) evaporates with CEM and Langmuir-Knudsen into `H2O`;
- `C(gr)` (NASA9, rho 2200) burns with IGLOO's `Beckstead` law, the constants of `test/MI2/cases/igloo-burn-box-rx`, to `CO2`
  with the gas's `O2` (`particle-mechanism = c-o2`, the file `c-o2.yaml` of this folder).

The gas is air (N2 0.77, O2 0.23) at 1 atm and 350 K. `INPUT/part-coupling.txt` holds one reaction per
material: the `evaporation` of `water` gives `H2O` 1, the `combustion` of `C(gr)` gives `O2` -2.664 and `CO2` 3.664, so each
gas species the drops change belongs to one material. The graphite burns out in about 5 ms; the water drops would
take about 80 ms, and `time-end = 0.02` stops them with about half their mass, so the two materials hand the gas
clearly different amounts (7.65e-9 and 1.45e-8 kg over the run): a material index swapped anywhere between IGLOO's
per-material rates and the gas species moves every species total by about half.

Each material has its own models, one word each: `evaporation = CEM none` and `combustion = none Beckstead`. In
`[IGLOO-Evaporation]`, `-` gives no value to the graphite. The latent heat, the molar mass and the heat capacity of
the vapour are columns of `part-properties.dat`.

`INPUT/` is what ATLAS writes for `input.ini` and `c-o2.yaml` (`GPB BCB ICB`, gfortran build, two regenerations
identical); `MESH/` is `test/MI2/cases/igloo-evap`'s. Gate: `test/MI2/run.sh igloo-two-materials`.
