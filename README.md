# SpiceSharpBSIM

This repository contains models that can be used with SpiceSharp.

## Using the models in netlists

The `SpiceSharpBSIM.Parser` project adds the models to SpiceSharp-Parser:

```csharp
var reader = new SpiceSharpReader();
reader.UseBSIM1(); // Level 4
reader.UseBSIM2(); // Level 5
reader.UseBSIM3(); // Levels 8 and 49, version 3.0, 3.1, 3.2 or 3.3 (default)
reader.UseBSIM4(); // Levels 14 and 54, version 4.5, 4.6, 4.7 or 4.8 (default)
```

BSIM4 versions before 4.5 use BSIM4.5, and add a warning to the validation results.

BSIM4.8 also supports the patch versions 4.8.0, 4.8.1, 4.8.2 and 4.8.3, and BSIM4.6 supports 4.6.0 to 4.6.5. Without a
patch version, 4.8 is 4.8.3 and 4.6 is 4.6.5. The other BSIM4 versions always use the same patch version (4.5.0 and 4.7.0).

### Models with a minimum and maximum size

BSIM3 and BSIM4 models can be limited to a range of sizes using `lmin`, `lmax`, `wmin` and `wmax`. Add a suffix to the
name of each model, and leave it out for the transistor:

```
M1 d g s b nch W=2u L=0.5u
.MODEL nch.1 NMOS(LEVEL=14 LMIN=0.18u LMAX=1u WMIN=0.5u WMAX=100u ...)
.MODEL nch.2 NMOS(LEVEL=14 LMIN=1u LMAX=10u WMIN=0.5u WMAX=100u ...)
```

- A size that is shared by two models uses the model for which it is the minimum.
- If no model fits, then a model without suffix (`nch`) is used. If there isn't one either, the simulation throws an exception.
- The model is chosen for each simulation, so `.STEP` with a parameter for the width or length works as expected.
  Sweeping the width or length of the transistor directly does not change the model.
- `wmin` and `wmax` are compared to the width of a single finger (`W/NF`) for BSIM4, like HSPICE. Use
  `UseBSIM4(widthPerFinger: false)` or `wnflag=0` on the transistor to compare them to the total width instead, which is the
  default for ngspice.

## Transient noise

All models support the `NoiseTransient` simulation of SpiceSharp, which adds random noise currents to a transient simulation:

```csharp
var tran = new NoiseTransient("tran", 1e-12, 1e-8, 10e9); // Timestep, stop time and maximum noise frequency
tran.NoiseParameters.Seed = 1;
foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
    Console.WriteLine($"{tran.Time} {tran.GetVoltage("out")}");
```

The noise sources use the same equations as the (small-signal) `Noise` simulation, evaluated at the operating point of the
last timepoint. There are a few differences that are needed in the time domain:

- The frequency exponent of flicker noise (`ef`) has to be between 0 and 2.
- The induced gate noise of BSIM4 with `tnoimod=2` is correlated with the channel noise. Its density is the same as for the
  small-signal simulation, but the phase shift only stays 90 degrees well below the transit frequency of the channel.
- BSIM4 with `tnoimod=1` has a noise voltage in series with the source. It is limited to a tenth of the thermal voltage, and
  the rest is added to the channel noise instead. This does not change the total noise of the drain current. BSIM4.5 and
  BSIM4.6.0 to 4.6.3 do not need this limit.
- Noise densities that are negative for some combinations of parameters are set to 0.
