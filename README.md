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
