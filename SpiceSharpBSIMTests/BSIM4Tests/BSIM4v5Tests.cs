using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using NUnit.Framework;
using SpiceSharp;
using SpiceSharp.Components;
using SpiceSharp.Simulations;

namespace SpiceSharpBSIMTests.BSIM4Tests;

/// <summary>
/// Tests for BSIM4.5.0. The references come from ngspice 45.2 (level=14 version=4.5).
/// </summary>
[TestFixture]
public class BSIM4v5Tests : Framework
{
    private const string _pins = "dgsb";
    private const string _card =
        "binunit=1 paramchk=0 mobmod=0 capmod=2 igcmod=1 igbmod=1 geomod=1 diomod=1 rdsmod=0 rbodymod=0 rgatemod=0 " +
        "permod=1 tnom=27 toxe=1.8e-9 toxp=1.5e-9 toxm=1.8e-9 epsrox=3.9 wint=5e-9 lint=0 toxref=1.8e-9 vth0=0.42261 " +
        "k1=0.4 k2=0.01 k3=0.5 k3b=0.1 w0=2.5e-6 dvt0=1 dvt1=2 dvt2=-0.03 dsub=0.1 minv=0.05 voffl=0 dvtp0=1e-10 " +
        "dvtp1=0.1 lpe0=1e-9 lpeb=1e-9 xj=1.4e-8 ngate=1e20 ndep=3.24e18 nsd=2e20 phin=0.01 cdsc=2e-4 cdscb=1e-5 " +
        "cdscd=1e-5 cit=1e-4 voff=-0.13 nfactor=1.6 eta0=0.0125 etab=-0.01 u0=0.049 ua=6e-10 ub=1.2e-18 uc=-3e-11 " +
        "vsat=130000 a0=1 ags=0.1 a1=0.01 a2=0.95 b0=1e-8 b1=1e-8 keta=0.04 dwg=1e-9 dwb=1e-9 pclm=0.02 pdiblc1=0.001 " +
        "pdiblc2=0.001 pdiblcb=-0.005 drout=0.5 pvag=0.1 delta=0.01 pscbe1=8.14e8 pscbe2=1e-7 fprout=0.2 pdits=0.08 " +
        "pditsd=0.23 pditsl=2.3e6 rsh=5 rdsw=210 rsw=80 rdw=80 prwg=0.1 prwb=0.05 wr=1 alpha0=0.0074 alpha1=0.005 " +
        "beta0=30 agidl=0.0002 bgidl=2.1e9 cgidl=0.0002 egidl=0.8 aigbacc=0.012 bigbacc=0.0028 cigbacc=0.002 nigbacc=1 " +
        "aigbinv=0.014 bigbinv=0.004 cigbinv=0.004 eigbinv=1.1 nigbinv=3 aigc=0.012211 bigc=0.0027432 cigc=0.002 " +
        "aigsd=0.0115 bigsd=0.0028 cigsd=0.0021 nigc=1 poxedge=1 pigcd=1 ntox=1 xrcrg1=12 xrcrg2=5 cgso=1.1e-10 " +
        "cgdo=1.1e-10 cgbo=2.56e-11 cgdl=2.653e-10 cgsl=2.653e-10 ckappas=0.03 ckappad=0.03 acde=1 moin=15 noff=0.9 " +
        "voffcv=0.02 kt1=-0.11 kt1l=0 kt2=0.022 ute=-1.5 ua1=4.31e-9 ub1=7.61e-18 uc1=-5.6e-11 prt=0 at=33000 jss=1e-4 " +
        "jsws=1e-11 jswgs=1e-10 njs=1 ijthsfwd=0.01 ijthsrev=0.001 bvs=10 xjbvs=1 pbs=1 cjs=5e-4 mjs=0.5 pbsws=1 " +
        "cjsws=5e-10 mjsws=0.33 pbswgs=1 cjswgs=3e-10 mjswgs=0.33 tpb=0.005 tcj=0.001 tpbsw=0.005 tcjsw=0.001 " +
        "tpbswg=0.005 tcjswg=0.001 xtis=3 dmcg=1e-7 dmci=1e-7 rshg=0.4 gbmin=1e-10 rbpb=5 rbpd=15 rbps=15 rbdb=15 " +
        "rbsb=15 ngcon=1";

    private static T Tighten<T>(T simulation, double temperature = 27.0) where T : BiasingSimulation
    {
        simulation.BiasingParameters.RelativeTolerance = 1e-9;
        simulation.BiasingParameters.VoltageTolerance = 1e-10;
        simulation.BiasingParameters.AbsoluteTolerance = 1e-15;
        simulation.BiasingParameters.DcMaxIterations = 500;
        simulation.BiasingParameters.Temperature = temperature + 273.15;
        return simulation;
    }

    private BSIM4v5Model CreateModel(bool pmos, string overrides)
    {
        var parameters = _card.Split(' ').Select(p => p.Split('=')).ToDictionary(p => p[0], p => p[1]);
        if (pmos)
            parameters["vth0"] = "-" + parameters["vth0"];
        foreach (var item in overrides.Split(' ', StringSplitOptions.RemoveEmptyEntries).Select(p => p.Split('=')))
        {
            if (item[1].Length == 0)
                parameters.Remove(item[0]);
            else
                parameters[item[0]] = item[1];
        }
        var model = new BSIM4v5Model("mod");
        model.SetParameter(pmos ? "pmos" : "nmos", true);
        model.Parameters.CheckPath = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"check_{Guid.NewGuid():N}.log");
        ApplyParameters(model, string.Join(" ", parameters.Select(p => p.Key + "=" + p.Value)));
        return model;
    }

    private BSIM4v5 CreateMosfet(string source, string bulk, string parameters)
    {
        var mosfet = new BSIM4v5("M1", "d", "g", source, bulk) { Model = "mod" };
        ApplyParameters(mosfet, "w=2e-6 l=0.1e-6 " + parameters);
        return mosfet;
    }

    private Circuit CreateCircuit(double[] bias, bool pmos, string model, string mosfet = "")
    {
        var ckt = new Circuit(CreateModel(pmos, model), CreateMosfet("s", "b", mosfet));
        for (int i = 0; i < 4; i++)
            ckt.Add(new VoltageSource("V" + _pins[i], _pins[i].ToString(), "0", bias[i]));
        return ckt;
    }

    /// <summary>
    /// The currents going into the drain, gate, source and bulk.
    /// </summary>
    private double[] Currents(double[] bias, string model, bool pmos = false, string mosfet = "", double temperature = 27.0)
    {
        var op = Tighten(new OP("op"), temperature);
        var exports = _pins.Select(p => new RealCurrentExport(op, "V" + p)).ToArray();
        double[] result = null;
        foreach (int _ in op.Run(CreateCircuit(bias, pmos, model, mosfet)))
            result = exports.Select(e => -e.Value).ToArray();
        return result;
    }

    /// <summary>
    /// The admittances at 1MHz from one pin to all pins.
    /// </summary>
    private Complex[] Admittances(double[] bias, int pin, string model, bool pmos = false, double temperature = 27.0)
    {
        var ckt = CreateCircuit(bias, pmos, model);
        ckt["V" + _pins[pin]].SetParameter("acmag", 1.0);
        var ac = Tighten(new AC("ac", new double[] { 1e6 }), temperature);
        var exports = _pins.Select(p => new ComplexCurrentExport(ac, "V" + p)).ToArray();
        Complex[] result = null;
        foreach (int _ in ac.Run(ckt))
            result = exports.Select(e => -e.Value).ToArray();
        return result;
    }

    private static double[] Shift(double[] bias, int pin, double delta)
    {
        var result = (double[])bias.Clone();
        result[pin] += delta;
        return result;
    }

    private static IEnumerable<TestCaseData> CurrentReferences()
    {
        yield return new TestCaseData(false, "", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093918e-06, 4.421176e-13, -1.093918e-06, -5.020066e-14 },
                new double[] { 0.0001473081, 2.569561e-08, -0.0001473338, -8.021111e-13 },
                new double[] { 5.112939e-05, 3.407466e-10, -5.112973e-05, -1.011973e-12 },
                new double[] { 0.0004950774, 2.333448e-08, -0.0004951008, -3.413686e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419255e-16, -2.745172e-10 },
                new double[] { -0.001058376, 1.019755e-07, 0.001058274, -1.023025e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(default)");
        yield return new TestCaseData(false, "ud=5e16", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.067934e-06, 4.42111e-13, -1.067934e-06, -5.020059e-14 },
                new double[] { 0.0001465725, 2.569558e-08, -0.0001465982, -8.021109e-13 },
                new double[] { 5.02556e-05, 3.407102e-10, -5.025594e-05, -1.011681e-12 },
                new double[] { 0.0004923206, 2.332905e-08, -0.0004923439, -3.413414e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.38462e-16, -2.745172e-10 },
                new double[] { -0.001055782, 1.019584e-07, 0.00105568, -1.023024e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(ud)");
        yield return new TestCaseData(false, "mobmod=1 ud=5e16 uc=-0.05", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.067934e-06, 4.42111e-13, -1.067934e-06, -5.020059e-14 },
                new double[] { 0.0001465725, 2.569558e-08, -0.0001465982, -8.021109e-13 },
                new double[] { 5.02556e-05, 3.407102e-10, -5.025594e-05, -1.011681e-12 },
                new double[] { 0.0004898087, 2.33241e-08, -0.000489832, -3.413166e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.38462e-16, -2.745172e-10 },
                new double[] { -0.001054758, 1.019516e-07, 0.001054657, -1.023023e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(mobmod1)");
        yield return new TestCaseData(false, "mobmod=2 ud=5e16 eu=1.5 ua=1e-14 uc=-1e-15", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.525821e-06, 4.422278e-13, -1.525821e-06, -5.020184e-14 },
                new double[] { 0.0002074065, 2.569862e-08, -0.0002074322, -8.021291e-13 },
                new double[] { 6.922208e-05, 3.414938e-10, -6.922242e-05, -1.018936e-12 },
                new double[] { 0.0006958925, 2.373468e-08, -0.0006959163, -3.434458e-12 },
                new double[] { 2.745196e-10, -2.183522e-15, -1.959091e-16, -2.745172e-10 },
                new double[] { -0.001412503, 1.045106e-07, 0.001412398, -1.023185e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(mobmod2)");
        yield return new TestCaseData(false, "epsrox=6 toxe=3e-9 toxp=2.7e-9 toxm=3e-9", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.23133e-06, 4.342304e-18, -1.23133e-06, -5.019206e-14 },
                new double[] { 0.0001648694, 9.293682e-13, -0.0001648694, -5.02255e-14 },
                new double[] { 5.523514e-05, 4.326053e-15, -5.523514e-05, -1.013025e-12 },
                new double[] { 0.0005500715, 8.746566e-13, -0.0005500715, -2.049857e-12 },
                new double[] { 8.010653e-13, -1.169513e-20, -2.906184e-16, -8.007747e-13 },
                new double[] { -0.001152017, 7.231132e-12, 0.001152017, -8.26342e-13 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(epsrox)");
        yield return new TestCaseData(false, "pigcd=", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093918e-06, 4.466879e-13, -1.093918e-06, -5.020066e-14 },
                new double[] { 0.0001473077, 2.627203e-08, -0.000147334, -8.021111e-13 },
                new double[] { 5.112938e-05, 3.575926e-10, -5.112974e-05, -1.011973e-12 },
                new double[] { 0.000495075, 2.710136e-08, -0.000495102, -3.413686e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419255e-16, -2.745172e-10 },
                new double[] { -0.001058384, 1.267871e-07, 0.001058257, -1.023025e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(igcmod)");
        yield return new TestCaseData(false, "igcmod=2 pigcd=", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093918e-06, 4.205487e-13, -1.093918e-06, -5.020066e-14 },
                new double[] { 0.0001473078, 2.618925e-08, -0.0001473339, -8.021111e-13 },
                new double[] { 5.112936e-05, 4.107054e-10, -5.112977e-05, -1.011973e-12 },
                new double[] { 0.0004950773, 2.249302e-08, -0.0004950997, -3.413686e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419255e-16, -2.745172e-10 },
                new double[] { -0.001058383, 1.240669e-07, 0.001058259, -1.023025e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(igcmod2)");
        yield return new TestCaseData(false, "jss=1e-2 jsd=1e-2", "as=0 ad=0 ps=0 pd=0", 27.0,
            new[] { new double[] { 0, 0, 0, 0.5 }, new double[] { 0.3, 0, 0, 0.6 } },
            new[]
            {
                new double[] { -2.486982e-06, -3.501209e-17, -2.486982e-06, 4.973964e-06 },
                new double[] { 1.298365e-07, -1.98928e-15, -0.0001189284, 0.0001187985 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(junction)");
        yield return new TestCaseData(false, "", "as=1e-12 ad=1e-12 ps=0 pd=0", 27.0,
            new[] { new double[] { 0, 0, 0, 0.5 }, new double[] { 0.3, 0, 0, 0.6 } },
            new[]
            {
                new double[] { -6.941215e-08, -3.501209e-17, -6.941215e-08, 1.388243e-07 },
                new double[] { 1.30896e-07, -1.98928e-15, -3.446563e-06, 3.315667e-06 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(perimeter)");
        yield return new TestCaseData(false, "diomod=0", "as=1e-12 ad=1e-12 ps=5e-6 pd=5e-6", 27.0,
            new[] { new double[] { 0, 0, 0, 0.7 }, new double[] { 1, 0, 0, -1 }, new double[] { 11, 0, 0, 0 } },
            new[]
            {
                new double[] { -0.0001867538, -1.090289e-13, -0.0001867538, 0.0003735076 },
                new double[] { 4.833098e-12, 2.691566e-16, -1.83244e-12, -3.000927e-12 },
                new double[] { 20.60462, -0, -2.850174e-07, -20.60462 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(diomod0)");
        yield return new TestCaseData(false, "diomod=2", "as=1e-12 ad=1e-12 ps=5e-6 pd=5e-6", 27.0,
            new[] { new double[] { 0, 0, 0, 0.7 }, new double[] { 1, 0, 0, -1 }, new double[] { 11, 0, 0, 0 } },
            new[]
            {
                new double[] { -0.0001867538, -1.090289e-13, -0.0001867538, 0.0003735076 },
                new double[] { 4.833098e-12, 2.691566e-16, -1.83244e-12, -3.000927e-12 },
                new double[] { 0.2604576, -0, -2.850174e-07, -0.2604573 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(diomod2)");
        yield return new TestCaseData(false, "jtss=1e-3 jtssws=1e-8 jtsswgs=1e-8 jtsd=2e-3 njts=15 njtssw=18 njtsswg=16 tnjts=0.1 xtss=0.5 vtss=5", "as=1e-12 ad=1e-12 ps=5e-6 pd=5e-6", 85.0,
            new[] { new double[] { 1, 0, 0, -1 }, new double[] { 0, 0, 0, 0.3 } },
            new[]
            {
                new double[] { 4.081453e-11, 1.254867e-15, -3.029461e-11, -1.052117e-11 },
                new double[] { -1.712281e-08, -6.158835e-18, -1.712279e-08, 3.42456e-08 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(tat)");
        yield return new TestCaseData(false, "lambda=1e-9 vtl=2e5 xn=3 lc=5e-9", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.096522e-06, 4.421176e-13, -1.096523e-06, -5.020067e-14 },
                new double[] { 0.0001473372, 2.569561e-08, -0.0001473629, -8.021111e-13 },
                new double[] { 5.238264e-05, 3.407466e-10, -5.238298e-05, -1.012259e-12 },
                new double[] { 0.0005225648, 2.333448e-08, -0.0005225881, -3.416104e-12 },
                new double[] { 2.745196e-10, -2.183522e-15, -1.435047e-16, -2.745172e-10 },
                new double[] { -0.001113968, 1.019755e-07, 0.001113866, -1.023035e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(velocity)");
        yield return new TestCaseData(false, "ud=5e16 ud1=1e14 tvoff=1e-3", "", 100.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.564934e-06, 1.501401e-12, -1.564933e-06, -3.018449e-12 },
                new double[] { 7.711382e-05, 2.82757e-08, -7.714209e-05, -5.513168e-12 },
                new double[] { 3.920586e-05, 3.779068e-10, -3.920623e-05, -4.768326e-12 },
                new double[] { 0.0002850433, 2.508113e-08, -0.0002850684, -1.487362e-11 },
                new double[] { 2.783048e-10, -8.607735e-15, -2.252287e-14, -2.782737e-10 },
                new double[] { -0.000599897, 1.091349e-07, 0.0005997881, -1.82798e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(temp0)");
        yield return new TestCaseData(false, "tempmod=1 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 tvoff=1e-3 tvfbsdoff=1e-3", "", 100.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 2.309013e-06, 1.501676e-12, -2.309011e-06, -3.018451e-12 },
                new double[] { 0.0001179153, 2.827771e-08, -0.0001179436, -5.513176e-12 },
                new double[] { 5.704907e-05, 3.788158e-10, -5.704945e-05, -4.770329e-12 },
                new double[] { 0.0004347592, 2.543419e-08, -0.0004347846, -1.488711e-11 },
                new double[] { 2.783152e-10, -8.607735e-15, -3.293152e-14, -2.782737e-10 },
                new double[] { -0.000897305, 1.108936e-07, 0.0008971943, -1.828049e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(temp1)");
        yield return new TestCaseData(false, "tempmod=2 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 tvoff=1e-3", "", -40.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 3.340077e-07, 4.468351e-13, -3.340081e-07, -5.001042e-14 },
                new double[] { 0.000185788, 2.423874e-08, -0.0001858122, -5.999188e-13 },
                new double[] { 4.130766e-05, 3.288962e-10, -4.130799e-05, -1.023491e-12 },
                new double[] { 0.0005663288, 2.212288e-08, -0.0005663509, -2.988697e-12 },
                new double[] { 2.745192e-10, -8.393114e-16, -4.649832e-20, -2.745183e-10 },
                new double[] { -0.001246998, 9.765536e-08, 0.001246901, -7.869605e-11 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(temp2)");
        yield return new TestCaseData(false, "rdsmod=1", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.094819e-06, 4.413776e-13, -1.094819e-06, -5.020073e-14 },
                new double[] { 0.0001630437, 2.496951e-08, -0.0001630687, -7.295476e-13 },
                new double[] { 5.209461e-05, 3.288103e-10, -5.209494e-05, -1.011105e-12 },
                new double[] { 0.0005369069, 2.097746e-08, -0.0005369279, -3.012369e-12 },
                new double[] { 2.745194e-10, -2.183522e-15, -1.418007e-16, -2.745171e-10 },
                new double[] { -0.001208214, 8.486661e-08, 0.001208129, -5.761661e-11 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(rdsmod)");
        yield return new TestCaseData(false, "", "nf=4 min=1", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.072814e-06, 4.354292e-13, -1.072814e-06, -5.020279e-14 },
                new double[] { 0.0001448816, 2.529982e-08, -0.0001449069, -7.894543e-13 },
                new double[] { 5.015619e-05, 3.3557e-10, -5.015653e-05, -1.011881e-12 },
                new double[] { 0.000485763, 2.298258e-08, -0.000485786, -3.390022e-12 },
                new double[] { 2.703931e-10, -2.158263e-15, -1.390628e-16, -2.703908e-10 },
                new double[] { -0.001038441, 1.004443e-07, 0.001038341, -1.006333e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(fingers)");
        yield return new TestCaseData(false, "wpemod=1 kvth0=1e-9 stk2=1e-9 steta0=1e-10 web=1 wec=1 kvth0we=1e-3 k2we=1e-3", "sa=2e-7 sb=3e-7 sc=1e-6", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 9.66872e-07, 3.589252e-13, -9.668723e-07, -5.020013e-14 },
                new double[] { 0.0001457888, 2.493551e-08, -0.0001458137, -7.282953e-13 },
                new double[] { 4.754632e-05, 3.098944e-10, -4.754663e-05, -1.012306e-12 },
                new double[] { 0.0004790213, 2.25383e-08, -0.0004790439, -3.233793e-12 },
                new double[] { 2.745195e-10, -2.682896e-15, -1.235791e-16, -2.745167e-10 },
                new double[] { -0.001043406, 9.935638e-08, 0.001043307, -9.397858e-11 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(stress)");
        yield return new TestCaseData(false, "pscbe1=-1e5 pscbe2=1e-5", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 3.368859e-06, 4.421176e-13, -3.368859e-06, -5.020066e-14 },
                new double[] { 0.0001879, 2.569561e-08, -0.0001879257, -8.021111e-13 },
                new double[] { 0.004659002, 3.407466e-10, -0.004659002, -1.011973e-12 },
                new double[] { 0.03480261, 2.333448e-08, -0.03480263, -3.413686e-12 },
                new double[] { 2.745303e-10, -2.183522e-15, -1.091969e-14, -2.745172e-10 },
                new double[] { -0.01665206, 1.019755e-07, 0.01665196, -1.023025e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(scbe)");
        yield return new TestCaseData(false, "agidl=1e-9", "", 27.0,
            new[] { new double[] { 1.5, -0.5, 0, 0 }, new double[] { -1, -0.5, 0, -1.2 } },
            new[]
            {
                new double[] { 3.62991e-11, -3.703357e-17, -2.670935e-15, -3.62964e-11 },
                new double[] { -2.743371e-05, 3.573142e-10, 2.743335e-05, -1.412881e-12 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(gidl)");
        yield return new TestCaseData(false, "rbodymod=1 rgatemod=2 capmod=1", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093918e-06, 4.421177e-13, -1.093918e-06, -5.020066e-14 },
                new double[] { 0.000147308, 2.569553e-08, -0.0001473337, -8.021037e-13 },
                new double[] { 5.112939e-05, 3.407466e-10, -5.112972e-05, -1.011973e-12 },
                new double[] { 0.0004950764, 2.333438e-08, -0.0004950997, -3.413686e-12 },
                new double[] { 2.745195e-10, -2.182282e-15, -1.41926e-16, -2.745172e-10 },
                new double[] { -0.001058372, 1.019742e-07, 0.00105827, -1.022988e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(body)");
        yield return new TestCaseData(false, "capmod=0", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093918e-06, 4.421176e-13, -1.093918e-06, -5.020066e-14 },
                new double[] { 0.0001473081, 2.569561e-08, -0.0001473338, -8.021111e-13 },
                new double[] { 5.112939e-05, 3.407466e-10, -5.112973e-05, -1.011973e-12 },
                new double[] { 0.0004950774, 2.333448e-08, -0.0004951008, -3.413686e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419255e-16, -2.745172e-10 },
                new double[] { -0.001058376, 1.019755e-07, 0.001058274, -1.023025e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(capmod0)");
        yield return new TestCaseData(true, "", "", 27.0,
            new[] { new double[] { -0.05, -0.3, 0, 0 }, new double[] { -0.05, -1, 0, 0 }, new double[] { -1, -0.5, 0, 0 }, new double[] { -1, -1, 0, 0.5 }, new double[] { -0.8, 0.6, 0, 0 }, new double[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new double[] { -1.093918e-06, -7.097579e-17, 1.093918e-06, 5.020066e-14 },
                new double[] { -0.0001473208, -1.116209e-11, 0.0001473209, 8.021111e-13 },
                new double[] { -5.112956e-05, -5.832189e-14, 5.112956e-05, 1.011973e-12 },
                new double[] { -0.0004950885, -1.099022e-11, 0.0004950885, 3.413686e-12 },
                new double[] { -2.745195e-10, 2.183522e-15, 1.419255e-16, 2.745172e-10 },
                new double[] { 0.001058321, -1.711701e-10, -0.001058321, 1.023025e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(default PMOS)");
        yield return new TestCaseData(true, "pigcd=", "", 27.0,
            new[] { new[] { -0.05, -0.3, 0, 0 }, new[] { -0.05, -1, 0, 0 }, new[] { -1, -0.5, 0, 0 }, new[] { -1, -1, 0, 0.5 }, new[] { -0.8, 0.6, 0, 0 }, new[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new[] { -1.093918e-06, -7.143069e-17, 1.093918e-06, 5.020066e-14 },
                new[] { -0.0001473208, -1.139562e-11, 0.0001473209, 8.021111e-13 },
                new[] { -5.112956e-05, -6.120038e-14, 5.112956e-05, 1.011973e-12 },
                new[] { -0.0004950885, -1.254335e-11, 0.0004950885, 3.413686e-12 },
                new[] { -2.745195e-10, 2.183522e-15, 1.419255e-16, 2.745172e-10 },
                new[] { 0.001058321, -1.881427e-10, -0.001058321, 1.023025e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(igcmod PMOS)");
        yield return new TestCaseData(true, "ud=5e16", "", 27.0,
            new[] { new[] { -0.05, -0.3, 0, 0 }, new[] { -0.05, -1, 0, 0 }, new[] { -1, -0.5, 0, 0 }, new[] { -1, -1, 0, 0.5 }, new[] { -0.8, 0.6, 0, 0 }, new[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new[] { -1.067934e-06, -7.097486e-17, 1.067934e-06, 5.020059e-14 },
                new[] { -0.0001465853, -1.116208e-11, 0.0001465853, 8.021109e-13 },
                new[] { -5.025577e-05, -5.831567e-14, 5.025577e-05, 1.011681e-12 },
                new[] { -0.0004923316, -1.098799e-11, 0.0004923316, 3.413414e-12 },
                new[] { -2.745195e-10, 2.183522e-15, 1.38462e-16, 2.745172e-10 },
                new[] { 0.001055727, -1.711584e-10, -0.001055727, 1.023024e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(ud PMOS)");
        yield return new TestCaseData(true, "ud=5e16 ud1=1e14 tvoff=1e-3", "", 100.0,
            new[] { new[] { -0.05, -0.3, 0, 0 }, new[] { -0.05, -1, 0, 0 }, new[] { -1, -0.5, 0, 0 }, new[] { -1, -1, 0, 0.5 }, new[] { -0.8, 0.6, 0, 0 }, new[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new[] { -1.564935e-06, -2.992248e-16, 1.564932e-06, 3.018449e-12 },
                new[] { -7.712784e-05, -1.458582e-11, 7.712785e-05, 5.513168e-12 },
                new[] { -3.920604e-05, -6.847591e-14, 3.920604e-05, 4.768326e-12 },
                new[] { -0.0002850551, -1.557839e-11, 0.0002850551, 1.487362e-11 },
                new[] { -2.783048e-10, 8.607735e-15, 2.252287e-14, 2.782737e-10 },
                new[] { 0.0005998379, -2.527599e-10, -0.0005998378, 1.82798e-10 }
            }).SetName("When_BSIM4v5Currents_Expect_Reference(temp0 PMOS)");
    }

    [TestCaseSource(nameof(CurrentReferences))]
    public void When_BSIM4v5Currents_Expect_Reference(bool pmos, string model, string mosfet, double temperature, double[][] biases, double[][] references)
    {
        for (int k = 0; k < biases.Length; k++)
        {
            var actual = Currents(biases[k], model, pmos, mosfet, temperature);
            for (int i = 0; i < 4; i++)
                Assert.That(actual[i], Is.EqualTo(references[k][i]).Within(1e-4 * Math.Abs(references[k][i]) + 1e-15), $"I{_pins[i]} at bias {k}");
        }
    }

    private static IEnumerable<TestCaseData> CapacitanceReferences()
    {
        // Imaginary part of the admittances ydd, ygd, ybd, ydg, ygg, ybg, ydb, ygb and ybb at 1MHz
        yield return new TestCaseData(false, "", 27.0, new[] { 0.05, 1, 0, 0 },
            new[] { 2.677223e-08, -1.584498e-08, -1.814681e-08, -1.632259e-08, 3.321816e-08, -4.147306e-10, -7.538218e-09, 1.46857e-10, 2.257686e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(default NMOS 1)");
        yield return new TestCaseData(false, "", 27.0, new[] { 1, 1, 0, -0.5 },
            new[] { 8.523889e-09, -4.708269e-09, -3.654055e-09, -1.053908e-08, 2.899071e-08, -3.994297e-09, -4.745462e-09, -6.49226e-10, 1.793325e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(default NMOS 3)");
        yield return new TestCaseData(false, "rbodymod=1 rgatemod=2 capmod=1", 27.0, new[] { 0.05, 1, 0, 0 },
            new[] { 2.597997e-08, -1.53493e-08, -1.747382e-08, -1.61487e-08, 3.252407e-08, -3.223493e-10, -7.471004e-09, 1.045881e-10, 2.24639e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(body NMOS 1)");
        yield return new TestCaseData(false, "rbodymod=1 rgatemod=2 capmod=1", 27.0, new[] { 1, 1, 0, -0.5 },
            new[] { 8.742972e-09, -4.715093e-09, -3.654376e-09, -1.170148e-08, 2.858197e-08, -3.902399e-09, -4.70586e-09, -6.195725e-10, 1.784002e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(body NMOS 3)");
        yield return new TestCaseData(false, "epsrox=6 toxe=3e-9 toxp=2.7e-9 toxm=3e-9", 27.0, new[] { 0.05, 1, 0, 0 },
            new[] { 2.499192e-08, -1.496486e-08, -1.616357e-08, -1.552614e-08, 3.153394e-08, -3.503835e-10, -7.134336e-09, -2.402063e-11, 2.192977e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(epsrox NMOS 1)");
        yield return new TestCaseData(false, "epsrox=6 toxe=3e-9 toxp=2.7e-9 toxm=3e-9", 27.0, new[] { 1, 1, 0, -0.5 },
            new[] { 9.117495e-09, -5.318189e-09, -3.650383e-09, -1.036751e-08, 2.772719e-08, -3.451458e-09, -4.568426e-09, -6.80896e-10, 1.75226e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(epsrox NMOS 3)");
        yield return new TestCaseData(false, "tempmod=1 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 tvoff=1e-3 tvfbsdoff=1e-3", 100.0, new[] { 0.05, 1, 0, 0 },
            new[] { 2.729527e-08, -1.599006e-08, -1.864533e-08, -1.622872e-08, 3.299256e-08, -3.900156e-10, -7.758747e-09, -1.945867e-11, 2.378409e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(temp1 NMOS 1)");
        yield return new TestCaseData(false, "tempmod=1 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 tvoff=1e-3 tvfbsdoff=1e-3", 100.0, new[] { 1, 1, 0, -0.5 },
            new[] { 8.408842e-09, -4.712659e-09, -3.536655e-09, -1.047397e-08, 2.878178e-08, -3.948364e-09, -4.580942e-09, -7.86284e-10, 1.794181e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(temp1 NMOS 3)");
        yield return new TestCaseData(true, "", 27.0, new[] { -0.05, -1, 0, 0 },
            new[] { 2.677223e-08, -1.584498e-08, -1.814681e-08, -1.632259e-08, 3.321816e-08, -4.147306e-10, -7.538218e-09, 1.46857e-10, 2.257686e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(default PMOS 1)");
        yield return new TestCaseData(true, "", 27.0, new[] { -1, -1, 0, 0.5 },
            new[] { 8.523889e-09, -4.708269e-09, -3.654055e-09, -1.053908e-08, 2.899071e-08, -3.994297e-09, -4.745462e-09, -6.49226e-10, 1.793325e-08 }).SetName("When_BSIM4v5Capacitances_Expect_Reference(default PMOS 3)");
    }

    [TestCaseSource(nameof(CapacitanceReferences))]
    public void When_BSIM4v5Capacitances_Expect_Reference(bool pmos, string model, double temperature, double[] bias, double[] references)
    {
        int[] pins = { 0, 1, 3 };
        for (int j = 0; j < 3; j++)
        {
            var actual = Admittances(bias, pins[j], model, pmos, temperature);
            for (int i = 0; i < 3; i++)
            {
                double expected = references[j * 3 + i];
                Assert.That(actual[pins[i]].Imaginary, Is.EqualTo(expected).Within(2e-3 * Math.Abs(expected) + 1e-11), $"y{_pins[pins[i]]}{_pins[pins[j]]}");
            }
        }
    }

    [Test]
    public void When_BSIM4v5Conductances_Expect_DerivativesOfCurrents(
        [Values("ud=5e16", "mobmod=1 ud=5e16 uc=-0.05", "mobmod=2 ud=5e16 eu=1.5 ua=1e-14 uc=-1e-15", "igcmod=2 pigcd=", "rdsmod=1",
            "lambda=1e-9 vtl=2e5 xn=3 lc=5e-9", "pscbe1=-1e5 pscbe2=1e-5")] string model,
        [Values(0, 1, 2)] int point)
    {
        const double h = 1e-4;
        double[] bias = point switch { 0 => new[] { 0.05, 1.0, 0.0, -0.1 }, 1 => new[] { 1.0, 0.7, 0.0, -0.5 }, _ => new[] { -0.6, 0.7, 0.0, -0.7 } };
        foreach (int pin in new[] { 0, 1, 3 })
        {
            var actual = Admittances(bias, pin, model);
            var high = Currents(Shift(bias, pin, h), model);
            var low = Currents(Shift(bias, pin, -h), model);
            double scale = high.Max(Math.Abs);
            for (int i = 0; i < 4; i++)
            {
                double expected = (high[i] - low[i]) / (2 * h);
                Assert.That(actual[i].Real, Is.EqualTo(expected).Within(1e-4 * Math.Abs(expected) + 1e-9 * scale), $"g{_pins[i]}{_pins[pin]}");
            }
        }
    }

    [Test]
    public void When_BSIM4v5Capacitances_Expect_DerivativesOfCharges([Values(0, 1, 2)] int capmod, [Values(0, 1, 2)] int point)
    {
        // The order of the derivatives of a charge does not matter
        const double h = 2e-3;
        string model = $"capmod={capmod} igcmod=0 igbmod=0 rsh=0";
        double[] bias = point switch { 0 => new[] { 0.05, 1.0, 0.0, -0.1 }, 1 => new[] { 1.0, 1.0, 0.0, -0.5 }, _ => new[] { -0.6, 0.7, 0.0, -0.7 } };
        double[] Slope(int pin, int swept)
        {
            var high = Admittances(Shift(bias, swept, h), pin, model);
            var low = Admittances(Shift(bias, swept, -h), pin, model);
            return high.Zip(low, (a, b) => (a.Imaginary - b.Imaginary) / (2 * h)).ToArray();
        }
        var gateBulk = Slope(1, 3);
        var bulkGate = Slope(3, 1);
        double scale = gateBulk.Max(Math.Abs);
        Assert.That(scale, Is.GreaterThan(1e-12));
        for (int i = 0; i < 4; i++)
            Assert.That(gateBulk[i], Is.EqualTo(bulkGate[i]).Within(1e-3 * scale), $"Charge at {_pins[i]}");
    }

    [TestCase("", "", 1000, 0.9430795, 1.545627e-06)]
    [TestCase("", "", 1e+09, 0.9430795, 6.627726e-09)]
    [TestCase("", "nf=4", 1e+09, 0.9476963, 5.962872e-09)]
    [TestCase("tnoimod=1", "", 1e+09, 0.9430795, 4.694014e-09)]
    [TestCase("tnoimod=1 tnoia=3 tnoib=5 rnoib=0.8", "", 1e+09, 0.9430795, 2.948284e-09)]
    [TestCase("tnoimod=1 rdsmod=1", "nf=2", 1e+09, 0.9310556, 4.736217e-09)]
    [TestCase("rgatemod=1", "nf=2", 1e+09, 0.944656, 6.354378e-09)]
    [TestCase("rgatemod=2 rshg=20", "nf=2", 1e+09, 0.9446562, 6.605673e-09)]
    [TestCase("rgatemod=3 rshg=20 rbodymod=1", "nf=2", 1e+09, 0.9446562, 6.422904e-09)]
    [TestCase("fnoimod=0 kf=1e-24 af=1.1 ef=0.9", "", 10000, 0.9430795, 1.17697e-05)]
    public void When_BSIM4v5Noise_Expect_Reference(string model, string mosfet, double frequency, double drain, double density)
    {
        var ckt = new Circuit(
            new VoltageSource("Vg", "in", "0", 0.7),
            new Resistor("Rg", "in", "g", 50.0),
            new VoltageSource("Vdd", "vdd", "0", 1.2),
            new Resistor("Rd", "vdd", "d", 1e3),
            CreateMosfet("0", "0", mosfet),
            CreateModel(false, model));
        ckt["Vg"].SetParameter("acmag", 1.0);
        var op = Tighten(new OP("op"));
        var voltage = new RealVoltageExport(op, "d");
        foreach (int _ in op.Run(ckt))
            Assert.That(voltage.Value, Is.EqualTo(drain).Within(1e-5));

        var noise = Tighten(new Noise("noise", "Vg", "d", new[] { frequency }));
        var export = new OutputNoiseDensityExport(noise);
        double actual = double.NaN;
        foreach (int code in noise.Run(ckt))
        {
            if (code == Noise.ExportNoise)
                actual = Math.Sqrt(export.Value);
        }
        Assert.That(actual, Is.EqualTo(density).Within(1e-3 * density));
    }

    [Test]
    public void When_BSIM4v5Transient_Expect_NoException()
    {
        var ckt = new Circuit(
            new VoltageSource("Vdd", "vdd", "0", 1.2),
            new VoltageSource("Vg", "g", "0", new Pulse(0.0, 1.2, 1e-9, 1e-10, 1e-10, 2e-9, 5e-9)),
            new Resistor("Rd", "vdd", "d", 5e3),
            new Capacitor("Cl", "d", "0", 10e-15),
            CreateMosfet("0", "0", "rgatemod=2 rbodymod=1 trnqsmod=1"),
            CreateModel(false, ""));
        var tran = new Transient("tran", 1e-11, 5e-9);
        var output = new RealVoltageExport(tran, "d");
        var values = new List<double>();
        foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
            values.Add(output.Value);
        Assert.That(values.First(), Is.EqualTo(1.2).Within(1e-2));
        Assert.That(values.Min(), Is.LessThan(0.3));
        Assert.That(values.Last(), Is.GreaterThan(1.1));
    }
}
