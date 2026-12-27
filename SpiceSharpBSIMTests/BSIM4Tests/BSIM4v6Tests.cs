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
/// Tests for BSIM4.6.5. The references come from ngspice 45.2 (level=14 version=4.6.5).
/// </summary>
[TestFixture]
public class BSIM4v6Tests : Framework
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
        "aigs=0.0115 aigd=0.0115 bigs=0.0028 bigd=0.0028 cigs=0.0021 cigd=0.0021 nigc=1 poxedge=1 pigcd=1 ntox=1 " +
        "xrcrg1=12 xrcrg2=5 cgso=1.1e-10 cgdo=1.1e-10 cgbo=2.56e-11 cgdl=2.653e-10 cgsl=2.653e-10 ckappas=0.03 " +
        "ckappad=0.03 acde=1 moin=15 noff=0.9 voffcv=0.02 kt1=-0.11 kt1l=0 kt2=0.022 ute=-1.5 ua1=4.31e-9 ub1=7.61e-18 " +
        "uc1=-5.6e-11 prt=0 at=33000 jss=1e-4 jsws=1e-11 jswgs=1e-10 njs=1 ijthsfwd=0.01 ijthsrev=0.001 bvs=10 xjbvs=1 " +
        "pbs=1 cjs=5e-4 mjs=0.5 pbsws=1 cjsws=5e-10 mjsws=0.33 pbswgs=1 cjswgs=3e-10 mjswgs=0.33 tpb=0.005 tcj=0.001 " +
        "tpbsw=0.005 tcjsw=0.001 tpbswg=0.005 tcjswg=0.001 xtis=3 dmcg=1e-7 dmci=1e-7 rshg=0.4 gbmin=1e-10 rbpb=5 " +
        "rbpd=15 rbps=15 rbdb=15 rbsb=15 ngcon=1";

    private static T Tighten<T>(T simulation, double temperature = 27.0) where T : BiasingSimulation
    {
        simulation.BiasingParameters.RelativeTolerance = 1e-9;
        simulation.BiasingParameters.VoltageTolerance = 1e-10;
        simulation.BiasingParameters.AbsoluteTolerance = 1e-15;
        simulation.BiasingParameters.DcMaxIterations = 500;
        simulation.BiasingParameters.Temperature = temperature + 273.15;
        return simulation;
    }

    private BSIM4v6Model CreateModel(bool pmos, string overrides)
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
        var model = new BSIM4v6Model("mod");
        model.SetParameter(pmos ? "pmos" : "nmos", true);
        model.Parameters.CheckPath = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"check_{Guid.NewGuid():N}.log");
        ApplyParameters(model, string.Join(" ", parameters.Select(p => p.Key + "=" + p.Value)));
        return model;
    }

    private BSIM4v6 CreateMosfet(string source, string bulk, string parameters)
    {
        var mosfet = new BSIM4v6("M1", "d", "g", source, bulk) { Model = "mod" };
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
        var ac = Tighten(new AC("ac", new[] { 1e6 }), temperature);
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
        yield return new TestCaseData(false, "mobmod=3 ua=0.3 eu=1.5 uc=-0.01 ud=0.1 ucs=1.7", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.165885e-06, 4.42136e-13, -1.165886e-06, -5.020086e-14 },
                new double[] { 0.000191032, 2.569777e-08, -0.0001910577, -8.021238e-13 },
                new double[] { 6.25287e-05, 3.412189e-10, -6.252904e-05, -1.016147e-12 },
                new double[] { 0.000652774, 2.364799e-08, -0.0006527977, -3.429846e-12 },
                new double[] { 2.745196e-10, -2.183522e-15, -1.445867e-16, -2.745172e-10 },
                new double[] { -0.001325783, 1.038561e-07, 0.001325679, -1.023141e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(mobmod3)");
        yield return new TestCaseData(false, "tempmod=3 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 ucste=-4e-3", "", 100.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 2.066896e-06, 4.391291e-13, -2.066894e-06, -3.018375e-12 },
                new double[] { 0.0001210321, 2.729874e-08, -0.0001210594, -4.057011e-12 },
                new double[] { 5.544662e-05, 3.489414e-10, -5.544696e-05, -4.76939e-12 },
                new double[] { 0.0004457398, 2.471703e-08, -0.0004457645, -1.231173e-11 },
                new double[] { 2.783098e-10, -6.195755e-15, -2.755195e-14, -2.782761e-10 },
                new double[] { -0.0009192943, 1.073911e-07, 0.0009191871, -1.426015e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(tempmod3)");
        yield return new TestCaseData(false, "mtrlmod=1 eot=1.7e-9 phig=4.1 epsrgate=11 easub=4.05 vddeot=1.2 leffeot=1e-6 weffeot=1e-5 tempeot=300 ados=1 bdos=1", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.436832e-06, 1.092444e-12, -1.436833e-06, -5.021948e-14 },
                new double[] { 0.0001351412, 5.84153e-08, -0.0001351996, -1.999737e-12 },
                new double[] { 5.730454e-05, 8.361763e-10, -5.730537e-05, -1.009225e-12 },
                new double[] { 0.0004723274, 5.249124e-08, -0.0004723799, -5.567414e-12 },
                new double[] { 3.542566e-09, -6.246958e-15, -1.384411e-16, -3.54256e-09 },
                new double[] { -0.0009783263, 2.126989e-07, 0.0009781138, -2.241407e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(mtrlmod)");
        yield return new TestCaseData(false, "mtrlmod=1 eot=1.7e-9 phig=4.1 epsrsub=12 ni0sub=1.5e10 bg0sub=1.17 tbgasub=7e-4 tbgbsub=1100", "", 85.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.582703e-06, 3.05776e-12, -1.582706e-06, -6.395405e-13 },
                new double[] { 7.577299e-05, 6.467088e-08, -7.583766e-05, -6.414394e-12 },
                new double[] { 4.217628e-05, 9.256447e-10, -4.21772e-05, -1.741451e-12 },
                new double[] { 0.0002907657, 5.691988e-08, -0.0002908226, -1.42824e-11 },
                new double[] { 2.26484e-09, -2.008504e-14, -8.055406e-15, -2.264811e-09 },
                new double[] { -0.0005917499, 2.32363e-07, 0.000591518, -3.961141e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(mtrlmodT)");
        yield return new TestCaseData(false, "cvchargemod=1 minvcv=0.1 voffcvl=1e-9", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093971e-06, 4.421177e-13, -1.093972e-06, -5.020066e-14 },
                new double[] { 0.0001473096, 2.569561e-08, -0.0001473353, -8.021111e-13 },
                new double[] { 5.113118e-05, 3.407467e-10, -5.113152e-05, -1.011974e-12 },
                new double[] { 0.000495083, 2.333449e-08, -0.0004951063, -3.413687e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419326e-16, -2.745172e-10 },
                new double[] { -0.001058381, 1.019755e-07, 0.001058279, -1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(cvcharge)");
        yield return new TestCaseData(false, "agidl=1e-9 agisl=2e-9 bgisl=2.2e9 cgisl=3e-4 egisl=0.7", "", 27.0,
            new[] { new double[] { 1.5, -0.5, 0, 0 }, new double[] { -1, -0.5, 0, -1.2 } },
            new[]
            {
                new double[] { 3.62991e-11, -3.703357e-17, -2.671071e-15, -3.62964e-11 },
                new double[] { -2.743475e-05, 3.573142e-10, 2.743439e-05, -1.412882e-12 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(gisl)");
        yield return new TestCaseData(false, "aigs=0.012 aigd=0.011 bigs=0.003 bigd=0.0025", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093971e-06, 4.421177e-13, -1.093972e-06, -5.020066e-14 },
                new double[] { 0.0001473096, 2.569561e-08, -0.0001473353, -8.021111e-13 },
                new double[] { 5.113118e-05, 3.407467e-10, -5.113152e-05, -1.011974e-12 },
                new double[] { 0.000495083, 2.333449e-08, -0.0004951063, -3.413687e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419326e-16, -2.745172e-10 },
                new double[] { -0.001058381, 1.019755e-07, 0.001058279, -1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(aigsaigd)");
        yield return new TestCaseData(false, "jtss=1e-3 jtssws=1e-8 jtsswgs=1e-8 jtsd=2e-3 njts=15 njtsd=12 njtssw=18 njtsswg=16 jtweff=1e-7", "as=1e-12 ad=1e-12 ps=5e-6 pd=5e-6", 60.0,
            new[] { new double[] { 1, 0, 0, -1 }, new double[] { 0, 0, 0, 0.3 } },
            new[]
            {
                new double[] { 1.767939e-11, 6.870297e-16, -1.109861e-11, -6.581464e-12 },
                new double[] { -1.530614e-09, -2.716996e-18, -1.530613e-09, 3.061227e-09 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(njts)");
        yield return new TestCaseData(false, "njs=0.6 njd=0.65", "as=1e-12 ad=1e-12 ps=5e-6 pd=5e-6", 27.0,
            new[] { new double[] { 0, 0, 0, 0.3 }, new double[] { 1, 0, 0, -1 } },
            new[]
            {
                new double[] { -1.850063e-08, -7.629952e-19, -8.184685e-08, 1.003475e-07 },
                new double[] { 4.833213e-12, 2.691566e-16, -1.832555e-12, -3.000927e-12 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(njs)");
        yield return new TestCaseData(false, "toxe= toxm= toxp=1.5e-9 dtox=3e-10", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 2.224887e-05, 3.214515e-13, -2.224887e-05, -5.021756e-14 },
                new double[] { 0.0001911186, 2.57855e-08, -0.0001911444, -8.170157e-13 },
                new double[] { 0.0002623235, 3.1337e-10, -0.0002623238, -1.027217e-12 },
                new double[] { 0.0009662988, 2.252723e-08, -0.0009663214, -3.546444e-12 },
                new double[] { 2.745299e-10, -2.119615e-15, -1.052644e-14, -2.745173e-10 },
                new double[] { -0.001496886, 9.984659e-08, 0.001496787, -1.0509e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(toxp)");
        yield return new TestCaseData(false, "", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093971e-06, 4.421177e-13, -1.093972e-06, -5.020066e-14 },
                new double[] { 0.0001473096, 2.569561e-08, -0.0001473353, -8.021111e-13 },
                new double[] { 5.113118e-05, 3.407467e-10, -5.113152e-05, -1.011974e-12 },
                new double[] { 0.000495083, 2.333449e-08, -0.0004951063, -3.413687e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419326e-16, -2.745172e-10 },
                new double[] { -0.001058381, 1.019755e-07, 0.001058279, -1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(default)");
        yield return new TestCaseData(false, "ud=5e16", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.067948e-06, 4.42111e-13, -1.067949e-06, -5.020059e-14 },
                new double[] { 0.0001465728, 2.569558e-08, -0.0001465985, -8.021109e-13 },
                new double[] { 5.025606e-05, 3.407103e-10, -5.02564e-05, -1.011682e-12 },
                new double[] { 0.0004923213, 2.332905e-08, -0.0004923447, -3.413414e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.384639e-16, -2.745172e-10 },
                new double[] { -0.001055783, 1.019584e-07, 0.001055681, -1.023024e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(ud)");
        yield return new TestCaseData(false, "mobmod=1 ud=5e16 uc=-0.05", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.067948e-06, 4.42111e-13, -1.067949e-06, -5.020059e-14 },
                new double[] { 0.0001465728, 2.569558e-08, -0.0001465985, -8.021109e-13 },
                new double[] { 5.025606e-05, 3.407103e-10, -5.02564e-05, -1.011682e-12 },
                new double[] { 0.0004898094, 2.33241e-08, -0.0004898327, -3.413166e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.384639e-16, -2.745172e-10 },
                new double[] { -0.001054759, 1.019516e-07, 0.001054657, -1.023023e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(mobmod1)");
        yield return new TestCaseData(false, "mobmod=2 ud=5e16 eu=1.5 ua=1e-14 uc=-1e-15", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.475663e-06, 4.42215e-13, -1.475664e-06, -5.02017e-14 },
                new double[] { 0.0002059511, 2.569854e-08, -0.0002059768, -8.021286e-13 },
                new double[] { 6.76336e-05, 3.414287e-10, -6.763395e-05, -1.01825e-12 },
                new double[] { 0.0006905937, 2.372401e-08, -0.0006906175, -3.433887e-12 },
                new double[] { 2.745196e-10, -2.183522e-15, -1.893633e-16, -2.745172e-10 },
                new double[] { -0.001408071, 1.044767e-07, 0.001407967, -1.023183e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(mobmod2)");
        yield return new TestCaseData(false, "epsrox=6 toxe=3e-9 toxp=2.7e-9 toxm=3e-9", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.230398e-06, 4.342305e-18, -1.230398e-06, -5.019206e-14 },
                new double[] { 0.0001648605, 9.293682e-13, -0.0001648605, -5.02255e-14 },
                new double[] { 5.513724e-05, 4.326057e-15, -5.513724e-05, -1.013e-12 },
                new double[] { 0.0005493241, 8.746583e-13, -0.0005493241, -2.049789e-12 },
                new double[] { 8.010647e-13, -1.169513e-20, -2.899923e-16, -8.007747e-13 },
                new double[] { -0.001151049, 7.231143e-12, 0.001151049, -8.263211e-13 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(epsrox)");
        yield return new TestCaseData(false, "pigcd=", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093971e-06, 4.466879e-13, -1.093972e-06, -5.020066e-14 },
                new double[] { 0.0001473092, 2.627203e-08, -0.0001473355, -8.021111e-13 },
                new double[] { 5.113116e-05, 3.575926e-10, -5.113152e-05, -1.011974e-12 },
                new double[] { 0.0004950805, 2.710136e-08, -0.0004951076, -3.413687e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419326e-16, -2.745172e-10 },
                new double[] { -0.001058389, 1.267871e-07, 0.001058263, -1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(igcmod)");
        yield return new TestCaseData(false, "igcmod=2 pigcd=", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093971e-06, 4.205487e-13, -1.093971e-06, -5.020066e-14 },
                new double[] { 0.0001473092, 2.618925e-08, -0.0001473354, -8.021111e-13 },
                new double[] { 5.113114e-05, 4.107054e-10, -5.113155e-05, -1.011974e-12 },
                new double[] { 0.0004950828, 2.249302e-08, -0.0004951053, -3.413687e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419326e-16, -2.745172e-10 },
                new double[] { -0.001058388, 1.240669e-07, 0.001058264, -1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(igcmod2)");
        yield return new TestCaseData(false, "jss=1e-2 jsd=1e-2", "as=0 ad=0 ps=0 pd=0", 27.0,
            new[] { new double[] { 0, 0, 0, 0.5 }, new double[] { 0.3, 0, 0, 0.6 } },
            new[]
            {
                new double[] { -5e-13, -3.501209e-17, -5e-13, 1.000035e-12 },
                new double[] { 1.309343e-07, -1.98928e-15, -1.309352e-07, 9.019849e-13 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(junction)");
        yield return new TestCaseData(false, "", "as=1e-12 ad=1e-12 ps=0 pd=0", 27.0,
            new[] { new double[] { 0, 0, 0, 0.5 }, new double[] { 0.3, 0, 0, 0.6 } },
            new[]
            {
                new double[] { -7.436124e-08, -3.501209e-17, -7.436124e-08, 1.487225e-07 },
                new double[] { 1.309017e-07, -1.98928e-15, -3.682978e-06, 3.552076e-06 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(perimeter)");
        yield return new TestCaseData(false, "diomod=0", "as=1e-12 ad=1e-12 ps=5e-6 pd=5e-6", 27.0,
            new[] { new double[] { 0, 0, 0, 0.7 }, new double[] { 1, 0, 0, -1 }, new double[] { 11, 0, 0, 0 } },
            new[]
            {
                new double[] { -0.0001867538, -1.090289e-13, -0.0001867538, 0.0003735076 },
                new double[] { 4.833213e-12, 2.691566e-16, -1.832555e-12, -3.000927e-12 },
                new double[] { 20.60462, -0, -2.850337e-07, -20.60462 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(diomod0)");
        yield return new TestCaseData(false, "diomod=2", "as=1e-12 ad=1e-12 ps=5e-6 pd=5e-6", 27.0,
            new[] { new double[] { 0, 0, 0, 0.7 }, new double[] { 1, 0, 0, -1 }, new double[] { 11, 0, 0, 0 } },
            new[]
            {
                new double[] { -0.0001867538, -1.090289e-13, -0.0001867538, 0.0003735076 },
                new double[] { 4.833213e-12, 2.691566e-16, -1.832555e-12, -3.000927e-12 },
                new double[] { 0.2604577, -0, -2.850337e-07, -0.2604574 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(diomod2)");
        yield return new TestCaseData(false, "jtss=1e-3 jtssws=1e-8 jtsswgs=1e-8 jtsd=2e-3 njts=15 njtssw=18 njtsswg=16 tnjts=0.1 xtss=0.5 vtss=5", "as=1e-12 ad=1e-12 ps=5e-6 pd=5e-6", 85.0,
            new[] { new double[] { 1, 0, 0, -1 }, new double[] { 0, 0, 0, 0.3 } },
            new[]
            {
                new double[] { 4.081541e-11, 1.254867e-15, -3.029549e-11, -1.052117e-11 },
                new double[] { -1.712281e-08, -6.158835e-18, -1.712279e-08, 3.42456e-08 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(tat)");
        yield return new TestCaseData(false, "lambda=1e-9 vtl=2e5 xn=3 lc=5e-9", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.096591e-06, 4.421177e-13, -1.096591e-06, -5.020067e-14 },
                new double[] { 0.0001473387, 2.569561e-08, -0.0001473644, -8.021111e-13 },
                new double[] { 5.239597e-05, 3.407467e-10, -5.239631e-05, -1.012262e-12 },
                new double[] { 0.0005227765, 2.333449e-08, -0.0005227998, -3.416123e-12 },
                new double[] { 2.745196e-10, -2.183522e-15, -1.435272e-16, -2.745172e-10 },
                new double[] { -0.001114254, 1.019755e-07, 0.001114152, -1.023035e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(velocity)");
        yield return new TestCaseData(false, "ud=5e16 ud1=1e14 tvoff=1e-3", "", 100.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.56495e-06, 1.501401e-12, -1.564948e-06, -3.018449e-12 },
                new double[] { 7.711391e-05, 2.82757e-08, -7.714218e-05, -5.513168e-12 },
                new double[] { 3.920611e-05, 3.779068e-10, -3.920649e-05, -4.768326e-12 },
                new double[] { 0.0002850437, 2.508113e-08, -0.0002850687, -1.487362e-11 },
                new double[] { 2.783048e-10, -8.607735e-15, -2.252313e-14, -2.782737e-10 },
                new double[] { -0.0005998973, 1.091349e-07, 0.0005997884, -1.82798e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(temp0)");
        yield return new TestCaseData(false, "tempmod=1 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 tvoff=1e-3 tvfbsdoff=1e-3", "", 100.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 2.309049e-06, 1.501676e-12, -2.309047e-06, -3.018451e-12 },
                new double[] { 0.0001179155, 2.827771e-08, -0.0001179438, -5.513176e-12 },
                new double[] { 5.704966e-05, 3.788158e-10, -5.705003e-05, -4.770329e-12 },
                new double[] { 0.0004347599, 2.543419e-08, -0.0004347853, -1.488711e-11 },
                new double[] { 2.783152e-10, -8.607735e-15, -3.29321e-14, -2.782737e-10 },
                new double[] { -0.0008973057, 1.108936e-07, 0.000897195, -1.828049e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(temp1)");
        yield return new TestCaseData(false, "tempmod=2 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 tvoff=1e-3", "", -40.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 3.340113e-07, 4.468351e-13, -3.340117e-07, -5.001042e-14 },
                new double[] { 0.0001857882, 2.423874e-08, -0.0001858125, -5.999188e-13 },
                new double[] { 4.130801e-05, 3.288963e-10, -4.130833e-05, -1.023491e-12 },
                new double[] { 0.0005663295, 2.212288e-08, -0.0005663516, -2.988697e-12 },
                new double[] { 2.745192e-10, -8.393114e-16, -4.649886e-20, -2.745183e-10 },
                new double[] { -0.001246999, 9.765537e-08, 0.001246901, -7.869605e-11 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(temp2)");
        yield return new TestCaseData(false, "rdsmod=1", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.094872e-06, 4.413776e-13, -1.094873e-06, -5.020073e-14 },
                new double[] { 0.0001630456, 2.49695e-08, -0.0001630705, -7.295468e-13 },
                new double[] { 5.209648e-05, 3.288099e-10, -5.209681e-05, -1.011105e-12 },
                new double[] { 0.000536914, 2.097745e-08, -0.000536935, -3.012365e-12 },
                new double[] { 2.745194e-10, -2.183522e-15, -1.418078e-16, -2.745171e-10 },
                new double[] { -0.001208222, 8.486654e-08, 0.001208137, -5.761639e-11 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(rdsmod)");
        yield return new TestCaseData(false, "", "nf=4 min=1", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.072866e-06, 4.354292e-13, -1.072866e-06, -5.020279e-14 },
                new double[] { 0.0001448831, 2.529982e-08, -0.0001449084, -7.894543e-13 },
                new double[] { 5.015794e-05, 3.355701e-10, -5.015828e-05, -1.011882e-12 },
                new double[] { 0.0004857685, 2.298259e-08, -0.0004857914, -3.390022e-12 },
                new double[] { 2.703931e-10, -2.158263e-15, -1.390698e-16, -2.703908e-10 },
                new double[] { -0.001038446, 1.004444e-07, 0.001038346, -1.006333e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(fingers)");
        yield return new TestCaseData(false, "wpemod=1 kvth0=1e-9 stk2=1e-9 steta0=1e-10 web=1 wec=1 kvth0we=1e-3 k2we=1e-3", "sa=2e-7 sb=3e-7 sc=1e-6", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 9.669189e-07, 3.589252e-13, -9.669192e-07, -5.020013e-14 },
                new double[] { 0.0001457903, 2.493551e-08, -0.0001458152, -7.282953e-13 },
                new double[] { 4.7548e-05, 3.098945e-10, -4.754831e-05, -1.012307e-12 },
                new double[] { 0.0004790269, 2.253831e-08, -0.0004790494, -3.233793e-12 },
                new double[] { 2.745195e-10, -2.682896e-15, -1.235852e-16, -2.745167e-10 },
                new double[] { -0.001043411, 9.935641e-08, 0.001043312, -9.397858e-11 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(stress)");
        yield return new TestCaseData(false, "pscbe1=-1e5 pscbe2=1e-5", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093971e-06, 4.421177e-13, -1.093972e-06, -5.020066e-14 },
                new double[] { 0.0001473096, 2.569561e-08, -0.0001473353, -8.021111e-13 },
                new double[] { 5.111338e-05, 3.407467e-10, -5.111372e-05, -1.011974e-12 },
                new double[] { 0.0004950706, 2.333449e-08, -0.0004950939, -3.413687e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419231e-16, -2.745172e-10 },
                new double[] { -0.001058381, 1.019755e-07, 0.001058279, -1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(scbe)");
        yield return new TestCaseData(false, "agidl=1e-9", "", 27.0,
            new[] { new double[] { 1.5, -0.5, 0, 0 }, new double[] { -1, -0.5, 0, -1.2 } },
            new[]
            {
                new double[] { 3.62991e-11, -3.703357e-17, -2.671071e-15, -3.62964e-11 },
                new double[] { -2.743475e-05, 3.573142e-10, 2.743439e-05, -1.412882e-12 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(gidl)");
        yield return new TestCaseData(false, "rbodymod=1 rgatemod=2 capmod=1", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093971e-06, 4.421168e-13, -1.093972e-06, -5.020066e-14 },
                new double[] { 0.0001473095, 2.569553e-08, -0.0001473352, -8.021037e-13 },
                new double[] { 5.113117e-05, 3.407466e-10, -5.113151e-05, -1.011974e-12 },
                new double[] { 0.0004950819, 2.333439e-08, -0.0004951053, -3.413686e-12 },
                new double[] { 2.745195e-10, -2.182282e-15, -1.419331e-16, -2.745172e-10 },
                new double[] { -0.001058377, 1.019742e-07, 0.001058275, -1.022988e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(body)");
        yield return new TestCaseData(false, "capmod=0", "", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.093971e-06, 4.421177e-13, -1.093972e-06, -5.020066e-14 },
                new double[] { 0.0001473096, 2.569561e-08, -0.0001473353, -8.021111e-13 },
                new double[] { 5.113118e-05, 3.407467e-10, -5.113152e-05, -1.011974e-12 },
                new double[] { 0.000495083, 2.333449e-08, -0.0004951063, -3.413687e-12 },
                new double[] { 2.745195e-10, -2.183522e-15, -1.419326e-16, -2.745172e-10 },
                new double[] { -0.001058381, 1.019755e-07, 0.001058279, -1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(capmod0)");
        yield return new TestCaseData(true, "", "", 27.0,
            new[] { new double[] { -0.05, -0.3, 0, 0 }, new double[] { -0.05, -1, 0, 0 }, new double[] { -1, -0.5, 0, 0 }, new double[] { -1, -1, 0, 0.5 }, new double[] { -0.8, 0.6, 0, 0 }, new double[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new double[] { -1.093971e-06, -7.097579e-17, 1.093971e-06, 5.020066e-14 },
                new double[] { -0.0001473223, -1.116209e-11, 0.0001473223, 8.021111e-13 },
                new double[] { -5.113134e-05, -5.83219e-14, 5.113134e-05, 1.011974e-12 },
                new double[] { -0.0004950941, -1.099023e-11, 0.0004950941, 3.413687e-12 },
                new double[] { -2.745195e-10, 2.183522e-15, 1.419326e-16, 2.745172e-10 },
                new double[] { 0.001058326, -1.711701e-10, -0.001058326, 1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(default PMOS)");
        yield return new TestCaseData(true, "pigcd=", "", 27.0,
            new[] { new double[] { -0.05, -0.3, 0, 0 }, new double[] { -0.05, -1, 0, 0 }, new double[] { -1, -0.5, 0, 0 }, new double[] { -1, -1, 0, 0.5 }, new double[] { -0.8, 0.6, 0, 0 }, new double[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new double[] { -1.093971e-06, -7.143069e-17, 1.093971e-06, 5.020066e-14 },
                new double[] { -0.0001473223, -1.139562e-11, 0.0001473223, 8.021111e-13 },
                new double[] { -5.113134e-05, -6.120038e-14, 5.113134e-05, 1.011974e-12 },
                new double[] { -0.000495094, -1.254335e-11, 0.0004950941, 3.413687e-12 },
                new double[] { -2.745195e-10, 2.183522e-15, 1.419326e-16, 2.745172e-10 },
                new double[] { 0.001058326, -1.881427e-10, -0.001058326, 1.023025e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(igcmod PMOS)");
        yield return new TestCaseData(true, "ud=5e16", "", 27.0,
            new[] { new double[] { -0.05, -0.3, 0, 0 }, new double[] { -0.05, -1, 0, 0 }, new double[] { -1, -0.5, 0, 0 }, new double[] { -1, -1, 0, 0.5 }, new double[] { -0.8, 0.6, 0, 0 }, new double[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new double[] { -1.067948e-06, -7.097486e-17, 1.067948e-06, 5.020059e-14 },
                new double[] { -0.0001465855, -1.116208e-11, 0.0001465855, 8.021109e-13 },
                new double[] { -5.025623e-05, -5.831567e-14, 5.025623e-05, 1.011682e-12 },
                new double[] { -0.0004923324, -1.098799e-11, 0.0004923324, 3.413414e-12 },
                new double[] { -2.745195e-10, 2.183522e-15, 1.384639e-16, 2.745172e-10 },
                new double[] { 0.001055728, -1.711584e-10, -0.001055728, 1.023024e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(ud PMOS)");
        yield return new TestCaseData(true, "ud=5e16 ud1=1e14 tvoff=1e-3", "", 100.0,
            new[] { new double[] { -0.05, -0.3, 0, 0 }, new double[] { -0.05, -1, 0, 0 }, new double[] { -1, -0.5, 0, 0 }, new double[] { -1, -1, 0, 0.5 }, new double[] { -0.8, 0.6, 0, 0 }, new double[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new double[] { -1.56495e-06, -2.992248e-16, 1.564947e-06, 3.018449e-12 },
                new double[] { -7.712793e-05, -1.458582e-11, 7.712794e-05, 5.513168e-12 },
                new double[] { -3.92063e-05, -6.847592e-14, 3.920629e-05, 4.768326e-12 },
                new double[] { -0.0002850554, -1.557839e-11, 0.0002850554, 1.487362e-11 },
                new double[] { -2.783048e-10, 8.607735e-15, 2.252313e-14, 2.782737e-10 },
                new double[] { 0.0005998382, -2.527599e-10, -0.0005998381, 1.82798e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(temp0 PMOS)");
        yield return new TestCaseData(true, "mtrlmod=1 eot=1.7e-9 easub=4.05 phig=4.9", "", 27.0,
            new[] { new double[] { -0.05, -0.3, 0, 0 }, new double[] { -0.05, -1, 0, 0 }, new double[] { -1, -0.5, 0, 0 }, new double[] { -1, -1, 0, 0.5 }, new double[] { -0.8, 0.6, 0, 0 }, new double[] { 0.6, -0.7, 0, 0.7 } },
            new[]
            {
                new double[] { -6.274292e-07, -2.702917e-16, 6.274292e-07, 5.021758e-14 },
                new double[] { -7.347774e-05, -3.845127e-11, 7.347778e-05, 2.189855e-12 },
                new double[] { -2.720621e-05, -2.29302e-13, 2.720621e-05, 1.003603e-12 },
                new double[] { -0.0002694306, -3.637896e-11, 0.0002694307, 5.885152e-12 },
                new double[] { -8.006185e-13, 6.246958e-15, 5.952363e-17, 7.94312e-13 },
                new double[] { 0.0006038261, -4.627117e-10, -0.0006038259, 2.514974e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(mtrlmodP PMOS)");
        yield return new TestCaseData(false, "kvth0=1e-9", "sa=2e-7 sb=3e-7", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 9.764363e-07, 3.63661e-13, -9.764366e-07, -5.020016e-14 },
                new double[] { 0.0001459089, 2.498114e-08, -0.0001459339, -7.324873e-13 },
                new double[] { 4.759358e-05, 3.114845e-10, -4.759389e-05, -1.012215e-12 },
                new double[] { 0.0004852646, 2.271307e-08, -0.0004852873, -3.286429e-12 },
                new double[] { 2.745195e-10, -2.648271e-15, -1.238354e-16, -2.745168e-10 },
                new double[] { -0.001046949, 9.954698e-08, 0.00104685, -9.476721e-11 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(st_kvth0)");
        yield return new TestCaseData(false, "wpemod=1 web=1 wec=1 kvth0we=1e-3", "sc=1e-6", 27.0,
            new[] { new double[] { 0.05, 0.3, 0, 0 }, new double[] { 0.05, 1, 0, 0 }, new double[] { 1, 0.5, 0, 0 }, new double[] { 1, 1, 0, -0.5 }, new double[] { 0.8, -0.6, 0, 0 }, new double[] { -0.6, 0.7, 0, -0.7 } },
            new[]
            {
                new double[] { 1.085663e-06, 4.363425e-13, -1.085663e-06, -5.020063e-14 },
                new double[] { 0.0001472154, 2.564697e-08, -0.0001472411, -7.972121e-13 },
                new double[] { 5.088748e-05, 3.387365e-10, -5.088782e-05, -1.011991e-12 },
                new double[] { 0.00049442, 2.32922e-08, -0.0004944433, -3.404736e-12 },
                new double[] { 2.745195e-10, -2.212065e-15, -1.406356e-16, -2.745172e-10 },
                new double[] { -0.001057611, 1.018103e-07, 0.001057509, -1.01779e-10 }
            }).SetName("When_BSIM4v6Currents_Expect_Reference(wpe_kv)");
    }

    [TestCaseSource(nameof(CurrentReferences))]
    public void When_BSIM4v6Currents_Expect_Reference(bool pmos, string model, string mosfet, double temperature, double[][] biases, double[][] references)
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
        yield return new TestCaseData(false, "", 27.0, new double[] { 0.05, 1, 0, 0 },
            new double[] { 2.677223e-08, -1.584498e-08, -1.814681e-08, -1.632259e-08, 3.321816e-08, -4.147306e-10, -7.538218e-09, 1.46857e-10, 2.257686e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(default NMOS 1)");
        yield return new TestCaseData(false, "", 27.0, new double[] { 1, 1, 0, -0.5 },
            new double[] { 8.523889e-09, -4.708269e-09, -3.654055e-09, -1.053908e-08, 2.899071e-08, -3.994297e-09, -4.745443e-09, -6.492362e-10, 1.793324e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(default NMOS 3)");
        yield return new TestCaseData(false, "rbodymod=1 rgatemod=2 capmod=1", 27.0, new double[] { 0.05, 1, 0, 0 },
            new double[] { 2.597997e-08, -1.53493e-08, -1.747382e-08, -1.61487e-08, 3.252407e-08, -3.223493e-10, -7.471004e-09, 1.045881e-10, 2.24639e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(body NMOS 1)");
        yield return new TestCaseData(false, "rbodymod=1 rgatemod=2 capmod=1", 27.0, new double[] { 1, 1, 0, -0.5 },
            new double[] { 8.742969e-09, -4.715093e-09, -3.654376e-09, -1.170146e-08, 2.858197e-08, -3.902399e-09, -4.70584e-09, -6.195839e-10, 1.784e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(body NMOS 3)");
        yield return new TestCaseData(false, "epsrox=6 toxe=3e-9 toxp=2.7e-9 toxm=3e-9", 27.0, new double[] { 0.05, 1, 0, 0 },
            new double[] { 2.499192e-08, -1.496486e-08, -1.616357e-08, -1.552614e-08, 3.153394e-08, -3.503835e-10, -7.134336e-09, -2.402063e-11, 2.192977e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(epsrox NMOS 1)");
        yield return new TestCaseData(false, "epsrox=6 toxe=3e-9 toxp=2.7e-9 toxm=3e-9", 27.0, new double[] { 1, 1, 0, -0.5 },
            new double[] { 9.117495e-09, -5.318189e-09, -3.650383e-09, -1.036751e-08, 2.772719e-08, -3.451458e-09, -4.568409e-09, -6.80905e-10, 1.752259e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(epsrox NMOS 3)");
        yield return new TestCaseData(false, "tempmod=1 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 tvoff=1e-3 tvfbsdoff=1e-3", 100.0, new double[] { 0.05, 1, 0, 0 },
            new double[] { 2.729527e-08, -1.599006e-08, -1.864533e-08, -1.622872e-08, 3.299256e-08, -3.900156e-10, -7.758747e-09, -1.945867e-11, 2.378409e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(temp1 NMOS 1)");
        yield return new TestCaseData(false, "tempmod=1 ud=5e16 ud1=1e-3 prt=1e-3 at=1e-3 ua1=1e-3 ub1=1e-3 uc1=1e-3 tvoff=1e-3 tvfbsdoff=1e-3", 100.0, new double[] { 1, 1, 0, -0.5 },
            new double[] { 8.408842e-09, -4.712659e-09, -3.536655e-09, -1.047397e-08, 2.878178e-08, -3.948364e-09, -4.580922e-09, -7.86295e-10, 1.794179e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(temp1 NMOS 3)");
        yield return new TestCaseData(false, "mtrlmod=1 eot=1.7e-9 phig=4.1 epsrgate=11 easub=4.05 vddeot=1.2 leffeot=1e-6 weffeot=1e-5 tempeot=300 ados=1 bdos=1", 27.0, new double[] { 0.05, 1, 0, 0 },
            new double[] { 2.609867e-08, -1.55176e-08, -1.75073e-08, -1.564319e-08, 3.180287e-08, -3.756134e-10, -7.289389e-09, 1.031717e-10, 2.211513e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(mtrlmod NMOS 1)");
        yield return new TestCaseData(false, "mtrlmod=1 eot=1.7e-9 phig=4.1 epsrgate=11 easub=4.05 vddeot=1.2 leffeot=1e-6 weffeot=1e-5 tempeot=300 ados=1 bdos=1", 27.0, new double[] { 1, 1, 0, -0.5 },
            new double[] { 8.534805e-09, -4.735349e-09, -3.654219e-09, -1.016604e-08, 2.77736e-08, -3.709381e-09, -4.638924e-09, -6.134136e-10, 1.763126e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(mtrlmod NMOS 3)");
        yield return new TestCaseData(false, "cvchargemod=1 minvcv=0.1 voffcvl=1e-9", 27.0, new double[] { 0.05, 1, 0, 0 },
            new double[] { 2.672006e-08, -1.577889e-08, -1.811765e-08, -1.848924e-08, 3.689115e-08, 2.800842e-10, -7.831215e-09, 6.469538e-10, 2.266755e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(cvcharge NMOS 1)");
        yield return new TestCaseData(false, "cvchargemod=1 minvcv=0.1 voffcvl=1e-9", 27.0, new double[] { 1, 1, 0, -0.5 },
            new double[] { 8.487891e-09, -4.612877e-09, -3.659884e-09, -1.235835e-08, 3.383345e-08, -4.291587e-09, -5.002091e-09, 4.842686e-11, 1.787682e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(cvcharge NMOS 3)");
        yield return new TestCaseData(true, "", 27.0, new double[] { -0.05, -1, 0, 0 },
            new double[] { 2.677223e-08, -1.584498e-08, -1.814681e-08, -1.632259e-08, 3.321816e-08, -4.147306e-10, -7.538218e-09, 1.46857e-10, 2.257686e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(default PMOS 1)");
        yield return new TestCaseData(true, "", 27.0, new double[] { -1, -1, 0, 0.5 },
            new double[] { 8.523889e-09, -4.708269e-09, -3.654055e-09, -1.053908e-08, 2.899071e-08, -3.994297e-09, -4.745443e-09, -6.492362e-10, 1.793324e-08 }).SetName("When_BSIM4v6Capacitances_Expect_Reference(default PMOS 3)");
    }

    [TestCaseSource(nameof(CapacitanceReferences))]
    public void When_BSIM4v6Capacitances_Expect_Reference(bool pmos, string model, double temperature, double[] bias, double[] references)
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
    public void When_BSIM4v6Conductances_Expect_DerivativesOfCurrents(
        [Values("ud=5e16", "mobmod=1 ud=5e16 uc=-0.05", "mobmod=2 ud=5e16 eu=1.5 ua=1e-14 uc=-1e-15", "igcmod=2 pigcd=", "rdsmod=1",
            "mobmod=3 ua=0.3 eu=1.5 uc=-0.01 ud=0.1 ucs=1.7", "mtrlmod=1 eot=1.7e-9 phig=4.1 epsrgate=11 easub=4.05",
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
    public void When_BSIM4v6Capacitances_Expect_DerivativesOfCharges([Values(0, 1, 2)] int capmod, [Values(0, 1, 2)] int point)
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

    [TestCase("", "", 1000, 0.943075, 1.545656e-06)]
    [TestCase("", "", 1e+09, 0.943075, 6.627772e-09)]
    [TestCase("", "nf=4", 1e+09, 0.9476919, 6.595685e-09)]
    [TestCase("tnoimod=1", "", 1e+09, 0.943075, 5.61814e-09)]
    [TestCase("tnoimod=1 tnoia=3 tnoib=5 rnoib=0.8", "", 1e+09, 0.943075, 5.61814e-09)]
    [TestCase("tnoimod=1 rdsmod=1", "nf=2", 1e+09, 0.9310503, 5.842826e-09)]
    [TestCase("rgatemod=1", "nf=2", 1e+09, 0.9446515, 6.618237e-09)]
    [TestCase("rgatemod=2 rshg=20", "nf=2", 1e+09, 0.9446517, 6.645778e-09)]
    [TestCase("rgatemod=3 rshg=20 rbodymod=1", "nf=2", 1e+09, 0.9446517, 6.684057e-09)]
    [TestCase("fnoimod=0 kf=1e-24 af=1.1 ef=0.9", "", 10000, 0.943075, 1.176981e-05)]
    public void When_BSIM4v6Noise_Expect_Reference(string model, string mosfet, double frequency, double drain, double density)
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
    public void When_BSIM4v6Transient_Expect_NoException()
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
