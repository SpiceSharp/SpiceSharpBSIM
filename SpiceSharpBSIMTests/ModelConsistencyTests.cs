using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using NUnit.Framework;
using SpiceSharp;
using SpiceSharp.Attributes;
using SpiceSharp.Components;
using SpiceSharp.Entities;
using SpiceSharp.Simulations;

namespace SpiceSharpBSIMTests;

/// <summary>
/// Tests that do not need another simulator: they check properties that every correct model has, such as
/// charge conservation, symmetry between drain and source, and simulations that can be repeated.
/// </summary>
[TestFixture]
public class ModelConsistencyTests : Framework
{
    private static readonly string[] _all = { "BSIM1", "BSIM2", "BSIM3v0", "BSIM3v1", "BSIM3v2", "BSIM3", "BSIM4" };
    private static readonly string[] _bsim3 = { "BSIM3v0", "BSIM3v1", "BSIM3v2", "BSIM3" };
    private static readonly string[] _pins = { "d", "g", "s", "b" };

    private const string _bsim1Card =
        "temp=25 muz=600 vdd=5 vfb=-0.3 phi=0.6 k1=0.5 k2=0.03 eta=0.02 u0=0.05 u1=0.05 x2e=-0.007 x3e=0.001 x2mz=2 " +
        "x2ms=3 x3ms=2 x2u0=0.002 x2u1=0.002 x3u1=0.002 mus=700 n0=0.9 nb=0.05 nd=0.02 tox=2.5e-2 mj=0.5 mjsw=0.33 " +
        "pb=0.8 pbsw=1.0 xpart=1.0 cj=4e-4 cjsw=3e-10 js=1e-4 rsh=20 dl=0.05 dw=0.1 cgso=2e-10 cgdo=2e-10 cgbo=1e-10";
    private const string _bsim2Card =
        "temp=27 vfb=-0.6 phi=0.8 k1=0.6 k2=0.02 mu0=450 n0=1.3 tox=2e-2 mj=0.5 mjsw=0.33 pb=0.8 pbsw=1.0 xpart=1.0 " +
        "vdd=5 vgg=5 vbb=5 eta0=0.01 etab=0.002 mus0=500 ua0=0.05 u10=0.05 cj=4e-4 cjsw=3e-10 js=1e-4 rsh=20 dl=0.05 " +
        "dw=0.1 cgso=2e-10 cgdo=2e-10 cgbo=1e-10 vof0=1.5 vghigh=0.2 vglow=-0.15 mu20=1.2 mu30=5 mu40=0.2 ai0=0.1 " +
        "bi0=10";
    private const string _bsim3Card =
        "tnom=27.0 nch=1.024685e17 tox=1.0e-08 xj=1.0e-07 lint=3.7586e-08 wint=-2.02e-07 vth0=0.6094574 k1=0.5341038 " +
        "k2=1.703463e-03 k3=-17.24589 dvt0=0.1767506 dvt1=0.5109418 dvt2=-0.05 nlx=9.979638e-08 w0=1e-6 k3b=4.139039 " +
        "vsat=97662.05 ua=-1.748481e-09 ub=3.178541e-18 uc=1.3623e-10 rdsw=298.873 u0=307.2991 prwb=-2.24e-4 " +
        "a0=0.4976366 keta=-2.195445e-02 a1=0.0332883 a2=0.9 voff=-9.623903e-02 nfactor=0.8408191 cit=3.994609e-04 " +
        "cdsc=1.130797e-04 cdscb=2.4e-5 eta0=0.0145072 etab=-3.870303e-03 dsub=0.4116711 pclm=1.813153 " +
        "pdiblc1=2.003703e-02 pdiblc2=0.00129051 pdiblcb=-1.034e-3 drout=0.4380235 pscbe1=5.752058e08 " +
        "pscbe2=7.510319e-05 pvag=0.6370527 prt=68.7 ngate=1.e20 alpha0=1.e-7 beta0=28.4 prwg=-0.001 ags=1.2 dvt0w=0.58 " +
        "dvt1w=5.3e6 dvt2w=-0.0032 kt1=-0.3 kt2=-0.03 at=33000 ute=-1.5 ua1=4.31e-09 ub1=7.61e-18 uc1=-2.378e-10 " +
        "kt1l=1e-8 wr=1 b0=1e-7 b1=1e-7 dwg=5e-8 dwb=2e-8 delta=0.015 cgdl=1e-10 cgsl=1e-10 cgbo=1e-10 xpart=0.0 " +
        "cgdo=0.4e-9 cgso=0.4e-9 clc=0.1e-6 cle=0.6 ckappa=0.6 cj=5e-4 cjsw=3e-10 js=1e-4 rsh=20";
    private const string _bsim4Card =
        "binunit=1 mobmod=0 capmod=2 igcmod=1 igbmod=1 geomod=1 diomod=1 rdsmod=0 rbodymod=0 rgatemod=0 permod=1 " +
        "acnqsmod=0 trnqsmod=0 tnom=27 toxe=1.8e-009 toxp=1.5e-009 toxm=1.8e-009 dtox=3e-010 epsrox=3.9 wint=5e-009 " +
        "lint=0 toxref=1.8e-009 vth0=0.42261 k1=0.4 k2=0.01 k3=0.5 k3b=0.1 w0=2.5e-006 dvt0=1 dvt1=2 dvt2=-0.03 " +
        "dvt0w=0.1 dvt1w=5e5 dvt2w=-0.03 dsub=0.1 minv=0.05 voffl=0 dvtp0=1e-010 dvtp1=0.1 lpe0=1e-9 lpeb=1e-9 " +
        "xj=1.4e-008 ngate=1e020 ndep=3.24e018 nsd=2e020 phin=0.01 cdsc=2e-4 cdscb=1e-5 cdscd=1e-5 cit=1e-4 voff=-0.13 " +
        "nfactor=1.6 eta0=0.0125 etab=-0.01 u0=0.049 ua=6e-010 ub=1.2e-018 uc=-3e-11 vsat=130000 a0=1 ags=0.1 a1=0.01 " +
        "a2=0.95 b0=1e-8 b1=1e-8 keta=0.04 dwg=1e-9 dwb=1e-9 pclm=0.02 pdiblc1=0.001 pdiblc2=0.001 pdiblcb=-0.005 " +
        "drout=0.5 pvag=0.1 delta=0.01 pscbe1=8.14e008 pscbe2=1e-007 fprout=0.2 pdits=0.08 pditsd=0.23 pditsl=2300000 " +
        "rsh=5 rdsw=210 rsw=80 rdw=80 prwg=0.1 prwb=0.05 wr=1 alpha0=0.0074 alpha1=0.005 beta0=30 agidl=0.0002 " +
        "bgidl=2.1e009 cgidl=0.0002 egidl=0.8 aigbacc=0.012 bigbacc=0.0028 cigbacc=0.002 nigbacc=1 aigbinv=0.014 " +
        "bigbinv=0.004 cigbinv=0.004 eigbinv=1.1 nigbinv=3 aigc=0.012211 bigc=0.0027432 cigc=0.002 aigs=0.011 " +
        "bigs=0.0027 cigs=0.002 aigd=0.0115 bigd=0.0028 cigd=0.0021 nigc=1 poxedge=1 pigcd=1 ntox=1 xrcrg1=12 xrcrg2=5 " +
        "cgso=1.1e-010 cgdo=1.1e-010 cgbo=2.56e-011 cgdl=2.653e-010 cgsl=2.653e-010 ckappas=0.03 ckappad=0.03 acde=1 " +
        "moin=15 noff=0.9 voffcv=0.02 kt1=-0.11 kt1l=1e-10 kt2=0.022 ute=-1.5 ua1=4.31e-009 ub1=7.61e-018 uc1=-5.6e-011 " +
        "prt=10 at=33000 fnoimod=1 tnoimod=0 jss=0.0001 jsws=1e-011 jswgs=1e-010 njs=1 ijthsfwd=0.01 ijthsrev=0.001 " +
        "bvs=10 xjbvs=1 jsd=0.0001 jswd=1e-011 jswgd=1e-010 njd=1 ijthdfwd=0.01 ijthdrev=0.001 bvd=10 xjbvd=1 pbs=1 " +
        "cjs=0.0005 mjs=0.5 pbsws=1 cjsws=5e-010 mjsws=0.33 pbswgs=1 cjswgs=3e-010 mjswgs=0.33 pbd=1 cjd=0.0005 mjd=0.5 " +
        "pbswd=1 cjswd=5e-010 mjswd=0.33 pbswgd=1 cjswgd=5e-010 mjswgd=0.33 tpb=0.005 tcj=0.001 tpbsw=0.005 tcjsw=0.001 " +
        "tpbswg=0.005 tcjswg=0.001 xtis=3 xtid=3 dmcg=5e-008 dmdg=5e-008 dmcgt=6e-008 dwj=4.5e-008 xgw=3e-007 " +
        "xgl=4e-008 rshg=0.4 gbmin=1e-010 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15 ngcon=1";

    private static double Supply(string type) => type switch { "BSIM1" or "BSIM2" => 3.0, "BSIM4" => 1.2, _ => 2.5 };

    /// <summary>
    /// Creates a model. An override without a value removes the parameter from the model card.
    /// </summary>
    private IEntity CreateModel(string type, string overrides = "")
    {
        IEntity model = type switch
        {
            "BSIM1" => new BSIM1Model("mod"),
            "BSIM2" => new BSIM2Model("mod"),
            "BSIM3v0" => new BSIM3v0Model("mod"),
            "BSIM3v1" => new BSIM3v1Model("mod"),
            "BSIM3v2" => new BSIM3v2Model("mod"),
            "BSIM3" => new BSIM3Model("mod"),
            "BSIM4" => new BSIM4Model("mod"),
            _ => throw new ArgumentException(type)
        };
        string card = type switch { "BSIM1" => _bsim1Card, "BSIM2" => _bsim2Card, "BSIM4" => _bsim4Card, _ => _bsim3Card };
        var parameters = card.Split(' ').Select(p => p.Split('=')).ToDictionary(p => p[0], p => p[1]);
        foreach (var item in overrides.Split(' ', StringSplitOptions.RemoveEmptyEntries).Select(p => p.Split('=')))
        {
            if (item[1].Length == 0)
                parameters.Remove(item[0]);
            else
                parameters[item[0]] = item[1];
        }
        model.TrySetParameter("path", Path.Combine(TestContext.CurrentContext.WorkDirectory, $"check_{Guid.NewGuid():N}.log"));
        ApplyParameters(model, string.Join(" ", parameters.Select(p => p.Key + "=" + p.Value)));
        return model;
    }

    private IComponent CreateMosfet(string type, string name, string suffix = "", string parameters = "")
    {
        IComponent mosfet = type switch
        {
            "BSIM1" => new BSIM1(name),
            "BSIM2" => new BSIM2(name),
            "BSIM3v0" => new BSIM3v0(name),
            "BSIM3v1" => new BSIM3v1(name),
            "BSIM3v2" => new BSIM3v2(name),
            "BSIM3" => new BSIM3(name),
            "BSIM4" => new BSIM4(name),
            _ => throw new ArgumentException(type)
        };
        ((Component)mosfet).Connect(_pins.Select(p => p + suffix).ToArray());
        mosfet.Model = "mod";
        ApplyParameters(mosfet, "w=5e-6 l=1e-6 as=5e-12 ad=5e-12 ps=12e-6 pd=12e-6 " + parameters);
        return mosfet;
    }

    /// <summary>
    /// Creates a circuit with one transistor, and a voltage source on every pin.
    /// </summary>
    private Circuit CreateCircuit(string type, double[] bias, string model = "", string mosfet = "")
    {
        var ckt = new Circuit(CreateModel(type, model), CreateMosfet(type, "M1", "", mosfet));
        for (int i = 0; i < 4; i++)
            ckt.Add(new VoltageSource("V" + _pins[i], _pins[i], "0", bias[i]));
        return ckt;
    }

    private static T Tighten<T>(T simulation) where T : BiasingSimulation
    {
        simulation.BiasingParameters.RelativeTolerance = 1e-7;
        simulation.BiasingParameters.VoltageTolerance = 1e-10;
        simulation.BiasingParameters.AbsoluteTolerance = 1e-15;
        simulation.BiasingParameters.DcMaxIterations = 500;
        return simulation;
    }

    /// <summary>
    /// The currents going into the drain, gate, source and bulk.
    /// </summary>
    private static double[] Currents(OP op, IEntityCollection ckt, bool rerun = false)
    {
        var exports = _pins.Select(p => new RealCurrentExport(op, "V" + p)).ToArray();
        double[] result = null;
        foreach (int _ in rerun ? op.Rerun() : op.Run(ckt))
            result = exports.Select(e => -e.Value).ToArray();
        return result;
    }

    private static double[] Currents(IEntityCollection ckt) => Currents(Tighten(new OP("op")), ckt);

    /// <summary>
    /// The admittances between all pins at 1MHz.
    /// </summary>
    private static Complex[,] Admittances(IEntityCollection ckt, double frequency = 1e6)
    {
        var result = new Complex[4, 4];
        for (int j = 0; j < 4; j++)
        {
            for (int i = 0; i < 4; i++)
                ckt["V" + _pins[i]].SetParameter("acmag", i == j ? 1.0 : 0.0);
            var ac = Tighten(new AC("ac", new[] { frequency }));
            var exports = _pins.Select(p => new ComplexCurrentExport(ac, "V" + p)).ToArray();
            foreach (int _ in ac.Run(ckt))
            {
                for (int i = 0; i < 4; i++)
                    result[i, j] = -exports[i].Value;
            }
        }
        return result;
    }

    private static void AssertClose(double[] actual, double[] expected, double relative)
    {
        double absolute = expected.Max(Math.Abs) * relative;
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(absolute), $"Element {i}");
    }

    private static double[] Flatten(Complex[,] values) => values.Cast<Complex>().Select(c => c.Imaginary).ToArray();

    [TestCaseSource(nameof(_all))]
    public void When_ParameterNotSpecified_Expect_NotGiven(string type)
    {
        // Default values that count as specified stop the models from deriving them from other parameters
        IEntity[] entities = type switch
        {
            "BSIM1" => new IEntity[] { new BSIM1Model("m"), new BSIM1("M") },
            "BSIM2" => new IEntity[] { new BSIM2Model("m"), new BSIM2("M") },
            "BSIM3v0" => new IEntity[] { new BSIM3v0Model("m"), new BSIM3v0("M") },
            "BSIM3v1" => new IEntity[] { new BSIM3v1Model("m"), new BSIM3v1("M") },
            "BSIM3v2" => new IEntity[] { new BSIM3v2Model("m"), new BSIM3v2("M") },
            "BSIM3" => new IEntity[] { new BSIM3Model("m"), new BSIM3("M") },
            _ => new IEntity[] { new BSIM4Model("m"), new BSIM4("M") },
        };
        var given = new List<string>();
        foreach (var set in entities.SelectMany(e => e.ParameterSets))
        {
            foreach (var property in set.GetType().GetProperties())
            {
                if (!property.PropertyType.IsGenericType || property.PropertyType.GetGenericTypeDefinition() != typeof(GivenParameter<>))
                    continue;
                object value = property.GetValue(set);
                if ((bool)property.PropertyType.GetProperty("Given").GetValue(value))
                    given.Add(property.Name);
            }
        }
        Assert.That(given, Is.Empty);
    }

    [Test]
    public void When_BSIM4BodyFactorNotSpecified_Expect_DerivedFromDoping()
    {
        // k1 and k2 follow from the doping if they are not specified, so the doping has to have an effect
        var bias = new[] { 1.2, 0.8, 0.0, -0.8 };
        double id1 = Currents(CreateCircuit("BSIM4", bias, "k1= k2= ndep=2e17 vth0= igcmod=0 igbmod=0"))[0];
        double id2 = Currents(CreateCircuit("BSIM4", bias, "k1= k2= ndep=2e18 vth0= igcmod=0 igbmod=0"))[0];
        Assert.That(id1, Is.GreaterThan(1.05 * id2));
    }

    [TestCaseSource(nameof(_all))]
    public void When_SheetResistance_Expect_SameAsResistors(string type)
    {
        double v = Supply(type);
        var bias = new[] { v, v, 0.0, 0.0 };
        double expected, actual = Currents(CreateCircuit(type, bias, "rsh=400", "nrd=0.7 nrs=0.5"))[0];
        {
            var ckt = new Circuit(CreateModel(type, "rsh=0"), CreateMosfet(type, "M1", "i"),
                new Resistor("Rd", "d", "di", 280), new Resistor("Rs", "s", "si", 200),
                new VoltageSource("Vgi", "gi", "g", 0), new VoltageSource("Vbi", "bi", "b", 0));
            for (int i = 0; i < 4; i++)
                ckt.Add(new VoltageSource("V" + _pins[i], _pins[i], "0", bias[i]));
            expected = Currents(ckt)[0];
        }
        double ideal = Currents(CreateCircuit(type, bias, "rsh=0"))[0];
        Assert.That(actual, Is.EqualTo(expected).Within(1e-5 * expected));
        Assert.That(actual, Is.LessThan(0.98 * ideal));
    }

    [TestCaseSource(nameof(_all))]
    public void When_DrainAndSourceSwapped_Expect_SwappedAdmittances(string type)
    {
        double v = Supply(type);
        string model = type == "BSIM4" ? "aigs=0.0115 bigs=0.0028 cigs=0.0021 cjs=0.0005 cjswgs=5e-10" : "";
        var forward = Admittances(CreateCircuit(type, new[] { 0.8 * v, 0.9 * v, 0.05 * v, -0.1 * v }, model));
        var reverse = Admittances(CreateCircuit(type, new[] { 0.05 * v, 0.9 * v, 0.8 * v, -0.1 * v }, model));
        var swapped = new Complex[4, 4];
        int[] map = { 2, 1, 0, 3 };
        for (int i = 0; i < 4; i++)
        {
            for (int j = 0; j < 4; j++)
                swapped[map[i], map[j]] = reverse[i, j];
        }
        AssertClose(Flatten(swapped), Flatten(forward), 1e-4);
    }

    [Test]
    public void When_ForwardBiasedJunctions_Expect_CurrentsSumToZero(
        [ValueSource(nameof(_all))] string type, [Values(-0.4, 0.4)] double drain)
    {
        var currents = Currents(CreateCircuit(type, new[] { drain, 1.0, 0.0, 0.2 }, "js=1e-2 jsd=1e-2 jss=1e-2".Split(' ')
            .Where(p => type == "BSIM4" ? !p.StartsWith("js=") : p.StartsWith("js=")).Aggregate("rsh=0", (a, b) => a + " " + b)));
        Assert.That(currents.Sum(), Is.EqualTo(0.0).Within(1e-6 * currents.Max(Math.Abs)));
    }

    [TestCaseSource(nameof(_bsim3))]
    public void When_ChargePartitionChanges_Expect_SameBulkCapacitance(string type)
    {
        // The partition divides the channel charge over drain and source, the bulk charge does not depend on it
        var bias = new[] { 0.1, 1.5, 0.0, -0.2 };
        double[] BulkRow(string xpart)
        {
            var y = Admittances(CreateCircuit(type, bias, "rsh=0 capmod=0 xpart=" + xpart));
            return Enumerable.Range(0, 4).Select(j => y[3, j].Imaginary).ToArray();
        }
        var expected = BulkRow("1");
        AssertClose(BulkRow("0"), expected, 1e-2);
        AssertClose(BulkRow("0.5"), expected, 1e-2);
    }

    [TestCaseSource(nameof(_all))]
    public void When_LengthChangesBetweenRuns_Expect_SameAsNewCircuit(string type)
    {
        double v = Supply(type);
        var bias = new[] { v, v, 0.0, 0.0 };
        string model = type == "BSIM3v2" ? "lmlt=0.9" : "";
        var ckt = CreateCircuit(type, bias, model);
        var op = Tighten(new OP("op"));
        var original = Currents(op, ckt);
        AssertClose(Currents(op, ckt, true), original, 1e-6);
        ckt["M1"].SetParameter("l", 2e-6);
        var actual = Currents(op, ckt, true);
        AssertClose(actual, Currents(CreateCircuit(type, bias, model, "l=2e-6")), 1e-6);
        Assert.That(actual[0], Is.LessThan(0.8 * original[0]));
    }

    [TestCaseSource(nameof(_all))]
    public void When_OxideChangesBetweenRuns_Expect_SameAsNewCircuit(string type)
    {
        double v = Supply(type);
        var bias = new[] { v, v, 0.0, 0.0 };
        var (name, value) = type switch { "BSIM1" or "BSIM2" => ("tox", 3e-2), "BSIM4" => ("toxe", 2.2e-9), _ => ("tox", 1.3e-8) };
        var ckt = CreateCircuit(type, bias);
        var op = Tighten(new OP("op"));
        Currents(op, ckt);
        ckt["mod"].SetParameter(name, value);
        var expected = CreateCircuit(type, bias);
        expected["mod"].SetParameter(name, value);
        AssertClose(Currents(op, ckt, true), Currents(expected), 1e-6);
    }

    [Test]
    public void When_BSIM4ElectricalOxideNotSpecified_Expect_SameSecondRun()
    {
        var ckt = CreateCircuit("BSIM4", new[] { 1.0, 1.0, 0.0, 0.0 }, "toxe= toxm= toxp=2e-9 dtox=3e-10");
        AssertClose(Flatten(Admittances(ckt)), Flatten(Admittances(CreateCircuit("BSIM4", new[] { 1.0, 1.0, 0.0, 0.0 },
            "toxe= toxm= toxp=2e-9 dtox=3e-10"))), 1e-9);
        var ac = Tighten(new AC("ac", new[] { 1e6 }));
        ckt = CreateCircuit("BSIM4", new[] { 1.0, 1.0, 0.0, 0.0 }, "toxe= toxm= toxp=2e-9 dtox=3e-10");
        ckt["Vg"].SetParameter("acmag", 1.0);
        var export = new ComplexCurrentExport(ac, "Vd");
        var results = new List<double>();
        foreach (int _ in ac.Run(ckt))
            results.Add(export.Value.Imaginary);
        double first = results.Last();
        foreach (int _ in ac.Rerun())
            results.Add(export.Value.Imaginary);
        Assert.That(results.Last(), Is.EqualTo(first).Within(1e-6 * Math.Abs(first)));
    }

    [TestCase("BSIM3", "", "nqsmod=1")]
    [TestCase("BSIM3", "", "acnqsmod=1")]
    [TestCase("BSIM3v2", "", "nqsmod=1")]
    [TestCase("BSIM4", "rgatemod=2 rbodymod=2", "")]
    [TestCase("BSIM4", "rgatemod=1 xgl=2e-7", "")]
    public void When_DevicesShareTheirSize_Expect_SameCurrents(string type, string model, string mosfet)
    {
        // Size-dependent parameters are only calculated for the first device of a size
        double v = Supply(type);
        var ckt = new Circuit(CreateModel(type, model));
        for (int k = 0; k < 2; k++)
        {
            ckt.Add(CreateMosfet(type, "M" + k, k.ToString(), mosfet));
            var bias = new[] { 0.8 * v, 0.8 * v, 0.0, 0.0 };
            for (int i = 0; i < 4; i++)
                ckt.Add(new VoltageSource($"V{_pins[i]}{k}", _pins[i] + k, "0", bias[i]));
            ckt[$"Vg{k}"].SetParameter("acmag", 1.0);
        }
        var ac = Tighten(new AC("ac", new[] { 1e9 }));
        var exports = Enumerable.Range(0, 2).Select(k => new ComplexCurrentExport(ac, "Vd" + k)).ToArray();
        foreach (int _ in ac.Run(ckt, AC.ExportSmallSignal))
        {
            var difference = exports[0].Value - exports[1].Value;
            Assert.That(difference.Magnitude, Is.LessThan(1e-6 * exports[0].Value.Magnitude));
        }
    }

    [Test]
    public void When_BSIM4MobilityMultiplierWithStress_Expect_StressEffect()
    {
        var bias = new[] { 1.2, 1.2, 0.0, 0.0 };
        const string model = "ku0=-3e-8 saref=1e-6 sbref=1e-6 llodku0=0 wlodku0=0";
        double expected = Currents(CreateCircuit("BSIM4", bias, model, "sa=2e-7 sb=2e-7"))[0];
        double unstressed = Currents(CreateCircuit("BSIM4", bias, model, "sa=1e-6 sb=1e-6"))[0];
        double actual = Currents(CreateCircuit("BSIM4", bias, model, "sa=2e-7 sb=2e-7 mulu0=1"))[0];
        Assert.That(actual, Is.EqualTo(expected).Within(1e-6 * expected));
        Assert.That(Math.Abs(actual - unstressed), Is.GreaterThan(1e-3 * unstressed));
    }

    [Test]
    public void When_BSIM4DiffusionResistanceSelector_Expect_Accepted([Range(0, 8)] int rgeomod)
    {
        // Values other than 0 and 1 used to be replaced by the value of the model
        var warnings = new List<string>();
        void Warn(object sender, WarningEventArgs args) { lock (warnings) warnings.Add(args.Message); }
        SpiceSharpWarning.WarningGenerated += Warn;
        try
        {
            Currents(CreateCircuit("BSIM4", new[] { 1.2, 1.2, 0.0, 0.0 }, "", "rgeomod=" + rgeomod));
        }
        finally
        {
            SpiceSharpWarning.WarningGenerated -= Warn;
        }
        lock (warnings)
            Assert.That(warnings.Where(w => w != null && w.Contains("rgeoMod", StringComparison.OrdinalIgnoreCase)), Is.Empty);
    }

    [TestCaseSource(nameof(_all))]
    public void When_InitialConditions_Expect_StartFromThem(string type)
    {
        // A charged drain and gate cannot change instantly
        double v = Supply(type);
        var ckt = new Circuit(CreateModel(type), CreateMosfet(type, "M1"),
            new VoltageSource("Vg", "in", "0", 0.6 * v), new Resistor("Rg", "in", "g", 1e6),
            new VoltageSource("Vdd", "vdd", "0", v), new Resistor("Rd", "vdd", "d", 1e6),
            new VoltageSource("Vs", "s", "0", 0), new VoltageSource("Vb", "b", "0", 0));
        var tran = new Transient("tran", new SpiceSharp.Simulations.IntegrationMethods.Trapezoidal
        {
            StopTime = 1e-13,
            InitialStep = 1e-14,
            MaxStep = 1e-14,
            UseIc = true,
        });
        tran.TimeParameters.InitialConditions["g"] = 0.6 * v;
        tran.TimeParameters.InitialConditions["d"] = v;
        var gate = new RealVoltageExport(tran, "g");
        var drain = new RealVoltageExport(tran, "d");
        int count = 0;
        foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
        {
            if (tran.Time <= 0.0)
                continue;
            Assert.That(gate.Value, Is.EqualTo(0.6 * v).Within(0.02 * v));
            Assert.That(drain.Value, Is.EqualTo(v).Within(0.05 * v));
            count++;
        }
        Assert.That(count, Is.GreaterThan(1));
    }

    [Test]
    public void When_ThermalNoise_Expect_ChannelConductance([ValueSource(nameof(_all))] string type)
    {
        // Long channel transistors in saturation have a thermal noise of about 4kT * 2/3 * gm
        double v = Supply(type);
        var ckt = CreateCircuit(type, new[] { 0.0, 0.6 * v, 0.0, 0.0 }, type == "BSIM4" ? "fnoimod=0 kf=0 rsh=0" : "rsh=0 kf=0", "l=10e-6 w=10e-6");
        ckt.Remove("Vd");
        ckt.Add(new Resistor("Rd", "vdd", "d", 1e3));
        ckt.Add(new VoltageSource("Vdd", "vdd", "0", v));
        ckt["Vg"].SetParameter("acmag", 1.0);
        var noise = new Noise("noise", "Vg", "d", new[] { 1e6 });
        var density = new OutputNoiseDensityExport(noise);
        var total = new RealPropertyExport(noise, "M1", "noise");
        var ac = new AC("ac", new[] { 1e6 });
        var gain = new ComplexVoltageExport(ac, "d");
        double gm = 0.0;
        foreach (int _ in ac.Run(ckt, AC.ExportSmallSignal))
            gm = gain.Value.Magnitude / 1e3;
        int count = 0;
        foreach (int _ in noise.Run(ckt, Noise.ExportNoise))
        {
            double kt4 = 4.0 * Constants.Boltzmann * 300.15;
            Assert.That(total.Value / (1e6 * kt4 * 2.0 / 3.0 * gm), Is.InRange(0.7, 2.0));
            Assert.That(density.Value, Is.EqualTo(total.Value + kt4 * 1e3).Within(0.03 * density.Value));
            count++;
        }
        Assert.That(count, Is.EqualTo(1));
    }

    [Test]
    public void When_ModelsShareLogFile_Expect_NoException([Values("BSIM3v1", "BSIM3v2", "BSIM3", "BSIM4")] string type)
    {
        string path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"shared_{type}.log");
        Assert.DoesNotThrow(() => System.Threading.Tasks.Parallel.For(0, 24, _ =>
        {
            var ckt = CreateCircuit(type, new[] { 1.0, 1.0, 0.0, 0.0 }, "paramchk=1");
            ckt["mod"].SetParameter("path", path);
            Currents(ckt);
        }));
        File.Delete(path);
    }

    [Test]
    public void When_BSIM3v2ThresholdBinning_Expect_BothNames([Values("l", "w", "p")] string prefix)
    {
        var bias = new[] { 2.5, 1.2, 0.0, 0.0 };
        double reference = Currents(CreateCircuit("BSIM3v2", bias))[0];
        double expected = Currents(CreateCircuit("BSIM3v2", bias, prefix + "vtho=0.05"))[0];
        double actual = Currents(CreateCircuit("BSIM3v2", bias, prefix + "vth0=0.05"))[0];
        Assert.That(actual, Is.EqualTo(expected).Within(1e-9 * expected));
        Assert.That(actual, Is.LessThan(0.99 * reference));
    }

    [TestCaseSource(nameof(_all))]
    public void When_NamedProperties_Expect_Exported(string type)
    {
        // Named properties are only found if the behavior that declares them is marked with [GeneratedParameters]
        double v = Supply(type);
        var ckt = CreateCircuit(type, new[] { v, v, 0.0, 0.0 });
        ckt["Vg"].SetParameter("acmag", 1.0);
        var noise = new Noise("noise", "Vg", "g", new[] { 1e6 });
        var missing = new List<string>();
        foreach (int _ in noise.Run(ckt, Noise.ExportNoise))
        {
            var behavior = noise.EntityBehaviors["M1"].GetValue<SpiceSharp.Behaviors.INoiseBehavior>();
            foreach (var property in behavior.GetType().GetProperties())
            {
                foreach (ParameterNameAttribute name in property.GetCustomAttributes(typeof(ParameterNameAttribute), true))
                {
                    bool found = property.PropertyType == typeof(double) ? behavior.TryGetProperty(name.Name, out double _)
                        : property.PropertyType != typeof(Complex) || behavior.TryGetProperty(name.Name, out Complex _);
                    if (!found)
                        missing.Add(name.Name);
                }
            }
        }
        Assert.That(missing, Is.Empty);
    }
}
