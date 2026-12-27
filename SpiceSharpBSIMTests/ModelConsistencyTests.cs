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
public partial class ModelConsistencyTests : Framework
{
    // BSIM4.5 has one set of gate tunneling parameters for the source and the drain
    private static readonly string _bsim4v5Card = _bsim4Card.Replace("aigs=", "aigsd=").Replace("bigs=", "bigsd=").Replace("cigs=", "cigsd=")
        .Replace("aigd=0.0115 bigd=0.0028 cigd=0.0021 ", "");
    private static readonly string[] _all = { "BSIM1", "BSIM2", "BSIM3v0", "BSIM3v1", "BSIM3v2", "BSIM3", "BSIM4v5", "BSIM4v6", "BSIM4v7", "BSIM4" };
    private static readonly string[] _bsim4 = { "BSIM4v5", "BSIM4v6", "BSIM4v7", "BSIM4" };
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

    private static double Supply(string type) => type switch { "BSIM1" or "BSIM2" => 3.0, "BSIM4v5" or "BSIM4v6" or "BSIM4v7" or "BSIM4" => 1.2, _ => 2.5 };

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
            "BSIM4v5" => new BSIM4v5Model("mod"),
            "BSIM4v6" => new BSIM4v6Model("mod"),
            "BSIM4v7" => new BSIM4v7Model("mod"),
            "BSIM4" => new BSIM4Model("mod"),
            _ => throw new ArgumentException(type)
        };
        string card = type switch { "BSIM1" => _bsim1Card, "BSIM2" => _bsim2Card, "BSIM4v5" => _bsim4v5Card, "BSIM4v6" or "BSIM4v7" or "BSIM4" => _bsim4Card, _ => _bsim3Card };
        var parameters = card.Split(' ').Select(p => p.Split('=')).ToDictionary(p => p[0], p => p[1]);
        foreach (var item in overrides.Split(' ', StringSplitOptions.RemoveEmptyEntries).Select(p => p.Split('=')))
        {
            if (item[1].Length == 0)
                parameters.Remove(item[0]);
            else
                parameters[item[0]] = item[1];
        }
        model.TrySetParameter("path", Path.Combine(TestContext.CurrentContext.WorkDirectory, $"check_{Guid.NewGuid():N}.log"));
        if (parameters.Remove("version", out string version))
            model.SetParameter("version", version);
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
            "BSIM4v5" => new BSIM4v5(name),
            "BSIM4v6" => new BSIM4v6(name),
            "BSIM4v7" => new BSIM4v7(name),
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
            "BSIM4v5" => new IEntity[] { new BSIM4v5Model("m"), new BSIM4v5("M") },
            "BSIM4v6" => new IEntity[] { new BSIM4v6Model("m"), new BSIM4v6("M") },
            "BSIM4v7" => new IEntity[] { new BSIM4v7Model("m"), new BSIM4v7("M") },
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

    [TestCaseSource(nameof(_bsim4))]
    public void When_BSIM4BodyFactorNotSpecified_Expect_DerivedFromDoping(string type)
    {
        // k1 and k2 follow from the doping if they are not specified, so the doping has to have an effect
        var bias = new[] { 1.2, 0.8, 0.0, -0.8 };
        double id1 = Currents(CreateCircuit(type, bias, "k1= k2= ndep=2e17 vth0= igcmod=0 igbmod=0"))[0];
        double id2 = Currents(CreateCircuit(type, bias, "k1= k2= ndep=2e18 vth0= igcmod=0 igbmod=0"))[0];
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
        string model = _bsim4.Contains(type) ? "cjs=0.0005 cjswgs=5e-10" : "";
        if (type is "BSIM4v6" or "BSIM4v7" or "BSIM4")
            model += " aigs=0.0115 bigs=0.0028 cigs=0.0021";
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
            .Where(p => _bsim4.Contains(type) ? !p.StartsWith("js=") : p.StartsWith("js=")).Aggregate("rsh=0", (a, b) => a + " " + b)));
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
        var (name, value) = type switch { "BSIM1" or "BSIM2" => ("tox", 3e-2), "BSIM4v5" or "BSIM4v6" or "BSIM4v7" or "BSIM4" => ("toxe", 2.2e-9), _ => ("tox", 1.3e-8) };
        var ckt = CreateCircuit(type, bias);
        var op = Tighten(new OP("op"));
        Currents(op, ckt);
        ckt["mod"].SetParameter(name, value);
        var expected = CreateCircuit(type, bias);
        expected["mod"].SetParameter(name, value);
        AssertClose(Currents(op, ckt, true), Currents(expected), 1e-6);
    }

    [TestCaseSource(nameof(_bsim4))]
    public void When_BSIM4ElectricalOxideNotSpecified_Expect_SameSecondRun(string type)
    {
        var ckt = CreateCircuit(type, new[] { 1.0, 1.0, 0.0, 0.0 }, "toxe= toxm= toxp=2e-9 dtox=3e-10");
        AssertClose(Flatten(Admittances(ckt)), Flatten(Admittances(CreateCircuit(type, new[] { 1.0, 1.0, 0.0, 0.0 },
            "toxe= toxm= toxp=2e-9 dtox=3e-10"))), 1e-9);
        var ac = Tighten(new AC("ac", new[] { 1e6 }));
        ckt = CreateCircuit(type, new[] { 1.0, 1.0, 0.0, 0.0 }, "toxe= toxm= toxp=2e-9 dtox=3e-10");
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
    [TestCase("BSIM4v5", "rgatemod=2 rbodymod=2", "")]
    [TestCase("BSIM4v5", "rgatemod=1 xgl=2e-7", "")]
    [TestCase("BSIM4v6", "rgatemod=2 rbodymod=2", "")]
    [TestCase("BSIM4v7", "rgatemod=2 rbodymod=2", "")]
    [TestCase("BSIM4v6", "rgatemod=1 xgl=2e-7", "")]
    [TestCase("BSIM4v7", "rgatemod=1 xgl=2e-7", "")]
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

    [TestCaseSource(nameof(_bsim4))]
    public void When_BSIM4MobilityMultiplierWithStress_Expect_StressEffect(string type)
    {
        var bias = new[] { 1.2, 1.2, 0.0, 0.0 };
        const string model = "ku0=-3e-8 saref=1e-6 sbref=1e-6 llodku0=0 wlodku0=0";
        double expected = Currents(CreateCircuit(type, bias, model, "sa=2e-7 sb=2e-7"))[0];
        double unstressed = Currents(CreateCircuit(type, bias, model, "sa=1e-6 sb=1e-6"))[0];
        double actual = Currents(CreateCircuit(type, bias, model, "sa=2e-7 sb=2e-7 mulu0=1"))[0];
        Assert.That(actual, Is.EqualTo(expected).Within(1e-6 * expected));
        Assert.That(Math.Abs(actual - unstressed), Is.GreaterThan(1e-3 * unstressed));
    }

    [Test]
    public void When_BSIM4DiffusionResistanceSelector_Expect_Accepted(
        [ValueSource(nameof(_bsim4))] string type, [Range(0, 8)] int rgeomod)
    {
        // Values other than 0 and 1 used to be replaced by the value of the model
        var warnings = new List<string>();
        void Warn(object sender, WarningEventArgs args) { lock (warnings) warnings.Add(args.Message); }
        SpiceSharpWarning.WarningGenerated += Warn;
        try
        {
            Currents(CreateCircuit(type, new[] { 1.2, 1.2, 0.0, 0.0 }, "", "rgeomod=" + rgeomod));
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
        var ckt = CreateCircuit(type, new[] { 0.0, 0.6 * v, 0.0, 0.0 }, _bsim4.Contains(type) ? "fnoimod=0 kf=0 rsh=0" : "rsh=0 kf=0", "l=10e-6 w=10e-6");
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
    public void When_ModelsShareLogFile_Expect_NoException([Values("BSIM3v1", "BSIM3v2", "BSIM3", "BSIM4v5", "BSIM4v6", "BSIM4v7", "BSIM4")] string type)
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

    [Test]
    public void When_BSIM4Multipliers_Expect_ScaledAdmittances([Values("", "rgatemod=1", "rgatemod=2", "rgatemod=3", "rbodymod=1",
        "rdsmod=1", "rgatemod=3 rbodymod=1 rdsmod=1", "igcmod=2 gidlmod=1", "trnqsmod=1")] string model, [Values(1.0, 0.1)] double vd)
    {
        // If all conductances scale with a and all capacitances scale with b, then Y(f) = a * Y1(f * b / a)
        const double a = 1.3, b = 0.7;
        var bias = new[] { vd, 0.9, 0.4, -0.2 };
        var actual = CreateCircuit("BSIM4", bias, model, "mult_i=1.3 mult_q=0.7");
        var reference = CreateCircuit("BSIM4", bias, model);
        AssertClose(Currents(actual), Currents(reference).Select(i => a * i).ToArray(), 1e-5);
        var y = Admittances(actual, 1e9);
        var expected = Admittances(reference, 1e9 * b / a);
        double max = expected.Cast<Complex>().Max(c => c.Magnitude) * a;
        for (int i = 0; i < 4; i++)
        {
            for (int j = 0; j < 4; j++)
                Assert.That((y[i, j] - a * expected[i, j]).Magnitude, Is.LessThan(1e-5 * max), $"Element {i}, {j}");
        }
    }

    [TestCase("")]
    [TestCase("rgatemod=2 rbodymod=1")]
    [TestCase("rgatemod=3 rbodymod=1 rdsmod=1")]
    public void When_BSIM4Multipliers_Expect_ScaledTransient(string model)
    {
        // With resistors that are a times smaller, the same waveforms take b / a times as long
        double[] Simulate(double a, double b)
        {
            double scale = b / a;
            var ckt = new Circuit(CreateModel("BSIM4", model), CreateMosfet("BSIM4", "M1", "", FormattableString.Invariant($"mult_i={a} mult_q={b}")),
                new VoltageSource("Vg", "in", "0", new Pulse(0.0, 1.2, 1e-11 * scale, 1e-11 * scale, 1e-11 * scale, 2e-10 * scale, 1e-9 * scale)),
                new Resistor("Rg", "in", "g", 1e3 / a), new VoltageSource("Vdd", "vdd", "0", 1.2), new Resistor("Rd", "vdd", "d", 5e3 / a),
                new VoltageSource("Vs", "s", "0", 0), new VoltageSource("Vb", "b", "0", 0));
            var tran = new Transient("tran", 1e-13 * scale, 4e-10 * scale, 1e-12 * scale);
            var export = new RealVoltageExport(tran, "d");
            var times = new List<double>();
            var values = new List<double>();
            foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
            {
                Assert.That(times.Count, Is.LessThan(20000), "Too many timepoints");
                times.Add(tran.Time / scale);
                values.Add(export.Value);
            }
            return Enumerable.Range(0, 40).Select(k =>
            {
                double t = k * 1e-11;
                int i = Math.Max(1, times.FindIndex(x => x >= t));
                return values[i - 1] + (values[i] - values[i - 1]) * (t - times[i - 1]) / (times[i] - times[i - 1]);
            }).ToArray();
        }
        var expected = Simulate(1.0, 1.0);
        Assert.That(expected.Max() - expected.Min(), Is.GreaterThan(0.8));
        AssertClose(Simulate(1.3, 0.7), expected, 5e-3);
    }

    [Test]
    public void When_BSIM4FlickerNoiseMultiplier_Expect_ScaledNoise()
    {
        // The multiplier for the currents also applies to the flicker noise, unless there is a separate one
        double NoiseCurrent(string mosfet)
        {
            var ckt = CreateCircuit("BSIM4", new[] { 1.0, 0.8, 0.0, 0.0 }, "rsh=0 fnoimod=1", mosfet);
            ckt.Remove("Vd");
            ckt.Add(new Resistor("Rd", "vdd", "d", 1e-3));
            ckt.Add(new VoltageSource("Vdd", "vdd", "0", 1.0));
            var noise = new Noise("noise", "Vg", "d", new[] { 1.0 });
            var export = new RealPropertyExport(noise, "M1", "noise");
            double result = 0.0;
            foreach (int _ in noise.Run(ckt, Noise.ExportNoise))
                result = export.Value;
            return result;
        }
        double reference = NoiseCurrent("");
        Assert.That(NoiseCurrent("mult_i=2"), Is.EqualTo(2.0 * reference).Within(1e-3 * reference));
        Assert.That(NoiseCurrent("mult_fn=3"), Is.EqualTo(3.0 * reference).Within(1e-3 * reference));
        Assert.That(NoiseCurrent("mult_i=2 mult_fn=1"), Is.EqualTo(reference).Within(1e-3 * reference));
    }

    [Test]
    public void When_BSIM4ChargeBodyFactor_Expect_OnlyChargesChange([Values(0, 1, 2)] int capmod)
    {
        var bias = new[] { 1.0, 1.0, 0.0, -0.8 };
        string model = "keta=-0.05 capmod=" + capmod;
        var reference = CreateCircuit("BSIM4", bias, model);
        var same = CreateCircuit("BSIM4", bias, model + " ketac=-0.05");
        var other = CreateCircuit("BSIM4", bias, model + " ketac=0.3");
        AssertClose(Currents(other), Currents(reference), 1e-9);
        var expected = Flatten(Admittances(reference));
        AssertClose(Flatten(Admittances(same)), expected, 1e-9);
        var actual = Flatten(Admittances(other));
        Assert.That(actual.Zip(expected, (x, y) => Math.Abs(x - y)).Max(), Is.GreaterThan(1e-3 * expected.Max(Math.Abs)));
    }

    [Test]
    public void When_BSIM4ChargeBodyFactorNotSpecified_Expect_FollowsDcParameter()
    {
        var bias = new[] { 1.0, 1.0, 0.0, -0.8 };
        var ckt = CreateCircuit("BSIM4", bias);
        Admittances(ckt);
        ckt["mod"].SetParameter("keta", 0.2);
        AssertClose(Flatten(Admittances(ckt)), Flatten(Admittances(CreateCircuit("BSIM4", bias, "keta=0.2 ketac=0.2"))), 1e-9);
    }

    [Test]
    public void When_BSIM4GidlClamp_Expect_LimitedBodyEffect()
    {
        // The factor exp(kgidl / (Vbd - fgidl)) explodes if Vbd - fgidl becomes positive
        const string model = "igcmod=0 igbmod=0 gidlmod=1 agidl=1e-6 bgidl=1e9 rgidl=1 egidl=0.1 cgidl=0.5 kgidl=0.2 fgidl=";
        var bias = new[] { 1.0, -1.0, 0.0, 0.0 };
        double Gidl(string parameters) => Currents(CreateCircuit("BSIM4", bias, model + parameters))[0];
        double free = Gidl("0 kgidl=0");
        Assert.That(Gidl("0"), Is.EqualTo(free * Math.Exp(-0.2)).Within(1e-3 * free));
        Assert.That(Gidl("-0.9 gidlclamp=-0.4"), Is.EqualTo(free * Math.Exp(-0.5)).Within(1e-3 * free));
        Assert.That(Gidl("-1.1"), Is.LessThan(1e-3 * free));
    }

    [Test]
    public void When_BSIM4NoiseLimit_Expect_LessNoise()
    {
        double NoiseAt(string limit)
        {
            var ckt = CreateCircuit("BSIM4", new[] { 1.0, 0.8, 0.0, 0.0 }, "tnoimod=1 fnoimod=0 kf=0 " + limit);
            ckt.Remove("Vd");
            ckt.Add(new Resistor("Rd", "vdd", "d", 1.0));
            ckt.Add(new VoltageSource("Vdd", "vdd", "0", 1.0));
            var noise = new Noise("noise", "Vg", "d", new[] { 1e6 });
            var export = new RealPropertyExport(noise, "M1", "noise");
            double result = 0.0;
            foreach (int _ in noise.Run(ckt, Noise.ExportNoise))
                result = export.Value;
            return result;
        }
        double reference = NoiseAt("");
        Assert.That(NoiseAt("idovvds=1e-9"), Is.EqualTo(reference).Within(1e-9 * reference));
        Assert.That(NoiseAt("idovvds=1"), Is.LessThan(0.1 * reference));
    }

    [TestCase("BSIM4v5", "4.5.0")]
    [TestCase("BSIM4v6", "4.6.5")]
    [TestCase("BSIM4v7", "4.7.0")]
    [TestCase("BSIM4", "4.8.3")]
    public void When_BSIM4VersionNotSpecified_Expect_Default(string type, string expected)
    {
        var ckt = CreateCircuit(type, new[] { 1.0, 1.0, 0.0, 0.0 });
        var warnings = Warnings(() => Currents(ckt));
        string actual = ckt["mod"] switch
        {
            BSIM4v5Model model => model.Parameters.Version,
            BSIM4v6Model model => model.Parameters.Version,
            BSIM4v7Model model => model.Parameters.Version,
            BSIM4Model model => model.Parameters.Version,
            _ => throw new ArgumentException(type)
        };
        Assert.That(actual, Is.EqualTo(expected));
        Assert.That(warnings.Where(w => w.Contains("version")), Is.Empty);
    }

    [Test]
    public void When_BSIM4WithoutTunneling_Expect_SameAsBSIM4v7(
        [Values("BSIM4v6", "BSIM4")] string type, [Values(0, 1, 2, 3)] int mobmod, [Values(0, 1, 2)] int capmod)
    {
        var bias = new[] { 1.0, 0.9, 0.0, -0.2 };
        string model = $"igcmod=0 igbmod=0 mobmod={mobmod} capmod={capmod}";
        AssertClose(Flatten(Admittances(CreateCircuit(type, bias, model))),
            Flatten(Admittances(CreateCircuit("BSIM4v7", bias, model))), 1e-9);
    }

    [Test]
    public void When_BSIM4ChannelTunneling_Expect_AppliedGateVoltage([Values(1, 2)] int igcmod)
    {
        // The current is proportional to Vgs since BSIM4.8.3, and to Vgs minus the voltage over the depleted gate before
        var bias = new[] { 0.6, 1.2, 0.0, 0.0 };
        string model = $"igcmod={igcmod} igbmod=0 dlcig=0 dlcigd=0 ngate=";
        double Gate(string type, string ngate) => Currents(CreateCircuit(type, bias, model + ngate))[1];
        double undepleted = Gate("BSIM4v7", "0");
        Assert.That(Gate("BSIM4", "0"), Is.EqualTo(undepleted).Within(1e-6 * Math.Abs(undepleted)));
        Assert.That(Gate("BSIM4", "5e19") / Gate("BSIM4v7", "5e19"), Is.InRange(1.02, 1.5));
    }

    [Test]
    public void When_BSIM4GateToBodyTunneling_Expect_DerivativesOfCurrent(
        [ValueSource(nameof(_bsim4))] string type, [Values(-0.8, 1.0)] double gate, [Values(0, 1, 3)] int pin)
    {
        const string model = "igcmod=0 igbmod=1 aigbacc=1e-2 aigbinv=0.8e-2 rsh=0";
        const double h = 1e-4;
        double[] Bias(double delta)
        {
            var bias = new[] { 1.0, gate, 0.0, -0.3 };
            bias[pin] += delta;
            return bias;
        }
        var admittances = Admittances(CreateCircuit(type, Bias(0.0), model));
        double expected = (Currents(CreateCircuit(type, Bias(h), model))[1] - Currents(CreateCircuit(type, Bias(-h), model))[1]) / (2 * h);
        Assert.That(admittances[1, pin].Real, Is.EqualTo(expected).Within(1e-5 * admittances[1, 1].Magnitude * 1e-3 + 1e-4 * Math.Abs(expected)));
    }

    [TestCase("BSIM4v7", "0")]
    [TestCase("BSIM4", "1")]
    public void When_BSIM4GidlOffsetNotSpecified_Expect_VersionDefault(string type, string expected)
    {
        var bias = new[] { 1.0, -1.0, 0.0, -0.5 };
        const string model = "igcmod=0 igbmod=0 gidlmod=1 agidl=1e-6 bgidl=1e9 rgidl=1 egidl=0.1 cgidl=0.5 kgidl=0.2";
        double actual = Currents(CreateCircuit(type, bias, model))[0];
        Assert.That(actual, Is.EqualTo(Currents(CreateCircuit(type, bias, model + " fgidl=" + expected))[0]).Within(1e-9 * actual));
        Assert.That(actual, Is.Not.EqualTo(Currents(CreateCircuit(type, bias, model + " fgidl=0.5"))[0]).Within(1e-3 * actual));
    }

    [Test]
    public void When_BSIM4v7NewerMobilityModel_Expect_DefaultMobilityModel([Values(4, 5, 6)] int mobmod)
    {
        var bias = new[] { 1.0, 1.0, 0.0, 0.0 };
        double reference = Currents(CreateCircuit("BSIM4v7", bias))[0], actual = 0.0;
        var warnings = Warnings(() => actual = Currents(CreateCircuit("BSIM4v7", bias, "mobmod=" + mobmod))[0]);
        Assert.That(actual, Is.EqualTo(reference).Within(1e-9 * reference));
        Assert.That(warnings.Any(w => w.Contains("mobMod")), Is.True);
        warnings = Warnings(() => actual = Currents(CreateCircuit("BSIM4", bias, "mobmod=" + mobmod))[0]);
        Assert.That(actual, Is.Not.EqualTo(reference).Within(1e-3 * reference));
        Assert.That(warnings.Any(w => w.Contains("mobMod")), Is.False);
    }

    [Test]
    public void When_BSIM4v6NewerNoiseModel_Expect_DefaultNoiseModel()
    {
        var bias = new[] { 1.0, 1.0, 0.0, 0.0 };
        foreach (var (type, expected) in new[] { ("BSIM4v6", 0), ("BSIM4v7", 2) })
        {
            var ckt = CreateCircuit(type, bias, "tnoimod=2");
            var warnings = Warnings(() => Currents(ckt));
            Assert.That(ckt["mod"].GetProperty<GivenParameter<int>>("tnoimod").Value, Is.EqualTo(expected));
            Assert.That(warnings.Any(w => w.Contains("tnoiMod")), Is.EqualTo(expected == 0));
        }
    }

    [TestCase("ngate")]
    [TestCase("nsd")]
    public void When_BSIM4DopingPerCubicMeter_Expect_Converted(string name)
    {
        // BSIM4.8.3 lowered the limit above which the doping is assumed to be specified per cubic meter
        double Doping(string type, double value)
        {
            var model = CreateModel(type);
            model.SetParameter(name, value);
            return model.GetProperty<GivenParameter<double>>(name);
        }
        Assert.That(Doping("BSIM4", 5e23), Is.EqualTo(5e17).Within(1e8));
        Assert.That(Doping("BSIM4", 5e22), Is.EqualTo(5e22));
        Assert.That(Doping("BSIM4v7", 5e23), Is.EqualTo(5e23));
        Assert.That(Doping("BSIM4v7", 5e24), Is.EqualTo(5e18).Within(1e9));
    }

    [Test]
    public void When_BSIM4FringeCapacitanceWithNewMaterials_Expect_EquivalentOxide()
    {
        // The default uses the equivalent oxide since BSIM4.8.3
        const double eps0 = 8.85418e-12, epsrox = 5.0;
        var bias = new[] { 0.0, 0.0, 0.0, 0.0 };
        const string model = "igcmod=0 igbmod=0 mtrlmod=1 mtrlcompatmod=1 eot=1.5e-9 toxe=3e-9 epsrox=5 cf=";
        double Fringe(double eps, double tox) => 2.0 * eps * eps0 / Math.PI * Math.Log(1.0 + 0.4e-6 / tox);
        foreach (var (type, value) in new[] { ("BSIM4", Fringe(3.9, 1.5e-9)), ("BSIM4v7", Fringe(epsrox, 3e-9)) })
        {
            AssertClose(Flatten(Admittances(CreateCircuit(type, bias, model))),
                Flatten(Admittances(CreateCircuit(type, bias, model + value.ToString("R", System.Globalization.CultureInfo.InvariantCulture)))), 1e-5);
        }
    }

    [Test]
    public void When_BSIM4OxideTemperatureNotPositive_Expect_Exception()
        => Assert.Throws(Is.InstanceOf<Exception>(), () => Currents(CreateCircuit("BSIM4", new[] { 1.0, 1.0, 0.0, 0.0 }, "tempeot=0")));

    [TestCase("4.8.0")]
    [TestCase("4.8.1")]
    [TestCase("4.8.2")]
    public void When_BSIM4PatchVersion_Expect_TunnelingOfBSIM4v7(string version)
    {
        // The gate tunneling only changed in BSIM4.8.3
        foreach (double gate in new[] { -0.8, 0.4, 1.1 })
        {
            foreach (double drain in new[] { 1.0, -1.0 })
            {
                var bias = new[] { drain, gate, 0.0, -0.2 };
                const string model = "igcmod=2 igbmod=1 ngate=5e19";
                var reference = CreateCircuit("BSIM4v7", bias, model);
                var actual = CreateCircuit("BSIM4", bias, model + " version=" + version);
                AssertClose(Currents(actual), Currents(reference), 1e-9);
                var actualAdmittances = Admittances(actual);
                var referenceAdmittances = Admittances(reference);
                AssertClose(Flatten(actualAdmittances), Flatten(referenceAdmittances), 1e-9);
                for (int i = 0; i < 4; i++)
                {
                    // The gate conductances are much smaller than the others
                    double scale = Enumerable.Range(0, 4).Max(j => Math.Abs(referenceAdmittances[i, j].Real));
                    for (int j = 0; j < 4; j++)
                        Assert.That(actualAdmittances[i, j].Real, Is.EqualTo(referenceAdmittances[i, j].Real).Within(1e-6 * scale), $"{i}, {j}");
                }
            }
        }
    }

    [Test]
    public void When_BSIM4LatestPatchVersion_Expect_Default([Values("4.8", "4.83", "4.8.3")] string version)
    {
        var bias = new[] { 1.0, 0.9, 0.0, -0.2 };
        const string model = "igcmod=1 igbmod=1 mobmod=5 ua= uc= uc1= ngate=5e19";
        var expected = Currents(CreateCircuit("BSIM4", bias, model));
        double[] actual = null;
        var warnings = Warnings(() => actual = Currents(CreateCircuit("BSIM4", bias, model + " version=" + version)));
        AssertClose(actual, expected, 1e-12);
        Assert.That(warnings.Where(w => w.Contains("version")), Is.Empty);
        Assert.That(Currents(CreateCircuit("BSIM4", bias, model + " version=4.8.2"))[1],
            Is.Not.EqualTo(expected[1]).Within(1e-3 * Math.Abs(expected[1])));
    }

    [Test]
    public void When_BSIM4UnknownPatchVersion_Expect_LatestWithWarning()
    {
        var bias = new[] { 1.0, 0.9, 0.0, -0.2 };
        double[] actual = null;
        var warnings = Warnings(() => actual = Currents(CreateCircuit("BSIM4", bias, "version=4.8.9")));
        AssertClose(actual, Currents(CreateCircuit("BSIM4", bias)), 1e-12);
        Assert.That(warnings.Any(w => w.Contains("wrong version number")), Is.True);
    }

    [Test]
    public void When_BSIM4PatchVersion_Expect_DerivativesOfCurrent(
        [Values("4.8.0", "4.8.1", "4.8.2", "4.8.3")] string version, [Values(-0.8, 1.0)] double gate, [Values(0, 1, 3)] int pin)
    {
        string model = "igcmod=2 igbmod=1 aigbacc=1e-2 aigbinv=0.8e-2 ngate=5e19 rsh=0 version=" + version;
        const double h = 1e-4;
        double[] Bias(double delta)
        {
            var bias = new[] { 1.0, gate, 0.0, -0.3 };
            bias[pin] += delta;
            return bias;
        }
        var admittances = Admittances(CreateCircuit("BSIM4", Bias(0.0), model));
        double expected = (Currents(CreateCircuit("BSIM4", Bias(h), model))[1] - Currents(CreateCircuit("BSIM4", Bias(-h), model))[1]) / (2 * h);
        Assert.That(admittances[1, pin].Real, Is.EqualTo(expected).Within(1e-5 * admittances[1, 1].Magnitude * 1e-3 + 1e-3 * Math.Abs(expected)));
    }

    [TestCase("4.8.0", false)]
    [TestCase("4.8.1", false)]
    [TestCase("4.8.2", true)]
    [TestCase("4.8.3", true)]
    public void When_BSIM4PatchVersion_Expect_GidlClamp(string version, bool clamped)
    {
        // Vbd - fgidl is 0.4 V here, so the factor exp(kgidl / (Vbd - fgidl)) is only small if the voltage is clamped
        var bias = new[] { 1.0, -1.0, 0.0, 0.0 };
        const string model = "igcmod=0 igbmod=0 gidlmod=1 agidl=1e-6 bgidl=1e9 rgidl=1 egidl=0.1 cgidl=0.5 fgidl=-1.4 version=";
        double free = Currents(CreateCircuit("BSIM4", bias, model + version + " kgidl=0"))[0];
        double actual = Currents(CreateCircuit("BSIM4", bias, model + version + " kgidl=0.2"))[0];
        if (clamped)
            Assert.That(actual, Is.LessThan(1e-3 * free));
        else
            Assert.That(actual, Is.EqualTo(free * Math.Exp(0.5)).Within(1e-3 * free));
    }

    [Test]
    public void When_BSIM4PatchVersion_Expect_DopingLimit([Values("ngate", "nsd")] string name, [Values] bool versionFirst)
    {
        foreach (var (version, expected) in new[] { ("4.8.0", 5e23), ("4.8.1", 5e23), ("4.8.2", 5e23), ("4.8.3", 5e17), ("4.8", 5e17) })
        {
            var model = new BSIM4Model("mod");
            if (versionFirst)
                model.SetParameter("version", version);
            model.SetParameter(name, 5e23);
            if (!versionFirst)
                model.SetParameter("version", version);
            foreach (var entity in new[] { model, model.Clone() })
            {
                var actual = entity.GetProperty<GivenParameter<double>>(name);
                Assert.That(actual.Given, Is.True);
                Assert.That(actual.Value, Is.EqualTo(expected).Within(1e-9 * expected));
            }
        }
    }

    [Test]
    public void When_BSIM4PatchVersion_Expect_FringeCapacitanceDefault()
    {
        const double eps0 = 8.85418e-12;
        double Fringe(double eps, double tox) => 2.0 * eps * eps0 / Math.PI * Math.Log(1.0 + 0.4e-6 / tox);
        double Default(string version, string model)
        {
            var ckt = CreateCircuit("BSIM4", new[] { 0.0, 0.0, 0.0, 0.0 }, "igcmod=0 igbmod=0 cf= epsrox=5 version=" + version + " " + model);
            Currents(ckt);
            return ((BSIM4Model)ckt["mod"]).Parameters.Cf;
        }
        const string newMaterial = "mtrlmod=1 mtrlcompatmod=1 eot=1.5e-9 toxe=3e-9";
        const string derived = "toxe= toxp=1.5e-9 dtox=0.5e-9";
        foreach (var (version, material, oxide) in new[] {
            ("4.8.0", Fringe(5, 3e-9), Fringe(5, 3e-9)), ("4.8.1", Fringe(5, 3e-9), Fringe(5, 3e-9)),
            ("4.8.2", Fringe(3.9, 1.5e-9), Fringe(5, 2e-9)), ("4.8.3", Fringe(3.9, 1.5e-9), Fringe(5, 2e-9)) })
        {
            Assert.That(Default(version, newMaterial), Is.EqualTo(material).Within(1e-5 * material), version);
            Assert.That(Default(version, derived), Is.EqualTo(oxide).Within(1e-5 * oxide), version);
        }
    }

    [TestCase(5, "uc", -0.0465e-9, -0.0465)]
    [TestCase(5, "uc1", -0.056e-9, -0.056)]
    [TestCase(6, "ua", 1e-9, 1e-15)]
    public void When_BSIM4PatchVersion_Expect_MobilityDefaults(int mobmod, string name, double v480, double newer)
    {
        foreach (var (version, expected) in new[] { ("4.8.0", v480), ("4.8.1", newer), ("4.8.2", newer), ("4.8.3", newer) })
        {
            var ckt = CreateCircuit("BSIM4", new[] { 1.0, 1.0, 0.0, 0.0 }, $"mobmod={mobmod} {name}= version={version}");
            Currents(ckt);
            Assert.That(ckt["mod"].GetProperty<GivenParameter<double>>(name).Value, Is.EqualTo(expected).Within(1e-9 * Math.Abs(expected)));
        }
    }

    [Test]
    public void When_BSIM4PatchVersion_Expect_NegativeOverlapTunneling()
    {
        // A negative dlcig is only set to zero since BSIM4.8.1
        var bias = new[] { 0.0, 1.0, 0.0, 0.0 };
        double Gate(string version, string dlcig)
            => Currents(CreateCircuit("BSIM4", bias, $"igcmod=1 igbmod=0 dlcig={dlcig} dlcigd={dlcig} version={version}"))[1];
        double zero = Gate("4.8.0", "0"), positive = Gate("4.8.0", "1e-8");
        Assert.That(Gate("4.8.0", "-1e-8"), Is.EqualTo(2 * zero - positive).Within(1e-6 * Math.Abs(zero)));
        Assert.That(Gate("4.8.1", "-1e-8"), Is.EqualTo(zero).Within(1e-6 * Math.Abs(zero)));
        Assert.That(Math.Abs(positive - zero), Is.GreaterThan(1e-3 * Math.Abs(zero)));
    }

    [Test]
    public void When_BSIM4PatchVersion_Expect_CorrelatedNoiseLimits()
    {
        double NoiseAt(string type, string model)
        {
            var ckt = CreateCircuit(type, new[] { 1.0, 0.8, 0.0, 0.0 }, "igcmod=0 igbmod=0 tnoimod=2 fnoimod=0 kf=0 " + model);

            // The correlation only matters if the induced gate noise is not shorted
            ckt.Remove("Vg");
            ckt.Add(new Resistor("Rg", "in", "g", 1e4));
            ckt.Add(new VoltageSource("Vin", "in", "0", 0.8));
            ckt.Remove("Vd");
            ckt.Add(new Resistor("Rd", "vdd", "d", 1.0));
            ckt.Add(new VoltageSource("Vdd", "vdd", "0", 1.0));
            var noise = new Noise("noise", "Vin", "d", new[] { 1e9 });
            var export = new RealPropertyExport(noise, "M1", "noise");
            double result = 0.0;
            foreach (int _ in noise.Run(ckt, Noise.ExportNoise))
                result = export.Value;
            return result;
        }

        // The correlation coefficient is larger than 1 for a large rnoic, which has a limit since BSIM4.8.1
        const string large = "rnoic=5", normal = "rnoic=0.395";
        double reference = NoiseAt("BSIM4v7", large);
        Assert.That(NoiseAt("BSIM4", large + " version=4.8.0"), Is.EqualTo(reference).Within(1e-9 * Math.Abs(reference)));
        Assert.That(NoiseAt("BSIM4", large + " version=4.8.1"), Is.Not.EqualTo(reference).Within(1e-3 * Math.Abs(reference)));
        reference = NoiseAt("BSIM4v7", normal);
        foreach (string version in new[] { "4.8.0", "4.8.1", "4.8.2", "4.8.3" })
            Assert.That(NoiseAt("BSIM4", normal + " version=" + version), Is.EqualTo(reference).Within(1e-9 * Math.Abs(reference)));
    }

    private static readonly string[] _bsim4v6Versions = { "4.6.0", "4.6.1", "4.6.2", "4.6.3", "4.6.4", "4.6.5" };

    /// <summary>
    /// The currents of a BSIM4v6 transistor for a version of the model.
    /// </summary>
    private double[] CurrentsBSIM4v6(string version, double[] bias, string model = "", string mosfet = "", double temperature = 27.0)
    {
        var op = Tighten(new OP("op"));
        op.BiasingParameters.Temperature = temperature + 273.15;
        return Currents(op, CreateCircuit("BSIM4v6", bias, model + " version=" + version, mosfet));
    }

    /// <summary>
    /// The output noise of a BSIM4v6 transistor for a version of the model.
    /// </summary>
    private double NoiseBSIM4v6(string version, string model, string mosfet = "")
    {
        var ckt = CreateCircuit("BSIM4v6", new[] { 1.0, 0.8, 0.0, 0.0 }, "igcmod=0 igbmod=0 fnoimod=0 kf=0 " + model + " version=" + version, mosfet);
        ckt.Remove("Vd");
        ckt.Add(new Resistor("Rd", "vdd", "d", 1.0));
        ckt.Add(new VoltageSource("Vdd", "vdd", "0", 1.0));
        var noise = new Noise("noise", "Vg", "d", new[] { 1e9 });
        var export = new RealPropertyExport(noise, "M1", "noise");
        double result = 0.0;
        foreach (int _ in noise.Run(ckt, Noise.ExportNoise))
            result = export.Value;
        Assert.That(result, Is.GreaterThan(0.0));
        return result;
    }

    [Test]
    public void When_BSIM4v6LatestPatchVersion_Expect_Default([Values("4.6", "4.65", "4.6.5")] string version)
    {
        var bias = new[] { 1.0, 0.9, 0.0, -0.2 };
        const string model = "epsrox=5";
        var expected = Currents(CreateCircuit("BSIM4v6", bias, model));
        double[] actual = null;
        var warnings = Warnings(() => actual = CurrentsBSIM4v6(version, bias, model));
        AssertClose(actual, expected, 1e-12);
        Assert.That(warnings.Where(w => w.Contains("version")), Is.Empty);
        Assert.That(CurrentsBSIM4v6("4.6.2", bias, model)[0], Is.Not.EqualTo(expected[0]).Within(1e-4 * Math.Abs(expected[0])));
    }

    [Test]
    public void When_BSIM4v6UnknownPatchVersion_Expect_LatestWithWarning()
    {
        var bias = new[] { 1.0, 0.9, 0.0, -0.2 };
        double[] actual = null;
        var warnings = Warnings(() => actual = CurrentsBSIM4v6("4.6.9", bias, "epsrox=5"));
        AssertClose(actual, CurrentsBSIM4v6("4.6.5", bias, "epsrox=5"), 1e-12);
        Assert.That(warnings.Any(w => w.Contains("wrong version number")), Is.True);
    }

    [Test]
    public void When_BSIM4v6PatchVersion_Expect_DerivativesOfCurrent(
        [ValueSource(nameof(_bsim4v6Versions))] string version, [Values(-0.8, 1.0)] double gate, [Values(0, 1, 3)] int pin)
    {
        // Velocity overshoot (lambda) changes the saturation field since BSIM4.6.4
        string model = "igcmod=2 igbmod=1 rsh=0 epsrox=5 lambda=4e-10 vtl=2e5 xn=6 lc=5e-9 version=" + version;
        const double h = 1e-4;
        double[] Bias(double delta)
        {
            var bias = new[] { 1.0, gate, 0.0, -0.3 };
            bias[pin] += delta;
            return bias;
        }
        var admittances = Admittances(CreateCircuit("BSIM4v6", Bias(0.0), model, "l=0.1e-6"));
        var high = Currents(CreateCircuit("BSIM4v6", Bias(h), model, "l=0.1e-6"));
        var low = Currents(CreateCircuit("BSIM4v6", Bias(-h), model, "l=0.1e-6"));
        foreach (int i in new[] { 0, 1 })
        {
            double expected = (high[i] - low[i]) / (2 * h);
            Assert.That(admittances[i, pin].Real, Is.EqualTo(expected).Within(1e-5 * admittances[1, 1].Magnitude * 1e-3 + 1e-3 * Math.Abs(expected)), $"{i}");
        }
    }

    [TestCase("mobmod=3", "mobmod", "4.6.2", 0)]
    [TestCase("tempmod=3", "tempmod", "4.6.4", 0)]
    [TestCase("mtrlmod=1 eot=1.5e-9", "mtrlmod", "4.6.1", 0)]
    [TestCase("cvchargemod=1", "cvchargemod", "4.6.1", 0)]
    [TestCase("ados=1.1", "ados", "4.6.1", 1)]
    [TestCase("bdos=1.1", "bdos", "4.6.1", 1)]
    [TestCase("jtweff=1e-7", "jtweff", "4.6.2", 0)]
    public void When_BSIM4v6PatchVersion_Expect_ParametersOfVersion(string model, string name, string first, double replacement)
    {
        double Value(string version, out List<string> warnings)
        {
            var ckt = CreateCircuit("BSIM4v6", new[] { 1.0, 1.0, 0.0, 0.0 }, model + " version=" + version);
            warnings = Warnings(() => Currents(ckt));
            var entity = ckt["mod"];
            return entity.TryGetProperty<GivenParameter<double>>(name, out var real) ? real.Value : entity.GetProperty<GivenParameter<int>>(name).Value;
        }
        double given = double.Parse(model.Split(' ')[0].Split('=')[1], System.Globalization.CultureInfo.InvariantCulture);
        foreach (string version in _bsim4v6Versions)
        {
            bool supported = string.CompareOrdinal(version, first) >= 0;
            Assert.That(Value(version, out var warnings), Is.EqualTo(supported ? given : replacement).Within(1e-12), version);
            Assert.That(warnings.Any(w => w.Contains(name, StringComparison.OrdinalIgnoreCase)), Is.EqualTo(!supported), version);
        }
    }

    [Test]
    public void When_BSIM4v6PatchVersion_Expect_OxideInChannelLengthModulation()
    {
        // The characteristic length only depends on the dielectric constant of the oxide since BSIM4.6.3
        var bias = new[] { 1.0, 0.9, 0.0, 0.0 };
        AssertClose(CurrentsBSIM4v6("4.6.2", bias), CurrentsBSIM4v6("4.6.3", bias), 1e-9);

        // Compensate the factor sqrt(3.9 / epsrox) in pclm. The other effects of the characteristic length are turned off.
        const string model = "epsrox=5 pscbe2=0 alpha0=0 alpha1=0 agidl=0 igcmod=0 igbmod=0 pclm=";
        string Pclm(double value) => value.ToString("R", System.Globalization.CultureInfo.InvariantCulture);
        double factor = Math.Sqrt(3.9 / 5.0);
        var expected = CurrentsBSIM4v6("4.6.3", bias, model + Pclm(0.02));
        AssertClose(CurrentsBSIM4v6("4.6.2", bias, model + Pclm(0.02 * factor)), expected, 1e-7);
        Assert.That(CurrentsBSIM4v6("4.6.2", bias, model + Pclm(0.02))[0], Is.Not.EqualTo(expected[0]).Within(1e-5 * expected[0]));
    }

    [Test]
    public void When_BSIM4v6PatchVersion_Expect_MobilityTemperature()
    {
        // The temperature dependence for mobmod=3 is applied twice before BSIM4.6.4
        const double ua = 0.3, uc = 0.05, ud = 0.5, ua1 = 1e-1, uc1 = 2e-1, ud1 = 3e-1, temperature = 87.0;
        var bias = new[] { 0.1, 1.0, 0.0, -0.2 };
        double ratio = (temperature + 273.15) / 300.15;
        double[] At(string version, double a, double c, double d) => CurrentsBSIM4v6(version, bias, FormattableString.Invariant(
            $"mobmod=3 tempmod=1 at=1e-3 prt=0 ua={a:R} uc={c:R} ud={d:R} ua1={ua1:R} ub1=0 uc1={uc1:R} ud1={ud1:R}"), "", temperature);
        var twice = At("4.6.4", ua * Math.Pow(ratio, ua1), uc * Math.Pow(ratio, uc1), ud * Math.Pow(ratio, ud1));
        var once = At("4.6.4", ua, uc, ud);
        AssertClose(At("4.6.2", ua, uc, ud), twice, 1e-9);
        AssertClose(At("4.6.3", ua, uc, ud), twice, 1e-9);
        AssertClose(At("4.6.5", ua, uc, ud), once, 1e-9);
        Assert.That(twice[0], Is.Not.EqualTo(once[0]).Within(1e-3 * once[0]));
    }

    [Test]
    public void When_BSIM4v6PatchVersion_Expect_ElectricalOxideOfTransistor()
    {
        // TOXP is derived from EOT with the size of the transistor in BSIM4.6.1, and with leffeot and weffeot afterwards
        var bias = new[] { 0.5, 1.0, 0.0, 0.0 };
        const string model = "mtrlmod=1 eot=1.5e-9 vddeot=1.2 tempeot=300.15";
        var actual = CurrentsBSIM4v6("4.6.1", bias, model, "l=0.1e-6");
        AssertClose(actual, CurrentsBSIM4v6("4.6.2", bias, model + " leffeot=0.1e-6 weffeot=4.99e-6", "l=0.1e-6"), 1e-6);
        Assert.That(actual[0], Is.Not.EqualTo(CurrentsBSIM4v6("4.6.2", bias, model, "l=0.1e-6")[0]).Within(1e-5 * actual[0]));
    }

    [Test]
    public void When_BSIM4v6PatchVersion_Expect_JunctionWithoutArea()
    {
        // The saturation current of a junction without area and perimeter was 1e-14 A before BSIM4.6.5
        const double vb = 0.4;
        var bias = new[] { 0.0, 0.0, 0.0, vb };
        const string mosfet = "as=0 ad=0 ps=0 pd=0", model = "permod=0 igcmod=0 igbmod=0 agidl=0";
        double latest = CurrentsBSIM4v6("4.6.5", bias, model, mosfet)[3];
        double expected = 2e-14 * (Math.Exp(vb * 1.60219e-19 / (1.38062e-23 * 300.15)) - 1.0);
        foreach (string version in _bsim4v6Versions.Take(5))
            Assert.That(CurrentsBSIM4v6(version, bias, model, mosfet)[3] - latest, Is.EqualTo(expected).Within(1e-3 * expected), version);
        Assert.That(Math.Abs(latest), Is.LessThan(1e-3 * expected));
    }

    [TestCase("ps=-1e-6 pd=-1e-6", "ps=0 pd=0", "4.6.2")]
    [TestCase("as=-1e-12 ad=-1e-12", "as=0 ad=0", "4.6.5")]
    public void When_BSIM4v6PatchVersion_Expect_NegativeJunctionSize(string negative, string zero, string first)
    {
        // Large enough to dominate the current
        var bias = new[] { 0.0, 0.0, 0.0, 0.4 };
        const string model = "permod=0 jsws=1e-9 jswd=1e-9 jswgs=0 jswgd=0 igcmod=0 igbmod=0 agidl=0";
        foreach (string version in _bsim4v6Versions)
        {
            double actual = CurrentsBSIM4v6(version, bias, model, negative)[3], expected = CurrentsBSIM4v6(version, bias, model, zero)[3];
            if (string.CompareOrdinal(version, first) >= 0)
                Assert.That(actual, Is.EqualTo(expected).Within(1e-9 * Math.Abs(expected)), version);
            else
                Assert.That(actual, Is.LessThan(expected - 1e-3 * Math.Abs(expected)), version);
        }
    }

    [Test]
    public void When_BSIM4v6PatchVersion_Expect_JunctionResetValues()
    {
        const string model = "diomod=2 bvs=-1 bvd=-1 xjbvs=-1 xjbvd=-1 ijthsfwd=-1 ijthdfwd=-1 ijthsrev=-1 ijthdrev=-1 cjsws=-1e-10 cjswd=-1e-10 version=";
        foreach (string version in _bsim4v6Versions)
        {
            bool zero = string.CompareOrdinal(version, "4.6.2") >= 0;
            var ckt = CreateCircuit("BSIM4v6", new[] { 0.0, 0.0, 0.0, 0.0 }, model + version);
            foreach (int _ in new OP("op").Run(ckt)) { }
            foreach (var (name, value) in new[] { ("bv", 10.0), ("xjbv", 1.0), ("cjsw", -1e-10) })
            {
                Assert.That(ckt["mod"].GetProperty<GivenParameter<double>>(name + "s").Value, Is.EqualTo(zero ? 0.0 : value), version);
                Assert.That(ckt["mod"].GetProperty<GivenParameter<double>>(name + "d").Value, Is.EqualTo(zero ? 0.0 : value), version);
            }
            foreach (string name in new[] { "ijthsfwd", "ijthdfwd", "ijthsrev", "ijthdrev" })
                Assert.That(ckt["mod"].GetProperty<GivenParameter<double>>(name).Value, Is.EqualTo(zero ? 0.0 : 0.1), version);
        }
    }

    [Test]
    public void When_BSIM4v6PatchVersion_Expect_NegativeWellProximity()
    {
        // Negative values are set to zero since BSIM4.6.2
        var bias = new[] { 1.0, 0.8, 0.0, 0.0 };
        const string model = "wpemod=1 kvth0we=1e-2 k2we=1e-3 ku0we=1e-2 web=0 wec=0";
        foreach (string version in _bsim4v6Versions)
        {
            var ckt = CreateCircuit("BSIM4v6", bias, model + " version=" + version, "sca=-2 scb=0 scc=0");
            var op = Tighten(new OP("op"));
            var actual = Currents(op, ckt);
            AssertClose(Currents(op, ckt, true), actual, 1e-9);
            double zero = CurrentsBSIM4v6(version, bias, model, "sca=0 scb=0 scc=0")[0];
            double positive = CurrentsBSIM4v6(version, bias, model, "sca=2 scb=0 scc=0")[0];
            if (string.CompareOrdinal(version, "4.6.2") >= 0)
                Assert.That(actual[0], Is.EqualTo(zero).Within(1e-9 * zero), version);
            else
                Assert.That((actual[0] - zero) * (positive - zero), Is.LessThan(0.0), version);
        }
    }

    [Test]
    public void When_BSIM4v6PatchVersion_Expect_ThermalNoise()
    {
        // The charge-based model includes the number of fingers in the drain-source resistance since BSIM4.6.2
        const string charge = "tnoimod=0 rdsw=2000";
        double expected = NoiseBSIM4v6("4.6.5", charge), fingers = NoiseBSIM4v6("4.6.5", charge, "nf=4");
        foreach (string version in _bsim4v6Versions)
        {
            Assert.That(NoiseBSIM4v6(version, charge), Is.EqualTo(expected).Within(1e-9 * expected), version);
            double actual = NoiseBSIM4v6(version, charge, "nf=4");
            if (string.CompareOrdinal(version, "4.6.2") >= 0)
                Assert.That(actual, Is.EqualTo(fingers).Within(1e-9 * fingers), version);
            else
                Assert.That(actual, Is.LessThan(0.999 * fingers), version);
        }

        // The holistic model limits the partition to 0.9 * rnoia since BSIM4.6.2 (a larger one gives negative noise), and increases the conductance of the source since BSIM4.6.4
        const string holistic = "tnoimod=1 rnoib=";
        double[] At(string rnoib) => _bsim4v6Versions.Select(v => NoiseBSIM4v6(v, holistic + rnoib)).ToArray();
        void Same(double actual, double reference) => Assert.That(actual, Is.EqualTo(reference).Within(1e-9 * reference));
        void Different(double actual, double reference) => Assert.That(actual, Is.Not.EqualTo(reference).Within(1e-5 * reference));
        var none = At("0");
        for (int i = 1; i < 6; i++)
            Same(none[i], none[0]);
        foreach (string rnoib in new[] { "0.37", "0.55" })
        {
            var noise = At(rnoib);
            Same(noise[1], noise[0]);
            if (rnoib == "0.55")
                Different(noise[2], noise[1]);
            else
                Same(noise[2], noise[1]);
            Same(noise[3], noise[2]);
            Different(noise[4], noise[3]);
            Same(noise[5], noise[4]);
        }
    }

    private static List<string> Warnings(Action action)
    {
        var warnings = new List<string>();
        void Warn(object sender, WarningEventArgs args) { lock (warnings) warnings.Add(args.Message); }
        SpiceSharpWarning.WarningGenerated += Warn;
        try
        {
            action();
        }
        finally
        {
            SpiceSharpWarning.WarningGenerated -= Warn;
        }
        return warnings;
    }
}
