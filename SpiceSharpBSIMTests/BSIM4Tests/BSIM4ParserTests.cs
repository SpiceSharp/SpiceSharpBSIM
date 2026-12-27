using System;
using System.Linq;
using NUnit.Framework;
using SpiceSharp;
using SpiceSharp.Components;
using SpiceSharp.Entities;
using SpiceSharp.Simulations;
using SpiceSharpBSIM.Parser;

namespace SpiceSharpBSIMTests.BSIM4Tests;

[TestFixture]
public class BSIM4ParserTests : ParserFramework
{
    private static string Netlist(string model, string instance = "") => $"""
        V1 g 0 1.5
        V2 d 0 1.5
        M1 d g 0 0 mod w=20u l=2u {instance}
        .MODEL mod.1 NMOS({model} lmin=1u lmax=10u wmin=1u wmax=5u)
        .MODEL mod.2 NMOS({model} lmin=1u lmax=10u wmin=5u wmax=100u)
        .OP
        """;

    [TestCase("level=14", typeof(BSIM4Model))]
    [TestCase("level=54 version=4.8.3", typeof(BSIM4Model))]
    [TestCase("level=54 version=4.8.1", typeof(BSIM4Model))]
    [TestCase("level=14 version=4.7", typeof(BSIM4v7Model))]
    [TestCase("level=14 version=4.6", typeof(BSIM4v6Model))]
    [TestCase("level=54 version=4.6.5", typeof(BSIM4v6Model))]
    [TestCase("level=54 version=4.6.0", typeof(BSIM4v6Model))]
    [TestCase("level=54 version=4.62", typeof(BSIM4v6Model))]
    [TestCase("level=14 version=4.5", typeof(BSIM4v5Model))]
    [TestCase("level=54 version=4.50", typeof(BSIM4v5Model))]
    public void When_Version_Expect_Model(string parameters, Type expected)
    {
        var model = Read(Netlist(parameters), r => r.UseBSIM4());
        Assert.That(model.ValidationResult.Select(e => e.Message), Is.Empty);
        Assert.That(model.Circuit["mod.1"], Is.TypeOf(expected));
        Run(model);
    }

    [Test]
    public void When_FingersByDefault_Expect_WidthPerFinger()
    {
        var result = Run(Netlist("level=14", "nf=10"), r => r.UseBSIM4()).Single();
        Assert.That(result.Models["M1"], Is.EqualTo("mod.1"));
    }

    [TestCase("4.0")]
    [TestCase("4.4")]
    public void When_OlderVersion_Expect_BSIM4v5WithWarning(string version)
    {
        var model = Read(Netlist("level=54 version=" + version), r => r.UseBSIM4());
        Assert.That(model.ValidationResult.HasError, Is.False);
        Assert.That(model.ValidationResult.HasWarning, Is.True);
        Assert.That(model.ValidationResult.Select(e => e.Message), Has.All.Contains("BSIM4.5 is used instead"));
        Assert.That(model.Circuit["mod.1"], Is.TypeOf<BSIM4v5Model>());
        Run(model);
    }

    [Test]
    public void When_UnknownVersion_Expect_Error()
    {
        var model = Read(Netlist("level=54 version=5.0"), r => r.UseBSIM4());
        Assert.That(model.ValidationResult.HasError, Is.True);
    }

    [TestCase(false, "", "mod.2")]
    [TestCase(true, "", "mod.2")]
    [TestCase(false, "nf=10", "mod.2")]
    [TestCase(true, "nf=10", "mod.1")]
    [TestCase(false, "nf=10 wnflag=1", "mod.1")]
    [TestCase(true, "nf=10 wnflag=0", "mod.2")]
    public void When_Fingers_Expect_Bin(bool widthPerFinger, string instance, string expected)
    {
        foreach (string version in new[] { "4.5", "4.6", "4.7", "4.8" })
        {
            var result = Run(Netlist($"level=14 version={version}", instance), r => r.UseBSIM4(widthPerFinger)).Single();
            Assert.That(result.Models["M1"], Is.EqualTo(expected));
        }
    }

    [TestCase("4.5", typeof(BSIM4v5), typeof(BSIM4v5Model))]
    [TestCase("4.6.5", typeof(BSIM4v6), typeof(BSIM4v6Model))]
    [TestCase("4.7", typeof(BSIM4v7), typeof(BSIM4v7Model))]
    [TestCase("4.8.3", typeof(BSIM4), typeof(BSIM4Model))]
    public void When_ModelCard_Expect_SameAsCircuit(string version, Type mosfetType, Type modelType)
    {
        const string card = "binunit=1 paramchk=1 mobmod=0 capmod=2 igcmod=1 igbmod=1 geomod=1 diomod=1 rdsmod=0 rbodymod=1 rgatemod=1 permod=1 acnqsmod=0 trnqsmod=0 tnom=27 toxe=1.8e-009 toxp=1.5e-009 toxm=1.8e-009 dtox=3e-010 epsrox=3.9 wint=5e-009 lint=0 ll=0 wl=0 lln=1 wln=1 lw=0 ww=0 lwn=1 wwn=1 lwl=0 wwl=0 xpart=0 toxref=1.8e-009 vth0=0.62261 k1=0.4 k2=0 k3=0 k3b=0 w0=2.5e-006 dvt0=1 dvt1=2 dvt2=0 dvt0w=0 dvt1w=0 dvt2w=0 dsub=0.1 minv=0.05 voffl=0 dvtp0=1e-010 dvtp1=0.1 lpe0=0 lpeb=0 xj=1.4e-008 ngate=1e023 ndep=3.24e018 nsd=2e020 phin=0 cdsc=0 cdscb=0 cdscd=0 cit=0 voff=-0.13 nfactor=1.6 eta0=0.0125 etab=0 vfb=-0.55 u0=0.049 ua=6e-010 ub=1.2e-018 uc=0 vsat=130000 a0=1 ags=0 a1=0 a2=1 b0=0 b1=0 keta=0.04 dwg=0 dwb=0 pclm=0.02 pdiblc1=0.001 pdiblc2=0.001 pdiblcb=-0.005 drout=0.5 pvag=1e-020 delta=0.01 pscbe1=8.14e008 pscbe2=1e-007 fprout=0.2 pdits=0.08 pditsd=0.23 pditsl=2300000 rsh=5 rdsw=210 rsw=80 rdw=80 rdswmin=0 rdwmin=0 rswmin=0 prwg=0 prwb=0 wr=1 alpha0=0.074 alpha1=0.005 beta0=30 agidl=0.0002 bgidl=2.1e009 cgidl=0.0002 egidl=0.8 aigbacc=0.012 bigbacc=0.0028 cigbacc=0.002 nigbacc=1 aigbinv=0.014 bigbinv=0.004 cigbinv=0.004 eigbinv=1.1 nigbinv=3 aigc=0.015211 bigc=0.0027432 cigc=0.002 aigsd=0.015211 bigsd=0.0027432 cigsd=0.002 nigc=1 poxedge=1 pigcd=1 ntox=1 xrcrg1=12 xrcrg2=5 cgso=1.1e-010 cgdo=1.1e-010 cgbo=2.56e-011 cgdl=2.653e-010 cgsl=2.653e-010 ckappas=0.03 ckappad=0.03 acde=1 moin=15 noff=0.9 voffcv=0.02 kt1=-0.11 kt1l=0 kt2=0.022 ute=-1.5 ua1=4.31e-009 ub1=7.61e-018 uc1=-5.6e-011 prt=0 at=33000 fnoimod=1 tnoimod=0 jss=0.0001 jsws=1e-011 jswgs=1e-010 njs=1 ijthsfwd=0.01 ijthsrev=0.001 bvs=10 xjbvs=1 jsd=0.0001 jswd=1e-011 jswgd=1e-010 njd=1 ijthdfwd=0.01 ijthdrev=0.001 bvd=10 xjbvd=1 pbs=1 cjs=0.0005 mjs=0.5 pbsws=1 cjsws=5e-010 mjsws=0.33 pbswgs=1 cjswgs=3e-010 mjswgs=0.33 pbd=1 cjd=0.0005 mjd=0.5 pbswd=1 cjswd=5e-010 mjswd=0.33 pbswgd=1 cjswgd=5e-010 mjswgd=0.33 tpb=0.005 tcj=0.001 tpbsw=0.005 tcjsw=0.001 tpbswg=0.005 tcjswg=0.001 xtis=3 xtid=3 dmcg=0 dmci=0 dmdg=0 dmcgt=0 dwj=0 xgw=0 xgl=0 rshg=0.4 gbmin=1e-010 rbpb=5 rbpd=15 rbps=15 rbdb=15 rbsb=15 ngcon=1";

        // Without the parser
        var model = (IEntity)Activator.CreateInstance(modelType, "mod");
        model.SetParameter("nmos", true);
        ApplyParameters(model, card);
        var mosfet = (Component)Activator.CreateInstance(mosfetType, "M1");
        mosfet.Connect("d", "g", "0", "0");
        mosfet.Model = "mod";
        ApplyParameters(mosfet, "w=20e-6 l=2e-6");
        var circuit = new Circuit(new VoltageSource("V1", "g", "0", 1.5), new VoltageSource("V2", "d", "0", 1.5), mosfet, model);
        var op = new OP("op");
        var current = new RealCurrentExport(op, "V2");
        double expected = double.NaN;
        foreach (int _ in op.Run(circuit, OP.ExportOperatingPoint))
            expected = current.Value;

        // With the parser, which should support all parameters
        var result = Run($"""
            V1 g 0 1.5
            V2 d 0 1.5
            M1 d g 0 0 mod w=20u l=2u
            .MODEL mod.1 NMOS(level=54 version={version} lmin=1u lmax=10u wmin=1u wmax=100u {card})
            .OP
            .SAVE I(V2)
            """, r => r.UseBSIM4()).Single();
        Assert.That(expected, Is.LessThan(-1e-6));
        Assert.That(result.Exports[0], Is.EqualTo(expected).Within(1e-9).Percent);
    }

    [Test]
    public void When_IntegerParameters_Expect_ValueForEachSimulation()
    {
        var model = Read("""
            .PARAM mob=0
            V1 g 0 1.5
            V2 d 0 1.5
            M1 d g 0 0 mod W=20u L=2u RGATEMOD=1
            .MODEL mod NMOS(LEVEL=14 MOBMOD={mob} VTH0=0.5 UA=1e-9)
            .OP
            .SAVE I(V2)
            .STEP PARAM mob LIST 0 2
            """, r => r.UseBSIM4());
        Assert.That(model.ValidationResult.Select(e => e.Message), Is.Empty);
        Assert.That(((BSIM4)model.Circuit["M1"]).Parameters.RgateMod.Value, Is.EqualTo(1));
        var results = Run(model);
        Assert.That(((BSIM4Model)model.Circuit["mod"]).Parameters.MobMod.Value, Is.EqualTo(2));
        Assert.That(results[0].Exports[0], Is.LessThan(-1e-6));
        Assert.That(results[1].Exports[0], Is.Not.EqualTo(results[0].Exports[0]).Within(0.01).Percent);
    }
}
