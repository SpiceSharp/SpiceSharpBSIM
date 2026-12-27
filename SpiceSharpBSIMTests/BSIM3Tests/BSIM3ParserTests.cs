using System;
using System.Linq;
using NUnit.Framework;
using SpiceSharp;
using SpiceSharp.Components;
using SpiceSharp.Entities;
using SpiceSharp.Simulations;
using SpiceSharpBSIM.Parser;

namespace SpiceSharpBSIMTests.BSIM3Tests;

[TestFixture]
public class BSIM3ParserTests : ParserFramework
{
    private static string Netlist(string model) => $"""
        V1 g 0 1.5
        V2 d 0 1.5
        M1 d g 0 0 mod w=2u l=2u
        .MODEL mod NMOS({model})
        .OP
        """;

    [TestCase("level=8", typeof(BSIM3Model))]
    [TestCase("level=49 version=3.3.0", typeof(BSIM3Model))]
    [TestCase("version=3.3 level=8", typeof(BSIM3Model))]
    [TestCase("level=8 version=3.24", typeof(BSIM3v2Model))]
    [TestCase("level=8 version=3.1", typeof(BSIM3v1Model))]
    [TestCase("level=8 version=3.0", typeof(BSIM3v0Model))]
    public void When_Version_Expect_Model(string parameters, Type expected)
    {
        var model = Read(Netlist(parameters), r => r.UseBSIM3());
        Assert.That(model.ValidationResult.Select(e => e.Message), Is.Empty);
        Assert.That(model.Circuit["mod"], Is.TypeOf(expected));
        Run(model);
    }

    [Test]
    public void When_Version322_Expect_VersionOnModel()
    {
        // The model behaves differently for each of its revisions
        var model = Read(Netlist("level=8 version=3.2.2"), r => r.UseBSIM3());
        Assert.That(((BSIM3v2Model)model.Circuit["mod"]).Parameters.Version.Value, Is.EqualTo("3.2.2"));
    }

    [Test]
    public void When_UnknownVersion_Expect_Error()
    {
        var model = Read(Netlist("level=8 version=2.0"), r => r.UseBSIM3());
        Assert.That(model.ValidationResult.HasError, Is.True);
        Assert.That(model.ValidationResult.Select(e => e.Message), Has.Some.Contains("Unsupported version 2.0"));
    }

    [Test]
    public void When_CustomLevel_Expect_Model()
    {
        var model = Read(Netlist("level=53"), r => r.UseBSIM3(53));
        Assert.That(model.Circuit["mod"], Is.TypeOf<BSIM3Model>());
    }

    [Test]
    public void When_OtherModels_Expect_StillSupported([Values] bool bsim3First)
    {
        var result = Run("""
            V1 g 0 1.5
            V2 d 0 1.5
            M1 d g 0 0 mos1 w=2u l=2u
            M2 d g 0 0 bsim1 w=2u l=2u
            M3 d g 0 0 bsim3 w=2u l=2u
            .MODEL mos1 NMOS(level=1 vto=0.5)
            .MODEL bsim1 NMOS(LEVEL=4 temp=25 muz=600 vdd=5 vfb=-0.3 phi=0.6 k1=0.5 u0=670 x2e=-0.07 mus=1082 n0=0.5 tox=1e-7 mj=0.5 mjsw=0.33 pb=0.8 pbsw=1.0 xpart=1.0)
            .MODEL bsim3 NMOS(level=8)
            .OP
            """,
            reader =>
            {
                if (bsim3First)
                    reader.UseBSIM3();
                reader.UseBSIM1();
                if (!bsim3First)
                    reader.UseBSIM3();
            }).Single();
        Assert.That(result.Models["M1"], Is.EqualTo("mos1"));
        Assert.That(result.Models["M2"], Is.EqualTo("bsim1"));
        Assert.That(result.Models["M3"], Is.EqualTo("bsim3"));
    }

    [TestCase("3.2.4", typeof(BSIM3v2), typeof(BSIM3v2Model))]
    [TestCase("3.3.0", typeof(BSIM3), typeof(BSIM3Model))]
    public void When_ModelCard_Expect_SameAsCircuit(string version, Type mosfetType, Type modelType)
    {
        const string card = "mobmod=2 capmod=2 noimod=2 binunit=2 paramchk=1 tnom=27.0 nch=1.024685e+17 tox=1.00000e-08 xj=1.00000e-07 lint=3.75860e-08 wint=-2.02101528644562e-07 vth0=0.6094574 k1=0.5341038 k2=1.703463e-03 k3=-17.24589 dvt0=0.1767506 dvt1=0.5109418 dvt2=-0.05 nlx=9.979638e-08 w0=1e-6 k3b=4.139039 vsat=97662.05 ua=-1.748481e-09 ub=3.178541e-18 uc=1.3623e-10 rdsw=298.873 u0=307.2991 prwb=-2.24e-4 a0=0.4976366 keta=-2.195445e-02 a1=0.0332883 a2=0.9 voff=-9.623903e-02 nfactor=0.8408191 cit=3.994609e-04 cdsc=1.130797e-04 cdscb=2.4e-5 eta0=0.0145072 etab=-3.870303e-03 dsub=0.4116711 pclm=1.813153 pdiblc1=2.003703e-02 pdiblc2=0.00129051 pdiblcb=-1.034e-3 drout=0.4380235 pscbe1=5.752058e+08 pscbe2=7.510319e-05 pvag=0.6370527 prt=68.7 ngate=1.e20 alpha0=1.e-7 beta0=28.4 prwg=-0.001 ags=1.2 dvt0w=0.58 dvt1w=5.3e6 dvt2w=-0.0032 kt1=-.3 kt2=-.03 at=33000 ute=-1.5 ua1=4.31e-09 ub1=7.61e-18 uc1=-2.378e-10 kt1l=1e-8 wr=1 b0=1e-7 b1=1e-7 dwg=5e-8 dwb=2e-8 delta=0.015 cgdl=1e-10 cgsl=1e-10 cgbo=1e-10 xpart=0.0 cgdo=0.4e-9 cgso=0.4e-9 clc=0.1e-6 cle=0.6 ckappa=0.6";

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
            .MODEL mod.1 NMOS(level=8 version={version} lmin=1u lmax=10u wmin=1u wmax=100u {card})
            .OP
            .SAVE I(V2)
            """, r => r.UseBSIM3()).Single();
        Assert.That(expected, Is.LessThan(-1e-6));
        Assert.That(result.Exports[0], Is.EqualTo(expected).Within(1e-9).Percent);
    }
}
