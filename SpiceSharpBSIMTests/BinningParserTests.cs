using System;
using System.Linq;
using NUnit.Framework;
using SpiceSharp;
using SpiceSharpBSIM.Parser;
using SpiceSharpParser;

namespace SpiceSharpBSIMTests;

/// <summary>
/// Tests for choosing a model based on lmin, lmax, wmin and wmax, for all models that support it.
/// </summary>
[TestFixture("LEVEL=8 version=3.0")]
[TestFixture("LEVEL=8 version=3.1")]
[TestFixture("LEVEL=8 version=3.2.4")]
[TestFixture("LEVEL=49")]
[TestFixture("LEVEL=14 version=4.5")]
[TestFixture("LEVEL=14 version=4.6.5")]
[TestFixture("LEVEL=14 version=4.7")]
[TestFixture("LEVEL=54 version=4.8.3")]
public class BinningParserTests : ParserFramework
{
    private const string _sources = """
        V1 g 0 1.5
        V2 d 0 1.5
        .OP
        .SAVE I(V2)

        """;
    private readonly string _level;

    public BinningParserTests(string level)
    {
        _level = level;
    }

    private static void Configure(SpiceSharpReader reader)
    {
        reader.UseBSIM3();
        reader.UseBSIM4();
    }

    private string[] Bins =>
    [
        $".MODEL nch.1 NMOS({_level} lmin=0.18u lmax=1u wmin=0.5u wmax=5u vth0=0.4)",
        $".MODEL nch.2 NMOS({_level} lmin=1u lmax=10u wmin=0.5u wmax=5u vth0=0.5)",
        $".MODEL nch.3 NMOS({_level} lmin=0.18u lmax=1u wmin=5u wmax=100u vth0=0.6)",
        $".MODEL nch.4 NMOS({_level} lmin=1u lmax=10u wmin=5u wmax=100u vth0=0.7)",
    ];

    private static string Lines(params string[] lines) => string.Join(Environment.NewLine, lines) + Environment.NewLine;

    private double GetReference(string size, double vth0)
        => Run(_sources + Lines($"M1 d g 0 0 ref {size}", $".MODEL ref NMOS({_level} vth0={vth0})"), Configure).Single().Exports.Single();

    [TestCase("w=2u l=0.5u", "nch.1")]
    [TestCase("w=2u l=2u", "nch.2")]
    [TestCase("w=20u l=0.5u", "nch.3")]
    [TestCase("w=20u l=2u", "nch.4")]
    // Edges that are shared belong to the bin that starts there
    [TestCase("w=2u l=1u", "nch.2")]
    [TestCase("w=5u l=0.5u", "nch.3")]
    [TestCase("w=5u l=1u", "nch.4")]
    // Outer edges
    [TestCase("w=0.5u l=180n", "nch.1")]
    [TestCase("w=2u l=10u", "nch.2")]
    [TestCase("w=5u l=10u", "nch.4")]
    [TestCase("w=100u l=1u", "nch.4")]
    [TestCase("w=100u l=10u", "nch.4")]
    // Rounding errors
    [TestCase("w=2u l={0.06u*3}", "nch.1")]
    // The default size is W=5u, L=5u
    [TestCase("l=0.5u", "nch.3")]
    [TestCase("w=2u", "nch.2")]
    public void When_Size_Expect_Bin(string size, string expected)
    {
        // The order of the models shouldn't matter
        foreach (var bins in new[] { Bins, Enumerable.Reverse(Bins).ToArray() })
        {
            var result = Run(_sources + Lines(bins) + Lines($"M1 d g 0 0 nch {size}"), Configure).Single();
            Assert.That(result.Models["M1"], Is.EqualTo(expected));
        }
    }

    [Test]
    public void When_Binned_Expect_ReferenceCurrent()
    {
        var result = Run(_sources + Lines(Bins) + Lines("M1 d g 0 0 nch w=20u l=2u"), Configure).Single();
        Assert.That(result.Exports[0], Is.LessThan(-1e-6));
        Assert.That(result.Exports[0], Is.EqualTo(GetReference("w=20u l=2u", 0.7)).Within(1e-9).Percent);
    }

    [Test]
    public void When_Step_Expect_BinForEachSimulation()
    {
        var results = Run(_sources + Lines(Bins) + Lines(
            ".PARAM wn=2u",
            "M1 d g 0 0 nch w={wn} l=2u",
            ".STEP PARAM wn LIST 2u 20u 3u"), Configure);
        Assert.That(results.Select(r => r.Models["M1"]), Is.EqualTo(new[] { "nch.2", "nch.4", "nch.2" }));
        Assert.That(results[1].Exports[0], Is.EqualTo(GetReference("w=20u l=2u", 0.7)).Within(1e-9).Percent);
        Assert.That(results[2].Exports[0], Is.EqualTo(GetReference("w=3u l=2u", 0.5)).Within(1e-9).Percent);
    }

    [Test]
    public void When_SubcircuitParameters_Expect_BinForEachInstance()
    {
        var results = Run(_sources + Lines(Bins) + Lines(
            ".PARAM wn=2u",
            "X1 d g 0 cell w={wn}",
            "X2 d g 0 cell w={wn*10}",
            ".SUBCKT cell d g s PARAMS: w=1u",
            "M1 d g s 0 nch w={w} l=2u",
            ".ENDS",
            ".STEP PARAM wn LIST 2u 0.5u 6u"), Configure);
        Assert.That(results.Select(r => r.Models["X1.M1"]), Is.EqualTo(new[] { "nch.2", "nch.2", "nch.4" }));
        Assert.That(results.Select(r => r.Models["X2.M1"]), Is.EqualTo(new[] { "nch.4", "nch.4", "nch.4" }));
    }

    [Test]
    public void When_ModelsInSubcircuit_Expect_LocalBins()
    {
        var result = Run(_sources + Lines(Bins) + Lines(
            "X1 d g 0 cell",
            "M1 d g 0 0 nch w=2u l=2u",
            ".SUBCKT cell d g s",
            "M1 d g s 0 nch w=2u l=2u",
            $".MODEL nch.5 NMOS({_level} lmin=1u lmax=10u wmin=0.5u wmax=5u)",
            ".ENDS"), Configure).Single();
        Assert.That(result.Models["M1"], Is.EqualTo("nch.2"));
        Assert.That(result.Models["X1.M1"], Is.EqualTo("X1.nch.5"));
    }

    [Test]
    public void When_NoBin_Expect_Exception()
    {
        var model = Read(_sources + Lines(Bins) + Lines("M1 d g 0 0 nch w=200u l=2u"), Configure);
        var exception = Assert.Throws<SpiceSharpException>(() => Run(model));
        Assert.That(exception.Message, Does.Contain("Could not find model nch for mosfet M1"));
    }

    [Test]
    public void When_NoBinWithBaseModel_Expect_BaseModel()
    {
        // Models with the exact name are used for any size
        var result = Run(_sources + Lines($".MODEL nch NMOS({_level} lmin=1u lmax=2u)") + Lines(Bins) + Lines(
            "M1 d g 0 0 nch w=200u l=2u",
            "M2 d g 0 0 nch w=20u l=2u"), Configure).Single();
        Assert.That(result.Models["M1"], Is.EqualTo("nch"));
        Assert.That(result.Models["M2"], Is.EqualTo("nch.4"));
    }

    [Test]
    public void When_PMOS_Expect_NegativeCurrent()
    {
        var result = Run(Lines(
            "V1 g 0 -1.5",
            "V2 d 0 -1.5",
            "M1 d g 0 0 pch w=2u l=2u",
            $".MODEL pch.1 PMOS({_level} lmin=1u lmax=10u wmin=1u wmax=10u vth0=-0.4)",
            ".OP",
            ".SAVE I(V2)"), Configure).Single();
        Assert.That(result.Models["M1"], Is.EqualTo("pch.1"));
        Assert.That(result.Exports[0], Is.GreaterThan(1e-6));
    }

    [Test]
    public void When_InitialConditions_Expect_Reference()
    {
        var model = Read(_sources + Lines(Bins) + Lines("M1 d g 0 0 nch w=2u l=2u ic=1,0.5,-0.25"), Configure);
        Assert.That(model.ValidationResult.Select(e => e.Message), Is.Empty);
        Run(model);
        var mosfet = model.Circuit["M1"];
        Assert.That(mosfet.GetProperty<double>("icvds"), Is.EqualTo(1.0));
        Assert.That(mosfet.GetProperty<double>("icvgs"), Is.EqualTo(0.5));
        Assert.That(mosfet.GetProperty<double>("icvbs"), Is.EqualTo(-0.25));
    }
}
