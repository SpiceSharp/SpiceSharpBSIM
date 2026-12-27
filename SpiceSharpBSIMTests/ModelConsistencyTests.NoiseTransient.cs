using NUnit.Framework;
using SpiceSharp;
using SpiceSharp.Behaviors;
using SpiceSharp.Components;
using SpiceSharp.Simulations;
using SpiceSharp.Simulations.IntegrationMethods;
using SpiceSharpBSIM.Components.Semiconductors.BSIM;
using System;
using System.Collections.Generic;
using System.Linq;

namespace SpiceSharpBSIMTests;

/// <summary>
/// Tests for transient noise. The small-signal noise analysis is the reference: the variance of a node has to be the
/// integral of the output noise density, after limiting it to the bandwidth of the transient noise sources.
/// </summary>
public partial class ModelConsistencyTests
{
    /// <summary>
    /// A conductance without noise.
    /// </summary>
    private static VoltageControlledCurrentSource Conductance(string name, string a, string b, double value)
        => new(name, a, b, a, b, value);

    /// <summary>
    /// Creates a transient noise simulation that resolves the maximum noise frequency.
    /// </summary>
    private static NoiseTransient CreateNoiseTransient(double maxFrequency, int steps, int seed = 1)
    {
        double step = 1.0 / (2.0 * Math.PI * maxFrequency) / 10.0;
        var tran = Tighten(new NoiseTransient("tran", new Trapezoidal
        {
            InitialStep = step,
            MaxStep = step,
            StopTime = steps * step,

            // The timestep already resolves the noise
            LteRelTol = 0.1,
            LteAbsTol = 0.1,
            ChargeTolerance = 1e-9
        }));
        tran.NoiseParameters.MaximumNoiseFrequency = maxFrequency;
        tran.NoiseParameters.Seed = seed;
        return tran;
    }

    /// <summary>
    /// Integrates the output noise density of a small-signal noise analysis over the bandwidth of transient noise.
    /// </summary>
    private static double ExpectedVariance(Circuit ckt, string input, string output, double maxFrequency)
    {
        var frequencies = Enumerable.Range(0, 141).Select(i => maxFrequency * Math.Pow(10.0, -4.0 + i * 0.05)).ToArray();
        var noise = Tighten(new Noise("noise", input, output, frequencies));
        var density = new OutputNoiseDensityExport(noise);
        double total = 0.0, lastFrequency = 0.0, lastValue = double.NaN;
        foreach (int _ in noise.Run(ckt, Noise.ExportNoise))
        {
            double shape = 1.0 + Math.Pow(noise.Frequency / maxFrequency, 2);
            double value = density.Value / (shape * shape);
            total += 0.5 * (value + (double.IsNaN(lastValue) ? value : lastValue)) * (noise.Frequency - lastFrequency);
            lastFrequency = noise.Frequency;
            lastValue = value;
        }
        return total;
    }

    /// <summary>
    /// Computes the variance of a node, without the first tenth of the simulation.
    /// </summary>
    private static double Variance(NoiseTransient tran, Circuit ckt, string node)
    {
        double weight = 0.0, sum = 0.0, squares = 0.0, lastTime = 0.0, reference = 0.0;
        foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
        {
            double dt = tran.Time - lastTime;
            lastTime = tran.Time;
            double value = tran.GetVoltage(node);
            if (dt == 0.0)
                reference = value;
            if (tran.Time < 0.1 * tran.TimeParameters.StopTime)
                continue;
            value -= reference;
            weight += dt;
            sum += dt * value;
            squares += dt * value * value;
        }
        double mean = sum / weight;
        return squares / weight - mean * mean;
    }

    private static void AssertVariance(Circuit ckt, string input, string output, double maxFrequency, int steps = 40000, double tolerance = 0.12)
    {
        double expected = ExpectedVariance(ckt, input, output, maxFrequency);
        double actual = Variance(CreateNoiseTransient(maxFrequency, steps), ckt, output);
        TestContext.Out.WriteLine($"expected {expected:g5}, actual {actual:g5}, ratio {actual / expected:g4}");
        Assert.That(actual, Is.EqualTo(expected).Within(tolerance * expected));
    }

    /// <summary>
    /// Creates a circuit where the gate is connected to the drain, such that only the noise of the transistor matters.
    /// </summary>
    private Circuit CreateDiodeConnected(string type, string model, string mosfet = "", double sign = 1.0)
    {
        var component = CreateMosfet(type, "M1", "", mosfet);
        ((Component)component).Connect("out", "out", "0", "0");
        return new Circuit(CreateModel(type, model), component,
            new CurrentSource("I1", "0", "out", sign * 1e-4),
            new Capacitor("C1", "out", "0", 1e-12));
    }

    private static string WithoutFlicker(string type) => type.StartsWith("BSIM4") ? "fnoimod=0" : "";

    [Test, Parallelizable(ParallelScope.Children)]
    public void When_NoiseTransient_Expect_SmallSignalVariance([ValueSource(nameof(_all))] string type)
        => AssertVariance(CreateDiodeConnected(type, WithoutFlicker(type)), "I1", "out", 5e8);

    [Parallelizable(ParallelScope.Children)]
    [TestCase("BSIM3", "noimod=2 noia=0 noib=0 noic=0", "")]
    [TestCase("BSIM3v2", "noimod=4", "")]
    [TestCase("BSIM4v5", "tnoimod=1", "")]
    [TestCase("BSIM4v6", "tnoimod=1", "")]
    [TestCase("BSIM4v7", "tnoimod=1 rdsmod=1", "")]
    [TestCase("BSIM4", "tnoimod=1", "")]
    [TestCase("BSIM4", "tnoimod=2", "mult_i=2")]
    [TestCase("BSIM4", "rgatemod=2 rshg=1000 rbodymod=1", "")]
    [TestCase("BSIM4", "rgatemod=3 rshg=1000", "m=3")]
    public void When_NoiseTransientOptions_Expect_SmallSignalVariance(string type, string model, string mosfet)
        => AssertVariance(CreateDiodeConnected(type, WithoutFlicker(type) + " " + model, mosfet), "I1", "out", 5e8);

    /// <summary>
    /// Creates a circuit where the induced gate noise is amplified by the transistor.
    /// </summary>
    private Circuit CreateInducedGateNoiseCircuit(string type, bool swapped, double gate = 1e-4)
    {
        var mosfet = CreateMosfet(type, "M1");
        ((Component)mosfet).Connect(swapped ? new[] { "0", "g", "d", "0" } : new[] { "d", "g", "0", "0" });
        return new Circuit(CreateModel(type, "tnoimod=2 fnoimod=0 igcmod=0 igbmod=0"), mosfet,
            new VoltageSource("Vg", "gi", "0", 0.8), Conductance("Gg", "gi", "g", gate),
            new VoltageSource("Vd", "di", "0", 1.2), Conductance("Gd", "di", "d", 1e-3));
    }

    [Test, Parallelizable(ParallelScope.Children)]
    public void When_InducedGateNoise_Expect_SmallSignalVariance([Values("BSIM4v7", "BSIM4")] string type, [Values] bool swapped,
        [Values("g", "d")] string output)
        => AssertVariance(CreateInducedGateNoiseCircuit(type, swapped), "Vg", output, 5e8);

    [TestCaseSource(nameof(_all))]
    public void When_NoiseTransientFlicker_Expect_SmallSignalDensity(string type)
    {
        // The flicker noise and the channel noise are between the same nodes, so their ratio does not depend on the circuit
        string flicker = type.StartsWith("BSIM4") ? "1overf" : "flicker";
        string[] models = type switch
        {
            "BSIM1" or "BSIM2" => new[] { "kf=1e-26 af=1.1" },
            "BSIM3v0" => new[] { "noimod=1 kf=1e-26 ef=1.2", "noimod=2 ef=0.9" },
            "BSIM3v1" or "BSIM3v2" or "BSIM3" => new[] { "noimod=1 kf=1e-26 ef=1.2", "noimod=2 ef=0.9", "noimod=3", "noimod=4 kf=1e-26" },
            _ => new[] { "fnoimod=0 kf=1e-26 ef=1.2", "fnoimod=1 ef=0.9" }
        };
        foreach (string model in models)
        {
            var ckt = CreateDiodeConnected(type, model);
            double exponent = double.Parse(model.Split(' ').FirstOrDefault(p => p.StartsWith("ef="))?[3..] ?? "1");

            var ratios = new List<double>();
            var noise = Tighten(new Noise("noise", "I1", "out", new[] { 1.0, 1e3 }));
            foreach (int _ in noise.Run(ckt, Noise.ExportNoise))
            {
                var behavior = noise.EntityBehaviors["M1"].GetValue<INoiseBehavior>();
                ratios.Add(behavior.GetProperty<INoiseSource>(flicker).OutputNoiseDensity * Math.Pow(noise.Frequency, exponent) /
                    behavior.GetProperty<INoiseSource>("id").OutputNoiseDensity);
            }
            Assert.That(ratios[0], Is.GreaterThan(0.0));

            var tran = CreateNoiseTransient(1e9, 10);
            foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
            {
                var behavior = tran.EntityBehaviors["M1"].GetValue<ITimeNoiseBehavior>();
                double ratio = behavior.GetProperty<ITimeNoiseSource>(flicker).NoiseDensity /
                    behavior.GetProperty<ITimeNoiseSource>("id").NoiseDensity;
                Assert.That(ratio, Is.EqualTo(ratios[0]).Within(1e-6 * ratios[0]), model);
                Assert.That(ratio, Is.EqualTo(ratios[1]).Within(1e-6 * ratios[1]), model);
                break;
            }
        }
    }

    [Test]
    public void When_NoiseTransientRerun_Expect_SameVoltages([Values("BSIM1", "BSIM2", "BSIM3", "BSIM4")] string type)
    {
        string model = type == "BSIM4" ? "tnoimod=2" : "";
        var ckt = CreateDiodeConnected(type, model);
        var tran = CreateNoiseTransient(1e9, 200);
        var voltage = new RealVoltageExport(tran, "out");
        var reference = new List<double>();
        foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
            reference.Add(voltage.Value);

        // The operating point does not have noise
        var op = Tighten(new OP("op"));
        foreach (int _ in op.Run(ckt))
            Assert.That(reference[0], Is.EqualTo(op.GetVoltage("out")).Within(1e-9));
        Assert.That(reference.Skip(1).Max(v => Math.Abs(v - reference[0])), Is.GreaterThan(1e-6));

        var same = new List<double>();
        foreach (int _ in tran.Rerun(Transient.ExportTransient))
            same.Add(voltage.Value);
        Assert.That(same, Is.EqualTo(reference));

        tran.NoiseParameters.Seed++;
        var other = new List<double>();
        foreach (int _ in tran.Rerun(Transient.ExportTransient))
            other.Add(voltage.Value);
        Assert.That(other[^1], Is.Not.EqualTo(reference[^1]));
    }

    [Test]
    public void When_NoiseTransientSubcircuits_Expect_IndependentNoise([Values("BSIM3", "BSIM4")] string type)
    {
        var mosfet = CreateMosfet(type, "M1");
        ((Component)mosfet).Connect("out", "out", "0", "0");
        var definition = new SubcircuitDefinition(new Circuit(mosfet, new CurrentSource("I1", "0", "out", 1e-4),
            new Capacitor("C1", "out", "0", 1e-12)), "out");
        var ckt = new Circuit(CreateModel(type), new Subcircuit("X1", definition, "a"), new Subcircuit("X2", definition, "b"));

        double sumA = 0.0, sumB = 0.0, product = 0.0;
        double? startA = null, startB = null;
        var tran = CreateNoiseTransient(1e9, 2000);
        foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
        {
            double a = tran.GetVoltage("a") - (startA ??= tran.GetVoltage("a"));
            double b = tran.GetVoltage("b") - (startB ??= tran.GetVoltage("b"));
            sumA += a * a;
            sumB += b * b;
            product += a * b;
        }
        Assert.That(sumA, Is.GreaterThan(0.0));
        Assert.That(sumB, Is.GreaterThan(0.0));
        Assert.That(Math.Abs(product) / Math.Sqrt(sumA * sumB), Is.LessThan(0.9));
    }

    [Test]
    public void When_PartitionNoiseOfTransistorThatIsOff_Expect_SmallVoltage([Values("BSIM4v5", "BSIM4v6", "BSIM4v7", "BSIM4")] string type)
    {
        // A part of the channel noise is a voltage in series with the source, that increases when the transistor turns off
        double SourceNoise(string model)
        {
            var tran = CreateNoiseTransient(1e10, 10);
            foreach (int _ in tran.Run(CreateCircuit(type, new[] { 1.2, 0.0, 0.0, 0.0 }, model, "nrs=1 nrd=1"), Transient.ExportTransient))
                return tran.EntityBehaviors["M1"].GetProperty<ITimeNoiseSource>("rs").NoiseDensity;
            return double.NaN;
        }
        double factor = 4.0 * Constants.Boltzmann * Constants.ReferenceTemperature;
        double conductance = SourceNoise("tnoimod=0") / factor;
        double rms = Math.Sqrt(SourceNoise("tnoimod=1") * Math.PI / 4.0 * 1e10) / conductance;
        TestContext.Out.WriteLine($"conductance {conductance:g4}, rms voltage {rms:g4}");
        Assert.That(rms, Is.GreaterThan(0.0).And.LessThan(3e-3));
    }

    [Test, Parallelizable(ParallelScope.Children)]
    public void When_PartitionNoiseIsLimited_Expect_SameDrainNoise([Values("BSIM4v6", "BSIM4v7", "BSIM4")] string type)
    {
        // Weak inversion, where the voltage in series with the source would be more than a few millivolts
        var ckt = CreateCircuit(type, new[] { 0.6, 0.05, 0.0, 0.0 }, "tnoimod=1 fnoimod=0");
        ckt.Remove("M1");
        var mosfet = CreateMosfet(type, "M1");
        ((Component)mosfet).Connect("out", "g", "s", "b");
        ckt.Add(mosfet);
        ckt.Add(Conductance("Gd", "d", "out", 2e-5));
        AssertVariance(ckt, "Vg", "out", 5e8);
    }

    [Test]
    public void When_NoiseTransientSwitching_Expect_SmallNoise([ValueSource(nameof(_all))] string type)
    {
        // Go through all operating regions, and swap the drain and source
        string[] models = type switch
        {
            "BSIM4" or "BSIM4v7" => new[] { "tnoimod=0", "tnoimod=1", "tnoimod=2 rgatemod=2 rbodymod=1", "tnoimod=2 rnoic=3" },
            "BSIM4v5" or "BSIM4v6" => new[] { "tnoimod=0", "tnoimod=1 rnoib=2", "rgatemod=3 rbodymod=2" },
            "BSIM1" or "BSIM2" => new[] { "" },
            _ => new[] { "noimod=1 kf=1e-26", "noimod=2" }
        };
        double vdd = Supply(type);
        foreach (string model in models)
        {
            var ckt = CreateCircuit(type, new double[4], model);
            ckt["Vd"].SetParameter<IWaveformDescription>("waveform", new Pulse(-vdd, vdd, 1e-10, 1e-9, 1e-9, 1e-9, 4e-9));
            ckt["Vg"].SetParameter<IWaveformDescription>("waveform", new Pulse(0.0, 2.0 * vdd, 1e-10, 3e-10, 3e-10, 4e-10, 1.4e-9));
            ckt["Vb"].SetParameter("dc", -vdd);

            double Maximum(Transient tran)
            {
                double maximum = 0.0;
                var current = new RealCurrentExport(tran, "Vd");
                foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
                {
                    Assert.That(double.IsFinite(current.Value), model);
                    maximum = Math.Max(maximum, Math.Abs(current.Value));
                }
                return maximum;
            }
            double reference = Maximum(new Transient("tran", 1e-11, 1e-8, 2e-11));
            var noisy = new NoiseTransient("tran", new Trapezoidal { InitialStep = 1e-11, StopTime = 1e-8, MaxStep = 2e-11 });
            noisy.NoiseParameters.MaximumNoiseFrequency = 1e10;
            Assert.That(Maximum(noisy), Is.EqualTo(reference).Within(0.1 * reference), model);
        }
    }

    [Test]
    public void When_NoiseTransient_Expect_DeterministicExports()
    {
        // The noise sources use the same names as some properties of the transistor
        var ckt = CreateDiodeConnected("BSIM3", "noimod=1 kf=1e-26");
        var tran = CreateNoiseTransient(1e9, 100);
        foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
        {
            var behavior = tran.EntityBehaviors["M1"].GetValue<ITimeNoiseBehavior>();
            Assert.That(behavior.GetProperty<double>("id"), Is.EqualTo(1e-4).Within(1e-5));

            // The densities are the ones of the accepted timepoint
            Assert.That(behavior.GetProperty<ITimeNoiseSource>("flicker").NoiseDensity / behavior.GetProperty<double>("id"),
                Is.EqualTo(tran.EntityBehaviors["M1"].GetProperty<ITimeNoiseSource>("flicker").NoiseDensity / behavior.GetProperty<double>("id")));
        }
    }

    [Test]
    public void When_CorrelatedNoiseTransitTimeIsZero_Expect_NoGateNoise()
    {
        var ckt = CreateInducedGateNoiseCircuit("BSIM4", false);
        ckt["mod"].SetParameter("rnoib", 0.0);
        var tran = CreateNoiseTransient(1e9, 100);
        foreach (int _ in tran.Run(ckt, Transient.ExportTransient))
        {
            var source = (CorrelatedTimeNoiseThermal)tran.EntityBehaviors["M1"].GetProperty<ITimeNoiseSource>("corl");
            Assert.That(source.GateCurrent, Is.Zero);
            Assert.That(source.Current, Is.Not.Zero);
        }
    }
}
