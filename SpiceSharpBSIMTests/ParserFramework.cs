using System;
using System.Collections.Generic;
using System.Linq;
using NUnit.Framework;
using SpiceSharp.Components;
using SpiceSharp.Simulations;
using SpiceSharpParser;
using SpiceSharpParser.ModelReaders.Netlist.Spice;

namespace SpiceSharpBSIMTests;

/// <summary>
/// Helper methods for testing netlists.
/// </summary>
public abstract class ParserFramework : Framework
{
    /// <summary>
    /// The result of a simulation.
    /// </summary>
    /// <param name="Models">The models of the mosfets by the name of the mosfet.</param>
    /// <param name="Exports">The operating point values in the order of the .SAVE statement.</param>
    protected record Result(Dictionary<string, string> Models, double[] Exports);

    /// <summary>
    /// Reads a netlist.
    /// </summary>
    protected static SpiceSharpModel Read(string netlist, Action<SpiceSharpReader> configure)
    {
        var parser = new SpiceNetlistParser();
        parser.Settings.Lexing.HasTitle = false;
        var parseResult = parser.ParseNetlist(netlist + Environment.NewLine + ".END" + Environment.NewLine);
        Assert.That(parseResult.ValidationResult.HasError, Is.False);

        var reader = new SpiceSharpReader();
        reader.Settings.CaseSensitivity.IsModelTypeCaseSensitive = false;
        configure(reader);
        return reader.Read(parseResult.FinalModel);
    }

    /// <summary>
    /// Reads a netlist without errors or warnings, and runs all simulations.
    /// </summary>
    protected static List<Result> Run(string netlist, Action<SpiceSharpReader> configure)
    {
        var model = Read(netlist, configure);
        Assert.That(model.ValidationResult.Select(e => e.Message), Is.Empty);
        var results = Run(model);
        Assert.That(model.ValidationResult.Select(e => e.Message), Is.Empty);
        return results;
    }

    /// <summary>
    /// Runs all simulations.
    /// </summary>
    protected static List<Result> Run(SpiceSharpModel model)
    {
        var results = new List<Result>();
        foreach (var simulation in model.Simulations)
        {
            double[] exports = [];
            foreach (int code in simulation.InvokeEvents(simulation.Run(model.Circuit, -1)))
            {
                if (code == OP.ExportOperatingPoint)
                    exports = model.Exports.Where(e => e.Simulation == simulation).Select(e => e.Extract()).ToArray();
            }
            results.Add(new Result(
                model.Circuit.OfType<Component>().Where(c => c.Model != null).ToDictionary(c => c.Name, c => c.Model),
                exports));
        }
        return results;
    }
}
