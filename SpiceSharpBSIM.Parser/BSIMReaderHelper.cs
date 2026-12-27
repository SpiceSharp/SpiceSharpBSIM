using System;
using System.Globalization;
using SpiceSharp.Entities;
using SpiceSharpParser;
using SpiceSharpParser.ModelReaders.Netlist.Spice.Context;
using SpiceSharpParser.Models.Netlist.Spice.Objects;
using SpiceSharpParser.Models.Netlist.Spice.Objects.Parameters;

namespace SpiceSharpBSIM.Parser;

/// <summary>
/// Helper methods for registering BSIM models.
/// </summary>
internal static class BSIMReaderHelper
{
    /// <summary>
    /// Gets the generator for BSIM models, and registers it if necessary.
    /// </summary>
    /// <param name="reader">The reader.</param>
    /// <returns>The generator.</returns>
    public static BSIMMosfetModelGenerator GetBSIMModelGenerator(this SpiceSharpReader reader)
    {
        var models = reader.Settings.Mappings.Models;
        var original = models.GetValue("NMOS", false);
        if (!ReferenceEquals(original, models.GetValue("PMOS", false)))
            throw new NotSupportedException("NMOS and PMOS models should use the same generator.");
        if (original is not BSIMMosfetModelGenerator generator)
        {
            generator = new BSIMMosfetModelGenerator(original);
            models.Map(["PMOS", "NMOS"], generator);
        }
        return generator;
    }

    /// <summary>
    /// Gets the generator for BSIM transistors, and registers it if necessary.
    /// </summary>
    /// <param name="reader">The reader.</param>
    /// <returns>The generator.</returns>
    public static BSIMMosfetGenerator GetBSIMGenerator(this SpiceSharpReader reader)
    {
        var components = reader.Settings.Mappings.Components;
        var original = components.GetValue("M", false);
        if (original is not BSIMMosfetGenerator generator)
        {
            generator = new BSIMMosfetGenerator(original);
            components.Map("M", generator);
        }
        return generator;
    }

    /// <summary>
    /// Sets the integer parameters of an entity, like mobmod or capmod. The parser itself only sets parameters
    /// as a double, which these parameters don't support.
    /// </summary>
    /// <param name="context">The context.</param>
    /// <param name="entity">The entity.</param>
    /// <param name="parameters">The parameters.</param>
    /// <returns>The other parameters, that still need to be set.</returns>
    public static ParameterCollection SetIntegerParameters(IReadingContext context, IEntity entity, ParameterCollection parameters)
    {
        var remaining = new ParameterCollection();
        foreach (Parameter parameter in parameters)
        {
            if (parameter is not AssignmentParameter ap || !entity.TryGetProperty<int>(ap.Name, out _))
            {
                remaining.Add(parameter);
                continue;
            }

            try
            {
                entity.SetParameter(ap.Name, ToInteger(context.Evaluator.EvaluateDouble(ap.Value)));
            }
            catch (Exception)
            {
                // The parser will run into the same issue, and adds it to the validation results
                remaining.Add(parameter);
                continue;
            }

            // Expressions can have another value for each simulation
            if (!double.TryParse(ap.Value, NumberStyles.Float, CultureInfo.InvariantCulture, out _))
            {
                context.SimulationPreparations.ExecuteActionBeforeSetup(simulation =>
                {
                    var evaluator = context.EvaluationContext.GetSimulationContext(simulation).Evaluator;
                    entity.SetParameter(ap.Name, ToInteger(evaluator.EvaluateDouble(ap.Value)));
                });
            }
        }
        return remaining;
    }

    private static int ToInteger(double value) => checked((int)Math.Round(value));
}
