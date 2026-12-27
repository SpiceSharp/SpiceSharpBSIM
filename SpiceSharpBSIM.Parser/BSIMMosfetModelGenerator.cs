using System;
using System.Collections.Generic;
using System.Linq;
using SpiceSharp.Entities;
using SpiceSharpParser.Common.Validation;
using SpiceSharpParser.ModelReaders.Netlist.Spice.Context;
using SpiceSharpParser.ModelReaders.Netlist.Spice.Readers.EntityGenerators;
using SpiceSharpParser.ModelReaders.Netlist.Spice.Readers.EntityGenerators.Models;
using SpiceSharpParser.Models.Netlist.Spice.Objects;
using SpiceSharpParser.Models.Netlist.Spice.Objects.Parameters;
using Model = SpiceSharpParser.ModelReaders.Netlist.Spice.Context.Models.Model;

namespace SpiceSharpBSIM.Parser;

/// <summary>
/// A generator for mosfet models that also uses the "version" parameter to decide on the model.
/// All levels that are not registered here are left to the generator that was used before.
/// </summary>
internal sealed class BSIMMosfetModelGenerator : MosfetModelGenerator
{
    private readonly IModelGenerator _original;
    private readonly Dictionary<int, Func<string, BSIMModelVersion>> _versionedLevels = [];

    /// <summary>
    /// Creates a new <see cref="BSIMMosfetModelGenerator"/>.
    /// </summary>
    /// <param name="original">The generator for the levels that aren't registered here.</param>
    public BSIMMosfetModelGenerator(IModelGenerator original)
    {
        _original = original ?? throw new ArgumentNullException(nameof(original));

        // Only levels that are added from now on belong here, the default ones could have been changed in the original.
        Levels.Clear();
    }

    /// <summary>
    /// Adds a level for which the model depends on the version.
    /// </summary>
    /// <param name="level">The level.</param>
    /// <param name="selector">
    /// Gets the model for a version. The argument is <c>null</c> if no version was specified.
    /// It should return <c>null</c> if there is no model for the version.
    /// </param>
    public void AddVersionedLevel(int level, Func<string, BSIMModelVersion> selector)
        => _versionedLevels[level] = selector;

    /// <inheritdoc />
    public override Model Generate(string id, string type, ParameterCollection parameters, IReadingContext context)
    {
        var levelParameter = Find(parameters, "level");
        int level = levelParameter == null ? 1 : (int)Math.Round(context.Evaluator.EvaluateDouble(levelParameter.Value));
        if (!_versionedLevels.TryGetValue(level, out var selector))
        {
            return Levels.ContainsKey(level)
                ? base.Generate(id, type, parameters, context)
                : _original.Generate(id, type, parameters, context);
        }

        // Find the model for the version
        var versionParameter = Find(parameters, "version");
        string version = versionParameter?.Value.Trim('\'', '"', ' ');
        var modelVersion = selector(version);
        if (modelVersion == null)
        {
            context.Result.ValidationResult.AddError(
                ValidationEntrySource.Reader,
                $"Unsupported version {version} for level {level} of model {id}",
                versionParameter?.LineInfo);
            return null;
        }
        if (modelVersion.Replacement != null)
        {
            context.Result.ValidationResult.AddWarning(
                ValidationEntrySource.Reader,
                $"Version {version} of model {id} is not available, {modelVersion.Replacement} is used instead",
                versionParameter?.LineInfo);
        }

        var model = modelVersion.Create(id, type);
        if (version != null && modelVersion.PassVersion)
            model.Entity.SetParameter("version", version);

        // All other parameters are for the model itself
        var modelParameters = new ParameterCollection();
        foreach (Parameter parameter in parameters)
        {
            if (!ReferenceEquals(parameter, levelParameter) && !ReferenceEquals(parameter, versionParameter))
                modelParameters.Add(parameter);
        }
        SetParameters(context, model.Entity, model, BSIMReaderHelper.SetIntegerParameters(context, model.Entity, modelParameters), type);
        return model;
    }

    private static AssignmentParameter Find(ParameterCollection parameters, string name)
        => parameters.OfType<AssignmentParameter>().FirstOrDefault(p => p.Name.Equals(name, StringComparison.OrdinalIgnoreCase));
}
